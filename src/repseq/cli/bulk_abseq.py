#!/usr/bin/env python3
"""
Preprocess bulk NEB AbSeq data using pRESTO Python commands directly.

Replicates presto-abseq.sh pipeline:
  FilterSeq → MaskPrimers → PairSeq → BuildConsensus → PairSeq →
  AssemblePairs → (MaskPrimers C-region) → ParseHeaders → CollapseSeq →
  SplitSeq → ParseHeaders table → ParseLog
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path
from typing import Iterable, List, Optional

from repseq.cli._bulk_common import (
    clear_sample_outdir,
    escapes_run_dir,
    ensure_single_dir,
    fastq_to_fasta,
    read_sample_list,
    run_cmd,
    validate_sample_id,
    working_dir,
    write_sample_list_from_samplesheet,
)
from repseq.utils import parse_bool

from repseq.cli.annotate import (
    _file_content_hash,
    fingerprint_diff,
    fingerprint_hash,
    read_fingerprint,
    write_fingerprint,
)

PRESTO_FINGERPRINT_SUFFIX = "_presto-params.json"

# nproc and sample_workers only change how fast the run goes, top_dir/samplesheet
# only where it reads its list from -- none of them change a single output base.
PRESTO_FINGERPRINT_IGNORE = {
    "skip_existing", "allow_external_output", "nproc", "sample_workers",
    "top_dir", "samplesheet", "project_id",
}
# Arguments whose VALUE is a file the run reads. Recorded by content, not by
# path: a primer FASTA edited in place, or an IMGT V reference rebuilt at the
# same path by scripts/setup_igblast.py, changes MaskPrimers and AssemblePairs
# output while the path string stays identical -- and the cache would hand
# back the old result forever.
PRESTO_FINGERPRINT_FILE_ARGS = (
    "primer_r1", "primer_r2", "path_ic", "ref_v", "ref_phix",
    "script_phix_removal", "script_fastq2fasta",
)
# Arguments parse_bool()ed before use, so "true"/"TRUE"/"True" mean the same
# thing. Fingerprinted raw, they are three different strings and a cosmetic
# YAML edit forces a recompute -- which on a shared, archived copy is not
# wasted compute but the _escapes_run_dir refusal, i.e. an unrunnable run.
PRESTO_FINGERPRINT_BOOL_ARGS = (
    "run_presto", "run_phix_removal", "phix_exists", "cs_keep",
)
# Only these two files decide what pRESTO does; the rest of the repo does not.
_PRESTO_CODE_FILES = ("bulk_abseq.py", "_bulk_common.py")


def _presto_code_version() -> str:
    """Content hash of the pRESTO driver, not the repo's git revision.

    _code_version() is the HEAD sha plus a "-dirty" flag, which is wrong here
    in both directions. Any unrelated commit changes it, invalidating every
    fingerprint at once -- and for a run whose data/presto is a symlink to an
    archived copy, "recompute" is then refused outright, so committing would
    leave that run unable to preprocess at all. Meanwhile "<sha>-dirty" is a
    constant across different dirty trees, so editing this module's hardcoded
    pipeline parameters (fs_qual, bc_mincount, ap_maxerr, cs_miss ...) -- which
    are in neither argv nor the sha -- changed the output and not the
    fingerprint.

    Hashing the two files that actually drive pRESTO gets both cases right.
    """
    here = Path(__file__).resolve().parent
    parts = []
    for name in _PRESTO_CODE_FILES:
        parts.append(f"{name}:{_file_content_hash(here / name)}")
    return " ".join(parts)


def presto_fingerprint(args, r1: Path, r2: Path) -> dict:
    """Parameters that determine a sample's pRESTO output."""
    vals = vars(args)
    phix_on = parse_bool(vals.get("run_phix_removal", "FALSE")) or parse_bool(
        vals.get("phix_exists", "FALSE"))
    params = {}
    for k, v in sorted(vals.items()):
        if k in PRESTO_FINGERPRINT_IGNORE:
            continue
        if k in PRESTO_FINGERPRINT_BOOL_ARGS:
            params[k] = str(parse_bool(v))
            continue
        if k in PRESTO_FINGERPRINT_FILE_ARGS:
            # A phix-only input cannot affect output while phix removal is
            # off, and recording it then turns an irrelevant config edit into
            # a recompute.
            if k in ("ref_phix", "script_phix_removal") and not phix_on:
                params[k] = None
                continue
            params[k] = str(v) if v is not None else None
            # Existence matters on its own: align_cregion is switched by
            # path_ic.exists(), which adds a whole MaskPrimers step and
            # changes CollapseSeq's --uf key. The path string alone cannot
            # tell a present internal-C FASTA from a deleted one.
            # expanduser(): main() resolves these with .expanduser(), so
            # hashing the raw string made a "~" path hash as None -- which
            # looks exactly like "no such file" and silently restored the
            # path-only behaviour this branch exists to remove.
            hashed = _file_content_hash(Path(v).expanduser()) if v is not None else None
            params[f"_{k}_hash"] = hashed
            params[f"_{k}_present"] = str(hashed is not None)
            continue
        params[k] = None if v is None else str(v)
    # Reads are large, so hash them: two FASTQs of equal byte length are
    # otherwise indistinguishable here, and a resequenced sample delivered
    # under the same filename would reuse the old result forever.
    # Identity by CONTENT, not by path. With phix removal on, the presto
    # input lives at <top_dir>/<project_id>/data/phix/..., so hashing the path
    # string smuggled project_id back into the fingerprint through the back
    # door -- the very thing PRESTO_FINGERPRINT_IGNORE excludes at the front,
    # and the reason two runs sharing one archived copy could never get a
    # cache hit. Every such miss on a shared copy is a refusal, not a
    # recompute. The basename is kept because it names the sample, which is
    # part of what the output is; the directory is not.
    for tag, path in (("r1", r1), ("r2", r2)):
        params[f"_{tag}_name"] = path.name
        try:
            params[f"_{tag}_size"] = str(path.stat().st_size)
        except OSError:
            params[f"_{tag}_size"] = None
        params[f"_{tag}_hash"] = _file_content_hash(path)
    params["_presto_code"] = _presto_code_version()
    return params


# Told apart from a real mismatch: "no fingerprint" is unknowable, while a
# mismatch is known-wrong. They deserve different answers when the output is
# not ours to regenerate -- see process_one_sample.
NO_FINGERPRINT = ("no parameter fingerprint recorded -- cannot prove the "
                  "existing output matches the current settings")


def _presto_reuse_verdict(args, sample_id, outdir: Path, fp_path: Path,
                          r1: Path, r2: Path) -> str | None:
    """None if the existing output is reusable, else why it is not.

    project_id is excluded from the fingerprint on purpose. A run dir whose
    data/presto is a symlink to another run's copy is the normal way these
    subjects share preprocessing, and keying on the run that happened to write
    it first would make every such reuse a cache miss -- which is exactly the
    miss that deletes the shared copy.
    """
    required = [
        outdir / f"{sample_id}-final_collapse-unique_atleast-2.fasta",
        outdir / f"{sample_id}-final_collapse-unique_atleast-2.fastq.gz",
        outdir / f"{sample_id}-final_collapse-unique.fasta",
        outdir / f"{sample_id}-final_total.fastq.gz",
    ]
    missing = [p.name for p in required if not p.exists()]
    if missing:
        return f"missing output ({', '.join(missing[:3])})"

    have = read_fingerprint(fp_path)
    if have is None:
        return NO_FINGERPRINT
    want = presto_fingerprint(args, r1, r2)
    if have.get("hash") != fingerprint_hash(want):
        changed = fingerprint_diff(have.get("params", {}), want)
        return "parameters changed: " + "; ".join(changed[:6])
    return None

# Re-exported for backward compatibility: bulk_dual_primer.py / bulk_no_umi.py
# historically imported these generic helpers from this module. They now
# live in _bulk_common.py (the shared home for anything not specific to the
# AbSeq protocol), imported above and re-exported here unchanged.
__all__ = [
    "ensure_single_dir", "fastq_to_fasta", "read_sample_list", "run_cmd",
    "working_dir", "write_sample_list_from_samplesheet", "run_presto_abseq",
    "parse_args", "main",
]


def run_presto_abseq(
    sample_id: str,
    r1: Path,
    r2: Path,
    primer_r1: Path,
    primer_r2: Path,
    path_ic: Optional[Path],
    ref_v: Path,
    outdir: Path,
    coord: str,
    nproc: int,
    log_path: Path,
    # Pipeline parameters (presto-abseq.sh defaults)
    fs_qual: int = 20,
    mp_uidlen: int = 17,
    mp_r1_start: int = 0,
    mp_r1_maxerr: float = 0.2,
    mp_r2_maxerr: float = 0.5,
    cregion_maxlen: int = 100,
    cregion_maxerr: float = 0.3,
    bc_prcons: float = 0.6,
    bc_qual: int = 0,
    bc_mincount: int = 1,
    bc_maxerr: float = 0.1,
    bc_maxgap: float = 0.5,
    ap_maxerr: float = 0.3,
    ap_minlen: int = 8,
    ap_alpha: float = 1e-5,
    ap_minident: float = 0.5,
    ap_evalue: float = 1e-5,
    ap_maxhits: int = 100,
    cs_miss: int = 0,
    cs_keep: bool = False,
) -> None:
    """Run pRESTO AbSeq preprocessing pipeline directly (no shell script)."""
    outdir.mkdir(parents=True, exist_ok=True)
    logdir = outdir / "logs"
    logdir.mkdir(exist_ok=True)
    (outdir / "report").mkdir(exist_ok=True)

    align_cregion = path_ic is not None and path_ic.exists()
    N = sample_id

    with working_dir(outdir):
        # Step 1: FilterSeq quality
        run_cmd([
            "FilterSeq.py", "quality",
            "-s", str(r1), "-q", str(fs_qual), "--nproc", str(nproc),
            "--outname", f"{N}-R1", "--outdir", ".",
            "--log", str(logdir / "quality-1.log"),
        ], log_path)
        run_cmd([
            "FilterSeq.py", "quality",
            "-s", str(r2), "-q", str(fs_qual), "--nproc", str(nproc),
            "--outname", f"{N}-R2", "--outdir", ".",
            "--log", str(logdir / "quality-2.log"),
        ], log_path)

        # Step 2: MaskPrimers score
        run_cmd([
            "MaskPrimers.py", "score",
            "-s", f"{N}-R1_quality-pass.fastq.gz", "-p", str(primer_r1),
            "--mode", "cut", "--start", str(mp_r1_start), "--maxerror", str(mp_r1_maxerr),
            "--nproc", str(nproc),
            "--log", str(logdir / "primers-1.log"), "--outname", f"{N}-R1", "--outdir", ".",
        ], log_path)
        run_cmd([
            "MaskPrimers.py", "score",
            "-s", f"{N}-R2_quality-pass.fastq.gz", "-p", str(primer_r2),
            "--mode", "cut", "--start", str(mp_uidlen), "--barcode",
            "--maxerror", str(mp_r2_maxerr), "--nproc", str(nproc),
            "--log", str(logdir / "primers-2.log"), "--outname", f"{N}-R2", "--outdir", ".",
        ], log_path)

        # Step 3: PairSeq (transfer BARCODE from R2 to R1)
        run_cmd([
            "PairSeq.py",
            "-1", f"{N}-R1_primers-pass.fastq.gz",
            "-2", f"{N}-R2_primers-pass.fastq.gz",
            "--2f", "BARCODE", "--coord", coord,
        ], log_path)

        # Step 4: BuildConsensus
        run_cmd([
            "BuildConsensus.py",
            "-s", f"{N}-R1_primers-pass_pair-pass.fastq.gz",
            "--bf", "BARCODE", "--pf", "PRIMER", "--prcons", str(bc_prcons),
            "-n", str(bc_mincount), "-q", str(bc_qual),
            "--maxerror", str(bc_maxerr), "--maxgap", str(bc_maxgap),
            "--nproc", str(nproc), "--log", str(logdir / "consensus-1.log"),
            "--outname", f"{N}-R1",
        ], log_path)
        run_cmd([
            "BuildConsensus.py",
            "-s", f"{N}-R2_primers-pass_pair-pass.fastq.gz",
            "--bf", "BARCODE", "--pf", "PRIMER",
            "-n", str(bc_mincount), "-q", str(bc_qual),
            "--maxerror", str(bc_maxerr), "--maxgap", str(bc_maxgap),
            "--nproc", str(nproc), "--log", str(logdir / "consensus-2.log"),
            "--outname", f"{N}-R2",
        ], log_path)

        # Step 5: PairSeq (synchronize consensus files)
        run_cmd([
            "PairSeq.py",
            "-1", f"{N}-R1_consensus-pass.fastq.gz",
            "-2", f"{N}-R2_consensus-pass.fastq.gz",
            "--coord", "presto",
        ], log_path)

        # Step 6: AssemblePairs sequential
        run_cmd([
            "AssemblePairs.py", "sequential",
            "-1", f"{N}-R2_consensus-pass_pair-pass.fastq.gz",
            "-2", f"{N}-R1_consensus-pass_pair-pass.fastq.gz",
            "-r", str(ref_v),
            "--coord", "presto", "--rc", "tail",
            "--1f", "CONSCOUNT", "--2f", "PRCONS", "CONSCOUNT",
            "--minlen", str(ap_minlen), "--maxerror", str(ap_maxerr),
            "--alpha", str(ap_alpha), "--scanrev",
            "--minident", str(ap_minident), "--evalue", str(ap_evalue),
            "--maxhits", str(ap_maxhits), "--aligner", "blastn",
            "--nproc", str(nproc), "--log", str(logdir / "assemble.log"),
            "--outname", N,
        ], log_path)
        ph_file = f"{N}_assemble-pass.fastq.gz"

        # Step 7: MaskPrimers align (C-region annotation, optional)
        cregion_fields: List[str] = []
        if align_cregion:
            run_cmd([
                "MaskPrimers.py", "align",
                "-s", ph_file, "-p", str(path_ic),
                "--maxlen", str(cregion_maxlen), "--maxerror", str(cregion_maxerr),
                "--mode", "tag", "--revpr", "--skiprc", "--pf", "CREGION",
                "--log", str(logdir / "cregion.log"),
                "--outname", f"{N}-CR", "--nproc", str(nproc),
            ], log_path)
            ph_file = f"{N}-CR_primers-pass.fastq.gz"
            cregion_fields = ["CREGION"]

        # Step 8: ParseHeaders collapse (min CONSCOUNT)
        run_cmd([
            "ParseHeaders.py", "collapse",
            "-s", ph_file, "-f", "CONSCOUNT", "--act", "min",
            "--outname", f"{N}-final",
        ], log_path)
        Path(f"{N}-final_reheader.fastq.gz").rename(f"{N}-final_total.fastq.gz")

        # Step 9: CollapseSeq
        collapse_cmd = [
            "CollapseSeq.py",
            "-s", f"{N}-final_total.fastq.gz", "-n", str(cs_miss),
            "--uf", "PRCONS", *cregion_fields,
            "--cf", "CONSCOUNT", "--act", "sum",
            "--inner", "--outname", f"{N}-final",
        ]
        if cs_keep:
            collapse_cmd.append("--keepmiss")
        run_cmd(collapse_cmd, log_path)

        # Step 10: SplitSeq group (CONSCOUNT >= 2)
        run_cmd([
            "SplitSeq.py", "group",
            "-s", f"{N}-final_collapse-unique.fastq.gz",
            "-f", "CONSCOUNT", "--num", "2",
        ], log_path)

        # Step 11: ParseHeaders table
        run_cmd([
            "ParseHeaders.py", "table",
            "-s", f"{N}-final_total.fastq.gz",
            "-f", "ID", "PRCONS", *cregion_fields, "CONSCOUNT",
            "--outname", "final-total", "--outdir", str(logdir),
        ], log_path)
        run_cmd([
            "ParseHeaders.py", "table",
            "-s", f"{N}-final_collapse-unique.fastq.gz",
            "-f", "ID", "PRCONS", *cregion_fields, "CONSCOUNT", "DUPCOUNT",
            "--outname", "final-unique", "--outdir", str(logdir),
        ], log_path)
        run_cmd([
            "ParseHeaders.py", "table",
            "-s", f"{N}-final_collapse-unique_atleast-2.fastq.gz",
            "-f", "ID", "PRCONS", *cregion_fields, "CONSCOUNT", "DUPCOUNT",
            "--outname", "final-unique-atleast2", "--outdir", str(logdir),
        ], log_path)

        # Step 12: ParseLog
        parse_log_cmds: List[List[str]] = [
            [
                "ParseLog.py", "-l",
                str(logdir / "primers-1.log"), str(logdir / "primers-2.log"),
                "-f", "ID", "BARCODE", "PRIMER", "ERROR",
                "--outdir", str(logdir),
            ],
            [
                "ParseLog.py", "-l",
                str(logdir / "consensus-1.log"), str(logdir / "consensus-2.log"),
                "-f", "BARCODE", "SEQCOUNT", "CONSCOUNT", "PRIMER",
                "PRCONS", "PRCOUNT", "PRFREQ", "ERROR",
                "--outdir", str(logdir),
            ],
            [
                "ParseLog.py", "-l", str(logdir / "assemble.log"),
                "-f", "ID", "REFID", "LENGTH", "OVERLAP", "GAP", "ERROR",
                "PVALUE", "EVALUE1", "EVALUE2", "IDENTITY", "FIELDS1", "FIELDS2",
                "--outdir", str(logdir),
            ],
        ]
        if align_cregion:
            parse_log_cmds.append([
                "ParseLog.py", "-l", str(logdir / "cregion.log"),
                "-f", "ID", "PRIMER", "ERROR",
                "--outdir", str(logdir),
            ])
        for cmd in parse_log_cmds:
            run_cmd(cmd, log_path)


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Preprocess bulk AbSeq using pRESTO directly.")
    p.add_argument("-J", "--project-id", required=True)
    p.add_argument("-T", "--top-dir", required=True)
    p.add_argument("-Y", "--nproc", type=int, required=True)
    p.add_argument("-A", "--run-phix-removal", required=True)
    p.add_argument("-P", "--phix-exists", required=True)
    p.add_argument("-B", "--run-presto", required=True)
    p.add_argument("-C", "--script-phix-removal", default=None,
                   help="Path to phix removal script (optional).")
    p.add_argument("-E", "--script-fastq2fasta", default=None,
                   help="Path to fastq2fasta.py (optional; built-in fallback used if absent).")
    p.add_argument("-G", "--ref-phix", default=None)
    p.add_argument("-H", "--primer-r1", required=True)
    p.add_argument("-I", "--primer-r2", required=True)
    p.add_argument("-K", "--path-ic", required=True)
    p.add_argument("-L", "--ref-v", required=True)
    p.add_argument("-M", "--coord", default="illumina")
    p.add_argument("-N", "--cs-keep", default="false",
                   help="Kept for CLI compatibility; pipeline uses CS_KEEP=true (--keepmiss).")
    p.add_argument("--mp-uidlen", type=int, default=17,
                   help="UMI length preceding the Read 2 primer (AbSeq default 17). "
                        "Set to match the actual protocol's UMI length (e.g. 8 for "
                        "Vollmers2013) -- MaskPrimers reads the barcode from this many "
                        "bases before --start on Read 2.")
    p.add_argument("--samplesheet", default=None,
                   help="CSV/TSV samplesheet; generates sample_list_<proj>.csv automatically.")
    p.add_argument("--skip-existing", default="FALSE",
                   help="Reuse a sample's existing pRESTO output when its inputs and "
                        "parameters are unchanged (default FALSE: always recompute). "
                        "Preprocess DELETES the sample's output folder before it runs, "
                        "so without this a re-run destroys the previous result before "
                        "producing anything -- and when data/presto is a symlink to an "
                        "archived copy, it destroys the archive.")
    p.add_argument("--allow-external-output", default="FALSE",
                   help="Permit deleting a sample's pRESTO output when it resolves "
                        "outside this run's own directory -- i.e. when data/presto is "
                        "a symlink to another run's (often archived) copy. Off by "
                        "default: that deletion removes the copy for every run sharing "
                        "it, and the symlink makes it look local.")
    p.add_argument("--sample-workers", type=int, default=1,
                   help="Samples to preprocess concurrently (default 1: sequential, the "
                        "original behavior). Each worker still runs every presto tool at "
                        "--nproc, so total cores in flight is roughly "
                        "sample_workers * nproc -- size both together against what's "
                        "actually free, not just nproc alone.")
    return p.parse_args(argv)


def _append_log(path_log: Path, text: str) -> None:
    # No lock: POSIX O_APPEND writes below PIPE_BUF (4096 bytes) are atomic,
    # and every write here is a handful of short lines, so concurrent samples
    # (--sample-workers > 1, separate processes) can't tear a line in half.
    # This file is a human-readable trace only; nothing downstream parses it.
    with path_log.open("a") as fh:
        fh.write(text)


def process_one_sample(
    idx: int,
    sample_id: str,
    path_raw: Path,
    fn_r1: str,
    fn_r2: str,
    *,
    path_log: Path,
    path_aux: Path,
    path_output_pr: Path,
    path_output_pa: Path,
    path_run_root: Path,
    run_phix: bool,
    phix_exists: bool,
    run_presto: bool,
    primer_r1: Path,
    primer_r2: Path,
    path_ic: Path,
    ref_v: Path,
    script_q2a: Optional[Path],
    args: argparse.Namespace,
) -> None:
    """One sample's phix-removal + presto-abseq + fastq2fasta, start to finish.

    Module-level (not a closure) and takes every path/flag explicitly so it
    can be pickled and sent to a worker *process* -- run_presto_abseq does
    ``os.chdir`` for the duration of a sample (see working_dir() in
    _bulk_common.py), which is process-global state. Threads would race on
    it and silently run one sample's presto commands inside another
    sample's output directory; separate processes each have their own cwd.
    """
    sample_id = validate_sample_id(sample_id)
    raw_1 = path_raw / fn_r1
    raw_2 = path_raw / fn_r2
    _append_log(path_log, f"IDX: {idx}; CUR_ID: {sample_id}\n - R1: {raw_1}\n - R2: {raw_2}\n")

    # Phix removal (optional)
    if run_phix:
        _append_log(path_log, "- phix removal\n")
        log_pr = path_aux / f"log_PR_{idx}_{sample_id}_{datetime.now():%m%d%Y_%H%M%S}.log"
        cmd_base = [
            str(args.script_phix_removal),
            "-r", str(Path(args.ref_phix).expanduser().resolve()),
            "-o", str(path_output_pr),
            "-p", str(args.nproc),
        ]
        run_cmd([*cmd_base, "-s", str(raw_1), "-n", f"{sample_id}_R1"], log_pr)
        run_cmd([*cmd_base, "-s", str(raw_2), "-n", f"{sample_id}_R2"], log_pr)
        input_abseq_1 = path_output_pr / f"{sample_id}_R1_nophix_selected.fastq"
        input_abseq_2 = path_output_pr / f"{sample_id}_R2_nophix_selected.fastq"
    else:
        if phix_exists:
            input_abseq_1 = path_output_pr / f"{sample_id}_R1_nophix_selected.fastq"
            input_abseq_2 = path_output_pr / f"{sample_id}_R2_nophix_selected.fastq"
        else:
            input_abseq_1 = raw_1
            input_abseq_2 = raw_2

    # pRESTO AbSeq pipeline
    if run_presto:
        _append_log(path_log, "- presto-abseq pipeline\n")
        log_pa = path_aux / f"log_PA_{idx}_{sample_id}_{datetime.now():%m%d%Y_%H%M%S}.log"
        path_output_pa_id = path_output_pa / sample_id
        fp_path = path_output_pa_id / f"{sample_id}{PRESTO_FINGERPRINT_SUFFIX}"
        allow_external = parse_bool(getattr(args, "allow_external_output", "FALSE"))
        if parse_bool(getattr(args, "skip_existing", "FALSE")):
            verdict = _presto_reuse_verdict(
                args, sample_id, path_output_pa_id, fp_path,
                input_abseq_1, input_abseq_2,
            )
            if verdict is None:
                _append_log(path_log, f"    SKIP {sample_id}: reusing existing presto output\n")
                return
            if (verdict is NO_FINGERPRINT and not allow_external
                    and escapes_run_dir(path_output_pa_id, path_run_root) is not None):
                # An archive written before fingerprints existed has complete
                # output and no fingerprint. Recomputing it is refused (it is
                # not ours to delete), so refusing to reuse it as well would
                # leave the run with nothing it can do -- every existing
                # shared copy unusable and unrecomputable at once. "Cannot
                # prove it matches" is not "known to differ": reuse it and say
                # so on every run. A real MISMATCH still refuses below, since
                # that one IS known to differ.
                msg = (f"    REUSING {sample_id} unverified: {verdict}, and it "
                       f"lives outside this run so it cannot be regenerated here\n")
                _append_log(path_log, msg)
                print(f"warning: reusing {sample_id}'s preprocessing output without "
                      f"verifying it -- no fingerprint, and it is outside this run "
                      f"({path_output_pa_id.resolve()}). Pass --allow-external-output "
                      f"TRUE to regenerate it instead.")
                return
            _append_log(path_log, f"    Recomputing {sample_id}: {verdict}\n")

        # Destructive, and deliberately the last thing before the run: the
        # sample's whole folder goes, so a partial previous attempt cannot be
        # mistaken for a complete one. Everything that could decide against
        # recomputing has to happen above this line. Shared with the other
        # protocols so the guard cannot be present in one driver and missing
        # in the next.
        clear_sample_outdir(
            path_output_pa_id, path_run_root, path_output_pa, sample_id,
            lambda line: _append_log(path_log, line),
            allow_external=allow_external,
        )

        run_presto_abseq(
            sample_id=sample_id,
            r1=input_abseq_1,
            r2=input_abseq_2,
            primer_r1=primer_r1,
            primer_r2=primer_r2,
            path_ic=path_ic,
            ref_v=ref_v,
            outdir=path_output_pa_id,
            coord=args.coord,
            nproc=args.nproc,
            log_path=log_pa,
            cs_keep=parse_bool(args.cs_keep),
            mp_uidlen=args.mp_uidlen,
        )

        # Convert FASTQ to FASTA
        _append_log(path_log, "    Converting output fastq to fasta\n")
        for fastq_name in (
            f"{sample_id}-final_collapse-unique_atleast-2.fastq.gz",
            f"{sample_id}-final_collapse-unique.fastq.gz",
        ):
            fastq_to_fasta(path_output_pa_id / fastq_name, log_pa, script=script_q2a)

        # Written last, so it only ever describes a run that finished. An
        # interrupted sample leaves no fingerprint and is recomputed.
        write_fingerprint(
            fp_path, presto_fingerprint(args, input_abseq_1, input_abseq_2)
        )


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)

    run_phix = parse_bool(args.run_phix_removal)
    phix_exists = parse_bool(args.phix_exists)
    run_presto = parse_bool(args.run_presto)

    path_root = Path(args.top_dir).expanduser().resolve()
    path_proj = path_root / args.project_id
    path_aux = path_proj / "aux"
    path_output_pr = path_proj / "data" / "phix"
    path_output_pa = path_proj / "data" / "presto"
    for p in (path_proj, path_aux, path_output_pr, path_output_pa):
        p.mkdir(parents=True, exist_ok=True)

    path_list = path_aux / f"sample_list_{args.project_id}.csv"
    if args.samplesheet:
        write_sample_list_from_samplesheet(
            Path(args.samplesheet).expanduser().resolve(), path_list
        )

    script_q2a = (
        Path(args.script_fastq2fasta).expanduser().resolve()
        if args.script_fastq2fasta
        else None
    )
    timestamp = datetime.now().strftime("%m%d%Y_%H%M%S")
    path_log = path_aux / f"log_bcr_bulk_abseq_{timestamp}.log"

    try:
        run_cmd(["MaskPrimers.py", "--version"], path_log)
    except FileNotFoundError:
        with path_log.open("a") as fh:
            fh.write("MaskPrimers.py not found; continuing.\n")
    with path_log.open("a") as fh:
        fh.write(f"NPROC={args.nproc}\n")
        fh.write(f"Sample list: {path_list.name}\n")
        fh.write(f"Primers to Read 1: {args.primer_r1}\n")
        fh.write(f"Primers to Read 2: {args.primer_r2}\n")
        fh.write(f"Internal-C fasta: {args.path_ic}\n")
        fh.write(f"V segment reference: {args.ref_v}\n")

    samples = read_sample_list(path_list)
    with path_log.open("a") as fh:
        fh.write(f"N_LINES: {len(samples)}\n")

    primer_r1 = Path(args.primer_r1).expanduser().resolve()
    primer_r2 = Path(args.primer_r2).expanduser().resolve()
    path_ic = Path(args.path_ic).expanduser().resolve()
    ref_v = Path(args.ref_v).expanduser().resolve()

    common_kwargs = dict(
        path_log=path_log,
        path_aux=path_aux,
        path_output_pr=path_output_pr,
        path_output_pa=path_output_pa,
        path_run_root=path_proj,
        run_phix=run_phix,
        phix_exists=phix_exists,
        run_presto=run_presto,
        primer_r1=primer_r1,
        primer_r2=primer_r2,
        path_ic=path_ic,
        ref_v=ref_v,
        script_q2a=script_q2a,
        args=args,
    )

    jobs = list(enumerate(samples, start=1))
    if args.sample_workers <= 1:
        for idx, (sample_id, path_raw, fn_r1, fn_r2) in jobs:
            process_one_sample(idx, sample_id, path_raw, fn_r1, fn_r2, **common_kwargs)
    else:
        # Separate *processes*, not threads: run_presto_abseq os.chdir()s for
        # the duration of a sample (working_dir() in _bulk_common.py), which
        # is process-global. Threads would race on it and silently run one
        # sample's presto commands inside another sample's output directory.
        with ProcessPoolExecutor(max_workers=args.sample_workers) as pool:
            futures = [
                pool.submit(process_one_sample, idx, sample_id, path_raw, fn_r1, fn_r2,
                            **common_kwargs)
                for idx, (sample_id, path_raw, fn_r1, fn_r2) in jobs
            ]
            for fut in futures:
                fut.result()  # surface the first exception instead of swallowing it

    _append_log(path_log, "Finished\n")


if __name__ == "__main__":
    main()
