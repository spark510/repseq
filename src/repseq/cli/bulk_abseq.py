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
import contextlib
import csv
import os
import shutil
import subprocess
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from typing import Iterable, List, Optional, Tuple

from repseq.utils import parse_bool


def run_cmd(cmd: List[str], log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a") as log_fh:
        subprocess.run(cmd, check=True, stdout=log_fh, stderr=subprocess.STDOUT)


@contextlib.contextmanager
def working_dir(path: Path):
    orig = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(orig)


def read_sample_list(path: Path) -> List[Tuple[str, Path, str, str]]:
    samples: List[Tuple[str, Path, str, str]] = []
    with path.open() as handle:
        reader = csv.reader(handle)
        for row in reader:
            if not row:
                continue
            sample_id, directory, r1, r2 = row[:4]
            samples.append((sample_id, Path(directory), r1, r2))
    return samples


def ensure_single_dir(paths: List[Path], sample_id: str) -> Path:
    dirs = {p.parent for p in paths}
    if len(dirs) != 1:
        raise ValueError(f"Sample {sample_id} spans multiple directories: {dirs}")
    return next(iter(dirs))


def write_sample_list_from_samplesheet(samplesheet: Path, out_path: Path) -> None:
    """Generate sample_list_<proj>.csv from a CSV/TSV samplesheet."""
    with samplesheet.open() as handle:
        sample = handle.read(1024)
        delimiter = "\t" if "\t" in sample else ","
        handle.seek(0)
        reader = csv.DictReader(handle, delimiter=delimiter)
        rows = [row for row in reader if any(row.values())]
    required = {"sample_id", "filename_R1", "filename_R2"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"Missing required columns in samplesheet: {', '.join(sorted(missing))}")
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["sample_id"]].append(row)

    with out_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        for sample_id, sample_rows in grouped.items():
            r1_paths = [Path(r["filename_R1"]) for r in sample_rows]
            r2_paths = [Path(r["filename_R2"]) for r in sample_rows]
            dir_path = ensure_single_dir(r1_paths + r2_paths, sample_id)
            r1_joined = ",".join(p.name for p in r1_paths)
            r2_joined = ",".join(p.name for p in r2_paths)
            writer.writerow([sample_id, str(dir_path), r1_joined, r2_joined])


def fastq_to_fasta(fastq_path: Path, log_path: Path, script: Optional[Path] = None) -> None:
    """Convert FASTQ to FASTA. Handles both .fastq and .fastq.gz.
    Falls back to built-in implementation if the external script fails."""
    import gzip

    if script and script.exists():
        try:
            run_cmd([str(script), str(fastq_path)], log_path)
            return
        except subprocess.CalledProcessError:
            with log_path.open("a") as fh:
                fh.write(f"  fastq2fasta script failed; using built-in converter.\n")

    fasta_path = fastq_path.with_name(
        fastq_path.name.replace(".fastq.gz", ".fasta").replace(".fastq", ".fasta")
    )
    opener = gzip.open if str(fastq_path).endswith(".gz") else open
    with opener(fastq_path, "rt") as fq, fasta_path.open("w") as fa:
        while True:
            header = fq.readline()
            if not header:
                break
            seq = fq.readline()
            fq.readline()   # +
            fq.readline()   # qual
            fa.write(">" + header[1:])
            fa.write(seq)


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
            "--mode", "cut", "--start", "0", "--maxerror", str(mp_r1_maxerr),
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
    p.add_argument("--samplesheet", default=None,
                   help="CSV/TSV samplesheet; generates sample_list_<proj>.csv automatically.")
    return p.parse_args(argv)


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

    for idx, (sample_id, path_raw, fn_r1, fn_r2) in enumerate(samples, start=1):
        raw_1 = path_raw / fn_r1
        raw_2 = path_raw / fn_r2
        with path_log.open("a") as fh:
            fh.write(f"IDX: {idx}; CUR_ID: {sample_id}\n")
            fh.write(f" - R1: {raw_1}\n")
            fh.write(f" - R2: {raw_2}\n")

        # Phix removal (optional)
        if run_phix:
            with path_log.open("a") as fh:
                fh.write("- phix removal\n")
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
            with path_log.open("a") as fh:
                fh.write("- presto-abseq pipeline\n")
            log_pa = path_aux / f"log_PA_{idx}_{sample_id}_{datetime.now():%m%d%Y_%H%M%S}.log"
            path_output_pa_id = path_output_pa / sample_id
            if path_output_pa_id.exists():
                with path_log.open("a") as fh:
                    fh.write(f"    Removed pre-existing folder for {sample_id}\n")
                shutil.rmtree(path_output_pa_id, ignore_errors=True)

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
            )

            # Convert FASTQ to FASTA
            with path_log.open("a") as fh:
                fh.write("    Converting output fastq to fasta\n")
            for fastq_name in (
                f"{sample_id}-final_collapse-unique_atleast-2.fastq.gz",
                f"{sample_id}-final_collapse-unique.fastq.gz",
            ):
                fastq_to_fasta(path_output_pa_id / fastq_name, log_pa, script=script_q2a)

    with path_log.open("a") as fh:
        fh.write("Finished\n")


if __name__ == "__main__":
    main()
