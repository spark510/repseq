#!/usr/bin/env python3
"""
Python port of bcr_annotate.sh

Performs V(D)J annotation (IgBLAST or IMGT), MakeDb.py processing, optional
QC, and optional split_db. CLI flags mirror the original shell script.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import csv
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from typing import Iterable, List, Optional
import glob

import pandas as pd

from repseq.utils import parse_bool
from repseq.qc import perform_qc, split_db


def run_cmd(
    cmd: List[str],
    log_path: Path,
    env: Optional[dict] = None,
    retries: int = 2,
    retry_delay: float = 5.0,
) -> None:
    import logging
    import time

    log = logging.getLogger("repseq")
    log_path.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, retries + 1):
        try:
            with log_path.open("a") as log_fh:
                subprocess.run(cmd, check=True, stdout=log_fh, stderr=subprocess.STDOUT, env=env)
            return
        except subprocess.CalledProcessError:
            if attempt < retries:
                log.warning("Command failed (attempt %d/%d), retrying in %.0fs: %s",
                            attempt, retries, retry_delay, " ".join(cmd))
                time.sleep(retry_delay)
            else:
                raise


def _clean_header(value: str) -> str:
    return str(value).strip().lower().replace("-", "_").replace(" ", "_")


def _clean_row(row: List[str]) -> List[str]:
    return [str(item).strip() for item in row]


def resolve_10x_annotations(path_10x: str) -> Path:
    """Resolve a ``path_10x_dir`` CSV entry to the Cell Ranger annotations file.

    Accepts either a directory (the Cell Ranger ``outs/``, which by convention
    holds ``filtered_contig_annotations.csv``) or a direct path to an
    annotations CSV. The latter is what demux-split samples need: their
    per-subject annotations are written as ``{sample}__{subject}_annotations.csv``,
    so the directory convention does not hold for them.

    Raises SystemExit if the file is missing. Failing loud matters here: when
    the merge silently does not happen, MakeDb emits no ``c_call``/``umi_count``/
    ``consensus_count`` at all, QC's NA filter then drops every row, and the
    pipeline only breaks two or three steps later with an unrelated message.
    """
    p = Path(path_10x)
    csv_10x = p if p.suffix.lower() == ".csv" else p / "filtered_contig_annotations.csv"
    if not csv_10x.exists():
        raise SystemExit(
            f"--mk-10x is true but the Cell Ranger annotations file was not found: {csv_10x}\n"
            f"  (path_10x_dir={path_10x})\n"
            f"Point path_10x_dir at the Cell Ranger outs/ directory or directly at an "
            f"annotations CSV, or set --mk-10x false to annotate without isotype/UMI counts."
        )
    return csv_10x


def _is_header_row(row: List[str]) -> bool:
    header = {_clean_header(col) for col in row}
    return ("sample_id" in header and ("path_input_ig" in header or "path_input" in header))


def read_input_csv(path: Path) -> tuple[List[dict], bool]:
    parsed_rows: List[dict] = []
    with path.open() as handle:
        reader = csv.reader(handle)
        raw_rows = [_clean_row(row) for row in reader if row and any(col.strip() for col in row)]

    if not raw_rows:
        return parsed_rows, False

    has_header = _is_header_row(raw_rows[0])
    if has_header:
        headers = [_clean_header(h) for h in raw_rows[0]]
        for row in raw_rows[1:]:
            data = dict(zip(headers, row))
            sample_id = data.get("sample_id", "")
            path_input = data.get("path_input_ig", data.get("path_input", ""))
            run_type = data.get("run_type", data.get("dtype", ""))
            tenx_dir = data.get("path_10x_dir", data.get("path_10x", ""))
            if sample_id and path_input:
                parsed_rows.append(
                    {
                        "sample_id": sample_id,
                        "path_input_ig": path_input,
                        "run_type": run_type.lower(),
                        "path_10x_dir": tenx_dir,
                    }
                )
        return parsed_rows, True

    # Backward-compatible mode (no header): sample_id,path_input_ig[,path_10x_dir]
    for row in raw_rows:
        sample_id = row[0] if len(row) > 0 else ""
        path_input = row[1] if len(row) > 1 else ""
        tenx_dir = row[2] if len(row) > 2 else ""
        if sample_id and path_input:
            parsed_rows.append(
                {
                    "sample_id": sample_id,
                    "path_input_ig": path_input,
                    "run_type": "",
                    "path_10x_dir": tenx_dir,
                }
            )

    return parsed_rows, False


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Annotate BCR/TCR sequences (Python port of bcr_annotate.sh).")
    p.add_argument("-A", "--project-id", required=True)
    p.add_argument("-t", "--chain-type", default="bcr", help="bcr or tcr (default: bcr)")
    p.add_argument("-B", "--run-type", required=True, help="bulk, mab, nested, or 10x")
    p.add_argument("-C", "--annotator", required=True, help="igblast or imgt")
    p.add_argument("-D", "--top-dir", required=True, help="Top-level working directory")
    p.add_argument("-E", "--nproc", type=int, required=True, help="Parallel cores")
    p.add_argument("-F", "--bool-ig", required=True, help="Run IgBLAST (true/false)")
    p.add_argument("-G", "--bool-mk", required=True, help="Run MakeDb.py (true/false)")
    p.add_argument("-H", "--bool-qc", required=True, help="Perform QC (true/false)")
    p.add_argument("-I", "--bool-sp", required=True, help="Perform split_db (true/false)")
    p.add_argument("-J", "--path-igdata", required=True)
    p.add_argument("-K", "--path-igblastn", required=True)
    p.add_argument("-L", "--path-refs", required=True, help="Prefix directory for concat_no_dup_[VDJ].fasta")
    p.add_argument("-M", "--ig-organism", required=True)
    p.add_argument("-N", "--ig-seqtype", required=True)
    p.add_argument("-O", "--ig-vdb", required=True)
    p.add_argument("-P", "--ig-ddb", required=True)
    p.add_argument("-Q", "--ig-jdb", required=True)
    p.add_argument("-r", "--bool-align-c", required=True, help="Annotate C region (true/false)")
    p.add_argument("-s", "--ig-cdb", required=True)
    p.add_argument("-R", "--ig-format", required=True, help="blast or airr")
    p.add_argument("-T", "--mk-10x", required=True, help="Use --10x flag (true/false)")
    p.add_argument("-U", "--mk-path-imgt", required=False, help="Path to IMGT output files (for annotator=imgt)")
    p.add_argument("-V", "--mk-imgt-suffix", required=False, help="Common suffix in IMGT filenames (e.g. _imgt.txz)")
    p.add_argument("-W", "--mk-format", required=True, help="airr or changeo")
    p.add_argument("-X", "--path-qc-wrapper", required=True, help="Path to QC wrapper script (Python).")
    p.add_argument("-Y", "--path-qc-helper", required=True, help="Path to QC helper script.")
    p.add_argument("-Z", "--qc-seq", default="FALSE")
    p.add_argument("-1", "--qc-cell", default="FALSE")
    p.add_argument("-2", "--qc-sequential", default="FALSE")
    p.add_argument("-3", "--qc-col-v", default="v_call")
    p.add_argument("-4", "--qc-col-d", default="d_call")
    p.add_argument("-5", "--qc-col-j", default="j_call")
    p.add_argument("-6", "--qc-col-c", default=None)
    p.add_argument("-7", "--qc-col-obsv", default="sequence_alignment")
    p.add_argument("-8", "--qc-col-germ", default="germline_alignment")
    p.add_argument("-9", "--qc-max-n", default="10")
    p.add_argument("-a", "--qc-col-n", default="cdr3")
    p.add_argument("-b", "--qc-last-pos-n", default=None)
    p.add_argument("-c", "--qc-as-perc-n", default="FALSE")
    p.add_argument("-d", "--qc-max-nonatgc", default="4")
    p.add_argument("-e", "--qc-as-perc-nonatgc", default="FALSE")
    p.add_argument("-f", "--qc-col-none-empty", default="germline_alignment")
    p.add_argument("-g", "--qc-col-na", default="PRCONS, CREGION, germline_alignment, cdr3, productive")
    p.add_argument("-i", "--qc-col-len-mod3", default="cdr3")
    p.add_argument("-j", "--qc-col-locus", default=None)
    p.add_argument("-k", "--qc-col-cell", default=None)
    p.add_argument("-m", "--qc-col-umi", default=None)
    p.add_argument("-n", "--qc-logic-num-hl", default=None)
    p.add_argument("-o", "--sp-col-v", default="v_call")
    p.add_argument("-p", "--sp-col-prod", default="productive")
    p.add_argument("-q", "--sp-val-prod", default="TRUE")
    p.add_argument("-u", "--sp-use-locus", default="FALSE")
    p.add_argument("--skip-existing", default="FALSE",
                   help="Skip samples whose QC output already exists (true/false).")
    p.add_argument("--strict-heavy", default="FALSE",
                   help="Cell QC: require exactly 1 heavy (R-faithful; drops multi-heavy "
                        "doublet-candidate cells). Default false = permissive (keep top-UMI heavy).")
    p.add_argument("--annotate-dual", default="FALSE",
                   help="Cell QC: annotate dual-chain info (n_vdj/n_vj/chain_pairing/"
                        "is_multichain/secondary chains) on kept rows instead of discarding it.")
    p.add_argument("--cell-qc-method", default="chain_count",
                   choices=["chain_count", "dominant_pair"],
                   help="chain_count (default) = the H/L count logic above. "
                        "dominant_pair = pick the representative receptor by UMI "
                        "dominance and keep the cell, flagging ambient/doublet "
                        "evidence instead of filtering on chain count.")
    p.add_argument("--dp-ambient-ratio", type=float, default=None,
                   help="dominant_pair: second/top UMI ratio at or below which the "
                        "extra chain is ambient.")
    p.add_argument("--dp-ambient-abs-umi", type=float, default=None,
                   help="dominant_pair: absolute UMI at or below which an extra "
                        "chain is ambient.")
    p.add_argument("--dp-doublet-ratio", type=float, default=None,
                   help="dominant_pair: ratio above which an extra chain is strong; "
                        "a doublet needs a strong extra chain on BOTH H and L.")
    p.add_argument("--dp-recurrence-min-cells", type=int, default=None,
                   help="dominant_pair: an extra heavy that is the primary chain of "
                        "at least this many other cells is ambient.")
    p.add_argument("--dp-drop-doublets", default="FALSE",
                   help="dominant_pair: remove doublet candidates instead of only "
                        "flagging them (true/false).")
    return p.parse_args(argv)


# ---------------------------------------------------------------------------
# Reuse safety: parameter fingerprint
# ---------------------------------------------------------------------------

# Excluded because they cannot change the CONTENT of the output. Everything
# else -- reference paths, QC thresholds, cell_qc_method, the dp_* values --
# is included, so altering any of them invalidates the cached result instead
# of being silently ignored.
FINGERPRINT_IGNORE = {"skip_existing", "nproc", "top_dir"}

FINGERPRINT_SUFFIX = "_annotate-params.json"

_HASH_CHUNK = 1 << 20  # 1 MiB


def _file_content_hash(path: Path) -> Optional[str]:
    """Streaming sha256 of a file's bytes, or None if it can't be read.

    Path + size alone let a same-size file swap (a re-run of an upstream
    step that overwrites the same filename with different sequences) go
    undetected -- two different FASTA/FASTQ files of equal byte length hash
    identically here only if their content is actually identical.
    """
    h = hashlib.sha256()
    try:
        with path.open("rb") as fh:
            for chunk in iter(lambda: fh.read(_HASH_CHUNK), b""):
                h.update(chunk)
    except OSError:
        return None
    return h.hexdigest()[:16]


def _code_version() -> str:
    """Git commit (+ '-dirty' if the tree has uncommitted changes), else the
    package __version__.

    A fingerprint built only from CLI args and the input file cannot tell a
    stale cache from a fresh one when the *code* changed but happened to
    leave every arg and input file untouched -- annotate.py's own logic
    fixes, for instance. Cached once per process: repeated per-sample calls
    within one annotate run must not each spawn `git`.
    """
    global _CODE_VERSION_CACHE
    if _CODE_VERSION_CACHE is not None:
        return _CODE_VERSION_CACHE
    pkg_root = Path(__file__).resolve().parents[3]
    try:
        proc = subprocess.run(
            ["git", "-C", str(pkg_root), "rev-parse", "HEAD"],
            capture_output=True, text=True, timeout=10,
        )
        commit = proc.stdout.strip() if proc.returncode == 0 else ""
    except (OSError, subprocess.SubprocessError):
        commit = ""
    if commit:
        dirty = subprocess.run(
            ["git", "-C", str(pkg_root), "status", "--porcelain"],
            capture_output=True, text=True, timeout=10,
        )
        if dirty.returncode == 0 and dirty.stdout.strip():
            commit += "-dirty"
        _CODE_VERSION_CACHE = commit
    else:
        from repseq import __version__
        _CODE_VERSION_CACHE = f"repseq=={__version__}"
    return _CODE_VERSION_CACHE


_CODE_VERSION_CACHE: Optional[str] = None


def annotate_fingerprint(args, input_path: Path) -> dict:
    """Parameters that determine a sample's annotate output."""
    params = {
        k: (None if v is None else str(v))
        for k, v in sorted(vars(args).items())
        if k not in FINGERPRINT_IGNORE
    }
    # A changed input file makes the output just as stale as a changed flag.
    params["_input_path"] = str(input_path)
    try:
        params["_input_size"] = str(input_path.stat().st_size)
    except OSError:
        params["_input_size"] = None
    params["_input_hash"] = _file_content_hash(input_path)
    # A changed annotate.py (or anything it calls) makes a cached result just
    # as stale as a changed flag or input file.
    params["_code_version"] = _code_version()
    return params


def fingerprint_hash(params: dict) -> str:
    blob = json.dumps(params, sort_keys=True).encode()
    return hashlib.sha256(blob).hexdigest()[:16]


def fingerprint_diff(old: dict, new: dict) -> list[str]:
    """Human-readable 'key: old -> new' lines for the parameters that changed."""
    keys = sorted(set(old) | set(new))
    return [
        f"{k}: {old.get(k)!r} -> {new.get(k)!r}"
        for k in keys if old.get(k) != new.get(k)
    ]


def write_fingerprint(path: Path, params: dict) -> None:
    path.write_text(json.dumps(
        {"hash": fingerprint_hash(params), "params": params}, indent=2, sort_keys=True
    ) + "\n")


def read_fingerprint(path: Path) -> dict | None:
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)
    bool_ig = parse_bool(args.bool_ig)
    bool_mk = parse_bool(args.bool_mk)
    bool_qc = parse_bool(args.bool_qc)
    bool_sp = parse_bool(args.bool_sp)
    mk_10x = parse_bool(args.mk_10x)
    bool_align_c = parse_bool(args.bool_align_c)
    sp_use_locus = parse_bool(args.sp_use_locus)

    chain_type = args.chain_type
    qc_chain_type = "IG" if chain_type == "bcr" else "TR"

    path_root = Path(args.top_dir).expanduser().resolve()
    path_proj = path_root / args.project_id
    path_aux = path_proj / "aux"
    # pipeline.py's data_dir()/bridge steps always look under "data/"
    # regardless of chain_type — a chain-specific "data_tcr/" here would
    # write annotate output where the pipeline's bridge (_bridge_annotate_to_tigger
    # etc.) never looks, silently producing "Bridge produced 0 rows".
    path_output = path_proj / "data" / f"annotate_{args.run_type}"
    for p in (path_proj, path_aux, path_output):
        p.mkdir(parents=True, exist_ok=True)

    path_log = path_aux / f"log_{chain_type}_annotate_{args.run_type}_{datetime.now():%m%d%Y_%H%M%S}.log"
    # pipeline.py always writes its bridge CSV as "bcr_input_annotate_..."
    # (hardcoded across every bridge step, not just annotate) regardless of
    # chain_type — matching that name here, not "{chain_type}_input_...",
    # is what lets annotate.py find the file pipeline.py actually wrote.
    path_csv = path_aux / f"bcr_input_annotate_{args.project_id}_{args.run_type}.csv"

    # Initial logging
    with path_log.open("a") as log_fh:
        log_fh.write("MakeDb: Change-O MakeDb.py (igblast parser) via subprocess\n")
    try:
        run_cmd([str(Path(args.path_igblastn).expanduser().resolve()), "-version"], path_log)
    except FileNotFoundError:
        with path_log.open("a") as log_fh:
            log_fh.write("igblastn not found; continuing.\n")
    with path_log.open("a") as log_fh:
        log_fh.write(f"NPROC={args.nproc}\n")
        log_fh.write(f"Input csv: {path_csv.name}\n")
        log_fh.write(f"ANNOTATOR: {args.annotator}\n")
        log_fh.write(f"BOOL_IG: {args.bool_ig}\n")
        log_fh.write(f"BOOL_ALIGN_C: {args.bool_align_c}\n")
        log_fh.write(f"BOOL_MK: {args.bool_mk}\n")
        log_fh.write(f"BOOL_QC: {args.bool_qc}\n")
        log_fh.write(f"BOOL_SP: {args.bool_sp}\n")
        log_fh.write(f"MK_10X: {args.mk_10x}\n")
        log_fh.write(f"{args.ig_organism}\n")
        log_fh.write(f"{args.path_refs}\n")

    # A 10x run with the merge switched off produces no c_call / umi_count /
    # consensus_count at all. That is survivable but almost never intended, and
    # it is invisible in the output until isotype analysis comes up empty — so
    # say it on stderr, not only in the log file.
    if args.run_type == "10x" and not mk_10x:
        print("[annotate] WARNING: run_type=10x but --mk-10x is false. Cell Ranger "
              "annotations will NOT be merged: c_call (isotype), umi_count and "
              "consensus_count will be absent from db-pass.tsv.", file=sys.stderr)

    rows, has_header = read_input_csv(path_csv)
    with path_log.open("a") as log_fh:
        log_fh.write(f"N_LINES: {len(rows)}\n")
        if has_header:
            log_fh.write("CSV mode: headered (run_type/dtype-aware)\n")
        else:
            log_fh.write("CSV mode: legacy (no header)\n")

    skip_existing = parse_bool(args.skip_existing)

    processed_idx = 0
    for row in rows:
        sample_id = row["sample_id"]
        path_input_ig = Path(row["path_input_ig"])
        row_run_type = str(row.get("run_type", "")).strip().lower()
        if row_run_type and row_run_type != args.run_type.lower():
            with path_log.open("a") as log_fh:
                log_fh.write(f"SKIP sample {sample_id}: run_type={row_run_type} (expected {args.run_type})\n")
            continue

        if skip_existing:
            path_output_id = path_output / sample_id
            # Require the FULL set, not "qc-pass OR heavy_pr". With `or`, a run
            # interrupted between writing qc-pass and running split_db counts as
            # done, so the heavy/light split files are never created — and the
            # tigger bridge then falls back to _qc-pass.tsv as "heavy", feeding
            # IGK/IGL rows into heavy clone inference.
            # split_db names the productive splits per locus family: heavy/light
            # for IG, vdj/vj for TR. Listing only the IG names made the
            # all-exist test unsatisfiable for TCR, so --skip-existing never
            # skipped a TR sample and every rerun redid IgBLAST silently.
            split_pr = ("heavy_pr", "light_pr") if qc_chain_type == "IG" else ("vdj_pr", "vj_pr")
            expected = [path_output_id / f"{sample_id}_qc-pass.tsv"] + [
                path_output_id / f"{sample_id}_qc-pass_{key}.tsv" for key in split_pr
            ]
            if all(p.exists() for p in expected):
                # File existence alone does not make output reusable: it says
                # nothing about the parameters that produced it. Changing
                # cell_qc_method, a QC threshold or the IMGT reference used to
                # leave the stale result in place, silently, and the run looked
                # like it had honoured the new setting.
                fp_path = path_output_id / f"{sample_id}{FINGERPRINT_SUFFIX}"
                want = annotate_fingerprint(args, path_input_ig)
                have = read_fingerprint(fp_path)

                if have is None:
                    reason = ("no parameter fingerprint recorded — cannot prove "
                              "the existing output matches the current settings")
                elif have.get("hash") != fingerprint_hash(want):
                    changed = fingerprint_diff(have.get("params", {}), want)
                    reason = "parameters changed: " + "; ".join(changed[:6])
                    if len(changed) > 6:
                        reason += f" (+{len(changed) - 6} more)"
                else:
                    reason = None

                if reason is None:
                    with path_log.open("a") as log_fh:
                        log_fh.write(f"SKIP sample {sample_id}: output exists and "
                                     f"parameters match\n")
                    print(f"[annotate] SKIP {sample_id}: reusing existing output "
                          f"(parameters match)", file=sys.stderr)
                    continue

                with path_log.open("a") as log_fh:
                    log_fh.write(f"RERUN sample {sample_id}: {reason}\n")
                print(f"[annotate] RERUN {sample_id}: {reason}", file=sys.stderr)

        processed_idx += 1
        csv_10x = None
        if args.run_type == "10x" and mk_10x and row.get("path_10x_dir"):
            csv_10x = resolve_10x_annotations(row["path_10x_dir"])
        elif args.run_type == "10x" and mk_10x:
            raise SystemExit(
                f"--mk-10x is true but sample {sample_id} has no path_10x_dir in "
                f"{path_csv.name}. Without it MakeDb cannot merge the Cell Ranger "
                f"annotations, leaving c_call/umi_count/consensus_count empty."
            )

        with path_log.open("a") as log_fh:
            log_fh.write(f"IDX: {processed_idx}; CUR_ID: {sample_id}\n")

        path_log_id = path_aux / f"log_{chain_type}_annotate_{args.run_type}_{processed_idx}_{sample_id}_{datetime.now():%m%d%Y_%H%M%S}.log"
        with path_log_id.open("w") as log_fh:
            log_fh.write(f"{args.project_id}_{args.run_type}_{sample_id}\n")
            log_fh.write(f"{path_input_ig}\n")
            if csv_10x:
                log_fh.write(f"{csv_10x}\n")

        path_output_id = path_output / sample_id
        path_output_id.mkdir(parents=True, exist_ok=True)

        # IgBLAST
        if bool_ig:
            outfmt = "7 std qseq sseq btop" if args.ig_format == "blast" else "19"
            path_ig_out = path_output_id / f"{sample_id}_igblast.fmt7"
            path_igdata = Path(args.path_igdata).expanduser().resolve()
            env = os.environ.copy()
            env["IGDATA"] = str(path_igdata)
            path_ig_aux = path_igdata / "optional_file" / f"{args.ig_organism}_gl.aux"
            path_ig_db_v = path_igdata / "database" / args.ig_vdb
            path_ig_db_d = path_igdata / "database" / args.ig_ddb
            path_ig_db_j = path_igdata / "database" / args.ig_jdb
            path_ig_db_c = path_igdata / "database" / args.ig_cdb

            cmd_ig = [
                str(Path(args.path_igblastn).expanduser().resolve()),
                "-query",
                str(path_input_ig),
                "-out",
                str(path_ig_out),
                "-num_threads",
                str(args.nproc),
                "-ig_seqtype",
                args.ig_seqtype,
                "-organism",
                args.ig_organism,
                "-auxiliary_data",
                str(path_ig_aux),
                "-germline_db_V",
                str(path_ig_db_v),
                "-germline_db_D",
                str(path_ig_db_d),
                "-germline_db_J",
                str(path_ig_db_j),
                "-outfmt",
                outfmt,
                "-domain_system",
                "imgt",
            ]
            if bool_align_c:
                cmd_ig.extend(["-c_region_db", str(path_ig_db_c)])
            run_cmd(cmd_ig, path_log_id, env=env)

        # MakeDb via Change-O MakeDb.py
        path_mk = path_output_id / f"{sample_id}_db-pass.tsv"
        if bool_mk:
            if args.annotator == "igblast":
                path_align = path_output_id / f"{sample_id}_igblast.fmt7"
            else:
                if not args.mk_path_imgt or not args.mk_imgt_suffix:
                    raise SystemExit("IMGT annotator requires --mk-path-imgt and --mk-imgt-suffix")
                path_align = Path(args.mk_path_imgt) / f"{sample_id}{args.mk_imgt_suffix}"

            if path_align.exists():
                # Prefer IMGT-gapped references for MakeDb.py (required for proper alignment)
                ref_pattern_gapped = str(Path(args.path_refs) / "concat_gapped_*.fasta")
                ref_files = sorted(glob.glob(ref_pattern_gapped))
                if not ref_files:
                    ref_pattern = str(Path(args.path_refs) / "concat_no_dup_*.fasta")
                    ref_files = sorted(glob.glob(ref_pattern))

                cmd_mk = [
                    "MakeDb.py", args.annotator,
                    "-i", str(path_align),
                    "-s", str(path_input_ig),
                    "-r",
                ] + ref_files + [
                    "--log", str(path_output_id / f"{sample_id}_makedb.log"),
                    "--format", args.mk_format,
                    "--extended",
                    "--failed",
                    "--outdir", str(path_output_id),
                    "--outname", sample_id,
                ]
                if mk_10x and csv_10x:
                    cmd_mk.extend(["--10x", str(csv_10x)])
                run_cmd(cmd_mk, path_log_id)
            else:
                with path_log_id.open("a") as log_fh:
                    log_fh.write(f"{path_align} does not exist.\n")

        # QC (inline Python)
        if bool_qc and path_mk.exists():
            db = pd.read_csv(path_mk, sep="\t")
            col_none_empty = [c.strip() for c in args.qc_col_none_empty.split(",") if c.strip()] if args.qc_col_none_empty else []
            col_na = [c.strip() for c in args.qc_col_na.split(",") if c.strip()] if args.qc_col_na else []
            col_n = [c.strip() for c in args.qc_col_n.split(",") if c.strip()] if args.qc_col_n else ["cdr3"]
            col_len_mod3 = [c.strip() for c in args.qc_col_len_mod3.split(",") if c.strip()] if args.qc_col_len_mod3 else None
            last_pos_n = None
            if args.qc_last_pos_n and args.qc_last_pos_n.upper() not in ("NA", ""):
                last_pos_n = [int(x) for x in args.qc_last_pos_n.split(",")]

            qc_pass, qc_fail = perform_qc(
                db,
                chain_type=qc_chain_type,
                col_v=args.qc_col_v,
                col_d=args.qc_col_d,
                col_j=args.qc_col_j,
                col_c=args.qc_col_c if args.qc_col_c and args.qc_col_c.upper() != "NA" else None,
                col_obsv=args.qc_col_obsv,
                col_germ=args.qc_col_germ,
                col_none_empty=col_none_empty,
                col_na=col_na,
                col_n=col_n,
                max_n=int(args.qc_max_n),
                last_pos_n=last_pos_n,
                as_perc_n=parse_bool(args.qc_as_perc_n),
                max_nonatgc=int(args.qc_max_nonatgc),
                as_perc_nonatgc=parse_bool(args.qc_as_perc_nonatgc),
                col_len_mod3=col_len_mod3,
                col_locus=args.qc_col_locus if args.qc_col_locus and args.qc_col_locus.upper() != "NA" else None,
                do_check_valid_vj=parse_bool(args.qc_seq),
                do_check_chain=parse_bool(args.qc_seq),
                do_check_n=True,
                do_check_nonatgc=True,
                do_check_none_empty=bool(col_none_empty),
                do_check_na=bool(col_na),
                do_check_len_mod3=bool(col_len_mod3),
                do_check_locus=bool(args.qc_col_locus and args.qc_col_locus.upper() != "NA"),
            )

            # Add cell_id from sequence_id for 10x data (BARCODE_contig_N → BARCODE)
            if args.run_type == "10x":
                for df_qc in (qc_pass, qc_fail):
                    if "cell_id" not in df_qc.columns and "sequence_id" in df_qc.columns:
                        df_qc["cell_id"] = df_qc["sequence_id"].str.replace(r"_contig_\d+$", "", regex=True)

            path_qc_pass = path_output_id / f"{sample_id}_qc-pass.tsv"
            path_qc_fail = path_output_id / f"{sample_id}_qc-fail.tsv"
            qc_pass.to_csv(path_qc_pass, sep="\t", index=False)
            qc_fail.to_csv(path_qc_fail, sep="\t", index=False)

            with path_log_id.open("a") as log_fh:
                log_fh.write(f"QC pass: {len(qc_pass)}, fail: {len(qc_fail)}\n")

            # Loud, visible warning when QC removed everything: the usual cause is
            # an all-NA column in --qc-col-na (e.g. c_call empty without MakeDb --10x).
            # Without this the failure only surfaces 2-3 steps later as a cryptic
            # "Bridge produced 0 rows".
            print(f"[annotate] {sample_id}: QC pass={len(qc_pass)} fail={len(qc_fail)}"
                  f" (db-pass={len(db)})", file=sys.stderr)
            if len(db) > 0 and len(qc_pass) == 0:
                print(f"[annotate] WARNING {sample_id}: ALL {len(db)} rows failed QC. "
                      f"Check --qc-col-na='{args.qc_col_na}' — a fully-NA column "
                      f"(often c_call when MakeDb --10x didn't run) drops every row.",
                      file=sys.stderr)

            path_input_sp = path_qc_pass

            # Cell-level QC for 10x: heavy/light count logic per cell
            if args.run_type == "10x" and "cell_id" in qc_pass.columns:
                from repseq.qc import cell_level_qc
                _logic = args.qc_logic_num_hl
                if not _logic or str(_logic).upper() == "NA":
                    _logic = "1H_min1L"
                # args.qc_col_umi was parsed but never threaded through to
                # cell_level_qc, so every 10x run silently ranked competing
                # contigs (e.g. 2 light chains on one cell) by consensus_count
                # (PCR read depth) instead of umi_count (true molecule count) —
                # cell_level_qc's own default. Read depth and UMI count don't
                # always agree on which contig is "bigger" (PCR amplification
                # bias), so this picked a different winner than the reference
                # analysis on real data. Falls back to the function's own
                # default when NA/unset, same as the other "NA sentinel" flags.
                _col_umi = args.qc_col_umi
                if not _col_umi or str(_col_umi).upper() == "NA":
                    _col_umi = "umi_count"
                if args.cell_qc_method == "dominant_pair":
                    from repseq.dominant_pair import dominant_pair_qc
                    # Only pass thresholds the caller actually set, so the
                    # module's documented defaults stay the single source.
                    dp_kwargs = {
                        k: v for k, v in {
                            "ambient_ratio": args.dp_ambient_ratio,
                            "ambient_abs_umi": args.dp_ambient_abs_umi,
                            "doublet_ratio": args.dp_doublet_ratio,
                            "recurrence_min_cells": args.dp_recurrence_min_cells,
                        }.items() if v is not None
                    }
                    cell_pass, cell_fail, cell_stats = dominant_pair_qc(
                        qc_pass, col_cell="cell_id", col_locus="locus",
                        col_umi=_col_umi,
                        chain_type=qc_chain_type,
                        drop_doublets=parse_bool(args.dp_drop_doublets),
                        **dp_kwargs,
                    )
                    # The per-cell evidence is the point of the method: written
                    # out so a threshold can be revisited without re-running.
                    path_cell_stats = path_output_id / f"{sample_id}_cell-qc-stats.csv"
                    cell_stats.to_csv(path_cell_stats)
                    summary = (
                        ", ".join(f"{k}={v}" for k, v in
                                  cell_stats["dp_call"].value_counts().items())
                        if not cell_stats.empty else "no cells"
                    )
                    qc_note = f"dominant_pair ({summary})"
                else:
                    cell_pass, cell_fail = cell_level_qc(
                        qc_pass, col_cell="cell_id", col_locus="locus",
                        col_umi=_col_umi,
                        chain_type=qc_chain_type,
                        logic_num_hl=_logic,
                        strict_heavy=parse_bool(args.strict_heavy),
                        annotate_dual=parse_bool(args.annotate_dual),
                    )
                    qc_note = f"chain_count logic={_logic}"

                # Overwrite qc-pass with cell-filtered result
                cell_pass.to_csv(path_qc_pass, sep="\t", index=False)
                path_cell_fail = path_output_id / f"{sample_id}_cell-qc-fail.tsv"
                cell_fail.to_csv(path_cell_fail, sep="\t", index=False)
                with path_log_id.open("a") as log_fh:
                    n_cells = cell_pass["cell_id"].nunique() if "cell_id" in cell_pass.columns else 0
                    log_fh.write(f"Cell QC: {n_cells} cells pass [{qc_note}], "
                                 f"{len(cell_fail)} contigs removed\n")

        elif bool_qc:
            with path_log_id.open("a") as log_fh:
                log_fh.write(f"QC skipped ({path_mk} does not exist)\n")
            path_input_sp = path_mk
        else:
            path_input_sp = path_mk

        # Split (inline Python)
        if bool_sp and path_input_sp.exists():
            sp_db = pd.read_csv(path_input_sp, sep="\t")
            splits = split_db(
                sp_db,
                chain_type=qc_chain_type,
                col_v=args.sp_col_v,
                col_locus=args.qc_col_locus if args.qc_col_locus and args.qc_col_locus.upper() != "NA" else None,
                col_prod=args.sp_col_prod,
                val_prod=args.sp_val_prod,
                use_locus=sp_use_locus,
            )
            outname = f"{sample_id}_qc-pass"
            for label, split_df in splits.items():
                split_path = path_output_id / f"{outname}_{label}.tsv"
                split_df.to_csv(split_path, sep="\t", index=False)

            with path_log_id.open("a") as log_fh:
                log_fh.write(f"Split: {', '.join(f'{k}={len(v)}' for k, v in splits.items())}\n")
        elif bool_sp:
            with path_log.open("a") as log_fh:
                log_fh.write(f"- splitting db skipped ({path_input_sp} does not exist)\n")

        # Record what produced this output, so the next --skip-existing run can
        # tell a reusable result from a stale one.
        write_fingerprint(
            path_output_id / f"{sample_id}{FINGERPRINT_SUFFIX}",
            annotate_fingerprint(args, path_input_ig),
        )

    with path_log.open("a") as log_fh:
        log_fh.write("Finished\n")


if __name__ == "__main__":
    main()
