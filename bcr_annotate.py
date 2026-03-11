#!/usr/bin/env python3
"""
Python port of bcr_annotate.sh

Performs V(D)J annotation (IgBLAST or IMGT), MakeDb.py processing, optional
QC, and optional split_db. CLI flags mirror the original shell script.
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
from datetime import datetime
from pathlib import Path
from typing import Iterable, List, Optional
import glob

import pandas as pd

from bcr_utils import parse_bool
from bcr_qc import perform_qc, split_db


def run_cmd(
    cmd: List[str],
    log_path: Path,
    env: Optional[dict] = None,
    retries: int = 2,
    retry_delay: float = 5.0,
) -> None:
    import logging
    import time

    log = logging.getLogger("c2b2")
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
    return p.parse_args(argv)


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
    if chain_type == "bcr":
        path_output = path_proj / "data" / f"annotate_{args.run_type}" 
    else:
        path_output = path_proj / f"data_{chain_type}" / f"annotate_{args.run_type}"
    for p in (path_proj, path_aux, path_output):
        p.mkdir(parents=True, exist_ok=True)

    path_log = path_aux / f"log_{chain_type}_annotate_{args.run_type}_{datetime.now():%m%d%Y_%H%M%S}.log"
    path_csv = path_aux / f"{chain_type}_input_annotate_{args.project_id}_{args.run_type}.csv"

    # Initial logging
    try:
        run_cmd(["MakeDb.py", "--version"], path_log)
    except FileNotFoundError:
        with path_log.open("a") as log_fh:
            log_fh.write("MakeDb.py not found; continuing.\n")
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
        log_fh.write(f"{args.ig_organism}\n")
        log_fh.write(f"{args.path_refs}\n")

    rows, has_header = read_input_csv(path_csv)
    with path_log.open("a") as log_fh:
        log_fh.write(f"N_LINES: {len(rows)}\n")
        if has_header:
            log_fh.write("CSV mode: headered (run_type/dtype-aware)\n")
        else:
            log_fh.write("CSV mode: legacy (no header)\n")

    processed_idx = 0
    for row in rows:
        sample_id = row["sample_id"]
        path_input_ig = Path(row["path_input_ig"])
        row_run_type = str(row.get("run_type", "")).strip().lower()
        if row_run_type and row_run_type != args.run_type.lower():
            with path_log.open("a") as log_fh:
                log_fh.write(f"SKIP sample {sample_id}: run_type={row_run_type} (expected {args.run_type})\n")
            continue

        processed_idx += 1
        csv_10x = None
        if args.run_type == "10x" and mk_10x and row.get("path_10x_dir"):
            csv_10x = Path(row["path_10x_dir"]) / "filtered_contig_annotations.csv"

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

        # MakeDb
        path_mk = path_output_id / f"{sample_id}_db-pass.tsv"
        if bool_mk:
            if args.annotator == "igblast":
                path_align = path_output_id / f"{sample_id}_igblast.fmt7"
            else:
                if not args.mk_path_imgt or not args.mk_imgt_suffix:
                    raise SystemExit("IMGT annotator requires --mk-path-imgt and --mk-imgt-suffix")
                path_align = Path(args.mk_path_imgt) / f"{sample_id}{args.mk_imgt_suffix}"

            if path_align.exists():
                ref_pattern = str(Path(args.path_refs) / "concat_no_dup_*.fasta")
                ref_files = sorted(glob.glob(ref_pattern))
                if not ref_files:
                    with path_log_id.open("a") as log_fh:
                        log_fh.write(f"No reference fastas found with pattern {ref_pattern}\n")
                cmd_mk = [
                    "MakeDb.py",
                    args.annotator,
                    "--outdir",
                    str(path_output_id),
                    "--outname",
                    sample_id,
                    "--log",
                    str(path_output_id / f"log_makedb_{args.annotator}_{sample_id}.log"),
                    "--failed",
                    "--extended",
                    "--format",
                    args.mk_format,
                    "-i",
                    str(path_align),
                    "-s",
                    str(path_input_ig),
                ]
                if ref_files:
                    cmd_mk.extend(["-r", *ref_files])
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

            path_qc_pass = path_output_id / f"{sample_id}_qc-pass.tsv"
            path_qc_fail = path_output_id / f"{sample_id}_qc-fail.tsv"
            qc_pass.to_csv(path_qc_pass, sep="\t", index=False)
            qc_fail.to_csv(path_qc_fail, sep="\t", index=False)

            with path_log_id.open("a") as log_fh:
                log_fh.write(f"QC pass: {len(qc_pass)}, fail: {len(qc_fail)}\n")

            path_input_sp = path_qc_pass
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

    with path_log.open("a") as log_fh:
        log_fh.write("Finished\n")


if __name__ == "__main__":
    main()
