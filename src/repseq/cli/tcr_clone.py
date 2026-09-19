#!/usr/bin/env python3
"""
Python wrapper for TCR clone inference.

Uses the native Python engine (tcr_clone.define_tcr_clone).
No R dependencies.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import List

import pandas as pd

from repseq.tcr_clone import define_tcr_clone
from repseq.utils import parse_bool, write_or_remove_output

log = logging.getLogger("repseq")


VEC_LOCI_VDJ = {"TRB", "TRD"}
VEC_LOCI_VJ = {"TRA", "TRG"}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Infer TCR clones using the native Python engine."
    )
    parser.add_argument("--pathCSV", dest="path_csv", required=True)
    parser.add_argument("--pathWork", dest="path_work", required=True)
    parser.add_argument("--pathHelper", dest="path_helper", required=False, default="")
    parser.add_argument("--pathAux", dest="path_aux", required=True)
    parser.add_argument("--colV", dest="col_v", default="v_call")
    parser.add_argument("--colJ", dest="col_j", default="j_call")
    parser.add_argument("--colJuncLen", dest="col_junc_len", default="cdr3_length")
    parser.add_argument("--colJunc", dest="col_junc", default="cdr3")
    parser.add_argument("--colCell", dest="col_cell", default="cell_id")
    parser.add_argument("--colLocus", dest="col_locus", default="locus")
    parser.add_argument("--colClone", dest="col_clone", default="clone_id")
    parser.add_argument("--singleCellMode", dest="single_cell_mode", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--useOnlyVDJ", dest="use_only_vdj", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument(
        "--createGermlinesCSV",
        dest="create_germlines_csv",
        default="TRUE",
        help="Boolean (TRUE/FALSE). Defaults to TRUE.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)

    single_cell_mode = parse_bool(args.single_cell_mode)
    use_only_vdj = parse_bool(args.use_only_vdj)
    create_germlines_csv = parse_bool(args.create_germlines_csv)

    path_work = Path(args.path_work)
    path_work.mkdir(parents=True, exist_ok=True)
    path_aux = Path(args.path_aux)
    path_aux.mkdir(parents=True, exist_ok=True)

    subj_info = pd.read_csv(args.path_csv)
    if "subj" not in subj_info.columns or "path_vdj" not in subj_info.columns:
        raise ValueError("Input CSV must contain columns: subj, path_vdj")

    if single_cell_mode:
        if "path_vj" not in subj_info.columns:
            raise ValueError("Single-cell mode requires 'path_vj' column in input CSV.")
        out_suffix = "onlyVDJ" if use_only_vdj else "VDJandVJ"
    else:
        out_suffix = "onlyVDJ"

    col_locus = args.col_locus
    germline_rows: List[List[str]] = []

    for _, row in subj_info.iterrows():
        subj = str(row["subj"])
        log.info("************************")
        log.info("%s", subj)

        # Load VDJ data
        fn_vdj = str(row["path_vdj"])
        if fn_vdj.endswith(".tsv"):
            db_vdj = pd.read_csv(fn_vdj, sep="\t")
        else:
            raise ValueError(
                f"Unsupported VDJ file format: {fn_vdj}. Python engine supports TSV only."
            )

        if single_cell_mode:
            # Load VJ data
            fn_vj = str(row["path_vj"])
            if fn_vj.endswith(".tsv"):
                db_vj = pd.read_csv(fn_vj, sep="\t")
            else:
                raise ValueError(
                    f"Unsupported VJ file format: {fn_vj}. Python engine supports TSV only."
                )

            # Verify columns match, then combine
            if list(db_vdj.columns) != list(db_vj.columns):
                raise ValueError("VDJ and VJ dataframes must have identical columns.")
            db_input = pd.concat([db_vdj, db_vj], ignore_index=True)
        else:
            db_input = db_vdj

        # Run clone inference
        db_passed, db_failed = define_tcr_clone(
            df=db_input,
            col_v=args.col_v,
            col_j=args.col_j,
            col_junc_len=args.col_junc_len,
            col_junc=args.col_junc,
            col_cell=args.col_cell,
            col_locus=col_locus,
            single_cell_mode=single_cell_mode,
            use_only_vdj=use_only_vdj,
            col_clone=args.col_clone,
        )

        # Split passed/failed results by locus type and export.
        # write_or_remove_output, not "if ... .any(): write" -- a rerun that
        # now has no VDJ (or VJ) rows on one side must not leave an earlier
        # run's file sitting at this same deterministic path.
        pass_vdj_path = path_work / f"cluster-pass_partition-{out_suffix}_chain-vdj_{subj}.tsv"
        pass_vj_path = path_work / f"cluster-pass_partition-{out_suffix}_chain-vj_{subj}.tsv"
        if db_passed is not None and len(db_passed) > 0:
            write_or_remove_output(db_passed[db_passed[col_locus].isin(VEC_LOCI_VDJ)], pass_vdj_path)
            write_or_remove_output(db_passed[db_passed[col_locus].isin(VEC_LOCI_VJ)], pass_vj_path)
        else:
            write_or_remove_output(None, pass_vdj_path)
            write_or_remove_output(None, pass_vj_path)

        fail_vdj_path = path_work / f"cluster-fail_partition-{out_suffix}_chain-vdj_{subj}.tsv"
        fail_vj_path = path_work / f"cluster-fail_partition-{out_suffix}_chain-vj_{subj}.tsv"
        if db_failed is not None and len(db_failed) > 0:
            write_or_remove_output(db_failed[db_failed[col_locus].isin(VEC_LOCI_VDJ)], fail_vdj_path)
            write_or_remove_output(db_failed[db_failed[col_locus].isin(VEC_LOCI_VJ)], fail_vj_path)
        else:
            write_or_remove_output(None, fail_vdj_path)
            write_or_remove_output(None, fail_vj_path)

        # Collect germline CSV rows
        germline_row = [
            subj,
            str(path_work / f"cluster-pass_partition-{out_suffix}_chain-vdj_{subj}.tsv"),
        ]
        if single_cell_mode:
            germline_row.append(
                str(path_work / f"cluster-pass_partition-{out_suffix}_chain-vj_{subj}.tsv")
            )
        germline_rows.append(germline_row)

    # Output subj_info_createGermlines.csv
    if create_germlines_csv and germline_rows:
        out_csv = path_aux / "subj_info_createGermlines.csv"
        pd.DataFrame(germline_rows).to_csv(out_csv, header=False, index=False)


if __name__ == "__main__":
    main()
