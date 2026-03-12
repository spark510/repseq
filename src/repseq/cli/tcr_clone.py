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
from repseq.utils import parse_bool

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
        lst_results = define_tcr_clone(
            db=db_input,
            v_call=args.col_v,
            j_call=args.col_j,
            junc_len=args.col_junc_len,
            junc=args.col_junc,
            cell_id=args.col_cell,
            locus=col_locus,
            single_cell_mode=single_cell_mode,
            use_only_vdj=use_only_vdj,
            clone_id=args.col_clone,
        )

        db_passed = lst_results["db_passed"]
        db_failed = lst_results["db_failed"]

        # Split passed results by locus type and export
        if db_passed is not None and len(db_passed) > 0:
            bool_vdj = db_passed[col_locus].isin(VEC_LOCI_VDJ)
            bool_vj = db_passed[col_locus].isin(VEC_LOCI_VJ)

            if bool_vdj.any():
                db_clust_vdj = db_passed[bool_vdj]
                pass_vdj_path = path_work / f"cluster-pass_partition-{out_suffix}_chain-vdj_{subj}.tsv"
                db_clust_vdj.to_csv(pass_vdj_path, sep="\t", index=False)

            if bool_vj.any():
                db_clust_vj = db_passed[bool_vj]
                pass_vj_path = path_work / f"cluster-pass_partition-{out_suffix}_chain-vj_{subj}.tsv"
                db_clust_vj.to_csv(pass_vj_path, sep="\t", index=False)

        # Split failed results by locus type and export
        if db_failed is not None and len(db_failed) > 0:
            bool_fail_vdj = db_failed[col_locus].isin(VEC_LOCI_VDJ)
            bool_fail_vj = db_failed[col_locus].isin(VEC_LOCI_VJ)

            if bool_fail_vdj.any():
                db_failed_vdj = db_failed[bool_fail_vdj]
                fail_vdj_path = path_work / f"cluster-fail_partition-{out_suffix}_chain-vdj_{subj}.tsv"
                db_failed_vdj.to_csv(fail_vdj_path, sep="\t", index=False)

            if bool_fail_vj.any():
                db_failed_vj = db_failed[bool_fail_vj]
                fail_vj_path = path_work / f"cluster-fail_partition-{out_suffix}_chain-vj_{subj}.tsv"
                db_failed_vj.to_csv(fail_vj_path, sep="\t", index=False)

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
