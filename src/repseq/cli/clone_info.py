#!/usr/bin/env python3
"""
Python wrapper for summarizing clonal compositions.

Uses the native Python engine (bcr_clone_info.summarize_clone).
No R dependencies.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import pandas as pd

log = logging.getLogger("repseq")

from repseq.clone_info import summarize_clone


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Summarize clone info using the native Python engine."
    )
    parser.add_argument("--pathHelper", dest="path_helper", required=False, default="")
    parser.add_argument("--pathCSV", dest="path_csv", required=True)
    parser.add_argument("--pathWork", dest="path_work", required=True)
    parser.add_argument("--inputFileFormat", dest="input_file_format", default="tsv")
    parser.add_argument("--colClone", dest="col_clone", default="clone_id")
    parser.add_argument("--colVec", dest="col_vec", required=True)
    parser.add_argument("--order", default="decreasing")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)

    path_work = Path(args.path_work)
    path_work.mkdir(parents=True, exist_ok=True)

    subj_info = pd.read_csv(args.path_csv)
    if "subj" not in subj_info.columns or "path_db_heavy" not in subj_info.columns:
        raise ValueError("Input CSV must contain columns: subj, path_db_heavy")

    # Parse colVec (comma-separated list of column names)
    col_vec = [c.strip() for c in args.col_vec.split(",") if c.strip()]

    for _, row in subj_info.iterrows():
        subj = str(row["subj"])
        log.info("%s", subj)

        cur_fn_db = str(row["path_db_heavy"])

        if args.input_file_format == "tsv":
            db = pd.read_csv(cur_fn_db, sep="\t")
        else:
            raise ValueError(
                f"Unsupported input file format: {args.input_file_format}. "
                "Python engine supports 'tsv' only."
            )

        clone_info = summarize_clone(
            db,
            col_clone=args.col_clone,
            col_vec=col_vec,
            order_by_size=args.order,
        )

        fn_out = path_work / f"clone_info_{subj}.tsv"
        clone_info.to_csv(fn_out, sep="\t", index=False)
        log.info("  Saved: %s", fn_out)


if __name__ == "__main__":
    main()
