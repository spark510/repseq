#!/usr/bin/env python3
"""
Python wrapper for running Tigger genotype refinement.

Calls the pure-Python ``bcr_tigger`` module directly (no R dependency).
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

from repseq.utils import parse_bool

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run Tigger genotype refinement on BCR repertoire data."
    )
    parser.add_argument("--pathRunTigger", dest="path_run_tigger", default=None)
    parser.add_argument("--pathCSV", dest="path_csv", required=True)
    parser.add_argument("--pathIMGT", dest="path_imgt", required=True)
    parser.add_argument("--pathHelper", dest="path_helper", default=None)
    parser.add_argument("--pathWork", dest="path_work", required=True)
    parser.add_argument("--heavyLight", dest="heavy_light", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--noSplitVersion", dest="no_split_version", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--colSeq", dest="col_seq", default="sequence_alignment")
    parser.add_argument("--colV", dest="col_v", default="v_call")
    parser.add_argument("--colProd", dest="col_prod", default="productive")
    parser.add_argument("--colCDR3Len", dest="col_cdr3_len", default="cdr3_length")
    parser.add_argument(
        "--findUnmutated",
        dest="find_unmutated",
        default="TRUE",
        help="Boolean (TRUE/FALSE). Defaults to TRUE.",
    )
    parser.add_argument("--textSize", dest="text_size", type=int, default=12)
    parser.add_argument("--keepGene", dest="keep_gene", default="gene")
    return parser.parse_args(argv)


def run_python_engine(args: argparse.Namespace) -> None:
    import pandas as pd

    from repseq.tigger import genotype_v_call

    path_work = Path(args.path_work)
    path_work.mkdir(parents=True, exist_ok=True)
    subj_info = pd.read_csv(args.path_csv)
    run_mode = ["heavy", "light"] if parse_bool(args.heavy_light) else ["heavy"]

    # Validate required columns exist
    for mode in run_mode:
        col = f"path_db_{mode}"
        if col not in subj_info.columns:
            raise ValueError(f"Required column '{col}' not found in {args.path_csv}")

    for _, row in subj_info.iterrows():
        subj = str(row["subj"])
        for mode in run_mode:
            col = f"path_db_{mode}"
            if pd.isna(row[col]):
                log.warning("Skipping %s / %s: path is NA", subj, mode)
                continue

            p = Path(str(row[col]))
            log.info("%s ; %s", subj, mode)
            log.info(" - loading %s", p)
            db = pd.read_csv(p, sep="\t")

            db_out = genotype_v_call(
                df=db,
                col_v=args.col_v,
            )

            out_path = path_work / f"tigger_{mode}_{subj}.tsv"
            db_out.to_csv(out_path, sep="\t", index=False)
            log.info(" - saved %d rows -> %s", len(db_out), out_path)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    run_python_engine(args)


if __name__ == "__main__":
    main()
