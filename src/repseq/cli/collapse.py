#!/usr/bin/env python3
"""
Python wrapper for collapsing duplicate BCR sequences.

Calls the pure-Python ``bcr_collapse`` module directly (no R dependency).
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

log = logging.getLogger("repseq")


def _csv_to_list(v: str | None) -> list[str] | None:
    if v is None:
        return None
    xs = [x.strip() for x in str(v).split(",") if x.strip()]
    return xs or None


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Collapse duplicate BCR sequences."
    )
    parser.add_argument("--pathHelper", dest="path_helper", default=None)
    parser.add_argument("--pathCSV", dest="path_csv", required=True)
    parser.add_argument("--pathWork", dest="path_work", required=True)
    parser.add_argument("--nproc", type=int, default=1)
    parser.add_argument("--heavyLight", dest="heavy_light", action="store_true", default=False)
    parser.add_argument("--colClone", dest="col_clone", default="clone_id")
    parser.add_argument("--colSeq", dest="col_seq", default="sequence_alignment")
    parser.add_argument("--colID", dest="col_id", default="")
    parser.add_argument("--colTextFields", dest="col_text_fields", default=None)
    parser.add_argument("--colNumFields", dest="col_num_fields", default=None)
    parser.add_argument("--colSeqFields", dest="col_seq_fields", default=None)
    parser.add_argument("--colPreserve", dest="col_preserve", default=None)
    parser.add_argument("--valPreserveVec", dest="val_preserve_vec", default=None)
    parser.add_argument("--colDistinctVec", dest="col_distinct_vec", default=None)
    parser.add_argument("--verify", action="store_true", default=False)
    parser.add_argument("--verifyN", dest="verify_n", type=int, default=1000)
    return parser.parse_args(argv)


def run_python_engine(args: argparse.Namespace) -> None:
    import pandas as pd

    from repseq.collapse import collapse_duplicates, verify_collapse

    path_work = Path(args.path_work)
    path_work.mkdir(parents=True, exist_ok=True)
    subj_info = pd.read_csv(args.path_csv)
    run_mode = ["heavy", "light"] if args.heavy_light else ["heavy"]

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

            db_collapsed = collapse_duplicates(
                df=db,
                col_clone=args.col_clone,
                col_seq=args.col_seq,
                col_id=args.col_id,
                col_text_fields=_csv_to_list(args.col_text_fields),
                col_num_fields=_csv_to_list(args.col_num_fields),
                col_seq_fields=_csv_to_list(args.col_seq_fields),
                col_preserve=args.col_preserve,
                val_preserve_vec=_csv_to_list(args.val_preserve_vec),
                col_distinct_vec=_csv_to_list(args.col_distinct_vec),
            )

            out_path = path_work / f"collapse_dups_{mode}_{subj}.tsv"
            db_collapsed.to_csv(out_path, sep="\t", index=False)
            log.info(" - saved %d rows -> %s", len(db_collapsed), out_path)

            if args.verify:
                log.info(" - verifying collapse")
                verify_collapse(
                    original=db,
                    collapsed=db_collapsed,
                    col_clone=args.col_clone,
                    col_seq=args.col_seq,
                    col_preserve=args.col_preserve,
                    val_preserve_vec=_csv_to_list(args.val_preserve_vec),
                    col_distinct_vec=_csv_to_list(args.col_distinct_vec),
                )


def main(argv: list[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)
    run_python_engine(args)


if __name__ == "__main__":
    main()
