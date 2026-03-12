#!/usr/bin/env python3
"""Native Python replacement for old/bcr_partition.R."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from repseq.partition import partition_by_vjl
from repseq.utils import parse_bool


def _load_table(path: str | Path) -> pd.DataFrame:
    p = Path(path)
    if p.suffix.lower() == ".tsv":
        return pd.read_csv(p, sep="\t")
    if p.suffix.lower() == ".csv":
        return pd.read_csv(p)
    raise ValueError(f"Unsupported input format (TSV/CSV required): {p}")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Partition sequences into vjl_group (Python native).")
    p.add_argument("--pathCSV", required=True)
    p.add_argument("--pathWork", required=True)
    p.add_argument("--calcWithin", default="TRUE")
    p.add_argument("--calcBetween", default="TRUE")
    p.add_argument("--colSubj", default="subject_id")
    p.add_argument("--colSeqID", default="sequence_id")
    p.add_argument("--colSeq", default="cdr3")
    p.add_argument("--colV", default="v_call")
    p.add_argument("--colJ", default="j_call")
    p.add_argument("--heavyLight", default="FALSE")
    p.add_argument("--colCell", default="cell_id")
    p.add_argument("--colLocus", default="locus")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    path_work = Path(args.pathWork)
    path_work.mkdir(parents=True, exist_ok=True)
    subj_info = pd.read_csv(args.pathCSV)
    heavy_light = parse_bool(args.heavyLight)
    out_suffix = "_groupByHL" if heavy_light else "_groupByHonly"

    part_kw = dict(
        col_v=args.colV, col_j=args.colJ, col_seq=args.colSeq,
        col_cell=args.colCell, col_locus=args.colLocus, heavy_light=heavy_light,
    )

    if parse_bool(args.calcWithin):
        for _, row in subj_info.iterrows():
            subj = str(row["subj"])
            if heavy_light:
                db_h = _load_table(str(row["path_db_heavy"]))
                db_l = _load_table(str(row["path_db_light"]))
                db = pd.concat([db_h, db_l], ignore_index=True)
            else:
                db = _load_table(str(row["path_db_heavy"]))
            out = partition_by_vjl(db, **part_kw)
            out.to_csv(path_work / f"dtn{out_suffix}_{subj}.tsv", sep="\t", index=False)

    if parse_bool(args.calcBetween) and len(subj_info) > 1:
        all_rows = []
        for _, row in subj_info.iterrows():
            subj = str(row["subj"])
            if heavy_light:
                db_h = _load_table(str(row["path_db_heavy"]))
                db_l = _load_table(str(row["path_db_light"]))
                db = pd.concat([db_h, db_l], ignore_index=True)
            else:
                db = _load_table(str(row["path_db_heavy"]))
            db = db.copy()
            db[args.colSubj] = subj
            all_rows.append(db)
        merged = pd.concat(all_rows, ignore_index=True)
        merged = partition_by_vjl(merged, **part_kw)
        merged.to_csv(path_work / f"dtn{out_suffix}_btwSubj.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()

