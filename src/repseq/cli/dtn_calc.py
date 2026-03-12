#!/usr/bin/env python3
"""Native Python replacement for old/bcr_dtn_calc.R."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from repseq.distance import dist_to_nearest_within, dist_to_nearest_between, estimate_threshold
from repseq.utils import parse_bool


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compute dist-to-nearest (Python native).")
    p.add_argument("--pathCSV", required=True)
    p.add_argument("--pathWork", required=True)
    p.add_argument("--nproc", type=int, default=1)
    p.add_argument("--calcWithin", default="TRUE")
    p.add_argument("--calcBetween", default="FALSE")
    p.add_argument("--subsampleWithin", default=None)
    p.add_argument("--subsampleBetween", default=None)
    p.add_argument("--calcThreshold", default="TRUE")
    p.add_argument("--colSubj", default="subject_id")
    p.add_argument("--colSeqID", default="sequence_id")
    p.add_argument("--colSeq", default="cdr3")
    p.add_argument("--colV", default="v_call")
    p.add_argument("--colJ", default="j_call")
    p.add_argument("--heavyLight", default="FALSE")
    p.add_argument("--colCell", default="cell_id")
    p.add_argument("--colLocus", default="locus")
    return p.parse_args()


def _maybe_subsample(df: pd.DataFrame, value: str | None) -> pd.DataFrame:
    if value is None or str(value).strip() == "" or str(value).lower() == "na":
        return df
    n = int(float(value))
    if n <= 0 or n >= len(df):
        return df
    return df.sample(n=n, random_state=0)


def main() -> None:
    args = parse_args()
    path_work = Path(args.pathWork)
    path_work.mkdir(parents=True, exist_ok=True)
    subj_info = pd.read_csv(args.pathCSV)
    heavy_light = parse_bool(args.heavyLight)
    out_suffix = "_groupByHL" if heavy_light else "_groupByHonly"

    col_seq = args.colSeq
    col_group = "vjl_group"

    if parse_bool(args.calcWithin):
        for _, row in subj_info.iterrows():
            subj = str(row["subj"])
            p = Path(str(row["path_db_heavy"]))
            db = pd.read_csv(p, sep="\t")
            db = _maybe_subsample(db, args.subsampleWithin)
            db = dist_to_nearest_within(db, col_seq=col_seq, col_group=col_group)
            db.to_csv(path_work / f"dtn{out_suffix}_{subj}.tsv", sep="\t", index=False)
            if parse_bool(args.calcThreshold):
                th = estimate_threshold(db["dist_nearest"].to_numpy())
                pd.DataFrame(
                    {
                        "subj": [subj],
                        "threshold": [th.threshold],
                    }
                ).to_csv(path_work / f"thresh_density{out_suffix}_{subj}.tsv", sep="\t", index=False)

    if parse_bool(args.calcBetween) and len(subj_info) > 1:
        rows = []
        for _, row in subj_info.iterrows():
            subj = str(row["subj"])
            p = Path(str(row["path_db_heavy"]))
            db = pd.read_csv(p, sep="\t")
            db[args.colSubj] = subj
            rows.append(db)
        merged = pd.concat(rows, ignore_index=True)
        merged = _maybe_subsample(merged, args.subsampleBetween)
        merged = dist_to_nearest_between(merged, col_seq=col_seq, col_group=col_group, col_subj=args.colSubj)
        merged.to_csv(path_work / f"dtn{out_suffix}_btwSubj.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()

