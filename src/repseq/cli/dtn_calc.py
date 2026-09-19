#!/usr/bin/env python3
"""Native Python replacement for old/bcr_dtn_calc.R."""

from __future__ import annotations

import logging
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from repseq.distance import (
    dist_to_nearest_within, dist_to_nearest_between, estimate_threshold,
)
from repseq.partition import partition_by_vjl
from repseq.utils import parse_bool

log = logging.getLogger("repseq")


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
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args()
    path_work = Path(args.pathWork)
    path_work.mkdir(parents=True, exist_ok=True)
    subj_info = pd.read_csv(args.pathCSV)
    heavy_light = parse_bool(args.heavyLight)
    out_suffix = "_groupByHL" if heavy_light else "_groupByHonly"

    col_seq = args.colSeq
    col_group = "vjl_group"

    def _ensure_groups(db: pd.DataFrame) -> pd.DataFrame:
        """Attach vjl_group, preserving whatever the partition step already built.

        The R pipeline calls distToNearest(..., VJthenLen=F, keepVJLgroup=T)
        (bcr_dtn_calc.R:173) — one-stage V+J+length grouping, the same semantics
        as groupGenes/partition_by_vjl. Recomputing here with
        assign_vjthenlen_groups (shazam's *two-stage* VJthenLen=TRUE) silently
        replaced partition's grouping with a coarser one: an ambiguous J call
        bridges two J genes at the length-independent stage, so length-matched
        sequences sharing no J gene end up in one clustering pool. Measured on
        subject 10000004: 1330 groups -> 1024.

        It also destroyed the per-cell heavy+light signature that partition
        builds for hl/propagate (assign_vjthenlen_groups has no cell/locus
        notion at all), making hl mode partition identically to heavy mode.

        So: keep an existing vjl_group, and only build one — one-stage, matching
        VJthenLen=F — when the input genuinely lacks it.
        """
        if col_group in db.columns and db[col_group].notna().all():
            return db
        log.info("  no %s in input; computing one-stage V+J+length groups", col_group)
        return partition_by_vjl(db, col_v=args.colV, col_j=args.colJ,
                                col_seq=col_seq, col_junc_len="junction_length")

    if parse_bool(args.calcWithin):
        for _, row in subj_info.iterrows():
            subj = str(row["subj"])
            p = Path(str(row["path_db_heavy"]))
            db = pd.read_csv(p, sep="\t")
            db = _maybe_subsample(db, args.subsampleWithin)
            db = _ensure_groups(db)
            db = dist_to_nearest_within(db, col_seq=col_seq, col_group=col_group)
            db.to_csv(path_work / f"dtn{out_suffix}_{subj}.tsv", sep="\t", index=False)
            if parse_bool(args.calcThreshold):
                # Clone calling operates on heavy chains only (infer_clone
                # filters to the heavy locus), so the threshold must be
                # estimated from heavy distances alone. Light CDR3s are shorter
                # and far less diverse; mixing them in shifts the density valley.
                dist = db["dist_nearest"]
                if heavy_light and args.colLocus in db.columns:
                    dist = dist[db[args.colLocus].astype(str).str.upper()
                                .isin({"IGH", "TRB", "TRD"})]
                th = estimate_threshold(dist.to_numpy())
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
        # Cross-subject: groups must be rebuilt over the pooled frame (each
        # subject's labels are only meaningful within itself), one-stage to
        # match VJthenLen=F as above.
        merged = partition_by_vjl(merged, col_v=args.colV, col_j=args.colJ,
                                  col_seq=col_seq, col_junc_len="junction_length")
        merged = dist_to_nearest_between(merged, col_seq=col_seq, col_group=col_group, col_subj=args.colSubj)
        merged.to_csv(path_work / f"dtn{out_suffix}_btwSubj.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()

