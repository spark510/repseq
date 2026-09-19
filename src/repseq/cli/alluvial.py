#!/usr/bin/env python3
"""CLI for alluvial plot preparation and paired SHM analysis."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import pandas as pd

from repseq.utils import read_airr_table

from repseq.alluvial import prep_for_alluv, prep_for_paired_mf, get_stat_paired_mf

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Prepare alluvial data and paired SHM analysis.")
    p.add_argument("--pathCloneInfo", required=True, help="Path to clone_info TSV.")
    p.add_argument("--pathDb", default=None, help="Path to sequence-level DB TSV (for paired MF).")
    p.add_argument("--pathWork", required=True, help="Output directory.")
    p.add_argument("--alluvCols", required=True, help="Comma-separated label columns.")
    p.add_argument("--colCloneId", default="clone_id")
    p.add_argument("--overlapRegex", default=None, help="Comma-separated overlap regex patterns.")
    p.add_argument("--lstPairs", default=None,
                   help="Semicolon-separated pairs for MF analysis, e.g. 'PB_d28,GC_d28;PB_d28,GC_d35'.")
    p.add_argument("--colMf", default="mu_freq", help="SHM frequency column.")
    p.add_argument("--colLabel", default="compartment_timepoint", help="Label column in db.")
    p.add_argument("--subj", default="subj", help="Subject label for output filenames.")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    path_work = Path(args.pathWork)
    path_work.mkdir(parents=True, exist_ok=True)

    clone_info = read_airr_table(args.pathCloneInfo)
    alluv_cols = [c.strip() for c in args.alluvCols.split(",")]
    overlap_regex = [r.strip() for r in args.overlapRegex.split(",")] if args.overlapRegex else None

    result = prep_for_alluv(alluv_cols, clone_info, args.colCloneId, overlap_regex)
    alluv_df = result["alluv_df"]
    alluv_lst_cl_id = result["alluv_lst_cl_id"]

    out_alluv = path_work / f"alluv_{args.subj}.tsv"
    alluv_df.to_csv(out_alluv, sep="\t", index=False)
    log.info("Saved alluvial data: %s", out_alluv)

    # Paired MF analysis
    if args.lstPairs and args.pathDb:
        db = read_airr_table(args.pathDb)
        lst_pairs = [tuple(p.strip().split(",")) for p in args.lstPairs.split(";")]

        paired = prep_for_paired_mf(
            lst_pairs, alluv_cols, alluv_df, alluv_lst_cl_id,
            db, args.colCloneId, args.colMf, args.colLabel,
        )

        if not paired["pairs_df_wide"].empty:
            paired["pairs_df_wide"].to_csv(
                path_work / f"paired_mf_wide_{args.subj}.tsv", sep="\t", index=False
            )
            paired["pairs_df_long"].to_csv(
                path_work / f"paired_mf_long_{args.subj}.tsv", sep="\t", index=False
            )

            stat = get_stat_paired_mf(paired["vec_facets"], paired["pairs_df_wide"])
            stat_df = pd.DataFrame({
                "facet": list(stat["vec_p_unadj"].keys()),
                "p_unadj": list(stat["vec_p_unadj"].values()),
                "p_adj": list(stat["vec_p_adj"].values()),
            })
            stat_df.to_csv(path_work / f"paired_mf_stat_{args.subj}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
