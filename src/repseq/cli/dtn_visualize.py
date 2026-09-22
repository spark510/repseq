#!/usr/bin/env python3
"""Native Python replacement for old/bcr_dtn_visualize.R."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from repseq.utils import parse_bool

log = logging.getLogger("repseq")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Visualize dtn distributions (Python native).")
    p.add_argument("--pathCSV", required=True)
    p.add_argument("--pathWork", required=True)
    p.add_argument("--pathBtw", default=None)
    p.add_argument("--pathHelper", default=None)
    p.add_argument("--plotWithin", default="TRUE")
    p.add_argument("--plotBetween", default="FALSE")
    p.add_argument("--colSubj", default="subject_id")
    p.add_argument("--heavyLight", default="FALSE")
    p.add_argument("--nPlotsPerRow", type=int, default=1)
    p.add_argument("--manualThresh", default=None)
    return p.parse_args()


def main() -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args()
    path_work = Path(args.pathWork)
    path_work.mkdir(parents=True, exist_ok=True)
    subj_info = pd.read_csv(args.pathCSV)
    heavy_light = parse_bool(args.heavyLight)
    out_suffix = "_groupByHL" if heavy_light else "_groupByHonly"

    # Parse manual threshold
    manual_thresh = None
    if args.manualThresh is not None:
        try:
            vals = [float(v.strip()) for v in str(args.manualThresh).split(",") if v.strip()]
            if vals:
                manual_thresh = vals
        except ValueError:
            log.warning("Could not parse --manualThresh=%r as float list, ignoring", args.manualThresh)

    if parse_bool(args.plotWithin):
        for idx, (_, row) in enumerate(subj_info.iterrows()):
            subj = str(row["subj"])
            dtn_file = path_work / f"dtn{out_suffix}_{subj}.tsv"
            if not dtn_file.exists():
                continue
            db = pd.read_csv(dtn_file, sep="\t")
            if "dist_nearest" not in db.columns:
                continue
            x = db["dist_nearest"].to_numpy(dtype=float)
            x = x[np.isfinite(x)]
            if x.size == 0:
                continue

            # Also load between-subject data for overlay if available
            btw_file = path_work / f"dtn{out_suffix}_btwSubj.tsv"
            x_btw = None
            if btw_file.exists():
                db_btw = pd.read_csv(btw_file, sep="\t")
                if "cross_dist_nearest" in db_btw.columns:
                    # Filter to this subject's rows if subject column exists
                    if args.colSubj in db_btw.columns:
                        mask = db_btw[args.colSubj].astype(str) == subj
                        xb = db_btw.loc[mask, "cross_dist_nearest"].to_numpy(dtype=float)
                    else:
                        xb = db_btw["cross_dist_nearest"].to_numpy(dtype=float)
                    xb = xb[np.isfinite(xb)]
                    if xb.size > 0:
                        x_btw = xb

            plt.figure(figsize=(5, 3.5))
            plt.hist(x, bins=40, density=True, color="#8ecae6", alpha=0.7, label="Within-subject")
            if x_btw is not None:
                plt.hist(x_btw, bins=40, density=True, color="#ffb703", alpha=0.5, label="Between-subject")

            # Add manual threshold line
            if manual_thresh is not None:
                thr = manual_thresh[idx] if idx < len(manual_thresh) else manual_thresh[0]
                plt.axvline(thr, color="red", linestyle="--", linewidth=1.2, label=f"Threshold={thr:.3f}")

            plt.title(subj)
            plt.xlabel("Distance to Nearest Neighbor")
            plt.ylabel("Density")
            plt.legend(fontsize=8)
            plt.tight_layout()
            plt.savefig(path_work / f"dtn_within{out_suffix}_{subj}.png", dpi=150)
            plt.close()

    if parse_bool(args.plotBetween):
        if args.pathBtw:
            p = Path(args.pathBtw)
        else:
            p = path_work / f"dtn{out_suffix}_btwSubj.tsv"
        if p.exists():
            db = pd.read_csv(p, sep="\t")
            if "cross_dist_nearest" in db.columns:
                x = db["cross_dist_nearest"].to_numpy(dtype=float)
                x = x[np.isfinite(x)]
                if x.size:
                    plt.figure(figsize=(5, 3))
                    plt.hist(x, bins=50, density=True, color="#ffb703", alpha=0.8)
                    plt.title("Between-subject Distance to Nearest")
                    plt.xlabel("Distance")
                    plt.ylabel("Density")
                    plt.tight_layout()
                    plt.savefig(path_work / f"dtn_between{out_suffix}.png", dpi=150)
                    plt.close()


if __name__ == "__main__":
    main()

