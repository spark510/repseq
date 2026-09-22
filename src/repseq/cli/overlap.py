#!/usr/bin/env python3
"""CLI for overlap heatmap visualization."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from repseq.utils import read_airr_table

from repseq.overlap import compute_overlap, plot_overlap_heatmap

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot overlap heatmap.")
    p.add_argument("--input", required=True, help="Input TSV file.")
    p.add_argument("--output", required=True, help="Output PNG file.")
    p.add_argument("--colGroup", default="sample_id", help="Grouping column.")
    p.add_argument("--colFeature", default="clone_id", help="Feature column for overlap.")
    p.add_argument("--similarity", default="min", choices=["min", "jaccard"])
    p.add_argument("--title", default=None)
    p.add_argument("--printZero", default="FALSE")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    db = read_airr_table(args.input)

    result = compute_overlap(
        db, group=args.colGroup, features=args.colFeature, similarity=args.similarity,
    )

    fig, ax = plt.subplots(figsize=(8, 8))
    plot_overlap_heatmap(
        result["perc_matrix"], result["count_matrix"], result["total_per_group"],
        group_names=result["group_names"],
        title=args.title,
        print_zero=args.printZero.strip().lower() in {"true", "t", "1"},
        ax=ax,
    )
    fig.tight_layout()
    fig.savefig(args.output, dpi=150)
    plt.close(fig)
    log.info("Saved: %s", args.output)


if __name__ == "__main__":
    main()
