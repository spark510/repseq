#!/usr/bin/env python3
"""CLI for visualization: violin/box plots, kinetics."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from repseq.utils import read_airr_table

from repseq.vis import vioplot, prep_kinetics_df, plot_kinetics

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Visualization tools.")
    sub = p.add_subparsers(dest="command", required=True)

    # Violin plot
    vio = sub.add_parser("vioplot", help="Violin / box plot.")
    vio.add_argument("--input", required=True, help="TSV file.")
    vio.add_argument("--output", required=True, help="Output PNG.")
    vio.add_argument("--colValue", required=True, help="Numeric column to plot.")
    vio.add_argument("--colGroup", required=True, help="Grouping column.")
    vio.add_argument("--ylabel", default="")
    vio.add_argument("--title", default="")
    vio.add_argument("--useBoxplot", default="FALSE")
    vio.add_argument("--showPoints", default="FALSE")
    vio.add_argument("--yHoriz", default=None, type=float)

    # Kinetics
    kin = sub.add_parser("kinetics", help="Temporal kinetics plot.")
    kin.add_argument("--pathCloneInfo", required=True, help="Clone info TSV.")
    kin.add_argument("--output", required=True, help="Output PNG.")
    kin.add_argument("--colTp", required=True, help="Comma-separated timepoint columns.")
    kin.add_argument("--labelTp", default=None, help="Comma-separated x-axis labels.")
    kin.add_argument("--singleLast", default="TRUE")

    return p.parse_args(argv)


def _parse_bool(v: str) -> bool:
    return str(v).strip().lower() in {"true", "t", "1", "yes"}


def cmd_vioplot(args: argparse.Namespace) -> None:
    db = read_airr_table(args.input)
    groups = db[args.colGroup].unique()
    vec_list = [db.loc[db[args.colGroup] == g, args.colValue].dropna().values for g in groups]

    fig, ax = plt.subplots(figsize=(max(4, len(groups) * 0.8), 5))
    vioplot(
        vec_list,
        names=list(groups),
        ylabel=args.ylabel,
        title=args.title,
        use_boxplot=_parse_bool(args.useBoxplot),
        show_points=_parse_bool(args.showPoints),
        y_horiz=args.yHoriz,
        ax=ax,
    )
    fig.tight_layout()
    fig.savefig(args.output, dpi=150)
    plt.close(fig)
    log.info("Saved: %s", args.output)


def cmd_kinetics(args: argparse.Namespace) -> None:
    clone_info = read_airr_table(args.pathCloneInfo)
    vec_col_tp = [c.strip() for c in args.colTp.split(",")]
    label_tp = [c.strip() for c in args.labelTp.split(",")] if args.labelTp else vec_col_tp

    df = prep_kinetics_df(clone_info, vec_col_tp, single_last=_parse_bool(args.singleLast))

    perc_cumu_cols = [f"{tp}_perc_cumu" for tp in vec_col_tp]

    # Generate colors
    n = len(df)
    cmap = plt.cm.get_cmap("tab20", max(n, 20))
    colors = [cmap(i % 20) for i in range(n)]
    # Gray out single-timepoint clones
    for i, single in enumerate(df["single"]):
        if single:
            colors[i] = (0.85, 0.85, 0.85, 1.0)

    fig, ax = plt.subplots(figsize=(max(4, len(vec_col_tp) * 1.5), 5))
    plot_kinetics(df, perc_cumu_cols, vec_color=colors, vec_label_tp=label_tp, ax=ax)
    fig.tight_layout()
    fig.savefig(args.output, dpi=150)
    plt.close(fig)
    log.info("Saved: %s", args.output)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    if args.command == "vioplot":
        cmd_vioplot(args)
    elif args.command == "kinetics":
        cmd_kinetics(args)


if __name__ == "__main__":
    main()
