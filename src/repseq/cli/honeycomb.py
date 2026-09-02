#!/usr/bin/env python3
"""Honeycomb mosaic plot of a clonal repertoire.

One clone is a hexagonal patch; one small hexagon inside it is one sequence,
coloured by category. Expanded clones sit in the middle.

Usage:
    # colour by tissue + cell type
    python -m repseq.cli.honeycomb -i mu_freq_heavy_SNU08.tsv -o honeycomb.pdf \\
        --color-by tissue,cell_type

    # keep only clones containing a mAb, and label those clones
    python -m repseq.cli.honeycomb -i mu_freq_heavy_SNU08.tsv -o honeycomb.pdf \\
        --color-by seq_type,tissue --only-clones-with seq_type=mAb --label clone_id

    # add binding specificity from a multi-label column
    python -m repseq.cli.honeycomb -i db.tsv -o hc.pdf --color-by tissue \\
        --keyword-col binding --keywords influenza,RSV,SARS_CoV_2
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd

from repseq.clone_info import summarize_clone
from repseq.honeycomb import (
    add_keyword_counts,
    counts_to_dict,
    pack_clones,
    plot_honeycomb,
)

log = logging.getLogger("repseq")

# Reasonably distinct default palette; --palette overrides per category.
DEFAULT_PALETTE = [
    "#ffd45d", "#ffad7d", "#a0e1ff", "#c6e1ff", "#b7ffb5", "#e9caff",
    "#ff6b6b", "#4d96ff", "#9b5de5", "#00bb7e", "#f9c74f", "#f9844a",
    "#577590", "#43aa8b", "#90be6d", "#f94144",
]


def _read(path: Path) -> pd.DataFrame:
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    return pd.read_csv(path, sep=sep, low_memory=False)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Honeycomb mosaic plot of clone composition.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-i", "--input", required=True, help="Sequence-level AIRR table.")
    p.add_argument("-o", "--output", required=True, help="Output figure (.pdf/.png).")
    p.add_argument("--col-clone", default="clone_id")
    p.add_argument("--color-by", default="seq_type",
                   help="Comma-separated columns whose values become categories. "
                        "Listing several facets counts each sequence once per "
                        "facet, so pick the ones you want with --categories.")
    p.add_argument("--categories", default=None,
                   help="Comma-separated subset of the generated categories to "
                        "colour by (default: all). Use this when --color-by "
                        "spans several facets, so each sequence is coloured once.")
    p.add_argument("--list-categories", action="store_true",
                   help="Print the categories --color-by would generate, and exit.")
    p.add_argument("--keyword-col", default=None,
                   help="Multi-label column (e.g. binding) to count keywords in.")
    p.add_argument("--keywords", default=None,
                   help="Comma-separated keywords to count in --keyword-col.")
    p.add_argument("--only-clones-with", default=None, metavar="COL=VALUE",
                   help="Keep only clones containing at least one sequence with "
                        "COL=VALUE (e.g. seq_type=mAb).")
    p.add_argument("--min-clone-size", type=int, default=1)
    p.add_argument("--label", default=None,
                   help="Column to write across each clone (default: no labels).")
    p.add_argument("--label-fontsize", type=float, default=7.0)
    p.add_argument("--palette", default=None,
                   help="Comma-separated category=color pairs, e.g. mAb=black,GC=#a0e1ff")
    p.add_argument("--gap", type=float, default=0.5)
    p.add_argument("--center-count", type=int, default=0,
                   help="Pack the first N clones with --center-gap for a denser core.")
    p.add_argument("--center-gap", type=float, default=None)
    p.add_argument("--size-thresholds", default="50,10",
                   help="Comma-separated sizes used to place big clones first.")
    p.add_argument("--cell-scale", type=float, default=0.72)
    p.add_argument("--clone-rotation", type=float, default=0.0)
    p.add_argument("--figsize", default=None, help="W,H in inches (default: auto).")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--title", default=None)
    p.add_argument("--stats-out", default=None,
                   help="Write the per-clone layout/summary table here.")
    p.add_argument("-v", "--verbose", action="store_true")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    logging.basicConfig(
        format="%(asctime)s %(levelname)-7s %(message)s", datefmt="%H:%M:%S",
        level=logging.DEBUG if args.verbose else logging.INFO,
    )

    in_path = Path(args.input)
    if not in_path.is_file():
        sys.exit(f"ERROR: input not found: {in_path}")

    db = _read(in_path)
    log.info("read %s: %d sequences", in_path, len(db))
    if args.col_clone not in db.columns:
        sys.exit(f"ERROR: clone column {args.col_clone!r} not in input "
                 f"(have: {', '.join(map(str, db.columns[:15]))})")

    # Restrict to clones containing a sequence of interest (e.g. the mAbs).
    if args.only_clones_with:
        if "=" not in args.only_clones_with:
            sys.exit("ERROR: --only-clones-with must look like COL=VALUE")
        col, _, val = args.only_clones_with.partition("=")
        if col not in db.columns:
            sys.exit(f"ERROR: --only-clones-with column {col!r} not in input")
        keep = db.loc[db[col].astype(str) == val, args.col_clone].unique()
        db = db[db[args.col_clone].isin(keep)]
        log.info("kept %d clones containing %s=%s (%d sequences)",
                 len(keep), col, val, len(db))
        if db.empty:
            sys.exit("ERROR: no sequences left after --only-clones-with")

    color_cols = [c.strip() for c in args.color_by.split(",") if c.strip()]
    missing = [c for c in color_cols if c not in db.columns]
    if missing:
        sys.exit(f"ERROR: --color-by column(s) not in input: {', '.join(missing)}")

    summary = summarize_clone(db, col_clone=args.col_clone, col_vec=color_cols,
                              order_by_size="decreasing")
    category_cols = [c for c in summary.columns
                     if c not in (args.col_clone, "clone_size")]

    if args.keyword_col:
        if not args.keywords:
            sys.exit("ERROR: --keyword-col needs --keywords")
        if args.keyword_col not in db.columns:
            sys.exit(f"ERROR: --keyword-col {args.keyword_col!r} not in input")
        kws = [k.strip() for k in args.keywords.split(",") if k.strip()]
        summary = add_keyword_counts(summary, db, kws, args.keyword_col,
                                     join_key=args.col_clone)
        # add_keyword_counts names the column with spaces replaced, so the
        # category list has to use the column name, not the raw keyword.
        category_cols += [k.replace(" ", "_") for k in kws]

    if args.list_categories:
        print("Categories from --color-by " + args.color_by + ":")
        for c in category_cols:
            print(f"  {c}")
        return

    if args.categories:
        wanted = [c.strip() for c in args.categories.split(",") if c.strip()]
        unknown = [c for c in wanted if c not in category_cols]
        if unknown:
            sys.exit(f"ERROR: --categories not generated by --color-by: "
                     f"{', '.join(unknown)}\n       available: {', '.join(category_cols)}")
        category_cols = wanted
    elif len(color_cols) > 1:
        # Each facet counts every sequence, so several facets over-count and the
        # renderer has to truncate. Say so here, where the fix is available.
        log.warning(
            "--color-by lists %d columns, so each sequence is counted once per "
            "column and clones will be over-coloured. Pick one facet's "
            "categories with --categories (see --list-categories).",
            len(color_cols),
        )

    if args.min_clone_size > 1:
        before = len(summary)
        summary = summary[summary["clone_size"] >= args.min_clone_size]
        log.info("min-clone-size %d: %d -> %d clones",
                 args.min_clone_size, before, len(summary))
    if summary.empty:
        sys.exit("ERROR: no clones left to plot")

    # Palette: explicit pairs win, everything else cycles the default.
    color_map: dict[str, str] = {}
    overrides = {}
    if args.palette:
        for pair in args.palette.split(","):
            if "=" not in pair:
                sys.exit(f"ERROR: --palette entry {pair!r} must be category=color")
            k, _, v = pair.partition("=")
            overrides[k.strip()] = v.strip()
    for i, cat in enumerate(category_cols):
        color_map[cat] = overrides.get(cat, DEFAULT_PALETTE[i % len(DEFAULT_PALETTE)])
    unknown = set(overrides) - set(color_map)
    if unknown:
        log.warning("--palette names no category present: %s", ", ".join(sorted(unknown)))

    summary = counts_to_dict(summary, category_cols)

    thresholds = [float(t) for t in args.size_thresholds.split(",") if t.strip()]
    # scale_factor must match the renderer's cell_scale: packing sizes each
    # clone's radius from it, so a different value there makes the patches
    # overlap by exactly the ratio between the two.
    layout = pack_clones(
        summary, col_clone=args.col_clone, size_thresholds=thresholds,
        gap=args.gap, center_gap=args.center_gap, center_count=args.center_count,
        scale_factor=args.cell_scale,
    )

    if args.label:
        if args.label in db.columns and args.label not in layout.columns:
            first = db.groupby(args.col_clone)[args.label].first()
            layout[args.label] = layout[args.col_clone].map(first)
        elif args.label not in layout.columns:
            sys.exit(f"ERROR: --label column {args.label!r} not found")

    figsize = None
    if args.figsize:
        w, _, h = args.figsize.partition(",")
        figsize = (float(w), float(h))

    plot_honeycomb(
        layout, color_map, col_clone=args.col_clone,
        col_label=args.label, label_fontsize=args.label_fontsize,
        clone_rotation=args.clone_rotation, cell_scale=args.cell_scale,
        figsize=figsize, title=args.title or in_path.stem,
        save_path=args.output, dpi=args.dpi,
    )

    if args.stats_out:
        out = layout.drop(columns=["color_counts"]).merge(
            summary.drop(columns=["color_counts"]), on=args.col_clone,
            how="left", suffixes=("", "_summary"),
        )
        out.to_csv(args.stats_out, index=False)
        log.info("wrote %s", args.stats_out)


if __name__ == "__main__":
    main()
