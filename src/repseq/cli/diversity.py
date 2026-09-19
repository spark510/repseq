#!/usr/bin/env python3
"""CLI for repertoire diversity metrics and rarefaction."""

from __future__ import annotations

import argparse
import glob
import logging
from pathlib import Path

import pandas as pd

from repseq.utils import read_airr_table

from repseq.diversity import clone_diversity, clone_rarefaction, DEFAULT_METRICS

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compute repertoire diversity indices.")
    p.add_argument("-i", "--input", nargs="+", required=True,
                   help="One or more AIRR TSV files (globs allowed).")
    p.add_argument("-o", "--outdir", required=True, help="Output directory.")
    p.add_argument("--col-clone", default="clone_id", help="Clone id column.")
    p.add_argument("--groupby", default=None,
                   help="Column to split on (e.g. sample_id, subject_id). "
                        "Omit for whole-table diversity.")
    p.add_argument("--metrics", default=",".join(DEFAULT_METRICS),
                   help="Comma-separated metric subset.")
    p.add_argument("--rarefaction", action="store_true",
                   help="Also write a rarefaction curve table.")
    p.add_argument("--n-points", type=int, default=20,
                   help="Rarefaction interpolation points.")
    p.add_argument("--min-size", default=None,
                   help="Depth-normalise: rarefy every group to this many "
                        "sequences before computing indices, and report "
                        "mean + 95%% CI over --n-boot draws. An integer, or "
                        "'auto' for the smallest group. Groups below the depth "
                        "are excluded with a warning. Without this, indices "
                        "largely track sequencing depth rather than the "
                        "repertoire (richness vs depth: Spearman rho ~ +0.99 "
                        "on real data), so groups of unequal size are not "
                        "comparable.")
    p.add_argument("--n-boot", type=int, default=200,
                   help="Bootstrap draws per group when --min-size is set.")
    p.add_argument("--seed", type=int, default=None,
                   help="Seed for reproducible --min-size bootstrap draws.")
    p.add_argument("--skip-missing", action="store_true",
                   help="Proceed with whatever -i patterns matched instead of "
                        "aborting when one matches nothing (e.g. a typo'd "
                        "subject). Off by default: a silently dropped input "
                        "still produces a normal-looking result and exit code.")
    args = p.parse_args(argv)
    if args.min_size is not None and args.min_size != "auto":
        try:
            args.min_size = int(args.min_size)
        except ValueError:
            p.error("--min-size must be an integer or 'auto'")
    return args


def _load(inputs: list[str], skip_missing: bool = False) -> pd.DataFrame:
    paths: list[str] = []
    missing: list[str] = []
    for pat in inputs:
        hits = glob.glob(pat)
        if hits:
            paths.extend(hits)
        elif Path(pat).exists():
            paths.append(pat)
        else:
            missing.append(pat)
    if missing:
        msg = f"{len(missing)}/{len(inputs)} -i pattern(s) matched nothing: {', '.join(missing)}"
        if not skip_missing:
            raise SystemExit(
                f"{msg}. A silently dropped subject changes a statistical "
                f"comparison without changing the exit code -- pass "
                f"--skip-missing to proceed with the rest anyway.")
        log.warning("%s (continuing: --skip-missing)", msg)
    if not paths:
        raise SystemExit("No input files loaded.")
    log.info("loading %d input file(s): %s", len(paths), ", ".join(paths))
    frames = [read_airr_table(p) for p in paths]
    return pd.concat(frames, ignore_index=True)


def main(argv: list[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = _load(args.input, skip_missing=args.skip_missing)
    metrics = [m.strip() for m in args.metrics.split(",") if m.strip()]

    div = clone_diversity(df, col_clone=args.col_clone,
                          groupby=args.groupby, metrics=metrics,
                          min_size=args.min_size, n_boot=args.n_boot,
                          seed=args.seed)
    if args.min_size is None and args.groupby:
        sizes = df.groupby(args.groupby).size()
        if len(sizes) > 1 and sizes.max() >= 5 * max(sizes.min(), 1):
            log.warning(
                "group sizes span %dx (%d..%d). Diversity indices are "
                "sample-size dependent, so these are not directly comparable "
                "-- pass --min-size auto (or an integer) to depth-normalise.",
                int(sizes.max() / max(sizes.min(), 1)), int(sizes.min()), int(sizes.max()),
            )
    out = outdir / "diversity.tsv"
    div.to_csv(out, sep="\t", index=False)
    log.info("Wrote %s (%d groups)", out, len(div))
    print(div.to_string(index=False))

    if args.rarefaction:
        rar = clone_rarefaction(df, col_clone=args.col_clone,
                                groupby=args.groupby, n_points=args.n_points)
        rout = outdir / "rarefaction.tsv"
        rar.to_csv(rout, sep="\t", index=False)
        log.info("Wrote %s (%d points)", rout, len(rar))


if __name__ == "__main__":
    main()
