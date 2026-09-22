#!/usr/bin/env python3
"""CLI for permutation-based significance testing of repertoire differences."""

from __future__ import annotations

import argparse
import glob
import logging
from pathlib import Path

import pandas as pd

from repseq.utils import read_airr_table

from repseq.stats_testing import differential_usage_table, differential_clone_size_table

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Permutation tests for V/J gene usage and clone-size "
                    "differences between all pairs of groups."
    )
    p.add_argument("-i", "--input", nargs="+", required=True,
                   help="One or more AIRR TSV files (globs allowed).")
    p.add_argument("-o", "--outdir", required=True, help="Output directory.")
    p.add_argument("--col-clone", default="clone_id",
                   help="Clone id column. Sequences within a clone are not "
                        "independent, so the gene-usage test permutes clones "
                        "rather than sequences. Pass an empty string to test "
                        "at the sequence level (rarely what you want).")
    p.add_argument("--col-gene", default="v_call",
                   help="Gene call column to test (e.g. v_call, j_call).")
    p.add_argument("--col-group", default="sample_id",
                   help="Column defining the groups to compare (e.g. sample_id).")
    p.add_argument("--col-count", default=None,
                   help="Abundance column (e.g. duplicate_count) to sum as the "
                        "clone size instead of counting rows. Required to get a "
                        "meaningful clone-size test on input already collapsed "
                        "to one row per clone.")
    p.add_argument("--n-perm", type=int, default=10000,
                   help="Number of permutations per pairwise test.")
    p.add_argument("--seed", type=int, default=None,
                   help="Base random seed for reproducible permutations.")
    p.add_argument("--skip-missing", action="store_true",
                   help="Proceed with whatever -i patterns matched instead of "
                        "aborting when one matches nothing (e.g. a typo'd "
                        "subject). Off by default: a silently dropped input "
                        "still produces a normal-looking result and exit code "
                        "-- especially risky here, since this command's whole "
                        "purpose is comparing groups.")
    return p.parse_args(argv)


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

    # Load and compute BEFORE creating the output directory, so a failed run
    # doesn't leave an empty directory behind that looks like real output.
    df = _load(args.input, skip_missing=args.skip_missing)
    col_clone = args.col_clone or None

    usage = differential_usage_table(
        df, col_gene=args.col_gene, col_group=args.col_group,
        n_perm=args.n_perm, col_clone=col_clone, seed=args.seed,
    )
    clone_size = differential_clone_size_table(
        df, col_clone=args.col_clone, col_group=args.col_group,
        n_perm=args.n_perm, seed=args.seed, col_count=args.col_count,
    )

    outdir.mkdir(parents=True, exist_ok=True)

    usage_out = outdir / "differential_usage.tsv"
    usage.to_csv(usage_out, sep="\t", index=False)
    log.info("Wrote %s (%d pairs)", usage_out, len(usage))
    print(usage.to_string(index=False))

    clone_size_out = outdir / "differential_clone_size.tsv"
    clone_size.to_csv(clone_size_out, sep="\t", index=False)
    log.info("Wrote %s (%d pairs)", clone_size_out, len(clone_size))
    print(clone_size.to_string(index=False))


if __name__ == "__main__":
    main()
