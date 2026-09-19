#!/usr/bin/env python3
"""
Python wrapper for calculating mutation frequencies.

Calls the pure-Python ``bcr_mutation`` module directly (no R dependency).
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

from repseq.utils import parse_bool

log = logging.getLogger("repseq")


def _csv_to_list(v: str | None) -> list[str] | None:
    if v is None:
        return None
    xs = [x.strip() for x in str(v).split(",") if x.strip()]
    return xs or None


def _parse_limits(segment_limits: str | None, use_full: bool) -> list[tuple[int | None, int | None]]:
    """Parse segment limits from CLI string.

    Format: "1,312" or "1,312@19,312" (@ separates segments).
    Returns list of (lower, upper) tuples. (None, None) means full sequence.
    """
    out: list[tuple[int | None, int | None]] = []
    if segment_limits:
        for part in str(segment_limits).split("@"):
            a, b = [int(x.strip()) for x in part.split(",")]
            if b <= a:
                raise ValueError(f"Upper bound {b} must be greater than lower bound {a}")
            out.append((a, b))
    if use_full:
        out.append((None, None))
    if not out:
        raise ValueError("No segment limits configured; set --useFull TRUE or --segmentLimits.")
    return out


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Calculate mutation frequency on BCR repertoire data."
    )
    parser.add_argument("--pathHelper", dest="path_helper", default=None)
    parser.add_argument("--pathCSV", dest="path_csv", required=True)
    parser.add_argument("--pathWork", dest="path_work", required=True)
    parser.add_argument("--nproc", type=int, default=1)
    parser.add_argument("--inputFileFormat", dest="input_file_format", default="tsv")
    parser.add_argument("--saveAsTSV", dest="save_as_tsv", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--heavyLight", dest="heavy_light", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--runMode", dest="run_mode", default=None, help="One of H, L, HL. Overrides --heavyLight.")
    parser.add_argument("--colObsv", dest="col_obsv", default="sequence_alignment")
    parser.add_argument("--colGerm", dest="col_germ", default="germline_alignment")
    parser.add_argument(
        "--useFull",
        dest="use_full",
        default="TRUE",
        help="Boolean (TRUE/FALSE). Defaults to TRUE.",
    )
    parser.add_argument("--segmentLimits", dest="segment_limits", default=None)
    parser.add_argument("--colRmv", dest="col_rmv", default=None)
    return parser.parse_args(argv)


def run_python_engine(args: argparse.Namespace) -> None:
    import pandas as pd

    from repseq.mutation import add_mutation_columns

    subj_info = pd.read_csv(args.path_csv)
    path_work = Path(args.path_work)
    path_work.mkdir(parents=True, exist_ok=True)

    # Determine run mode
    run_mode: list[str] = []
    if args.run_mode:
        if args.run_mode == "H":
            run_mode = ["heavy"]
        elif args.run_mode == "L":
            run_mode = ["light"]
        elif args.run_mode == "HL":
            run_mode = ["heavy", "light"]
        else:
            raise ValueError(f"Invalid --runMode: {args.run_mode}. Must be H, L, or HL.")
    else:
        run_mode = ["heavy", "light"] if parse_bool(args.heavy_light) else ["heavy"]

    # Validate required columns exist
    for mode in run_mode:
        col = f"path_db_{mode}"
        if col not in subj_info.columns:
            raise ValueError(f"Required column '{col}' not found in {args.path_csv}")

    limits = _parse_limits(args.segment_limits, parse_bool(args.use_full))

    # Parse columns to remove
    col_rmv = _csv_to_list(args.col_rmv)

    for _, row in subj_info.iterrows():
        subj = str(row["subj"])
        for mode in run_mode:
            col = f"path_db_{mode}"
            if pd.isna(row[col]):
                log.warning("Skipping %s / %s: path is NA", subj, mode)
                continue

            p = Path(str(row[col]))
            log.info("%s ; %s", subj, mode)
            log.info(" - loading %s", p)
            db = pd.read_csv(p, sep="\t")

            log.info(" - segments: %s",
                     ", ".join("full" if lo is None else f"{lo}_{hi}" for lo, hi in limits))
            # Column validation lives in add_mutation_columns; re-raise with the
            # subject/file context the CLI knows and the core function does not.
            try:
                db = add_mutation_columns(
                    db,
                    col_obsv=args.col_obsv,
                    col_germ=args.col_germ,
                    limits=limits,
                    nproc=args.nproc,
                )
            except ValueError as exc:
                raise ValueError(f"{subj}/{mode} ({p}): {exc}") from exc

            # Remove specified columns
            if col_rmv:
                cols_to_drop = [c for c in col_rmv if c in db.columns]
                if cols_to_drop:
                    db = db.drop(columns=cols_to_drop)

            out_tsv = path_work / f"mu_freq_{mode}_{subj}.tsv"
            db.to_csv(out_tsv, sep="\t", index=False)
            log.info(" - saved %d rows -> %s", len(db), out_tsv)


def main(argv: list[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)
    run_python_engine(args)


if __name__ == "__main__":
    main()
