#!/usr/bin/env python3
"""CLI for BASELINe selection-strength estimation (repseq.baseline)."""

from __future__ import annotations

import argparse
import glob
import logging
from pathlib import Path

import pandas as pd

from repseq.utils import read_airr_table

from repseq.baseline import calc_baseline_for_db

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Estimate BASELINe selection strength (Sigma) from somatic "
                    "hypermutation, using the HH_S5F human heavy-chain targeting model."
    )
    p.add_argument("-i", "--input", nargs="+", required=True,
                   help="One or more AIRR TSV files (globs allowed).")
    p.add_argument("-o", "--outdir", required=True, help="Output directory.")
    p.add_argument("--col-germ", default="germline_alignment",
                   help="Germline (IMGT-gapped) alignment column.")
    p.add_argument("--col-seq", default="sequence_alignment",
                   help="Observed (IMGT-gapped) alignment column.")
    p.add_argument("--groupby", default="clone_id",
                   help="Column to combine PDFs by (recommended: clone_id -- "
                        "per-sequence Sigma is noisy for low-mutation-count "
                        "records). Pass an empty string for per-row output.")
    return p.parse_args(argv)


def _load(inputs: list[str]) -> pd.DataFrame:
    paths: list[str] = []
    for pat in inputs:
        hits = glob.glob(pat)
        paths.extend(hits if hits else [pat])
    frames = [read_airr_table(p) for p in paths]
    return pd.concat(frames, ignore_index=True)


def main(argv: list[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    db = _load(args.input)
    log.info("loaded %d rows", len(db))

    col_group = args.groupby or None
    result = calc_baseline_for_db(db, col_germ=args.col_germ, col_seq=args.col_seq,
                                  col_group=col_group)

    out_path = outdir / "baseline_selection.tsv"
    result.to_csv(out_path, sep="\t", index=False)
    log.info("saved %d row(s) -> %s", len(result), out_path)


if __name__ == "__main__":
    main()
