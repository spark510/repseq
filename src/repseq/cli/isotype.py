#!/usr/bin/env python3
"""CLI: assign isotype (c_call) to any AIRR TSV via blastn against a C-region DB.

For **bulk / FASTA** input where Cell Ranger ``c_gene`` is not available (10x uses
the MakeDb ``--10x`` merge instead). Also works on 10x output as a fallback.

Two ways to get isotype on bulk:
  1. AbSeq-style libraries with internal C-region primers already capture it as
     ``cregion``/``PRCONS`` during pRESTO preprocessing — nothing to do.
  2. Anything else: this tool blasts each sequence against a constant-region DB
     and fills ``c_call`` from the best hit (dandelion ``assign_isotypes`` style).
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import pandas as pd

from repseq.utils import read_airr_table, write_airr_table

from repseq.isotype import assign_isotype_blastn

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Assign isotype (c_call) to an AIRR TSV via blastn (bulk/FASTA).")
    p.add_argument("-i", "--input", required=True,
                   help="AIRR TSV (needs sequence_id + sequence columns).")
    p.add_argument("-o", "--output", default=None,
                   help="Output TSV (default: overwrite input).")
    p.add_argument("--blastdb", required=True,
                   help="C-region nucleotide BLAST DB prefix "
                        "(e.g. .../igblast_db/database/ncbi_human_c_genes).")
    p.add_argument("--seq-col", default="sequence")
    p.add_argument("--id-col", default="sequence_id")
    p.add_argument("--evalue", type=float, default=1e4)
    p.add_argument("--nproc", type=int, default=1)
    p.add_argument("--overwrite-c-call", action="store_true",
                   help="Replace existing c_call values; default only fills missing.")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)

    df = read_airr_table(args.input)
    for col in (args.id_col, args.seq_col):
        if col not in df.columns:
            raise SystemExit(f"input missing required column '{col}'")

    iso = assign_isotype_blastn(
        df, blastdb=args.blastdb, seq_col=args.seq_col, id_col=args.id_col,
        evalue=args.evalue, nproc=args.nproc,
    ).set_index("sequence_id")

    new_c = df[args.id_col].map(iso["c_call"])
    new_id = df[args.id_col].map(iso["c_identity"])

    n_hits = int(new_c.notna().sum())
    if "c_call" in df.columns:
        if args.overwrite_c_call:
            # Overwrite only where blast actually produced a call. Assigning
            # `new_c` wholesale replaces every existing annotation with NaN when
            # blast returns no hits (e.g. blastn missing from PATH, or a
            # mismatched DB), i.e. it silently deletes the isotypes it was asked
            # to refine.
            df["c_call"] = new_c.where(new_c.notna(), df["c_call"]).values
        else:
            df["c_call"] = df["c_call"].where(df["c_call"].notna(), new_c)
    else:
        df["c_call"] = new_c.values
    df["c_call_identity"] = new_id.values

    if n_hits == 0:
        log.warning("blastn returned no isotype hits for any of %d sequences; "
                    "existing c_call values were left untouched. Check that "
                    "blastn is on PATH and that --blastdb points at a "
                    "constant-region nucleotide DB.", len(df))
    n = int(df["c_call"].notna().sum())
    log.info("isotype assigned: %d/%d (%.1f%%) [%d from blast]",
             n, len(df), 100 * n / max(len(df), 1), n_hits)

    out = args.output or args.input
    # Delimiter follows the extension: writing TSV over a .csv input (the
    # default output path is the input) leaves an unparseable file behind.
    write_airr_table(df, out)
    log.info("wrote %s", out)


if __name__ == "__main__":
    main()
