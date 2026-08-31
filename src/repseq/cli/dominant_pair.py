#!/usr/bin/env python3
"""Dominant-pair cell QC: pick each cell's representative BCR/TCR by UMI dominance.

Replaces "exactly 1H + 1L or the cell is discarded" with "which chain is the
real receptor", so a cell is not thrown away over an ambient contig from an
expanded plasma-cell clone. See :mod:`repseq.dominant_pair`.

Usage:
    # diagnostics first -- look at the distributions before fixing thresholds
    python -m repseq.cli.dominant_pair -i filtered_contig.tsv -o out/ --diagnose-only

    # then the QC itself
    python -m repseq.cli.dominant_pair -i filtered_contig.tsv -o out/ \\
        --ambient-ratio 0.1 --doublet-ratio 0.5

    # side-by-side with strict 1H1L, with GEX cell types
    python -m repseq.cli.dominant_pair -i filtered_contig.tsv -o out/ \\
        --compare-strict --celltype celltypes.csv
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd

from repseq.dominant_pair import (
    DEFAULT_AMBIENT_ABS_UMI,
    DEFAULT_AMBIENT_RATIO,
    DEFAULT_DOUBLET_RATIO,
    DEFAULT_RECURRENCE_CELLS,
    compare_with_strict,
    dominant_pair_qc,
    retention_by_celltype,
    second_heavy_diagnostics,
)

log = logging.getLogger("repseq")


def _read_table(path: Path) -> pd.DataFrame:
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, na_values=[""])


def _write_table(df: pd.DataFrame, path: Path) -> None:
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    df.to_csv(path, sep=sep, index=False)
    log.info("wrote %s (%d rows)", path, len(df))


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Dominant-pair cell QC for single-cell BCR/TCR contigs.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-i", "--input", required=True, help="Contig table (TSV/CSV).")
    p.add_argument("-o", "--outdir", required=True, help="Output directory.")
    p.add_argument("--prefix", default="dominant_pair", help="Output filename prefix.")

    p.add_argument("--col-cell", default="cell_id")
    p.add_argument("--col-locus", default="locus")
    p.add_argument("--col-umi", default="umi_count")
    p.add_argument("--col-productive", default="productive")
    p.add_argument("--col-high-confidence", default="high_confidence")
    p.add_argument("--chain-type", default="IG", choices=["IG", "TR"])

    p.add_argument("--ambient-ratio", type=float, default=DEFAULT_AMBIENT_RATIO,
                   help="second/top UMI ratio at or below which the extra chain "
                        "is called ambient.")
    p.add_argument("--ambient-abs-umi", type=float, default=DEFAULT_AMBIENT_ABS_UMI,
                   help="Absolute UMI at or below which an extra chain is ambient.")
    p.add_argument("--doublet-ratio", type=float, default=DEFAULT_DOUBLET_RATIO,
                   help="Ratio above which an extra chain counts as strong; a "
                        "doublet needs a strong extra chain on BOTH H and L.")
    p.add_argument("--recurrence-min-cells", type=int, default=DEFAULT_RECURRENCE_CELLS,
                   help="An extra heavy chain that is the primary chain of at "
                        "least this many other cells is ambient.")
    p.add_argument("--drop-doublets", action="store_true",
                   help="Remove doublet candidates. Default is to flag only, so "
                        "the call can be combined with GEX evidence first.")
    p.add_argument("--no-require-light", dest="require_light", action="store_false",
                   help="Keep cells with a heavy chain but no light chain.")

    p.add_argument("--diagnose-only", action="store_true",
                   help="Write only the second-heavy diagnostics and exit. Run "
                        "this before choosing thresholds.")
    p.add_argument("--compare-strict", action="store_true",
                   help="Also run strict 1H1L and report both retentions.")
    p.add_argument("--celltype", default=None,
                   help="CSV with cell id + label columns, for the retention "
                        "table broken down by GEX cell type.")
    p.add_argument("--celltype-col", default=None,
                   help="Label column in --celltype (default: the second column).")
    p.add_argument("-v", "--verbose", action="store_true")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    logging.basicConfig(
        format="%(asctime)s %(levelname)-7s %(message)s",
        datefmt="%H:%M:%S",
        level=logging.DEBUG if args.verbose else logging.INFO,
    )

    in_path = Path(args.input)
    if not in_path.is_file():
        sys.exit(f"ERROR: input not found: {in_path}")
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = _read_table(in_path)
    log.info("read %s: %d contigs", in_path, len(df))

    qc_kwargs = dict(
        col_cell=args.col_cell,
        col_locus=args.col_locus,
        col_umi=args.col_umi,
        chain_type=args.chain_type,
        col_productive=args.col_productive,
        col_high_confidence=args.col_high_confidence,
        ambient_ratio=args.ambient_ratio,
        ambient_abs_umi=args.ambient_abs_umi,
        doublet_ratio=args.doublet_ratio,
        recurrence_min_cells=args.recurrence_min_cells,
        drop_doublets=args.drop_doublets,
        require_light=args.require_light,
    )

    strict_kept = None
    if args.compare_strict:
        pass_df, fail_df, stats, strict_kept = compare_with_strict(df, **qc_kwargs)
    else:
        pass_df, fail_df, stats = dominant_pair_qc(df, **qc_kwargs)

    if stats.empty:
        log.warning("no cells were evaluated; nothing written beyond the input echo")
        return

    # --- diagnostics: what do the extra heavy chains look like?
    diag = second_heavy_diagnostics(stats)
    log.info("cells with >1 productive heavy: %d / %d",
             diag["n_multi_heavy"], len(stats))
    if diag["n_multi_heavy"]:
        log.info("second-heavy UMI distribution:\n%s", diag["umi_distribution"])
        log.info("second/top heavy ratio distribution:\n%s", diag["ratio_distribution"])
        log.info("second heavy shared with an expanded clone:\n%s", diag["recurrence"])
        for name, frame in diag.items():
            if isinstance(frame, pd.DataFrame) and not frame.empty:
                frame.to_csv(outdir / f"{args.prefix}_diag_{name}.csv")

    if args.diagnose_only:
        stats.to_csv(outdir / f"{args.prefix}_cell_stats.csv")
        log.info("--diagnose-only: no filtering applied")
        return

    log.info("call breakdown:\n%s", stats["dp_call"].value_counts().to_string())

    _write_table(pass_df, outdir / f"{args.prefix}_pass{in_path.suffix}")
    _write_table(fail_df, outdir / f"{args.prefix}_fail{in_path.suffix}")
    stats.to_csv(outdir / f"{args.prefix}_cell_stats.csv")
    log.info("wrote %s", outdir / f"{args.prefix}_cell_stats.csv")

    # --- retention by cell type
    if args.celltype:
        ct_path = Path(args.celltype)
        if not ct_path.is_file():
            log.warning("--celltype %s not found; skipping retention table", ct_path)
            return
        ct_df = pd.read_csv(ct_path, dtype=str)
        label_col = args.celltype_col or ct_df.columns[1]
        celltype = ct_df.set_index(ct_df.columns[0])[label_col]
        table = retention_by_celltype(stats, celltype, strict_kept=strict_kept)
        table.to_csv(outdir / f"{args.prefix}_retention_by_celltype.csv")
        log.info("retention by cell type:\n%s", table.to_string())
        if "retention_gain" in table.columns:
            worst = table["retention_gain"].idxmax()
            log.info(
                "largest gain over strict 1H1L: %s (+%.1f%%) — the population "
                "strict filtering was discarding most",
                worst, 100 * table.loc[worst, "retention_gain"],
            )


if __name__ == "__main__":
    main()
