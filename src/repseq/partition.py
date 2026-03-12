#!/usr/bin/env python3
"""Partition sequences into VJL groups.

Port of GenePartitioner from bcr_native_ops.py.
Approximates alakazam::groupGenes() behavior.
"""

from __future__ import annotations

from typing import Optional

import pandas as pd


def partition_by_vjl(
    df: pd.DataFrame,
    col_v: str = "v_call",
    col_j: str = "j_call",
    col_seq: str = "cdr3",
    col_cell: Optional[str] = None,
    col_locus: Optional[str] = None,
    heavy_light: bool = False,
) -> pd.DataFrame:
    """Assign VJL group labels based on V gene, J gene, and junction length.

    In non-heavy_light mode: groups by V|J|len(seq).
    In heavy_light mode: groups by per-cell signature of all chain rows.

    Returns dataframe with 'vjl_group' column added.
    """
    out = df.copy()

    for c in (col_v, col_j, col_seq):
        if c not in out.columns:
            raise ValueError(f"Missing column: {c}")

    seq_len = out[col_seq].astype(str).str.len()

    if not heavy_light:
        keys = (
            out[col_v].astype(str) + "|"
            + out[col_j].astype(str) + "|"
            + seq_len.astype(str)
        )
        code = pd.factorize(keys, sort=False)[0] + 1
        out["vjl_group"] = "G" + pd.Series(code, index=out.index).astype(str)
        return out

    # Heavy-light mode: need cell_id and locus
    if not col_cell or col_cell not in out.columns:
        raise ValueError(f"Missing cell column for heavyLight partition: {col_cell}")
    if not col_locus or col_locus not in out.columns:
        raise ValueError(f"Missing locus column for heavyLight partition: {col_locus}")

    sig_per_cell = {}
    for cell, sub in out.groupby(col_cell, sort=False):
        triples = []
        for _, r in sub.iterrows():
            triples.append((
                str(r.get(col_locus, "")),
                str(r.get(col_v, "")),
                str(r.get(col_j, "")),
                len(str(r.get(col_seq, ""))),
            ))
        triples.sort()
        sig_per_cell[cell] = repr(triples)

    sig_series = out[col_cell].map(sig_per_cell)
    code = pd.factorize(sig_series, sort=False)[0] + 1
    out["vjl_group"] = "G" + pd.Series(code, index=out.index).astype(str)
    return out
