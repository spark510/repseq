#!/usr/bin/env python3
"""Simple V-call genotyping surrogate.

Frequency-based approach: fills missing V calls with the most common
allele per gene. Sufficient for downstream VJL grouping.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def genotype_v_call(df: pd.DataFrame, col_v: str = "v_call") -> pd.DataFrame:
    """Add 'v_call_genotyped' column with missing V calls filled by consensus.

    For each V gene (e.g. IGHV1-2), finds the most common allele
    and fills NA/empty entries with it.
    """
    out = df.copy()
    if col_v not in out.columns:
        out["v_call_genotyped"] = np.nan
        return out

    # Extract gene name (without allele): e.g. "IGHV1-2*01" -> "IGHV1-2"
    v_calls = out[col_v].astype(str)
    genes = v_calls.str.replace(r"\*.*$", "", regex=True)

    # Find most common allele per gene
    gene_consensus: dict[str, str] = {}
    for gene, group in out.groupby(genes, sort=False):
        if str(gene) in ("nan", "", "None"):
            continue
        counts = group[col_v].dropna().astype(str).value_counts()
        if not counts.empty:
            gene_consensus[str(gene)] = counts.index[0]

    # Global fallback
    global_counts = out[col_v].dropna().astype(str).value_counts()
    global_consensus = global_counts.index[0] if not global_counts.empty else np.nan

    # Fill genotyped column
    if len(out) == 0:
        out["v_call_genotyped"] = pd.Series(dtype=object)
        return out

    def _genotype(row):
        v = row[col_v]
        if pd.isna(v) or str(v).strip() in ("", "None", "nan"):
            gene = str(genes.loc[row.name])
            return gene_consensus.get(gene, global_consensus)
        return v

    out["v_call_genotyped"] = out.apply(_genotype, axis=1)
    return out
