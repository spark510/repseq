#!/usr/bin/env python3
"""Summarize clonal compositions.

Port of old/bcr_clone_info.R summarize_clone() function.
"""

from __future__ import annotations

from typing import Sequence

import pandas as pd


def summarize_clone(
    df: pd.DataFrame,
    col_clone: str,
    col_vec: Sequence[str],
    order_by_size: str = "none",
) -> pd.DataFrame:
    """Summarize clonal compositions.

    For each clone, counts the number of sequences with each unique value
    in each column of col_vec.

    Args:
        df: Input dataframe.
        col_clone: Column name containing clone IDs.
        col_vec: Column names to summarize per clone.
        order_by_size: 'none', 'increasing', or 'decreasing'.

    Returns:
        DataFrame with col_clone, clone_size, and one column per unique value
        in each col_vec column.
    """
    # Validate
    missing = [c for c in [col_clone, *col_vec] if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    work = df.copy()

    # Pad NA/empty values with "{col}_na"
    for col in col_vec:
        mask = work[col].isna() | (work[col].astype(str).str.strip() == "")
        if mask.any():
            work.loc[mask, col] = f"{col}_na"

    # Collect unique values per column
    val_uniq: dict[str, list[str]] = {}
    for col in col_vec:
        val_uniq[col] = sorted(work[col].astype(str).unique())
        # Prefix TRUE/FALSE with column name to avoid ambiguity
        val_uniq[col] = [
            f"{col}_{v}" if v.upper() in ("TRUE", "FALSE") else v
            for v in val_uniq[col]
        ]

    # De-duplicate values across columns using col prefix
    all_vals = []
    for col in col_vec:
        all_vals.extend(val_uniq[col])

    if len(set(all_vals)) != len(all_vals):
        # Find duplicates and prefix with column name
        seen: dict[str, list[str]] = {}
        for col in col_vec:
            for v in val_uniq[col]:
                seen.setdefault(v, []).append(col)

        for col in col_vec:
            val_uniq[col] = [
                f"{col}_{v}" if len(seen.get(v, [])) > 1 else v
                for v in val_uniq[col]
            ]

    # Build clone_info
    clones = work[col_clone].unique()
    rows = []

    for cl in clones:
        clone_df = work[work[col_clone] == cl]
        row = {col_clone: cl, "clone_size": len(clone_df)}

        for col in col_vec:
            original_vals = sorted(clone_df[col].astype(str).unique())
            for i, mapped_name in enumerate(val_uniq[col]):
                # Get the original value (before any renaming)
                orig_val = sorted(work[col].astype(str).unique())[i] if i < len(sorted(work[col].astype(str).unique())) else mapped_name
                # Handle prefixed TRUE/FALSE
                if mapped_name.startswith(f"{col}_") and mapped_name[len(col)+1:].upper() in ("TRUE", "FALSE"):
                    check_val = mapped_name[len(col)+1:]
                elif "_" in mapped_name and mapped_name.split("_", 1)[0] in col_vec:
                    check_val = mapped_name.split("_", 1)[1]
                else:
                    check_val = mapped_name
                row[mapped_name] = int((clone_df[col].astype(str) == check_val).sum())

        rows.append(row)

    result = pd.DataFrame(rows)

    # Order by clone size
    if order_by_size == "increasing":
        result = result.sort_values("clone_size", ascending=True).reset_index(drop=True)
    elif order_by_size == "decreasing":
        result = result.sort_values("clone_size", ascending=False).reset_index(drop=True)

    return result
