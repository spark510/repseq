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
        work[col] = work[col].astype(str)

    # Build an explicit mapping from each column's ORIGINAL value to the display
    # (output column) name. We keep original<->display 1:1 so counts can never be
    # mis-attributed (the previous index-re-sort approach broke when NA padding or
    # underscores in values shifted positions).
    #   - TRUE/FALSE values are prefixed with the column name to disambiguate.
    #   - Any display name colliding across columns is prefixed with its column.
    orig_to_disp: dict[str, dict[str, str]] = {}
    for col in col_vec:
        mapping: dict[str, str] = {}
        for v in sorted(work[col].unique()):
            disp = f"{col}_{v}" if v.upper() in ("TRUE", "FALSE") else v
            mapping[v] = disp
        orig_to_disp[col] = mapping

    # Cross-column de-duplication of display names.
    disp_owners: dict[str, list[str]] = {}
    for col in col_vec:
        for disp in orig_to_disp[col].values():
            disp_owners.setdefault(disp, []).append(col)
    for col in col_vec:
        for orig, disp in list(orig_to_disp[col].items()):
            if len(disp_owners.get(disp, [])) > 1 and not disp.startswith(f"{col}_"):
                orig_to_disp[col][orig] = f"{col}_{disp}"

    # Count per clone x original value using crosstab, then rename to display.
    clone_size = work.groupby(col_clone).size()
    per_col_tables = []
    for col in col_vec:
        ct = pd.crosstab(work[col_clone], work[col])
        ct = ct.rename(columns=orig_to_disp[col])
        # Integrity: each column's category counts must sum to clone_size.
        row_sums = ct.sum(axis=1)
        if not row_sums.reindex(clone_size.index).fillna(0).astype(int).equals(
            clone_size.astype(int)
        ):
            raise ValueError(
                f"clone_info integrity check failed for column '{col}': "
                f"category counts do not sum to clone_size."
            )
        per_col_tables.append(ct)

    result = pd.concat(per_col_tables, axis=1)
    result.insert(0, "clone_size", clone_size.reindex(result.index).astype(int))
    result = result.reset_index()

    # Order by clone size
    if order_by_size == "increasing":
        result = result.sort_values("clone_size", ascending=True).reset_index(drop=True)
    elif order_by_size == "decreasing":
        result = result.sort_values("clone_size", ascending=False).reset_index(drop=True)

    return result
