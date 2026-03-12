#!/usr/bin/env python3
"""Collapse duplicate sequences within clones.

Port of old/bcr_collapse_duplicates.R run_collapse_duplicates() logic.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pandas as pd

from repseq.utils import ACGT


def _make_unique(vec: Sequence[str]) -> list[str]:
    """Make entries unique by appending _1, _2, ... to duplicates."""
    counts: dict[str, int] = {}
    out: list[str] = []
    for v in vec:
        v = str(v)
        if v in counts:
            counts[v] += 1
            out.append(f"{v}_{counts[v]}")
        else:
            counts[v] = 0
            out.append(v)
    return out


def _seq_quality_score(seq: str) -> int:
    """Count non-informative characters (N, -, ., ?) in a sequence.
    Lower score = better quality.
    """
    return sum(1 for ch in str(seq).upper() if ch not in ACGT)


def collapse_duplicates(
    df: pd.DataFrame,
    col_clone: str,
    col_seq: str,
    col_id: str,
    col_num_fields: Optional[Sequence[str]] = None,
    col_text_fields: Optional[Sequence[str]] = None,
    col_seq_fields: Optional[Sequence[str]] = None,
    col_preserve: Optional[str] = None,
    val_preserve_vec: Optional[Sequence[str]] = None,
    col_distinct_vec: Optional[Sequence[str]] = None,
) -> pd.DataFrame:
    """Collapse duplicate sequences within clones.

    Args:
        df: Input dataframe.
        col_clone: Column containing clone IDs.
        col_seq: Column containing sequences to collapse on.
        col_id: Column containing sequence IDs.
        col_num_fields: Columns to sum during collapse.
        col_text_fields: Columns to join unique values with comma.
        col_seq_fields: Sequence columns — pick the best quality representative.
        col_preserve: Column used to identify rows to preserve uncollapsed.
        val_preserve_vec: Values in col_preserve that trigger preservation.
        col_distinct_vec: Columns that keep duplicates separate when values differ.

    Returns:
        Collapsed dataframe with 'collapse_count' column added.
    """
    work = df.copy()

    # Separate preserved rows
    preserve_df = pd.DataFrame(columns=work.columns)
    collapse_df = work
    if col_preserve and val_preserve_vec:
        keep = work[col_preserve].astype(str).isin([str(v) for v in val_preserve_vec])
        preserve_df = work[keep].copy()
        collapse_df = work[~keep].copy()

    # Build groupby keys
    key_cols = [col_clone, col_seq]
    if col_distinct_vec:
        key_cols.extend([c for c in col_distinct_vec if c in collapse_df.columns])

    if collapse_df.empty:
        out = preserve_df.copy()
        out["collapse_count"] = 1
        return out

    # Build aggregation dict
    num_set = set(col_num_fields) if col_num_fields else set()
    text_set = set(col_text_fields) if col_text_fields else set()
    seq_set = set(col_seq_fields) if col_seq_fields else set()

    def _agg_group(group: pd.DataFrame) -> dict:
        """Aggregate a single group of duplicate rows."""
        result = {}
        result["collapse_count"] = len(group)

        for c in group.columns:
            if c in key_cols:
                result[c] = group[c].iloc[0]
                continue

            if c in num_set:
                result[c] = group[c].sum()
            elif c in text_set:
                vals = group[c].dropna().astype(str)
                vals = vals[vals != ""]
                result[c] = ",".join(pd.unique(vals)) if len(vals) > 0 else ""
            elif c in seq_set:
                # Pick the sequence with fewest non-informative characters
                scores = group[c].apply(_seq_quality_score)
                best_idx = scores.idxmin()
                result[c] = group[c].loc[best_idx]
            else:
                result[c] = group[c].iloc[0]

        return result

    # Group and aggregate
    rows = []
    for _, group in collapse_df.groupby(key_cols, sort=False):
        rows.append(_agg_group(group))

    out = pd.DataFrame(rows)

    # Recombine with preserved rows
    if not preserve_df.empty:
        preserve_df = preserve_df.copy()
        preserve_df["collapse_count"] = 1
        # Align columns
        all_cols = list(out.columns)
        for c in all_cols:
            if c not in preserve_df.columns:
                preserve_df[c] = np.nan
        for c in preserve_df.columns:
            if c not in out.columns:
                out[c] = np.nan
        out = pd.concat([preserve_df[out.columns], out], ignore_index=True)

    return out


def verify_collapse(
    original: pd.DataFrame,
    collapsed: pd.DataFrame,
    col_clone: str,
    col_seq: str,
    col_distinct_vec: Optional[Sequence[str]] = None,
    col_preserve: Optional[str] = None,
    val_preserve_vec: Optional[Sequence[str]] = None,
) -> bool:
    """Verify that collapse was performed correctly.

    Checks that within each clone, after removing preserved rows,
    the number of rows equals the number of unique (sequence, distinct-cols)
    combinations.
    """
    key_cols = [col_clone, col_seq]
    if col_distinct_vec:
        key_cols.extend([c for c in col_distinct_vec if c in original.columns])

    # Filter out preserved rows from both
    if col_preserve and val_preserve_vec:
        orig_work = original[~original[col_preserve].astype(str).isin(
            [str(v) for v in val_preserve_vec]
        )]
        coll_work = collapsed[~collapsed[col_preserve].astype(str).isin(
            [str(v) for v in val_preserve_vec]
        )]
    else:
        orig_work = original
        coll_work = collapsed

    # Expected: number of unique key combinations in original
    expected = orig_work.groupby(key_cols, sort=False).ngroups
    actual = len(coll_work)

    if expected != actual:
        print(f"Verification FAILED: expected {expected} groups, got {actual} rows")
        return False

    # Check collapse_count sums
    if "collapse_count" in coll_work.columns:
        total_collapsed = coll_work["collapse_count"].sum()
        if total_collapsed != len(orig_work):
            print(f"Verification FAILED: collapse_count sum {total_collapsed} != original {len(orig_work)}")
            return False

    return True
