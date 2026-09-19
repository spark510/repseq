#!/usr/bin/env python3
"""Miscellaneous utility functions.

Port of old/misc_ops.R and old/misc_conf_mtx.R:
  - get_full_range_table
  - scale_values
  - df_select
  - load_all_files
  - get_conf_mtx
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional, Sequence

import numpy as np
import pandas as pd

from repseq.utils import read_airr_table


def get_full_range_table(
    tab: dict | pd.Series,
    range_lower: Optional[int] = None,
    range_upper: Optional[int] = None,
    range_by: int = 1,
    na_for_zero: bool = True,
) -> pd.Series:
    """Compute a full-range table, filling in missing values.

    Args:
        tab: Named counts (dict or Series with integer keys).
        range_lower: Lower bound (default: min of tab keys).
        range_upper: Upper bound (default: max of tab keys).
        range_by: Interval between values.
        na_for_zero: If True, set missing entries to NaN; else 0.

    Returns:
        Series covering the full range.
    """
    if isinstance(tab, dict):
        tab = pd.Series(tab)
    # Copy before touching the index: assigning to `tab.index` rewrites the
    # CALLER's Series in place, so passing a string-keyed Series silently left it
    # integer-keyed afterwards.
    tab = tab.copy()
    tab.index = tab.index.astype(int)

    data_lower = int(tab.index.min())
    data_upper = int(tab.index.max())
    if range_lower is None:
        range_lower = data_lower
    if range_upper is None:
        range_upper = data_upper

    # Match R stopifnot: a user-provided range must cover the data, otherwise
    # values would be silently dropped.
    if range_lower > data_lower:
        raise ValueError(
            f"range_lower ({range_lower}) excludes data minimum ({data_lower})."
        )
    if range_upper < data_upper:
        raise ValueError(
            f"range_upper ({range_upper}) excludes data maximum ({data_upper})."
        )

    full_range = range(range_lower, range_upper + 1, range_by)
    fill = np.nan if na_for_zero else 0
    result = pd.Series(fill, index=list(full_range), dtype=float)

    unmatched = [k for k in tab.index if k not in result.index]
    if unmatched:
        raise ValueError(f"tab keys not covered by range/range_by: {unmatched}")
    for k, v in tab.items():
        result[k] = v

    return result


def scale_values(
    vec: np.ndarray | Sequence,
    max_scale: float,
    min_scale: float,
    max_orig: Optional[float] = None,
    min_orig: Optional[float] = None,
    keep_na: bool = False,
) -> np.ndarray:
    """Scale numeric values to a specified range.

    Args:
        vec: Original values.
        max_scale: Maximum of new scale.
        min_scale: Minimum of new scale.
        max_orig: Original maximum (auto-derived if None).
        min_orig: Original minimum (auto-derived if None).
        keep_na: Keep NaN values. If False, NaN → min_scale.

    Returns:
        Scaled array, clipped to ``[min_scale, max_scale]``.

    Values outside an explicitly supplied ``[min_orig, max_orig]`` are clipped
    rather than extrapolated: the point of passing an explicit original range is
    to hold the output scale fixed (e.g. a shared colour bar across plots), and
    without clipping an out-of-range input mapped past ``max_scale``.
    """
    arr = np.asarray(vec, dtype=float)
    if max_orig is None:
        max_orig = np.nanmax(arr)
    if min_orig is None:
        min_orig = np.nanmin(arr)

    range_orig = max_orig - min_orig
    range_scale = max_scale - min_scale

    with np.errstate(invalid="ignore", divide="ignore"):
        # np.where evaluates both branches, so the constant-input case (range 0)
        # still computes a 0/0 division that would emit a RuntimeWarning.
        scaled = (arr - min_orig) / range_orig * range_scale + min_scale
    result = np.where(
        np.isnan(arr),
        np.nan if keep_na else min_scale,
        np.where(range_orig > 0, scaled, min_scale),
    )
    lo, hi = min(min_scale, max_scale), max(min_scale, max_scale)
    result = np.clip(result, lo, hi)

    assert len(result) == len(arr)
    return result


def df_select(
    df: pd.DataFrame,
    col_vec: Sequence[str],
    val_lst: Sequence[Sequence],
    rev_vec: Sequence[bool],
) -> pd.Series:
    """Select rows matching specific values in specific columns.

    Args:
        df: Input DataFrame.
        col_vec: Column names.
        val_lst: Values to match for each column.
        rev_vec: If True, negate the match for that column.

    Returns:
        Boolean Series matching nrow(df).
    """
    if not (len(col_vec) == len(val_lst) == len(rev_vec)):
        raise ValueError("col_vec, val_lst, rev_vec must have equal length")

    missing = [c for c in col_vec if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    mask = pd.Series(True, index=df.index)
    for col, vals, rev in zip(col_vec, val_lst, rev_vec):
        cur = df[col].isin(vals)
        if rev:
            cur = ~cur
        mask = mask & cur

    return mask


def load_all_files(
    paths: Sequence[str | Path],
    file_type: str = "auto",
) -> pd.DataFrame:
    """Read and combine a list of files.

    Args:
        paths: File paths.
        file_type: 'auto' (delimiter from the extension), 'tsv', or 'csv'.
            'auto' is the default because the pipeline emits both -- per-stage
            tables as TSV and the combined mutation table as CSV -- and reading
            the latter with a hardcoded tab returned a single-column frame.

    Returns:
        Combined DataFrame.
    """
    if file_type not in ("auto", "tsv", "csv"):
        raise ValueError(f"file_type must be 'auto', 'tsv' or 'csv', got {file_type!r}")

    dfs = []
    for p in paths:
        p = Path(p)
        if not p.exists():
            print(f"Not found: {p}")
            continue

        if file_type == "auto":
            dfs.append(read_airr_table(p))
        elif file_type == "tsv":
            dfs.append(pd.read_csv(p, sep="\t"))
        else:
            dfs.append(pd.read_csv(p))

    if dfs:
        return pd.concat(dfs, ignore_index=True)
    return pd.DataFrame()


def get_conf_mtx(
    df_1: pd.DataFrame,
    df_2: pd.DataFrame,
    col_cell_id_1: str,
    col_cell_id_2: str,
    col_anno_1: str,
    col_anno_2: str,
) -> pd.DataFrame:
    """Compute confusion matrix for cell identity annotations.

    Cells present in one DataFrame but missing in the other are
    counted under 'absent'.

    Args:
        df_1, df_2: Input DataFrames.
        col_cell_id_1, col_cell_id_2: Cell ID columns.
        col_anno_1, col_anno_2: Annotation columns.

    Returns:
        Confusion matrix as DataFrame.
    """
    for df, cid, ca, name in [
        (df_1, col_cell_id_1, col_anno_1, "df_1"),
        (df_2, col_cell_id_2, col_anno_2, "df_2"),
    ]:
        if cid not in df.columns or ca not in df.columns:
            raise ValueError(f"Missing column in {name}")
        if df[cid].duplicated().any():
            raise ValueError(f"Duplicate cell IDs in {name}")

    # Prepare annotations: replace NA/empty/NaN with "na"
    a1 = df_1[col_anno_1].copy()
    a1 = a1.fillna("na").replace("", "na")
    a2 = df_2[col_anno_2].copy()
    a2 = a2.fillna("na").replace("", "na")

    for a, name in [(a1, "df_1"), (a2, "df_2")]:
        if a.isin(["absent"]).any():
            raise ValueError(f"'absent' found in annotations of {name}")

    # Merge on cell IDs
    left = pd.DataFrame({"cell_id": df_1[col_cell_id_1].values, "anno_1": a1.values})
    right = pd.DataFrame({"cell_id": df_2[col_cell_id_2].values, "anno_2": a2.values})

    merged = left.merge(right, on="cell_id", how="outer")
    merged["anno_1"] = merged["anno_1"].fillna("absent")
    merged["anno_2"] = merged["anno_2"].fillna("absent")

    # Build confusion matrix
    mtx = pd.crosstab(merged["anno_1"], merged["anno_2"], margins=False)

    return mtx
