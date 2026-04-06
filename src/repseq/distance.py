#!/usr/bin/env python3
"""Distance-to-nearest calculations and threshold estimation.

Port of DistanceEngine and ThresholdEstimator from bcr_native_ops.py.
Approximates shazam::distToNearest() and shazam::findThreshold().
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

import numpy as np
import pandas as pd

from repseq.utils import norm_hamming, pairwise_nearest


@dataclass
class DensityThreshold:
    threshold: float
    x: np.ndarray
    xdens: np.ndarray
    ydens: np.ndarray


def dist_to_nearest_within(
    df: pd.DataFrame,
    col_seq: str = "cdr3",
    col_group: str = "vjl_group",
) -> pd.DataFrame:
    """Calculate within-subject distance to nearest neighbor per VJL group.

    Adds 'dist_nearest' column.
    """
    if col_group not in df.columns:
        raise ValueError(f"Missing group column: {col_group}")
    out = df.copy()
    out["dist_nearest"] = np.nan
    for _, idx in out.groupby(col_group, sort=False).groups.items():
        seqs = out.loc[idx, col_seq].astype(str).tolist()
        out.loc[idx, "dist_nearest"] = pairwise_nearest(seqs)
    return out


def dist_to_nearest_between(
    df: pd.DataFrame,
    col_seq: str = "cdr3",
    col_group: str = "vjl_group",
    col_subj: str = "subject_id",
) -> pd.DataFrame:
    """Calculate between-subject distance to nearest neighbor per VJL group.

    Adds 'cross_dist_nearest' column.
    """
    if col_group not in df.columns:
        raise ValueError(f"Missing group column: {col_group}")
    if col_subj not in df.columns:
        raise ValueError(f"Missing subject column: {col_subj}")

    out = df.copy()
    out["cross_dist_nearest"] = np.nan

    for _, grp_df in out.groupby(col_group, sort=False):
        grp_idx = grp_df.index.tolist()
        seqs = grp_df[col_seq].astype(str).tolist()
        subj = grp_df[col_subj].astype(str).tolist()
        n_grp = len(seqs)
        if n_grp < 2:
            continue

        # Build character array for vectorized hamming
        seq_len = len(seqs[0])
        arr = np.array([list(s[:seq_len]) for s in seqs], dtype="<U1")
        subj_arr = np.array(subj)

        # Bulk compute cross-subject nearest distances
        cross_vals = np.full(n_grp, np.nan, dtype=np.float64)
        for i in range(n_grp):
            diff_subj = subj_arr != subj_arr[i]
            if not diff_subj.any():
                continue
            diffs = (arr[diff_subj] != arr[i]).sum(axis=1) / seq_len
            cross_vals[i] = float(diffs.min())
        out.loc[grp_idx, "cross_dist_nearest"] = cross_vals

    return out


def estimate_threshold(distances: Sequence[float]) -> DensityThreshold:
    """Estimate clone distance threshold from DTN distribution.

    Uses density-based approach: find first peak then next local minimum.
    """
    arr = np.asarray(distances, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return DensityThreshold(np.nan, np.array([]), np.array([]), np.array([]))

    bins = np.linspace(0.0, max(float(arr.max()) + 1e-6, 0.02), 128)
    hist, edges = np.histogram(arr, bins=bins, density=True)
    x = (edges[:-1] + edges[1:]) / 2.0

    # Smooth with moving average
    k = 5
    kernel = np.ones(k) / k
    y = np.convolve(hist, kernel, mode="same")

    # First major peak then next local minimum
    peak = int(np.argmax(y))
    mins = np.where((y[1:-1] <= y[:-2]) & (y[1:-1] <= y[2:]))[0] + 1
    mins = mins[mins > peak]
    thr = float(x[mins[0]]) if mins.size else float(np.quantile(arr, 0.95))

    return DensityThreshold(threshold=thr, x=arr, xdens=x, ydens=y)
