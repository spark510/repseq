#!/usr/bin/env python3
"""Distance-to-nearest calculations and threshold estimation.

Port of DistanceEngine and ThresholdEstimator from bcr_native_ops.py.
Approximates shazam::distToNearest() and shazam::findThreshold().
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Optional, Sequence

import numpy as np
import pandas as pd

from repseq.utils import norm_hamming, pairwise_nearest
from repseq.partition import partition_by_vjl

log = logging.getLogger("repseq")


@dataclass
class DensityThreshold:
    threshold: float
    x: np.ndarray
    xdens: np.ndarray
    ydens: np.ndarray
    used_histogram_fallback: bool = False
    fallback_reason: Optional[str] = None


def assign_vjthenlen_groups(
    df: pd.DataFrame,
    col_v: str = "v_call",
    col_j: str = "j_call",
    col_seq: str = "junction",
    col_junc_len: Optional[str] = None,
    col_group: str = "vjl_group",
) -> pd.DataFrame:
    """Assign distToNearest groups using shazam's VJthenLen=TRUE scheme.

    shazam::distToNearest groups by V and J genes FIRST (ignoring length, with
    transitive grouping of ambiguous calls), THEN subdivides by junction length.
    This differs from the V+J+length grouping used for clone definition: a
    sequence with an ambiguous J call (e.g. 'IGHJ4*02,IGHJ5*02') bridges those J
    genes at the V+J stage, so length-matched sequences of *both* J genes end up
    in one group even though no single record carries both at that length.

    Returns ``df`` with ``col_group`` added.
    """
    out = df.copy()
    # Stage 1: V+J transitive grouping, length-independent (constant length key).
    _const = "__vjlen_const__"
    out[_const] = "1"
    vj = partition_by_vjl(out, col_v=col_v, col_j=col_j, col_seq=col_seq,
                          col_junc_len=_const)["vjl_group"]
    # Stage 2: subdivide by actual junction length.
    if col_junc_len and col_junc_len in out.columns:
        length = pd.to_numeric(out[col_junc_len], errors="coerce").fillna(
            out[col_seq].astype(str).str.len()).astype(int)
    else:
        length = out[col_seq].astype(str).str.len()
    out[col_group] = vj.astype(str) + "_L" + length.astype(str)
    out = out.drop(columns=[_const])
    return out


def dist_to_nearest_within(
    df: pd.DataFrame,
    col_seq: str = "cdr3",
    col_group: str = "vjl_group",
    col_locus: str = "locus",
) -> pd.DataFrame:
    """Calculate within-subject distance to nearest neighbor per VJL group.

    Neighbours are searched only among sequences of the SAME LOCUS and the SAME
    LENGTH as the query. In hl/propagate mode ``vjl_group`` is a per-cell
    heavy+light signature, so a group contains IGH together with IGK/IGL: on
    real data every one of 651 groups mixed loci and 618 also mixed CDR3
    lengths. Comparing across them made 64% of IGH rows take their
    ``dist_nearest`` from a light chain and pushed the median from ~0.04 to
    ~0.74, which in turn corrupted the density-estimated threshold
    (0.33 instead of 0.18). A heavy chain has no clonal relationship to a light
    chain, and Hamming distance between different lengths is undefined.

    Adds 'dist_nearest' column (NaN where a sequence has no comparable
    neighbour).
    """
    if col_group not in df.columns:
        raise ValueError(f"Missing group column: {col_group}")
    out = df.copy()
    out["dist_nearest"] = np.nan

    lengths = out[col_seq].astype(str).str.len()
    if col_locus in out.columns:
        locus = out[col_locus].astype(str).str.upper()
    else:
        # No locus column: fall back to length-only blocking, which still
        # prevents the undefined cross-length comparison.
        locus = pd.Series("", index=out.index)

    for _, idx in out.groupby([col_group, locus, lengths], sort=False).groups.items():
        if len(idx) < 2:
            continue
        seqs = out.loc[idx, col_seq].astype(str).tolist()
        # exclude_identical=True: distance to nearest NON-identical sequence,
        # matching shazam::distToNearest (identical duplicates -> NaN).
        out.loc[idx, "dist_nearest"] = pairwise_nearest(seqs, exclude_identical=True)
    return out


def dist_to_nearest_between(
    df: pd.DataFrame,
    col_seq: str = "cdr3",
    col_group: str = "vjl_group",
    col_subj: str = "subject_id",
    col_locus: str = "locus",
) -> pd.DataFrame:
    """Calculate between-subject distance to nearest neighbor per VJL group.

    As in :func:`dist_to_nearest_within`, neighbours are restricted to the same
    LOCUS and the same LENGTH. This previously truncated every sequence in a
    group to the length of its FIRST member (``list(s[:seq_len])``), so both a
    heavy-vs-light comparison and a prefix-only match could be reported as a
    real distance.

    Adds 'dist_nearest' column (matching shazam/distToNearest, which writes the
    same column for within and cross modes so downstream findThreshold reads it).
    'cross_dist_nearest' is kept as an alias for backward compatibility.
    """
    if col_group not in df.columns:
        raise ValueError(f"Missing group column: {col_group}")
    if col_subj not in df.columns:
        raise ValueError(f"Missing subject column: {col_subj}")

    out = df.copy()
    out["dist_nearest"] = np.nan

    lengths = out[col_seq].astype(str).str.len()
    if col_locus in out.columns:
        locus_key = out[col_locus].astype(str).str.upper()
    else:
        locus_key = pd.Series("", index=out.index)

    for _, grp_df in out.groupby([col_group, locus_key, lengths], sort=False):
        grp_idx = grp_df.index.tolist()
        seqs = grp_df[col_seq].astype(str).tolist()
        subj = grp_df[col_subj].astype(str).tolist()
        n_grp = len(seqs)
        if n_grp < 2:
            continue

        # All equal length by construction of the grouping key above.
        seq_len = len(seqs[0])
        if seq_len == 0:
            continue
        arr = np.array([list(s) for s in seqs], dtype="<U1")
        subj_arr = np.array(subj)

        # Bulk compute cross-subject nearest distances
        cross_vals = np.full(n_grp, np.nan, dtype=np.float64)
        for i in range(n_grp):
            diff_subj = subj_arr != subj_arr[i]
            if not diff_subj.any():
                continue
            diffs = (arr[diff_subj] != arr[i]).sum(axis=1) / seq_len
            cross_vals[i] = float(diffs.min())
        out.loc[grp_idx, "dist_nearest"] = cross_vals

    # Backward-compatible alias.
    out["cross_dist_nearest"] = out["dist_nearest"]
    return out


# --- shazam smoothValley internals (kedd::h.ucv + KernSmooth::bkde port) -----
# Probabilists' Hermite polynomial He_8 (used for the 8th Gaussian derivative).
def _he8(z):
    z2 = z * z
    return z2**4 - 28 * z2**3 + 210 * z2**2 - 420 * z2 + 105


def _ucv_bandwidth(x_unique: np.ndarray, r: int = 4) -> float:
    """Unbiased cross-validation bandwidth (port of kedd::h.ucv, Gaussian, r=4).

    Reproduces shazam findThreshold(method="density"), which selects the
    bandwidth via kedd::h.ucv(unique(distances), 4).
    """
    from scipy.optimize import minimize_scalar
    n = x_unique.size
    sqrt2pi = np.sqrt(2 * np.pi)
    R_Kr1 = 105.0 / (32.0 * np.sqrt(np.pi))  # A3_kMr(gaussian, 4)
    diff = np.subtract.outer(x_unique, x_unique)

    def _kder8(z):                      # K^(8)(z) = He_8(z) * phi(z)
        return _he8(z) * np.exp(-z * z / 2) / sqrt2pi

    def _kconv8(z):                     # (K*K)^(8)(z) = K^(4) ⋆ K^(4)
        t = z / np.sqrt(2)
        return (1.0 / (2 * np.sqrt(np.pi))) * (2.0 ** -r) * _he8(t) * np.exp(-z * z / 4)

    p = 2 * r + 1
    def fucv(h):
        Z = diff / h
        D = _kder8(Z); np.fill_diagonal(D, 0.0)
        D1 = np.mean((1.0 / ((n - 1) * h ** p)) * D.sum(axis=0))
        D2 = _kconv8(Z); np.fill_diagonal(D2, 0.0)
        D4 = np.mean((1.0 / ((n - 1) * h ** p)) * D2.sum(axis=0))
        return (1.0 / (n * h ** p)) * R_Kr1 + D4 - 2 * D1

    hos = ((243 * (2 * r + 1) * R_Kr1) / 35.0) ** (1 / (2 * r + 5)) \
        * np.std(x_unique, ddof=1) * n ** (-1 / (2 * r + 5))
    res = minimize_scalar(fucv, bounds=(0.1 * hos, 2 * hos),
                          method="bounded", options={"xatol": 1e-7})
    return float(res.x)


def estimate_threshold(distances: Sequence[float]) -> DensityThreshold:
    """Estimate clone distance threshold from the DTN distribution.

    Faithful port of shazam::findThreshold(method="density") = smoothValley:
      1. bandwidth via unbiased cross-validation (kedd::h.ucv, Gaussian, r=4) on
         the UNIQUE distances;
      2. a Gaussian (binned) KDE of all distances at the canonically scaled
         bandwidth (KernSmooth::bkde, canonical=TRUE);
      3. the threshold is the first valley (local minimum) of that density.

    Returns threshold = NaN when there are fewer than 3 unique finite distances.
    """
    arr = np.asarray(distances, dtype=float)
    arr = arr[np.isfinite(arr)]
    uniq = np.unique(arr)
    if arr.size == 0 or uniq.size < 3:
        return DensityThreshold(np.nan, arr, np.array([]), np.array([]))

    fallback_reason = None
    try:
        h_ucv = _ucv_bandwidth(uniq, r=4)
        # KernSmooth canonical=TRUE: standard-scale bandwidth = h * delta0,
        # delta0 = R(K)^(1/5) = (1/(2*sqrt(pi)))^(1/5) for the Gaussian kernel.
        delta0 = (1.0 / (2 * np.sqrt(np.pi))) ** 0.2
        bw = h_ucv * delta0

        # bkde-style grid: data range extended by 3 bandwidths.
        # tau=4: match KernSmooth::bkde (shazam::findThreshold) grid extension,
        # which uses 4 bandwidths for the Gaussian kernel (not 3).
        lo = float(arr.min()) - 4 * bw
        hi = float(arr.max()) + 4 * bw
        x = np.linspace(lo, hi, 401)
        sqrt2pi = np.sqrt(2 * np.pi)
        # Gaussian KDE on the grid.
        z = (x[:, None] - arr[None, :]) / bw
        y = np.exp(-z * z / 2).sum(axis=1) / (arr.size * bw * sqrt2pi)
    except (ImportError, ValueError, FloatingPointError, ZeroDivisionError,
            np.linalg.LinAlgError) as e:
        # Expected numeric failure modes of the bandwidth/KDE computation
        # (e.g. a degenerate distance distribution). Anything else (an
        # actual bug in this code) must not be silently relabeled as "KDE
        # doesn't work here" -- it should surface as a crash, not a
        # threshold that quietly used a different algorithm.
        #
        # Fallback: histogram + moving-average smoothing if the KDE step
        # fails. Logged (not silent) and recorded on the returned
        # DensityThreshold, since the histogram estimate can differ
        # materially from the KDE one.
        fallback_reason = f"{type(e).__name__}: {e}"
        log.warning("KDE threshold estimation failed (%s); using histogram fallback",
                    fallback_reason)
        hist, edges = np.histogram(arr, bins=128, density=True)
        x = (edges[:-1] + edges[1:]) / 2.0
        y = np.convolve(hist, np.ones(5) / 5, mode="same")

    # smoothValley: first local minimum, i.e. first index where the sign of the
    # first difference goes from negative to positive (diff(sign(diff))==2).
    dsd = np.diff(np.sign(np.diff(y)))
    idx = np.where(dsd == 2)[0]
    if idx.size:
        thr = float(x[idx[0] + 1])
    else:
        # No valley: the distance distribution is unimodal, so there is no
        # within-clone / between-clone separation to cut at. The 95th-percentile
        # stand-in is NOT a threshold in the shazam sense and is typically far
        # larger than a real one (~0.37 vs ~0.15), which would massively
        # over-merge clones if fed to an *_auto method. Say so loudly — R's
        # findThreshold returns NULL here rather than substituting a quantile.
        thr = float(np.quantile(arr, 0.95))
        log.warning(
            "distance-to-nearest density has NO valley (unimodal) — cannot "
            "estimate a clonal threshold. Falling back to the 95th percentile "
            "(%.4f), which is NOT a clonal threshold; do not use it for "
            "clustering without inspecting the distribution.", thr)

    return DensityThreshold(threshold=thr, x=arr, xdens=x, ydens=y,
                            used_histogram_fallback=fallback_reason is not None,
                            fallback_reason=fallback_reason)
