#!/usr/bin/env python3
"""Repertoire diversity metrics and rarefaction.

Implements the clone-size diversity indices that dandelion exposes via
``tl.clone_diversity`` / ``tl.clone_rarefaction`` (external skbio shannon /
chao1 / gini), using only numpy/pandas so there is no R or skbio dependency.

All metrics are computed from the clone abundance vector ``a`` (number of
sequences/cells per clone) within each group.

Indices
-------
richness        : number of observed clones (Hill q=0)
shannon         : Shannon entropy  H = -Σ p ln p
shannon_exp     : effective number of clones  exp(H)  (Hill q=1)
simpson         : Σ p²
gini_simpson    : 1 - Σ p²
inv_simpson     : 1 / Σ p²  (Hill q=2)
pielou          : Shannon evenness  H / ln(S)
clonality       : 1 - pielou  (0 = even, 1 = monoclonal)
gini            : Gini coefficient of clone sizes (size inequality)
chao1           : Chao1 richness estimator
d50             : fraction of top clones accounting for 50% of cells
"""

from __future__ import annotations

import logging
from typing import Optional, Sequence

import numpy as np
import pandas as pd

log = logging.getLogger("repseq")

DEFAULT_METRICS = (
    "n_cells", "n_observations", "richness", "shannon", "shannon_exp", "simpson",
    "gini_simpson", "inv_simpson", "pielou", "clonality", "gini",
    "chao1", "d50",
)


# ---------------------------------------------------------------------------
# Scalar metrics over an abundance vector
# ---------------------------------------------------------------------------

def _as_abundance(counts: Sequence[float]) -> np.ndarray:
    a = np.asarray([c for c in counts if c > 0], dtype=float)
    return a


def shannon(counts: Sequence[float], base: Optional[float] = None) -> float:
    """Shannon entropy of a clone abundance vector (natural log by default)."""
    a = _as_abundance(counts)
    if a.size == 0:
        return float("nan")
    p = a / a.sum()
    h = -np.sum(p * np.log(p))
    if base is not None:
        h /= np.log(base)
    return float(h)


def simpson(counts: Sequence[float]) -> float:
    """Simpson index Σ p² (probability two cells share a clone)."""
    a = _as_abundance(counts)
    if a.size == 0:
        return float("nan")
    p = a / a.sum()
    return float(np.sum(p ** 2))


def gini_simpson(counts: Sequence[float]) -> float:
    """1 - Simpson."""
    s = simpson(counts)
    return float("nan") if np.isnan(s) else 1.0 - s


def inverse_simpson(counts: Sequence[float]) -> float:
    """1 / Simpson (Hill number of order 2)."""
    s = simpson(counts)
    return float("nan") if (np.isnan(s) or s == 0) else 1.0 / s


def pielou(counts: Sequence[float]) -> float:
    """Pielou evenness J = H / ln(S).

    A single clone (S == 1) makes the formula 0/0. It resolves to 0.0 -- one
    clone is maximally uneven -- which is what dandelion's
    calculate_shannon_entropy(normalize=True) returns, and it is what
    :func:`clonality` needs to report the documented 1.0 for a monoclonal
    repertoire. Returning NaN instead silently dropped exactly the maximally
    clonal samples out of every group comparison (2 of 35 real samples here).
    Empty input is still NaN: there is nothing to measure.
    """
    a = _as_abundance(counts)
    s = a.size
    if s == 0:
        return float("nan")
    if s == 1:
        return 0.0
    return shannon(a) / np.log(s)


def clonality(counts: Sequence[float]) -> float:
    """Clonality = 1 - Pielou evenness (0 even ... 1 monoclonal)."""
    j = pielou(counts)
    return float("nan") if np.isnan(j) else 1.0 - j


def gini_coefficient(counts: Sequence[float]) -> float:
    """Gini coefficient of clone sizes (0 = perfectly even, 1 = maximal skew)."""
    a = np.sort(_as_abundance(counts))
    n = a.size
    if n == 0 or a.sum() == 0:
        return float("nan")
    idx = np.arange(1, n + 1)
    return float((np.sum((2 * idx - n - 1) * a)) / (n * a.sum()))


def chao1(counts: Sequence[float]) -> float:
    """Chao1 richness estimator = S_obs + f1(f1-1) / (2(f2+1))."""
    a = _as_abundance(counts)
    s_obs = a.size
    if s_obs == 0:
        return float("nan")
    f1 = int(np.sum(a == 1))
    f2 = int(np.sum(a == 2))
    return float(s_obs + (f1 * (f1 - 1)) / (2.0 * (f2 + 1)))


def hill_number(counts: Sequence[float], q: float) -> float:
    """Hill number of order q (q=0 richness, q=1 expShannon, q=2 invSimpson)."""
    a = _as_abundance(counts)
    if a.size == 0:
        return float("nan")
    p = a / a.sum()
    if abs(q - 1.0) < 1e-9:
        return float(np.exp(-np.sum(p * np.log(p))))
    return float(np.sum(p ** q) ** (1.0 / (1.0 - q)))


def d50(counts: Sequence[float]) -> float:
    """Fraction of the largest clones that together hold >=50% of cells."""
    a = np.sort(_as_abundance(counts))[::-1]
    if a.size == 0:
        return float("nan")
    csum = np.cumsum(a)
    k = int(np.searchsorted(csum, 0.5 * a.sum()) + 1)
    return float(k / a.size)


def _metrics_for_abundance(a: np.ndarray) -> dict:
    return {
        # Total observations in the abundance vector -- i.e. rows/contigs of
        # the input table, NOT distinct cells. Named "n_cells" historically;
        # on a paired heavy+light table it is ~2x the cell count, so the
        # honest name is kept alongside for callers that care.
        "n_cells": int(a.sum()),
        "n_observations": int(a.sum()),
        "richness": int(a.size),
        "shannon": shannon(a),
        "shannon_exp": hill_number(a, 1.0),
        "simpson": simpson(a),
        "gini_simpson": gini_simpson(a),
        "inv_simpson": inverse_simpson(a),
        "pielou": pielou(a),
        "clonality": clonality(a),
        "gini": gini_coefficient(a),
        "chao1": chao1(a),
        "d50": d50(a),
    }


# ---------------------------------------------------------------------------
# DataFrame entry points
# ---------------------------------------------------------------------------

def _rarefied_metrics(
    a: np.ndarray,
    depth: int,
    n_boot: int,
    rng: np.random.Generator,
) -> dict:
    """Bootstrap diversity metrics at a fixed sampling depth.

    Draws ``depth`` observations without replacement from the group's
    abundance vector ``n_boot`` times, recomputes every metric on each draw,
    and returns ``{metric}_mean`` / ``_ci_lo`` / ``_ci_hi`` (2.5th/97.5th
    percentile). This is rarefaction: every group is compared at the same
    depth, so a difference reflects the repertoire rather than how deeply it
    was sequenced.
    """
    counts = np.asarray(a, dtype=np.int64)
    total = int(counts.sum())
    # Expand to one entry per observation, then subsample observations.
    pool = np.repeat(np.arange(counts.size), counts)

    per_metric: dict[str, list[float]] = {}
    for _ in range(n_boot):
        draw = rng.choice(pool, size=depth, replace=False)
        sub = np.bincount(draw, minlength=counts.size).astype(float)
        sub = sub[sub > 0]
        for k, v in _metrics_for_abundance(sub).items():
            per_metric.setdefault(k, []).append(float(v))

    out: dict = {}
    for k, vals in per_metric.items():
        arr = np.asarray(vals, dtype=float)
        if np.all(np.isnan(arr)):
            out[f"{k}_mean"] = np.nan
            out[f"{k}_ci_lo"] = np.nan
            out[f"{k}_ci_hi"] = np.nan
            continue
        out[f"{k}_mean"] = float(np.nanmean(arr))
        out[f"{k}_ci_lo"] = float(np.nanpercentile(arr, 2.5))
        out[f"{k}_ci_hi"] = float(np.nanpercentile(arr, 97.5))
    out["rarefied_depth"] = int(depth)
    out["n_boot"] = int(n_boot)
    out["n_observations_raw"] = total
    return out


def clone_diversity(
    df: pd.DataFrame,
    col_clone: str = "clone_id",
    groupby: Optional[str] = None,
    metrics: Sequence[str] = DEFAULT_METRICS,
    dropna: bool = True,
    min_size: "int | str | None" = None,
    n_boot: int = 200,
    seed: Optional[int] = None,
) -> pd.DataFrame:
    """Compute diversity indices per group from clone assignments.

    Parameters
    ----------
    df        : AIRR DataFrame with a clone column.
    col_clone : clone id column (default 'clone_id').
    groupby   : column to split on (e.g. 'sample_id', 'subject_id').
                None -> one row for the whole table.
    metrics   : subset of DEFAULT_METRICS to keep.
    dropna    : drop rows with missing clone id before counting.
    min_size  : sampling depth for depth-normalised (rarefied) metrics.
                ``None`` (default) -> raw metrics only, unchanged behaviour.
                An int -> rarefy every group to that many observations.
                ``"auto"`` -> use the smallest group's size.
                Groups smaller than the depth are excluded with a warning.
    n_boot    : bootstrap draws per group when ``min_size`` is set.
    seed      : seed for reproducible bootstrap draws.

    Returns
    -------
    DataFrame with one row per group and one column per metric. When
    ``min_size`` is set, the raw columns are kept and ``{metric}_mean``,
    ``{metric}_ci_lo``, ``{metric}_ci_hi`` are added alongside.

    Why depth normalisation
    -----------------------
    Every one of these indices is sample-size dependent, so comparing groups
    of different depth compares depth, not biology. Subsampling one real
    1086-sequence sample -- the SAME repertoire -- to 50 sequences moved gini
    from 0.340 to 0.076 and chao1 from 4060 to 453. Across a real 35-sample
    cohort spanning n=1..1086, richness correlated with depth at Spearman
    rho=+0.995 (i.e. it essentially *was* depth), shannon +0.968, chao1
    +0.883, gini +0.818, d50 -0.825; the three samples reported as the most
    even (gini=0.000) were simply the three smallest (n=19, 30, 31), where no
    clonal expansion is detectable at all. Rarefying to a common depth is the
    standard remedy (and what dandelion's estimate_diversity does).
    """
    if col_clone not in df.columns:
        raise ValueError(f"clone column '{col_clone}' not in data")
    unknown_metrics = [m for m in metrics if m not in DEFAULT_METRICS]
    if unknown_metrics:
        raise ValueError(
            f"unknown metric(s) {unknown_metrics}; valid metrics are "
            f"{list(DEFAULT_METRICS)}. A typo here silently drops the metric "
            f"from the output instead of raising, so it's checked up front.")
    if min_size is not None and n_boot < 1:
        raise ValueError(f"n_boot must be >= 1 when min_size is set; got {n_boot}")

    work = df.copy()
    if dropna:
        work = work[work[col_clone].notna()]

    abundances: list[tuple[object, np.ndarray]] = []
    if groupby is None:
        abundances.append(("all", work[col_clone].value_counts(dropna=dropna).values.astype(float)))
    else:
        if groupby not in work.columns:
            raise ValueError(f"groupby column '{groupby}' not in data")
        for g, sub in work.groupby(groupby, sort=True):
            abundances.append((g, sub[col_clone].value_counts(dropna=dropna).values.astype(float)))

    depth: Optional[int] = None
    if min_size is not None:
        sizes = [int(a.sum()) for _, a in abundances if a.size]
        if not sizes:
            raise ValueError("no non-empty groups to rarefy")
        if isinstance(min_size, str):
            if min_size != "auto":
                raise ValueError(f"min_size must be an int, 'auto', or None; got {min_size!r}")
            depth = min(sizes)
        else:
            depth = int(min_size)
        if depth < 1:
            raise ValueError(f"min_size must be >= 1; got {depth}")
        too_small = [str(g) for g, a in abundances if int(a.sum()) < depth]
        if too_small:
            log.warning(
                "clone_diversity: %d group(s) smaller than the rarefaction depth "
                "(%d) are excluded from the depth-normalised columns: %s",
                len(too_small), depth,
                ", ".join(too_small[:8]) + (" ..." if len(too_small) > 8 else ""),
            )

    rng = np.random.default_rng(seed)
    records = []
    for g, a in abundances:
        rec = {"group": g, **_metrics_for_abundance(a)}
        if depth is not None:
            if int(a.sum()) >= depth:
                rec.update(_rarefied_metrics(a, depth, n_boot, rng))
            else:
                rec["rarefied_depth"] = depth
                rec["n_boot"] = n_boot
                rec["n_observations_raw"] = int(a.sum())
        records.append(rec)

    out = pd.DataFrame.from_records(records)
    keep = ["group"] + [m for m in metrics if m in out.columns]
    if depth is not None:
        extra = [c for c in out.columns
                 if c.endswith(("_mean", "_ci_lo", "_ci_hi"))
                 or c in ("rarefied_depth", "n_boot", "n_observations_raw")]
        keep += [c for c in extra if c not in keep]
    return out[keep]


def _rarefaction_curve(a: np.ndarray, sizes: np.ndarray) -> np.ndarray:
    """Analytic (Hurlbert 1971) expected clone richness at subsample sizes.

    E[S_m] = S - Σ_i C(N - a_i, m) / C(N, m), computed in log space.
    Deterministic — no bootstrap/random sampling required.
    """
    from scipy.special import gammaln

    N = int(a.sum())
    out = np.zeros(sizes.shape, dtype=float)
    logCNn = gammaln(N + 1)  # log N!
    for k, m in enumerate(sizes):
        if m <= 0:
            out[k] = 0.0
            continue
        if m >= N:
            out[k] = a.size
            continue
        # log C(N, m)
        log_den = logCNn - gammaln(m + 1) - gammaln(N - m + 1)
        # Σ C(N - a_i, m) / C(N, m)  for clones with (N - a_i) >= m
        nm = N - a
        valid = nm >= m
        log_num = gammaln(nm[valid] + 1) - gammaln(m + 1) - gammaln(nm[valid] - m + 1)
        absent = np.sum(np.exp(log_num - log_den))
        out[k] = a.size - absent
    return out


def clone_rarefaction(
    df: pd.DataFrame,
    col_clone: str = "clone_id",
    groupby: Optional[str] = None,
    n_points: int = 20,
    dropna: bool = True,
) -> pd.DataFrame:
    """Rarefaction curve (expected clone richness vs sampling depth) per group.

    Uses the exact Hurlbert analytic expectation (deterministic).

    Returns
    -------
    long DataFrame with columns [group, depth, richness].
    """
    if col_clone not in df.columns:
        raise ValueError(f"clone column '{col_clone}' not in data")
    if groupby is not None and groupby not in df.columns:
        raise ValueError(f"groupby column '{groupby}' not in data")
    if n_points < 1:
        raise ValueError(f"n_points must be >= 1; got {n_points}")
    work = df.copy()
    if dropna:
        work = work[work[col_clone].notna()]

    def _one(sub, label):
        a = sub[col_clone].value_counts(dropna=dropna).values.astype(float)
        N = int(a.sum())
        if N == 0:
            return []
        sizes = np.unique(np.linspace(1, N, num=min(n_points, N)).astype(int))
        rich = _rarefaction_curve(a, sizes)
        return [{"group": label, "depth": int(s), "richness": float(r)}
                for s, r in zip(sizes, rich)]

    records = []
    if groupby is None:
        records += _one(work, "all")
    else:
        for g, sub in work.groupby(groupby, sort=True):
            records += _one(sub, g)
    return pd.DataFrame.from_records(records)
