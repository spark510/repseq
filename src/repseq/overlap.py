#!/usr/bin/env python3
"""Overlap heatmap for clones/sequences across groups.

Port of old/bcr_overlap_plot.R plotDbOverlap() function.
"""

from __future__ import annotations

import warnings
from typing import Optional, Sequence

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.axes import Axes


# IUPAC nucleotide ambiguity expansion (for exact=False sequence matching).
_IUPAC = {
    "A": set("A"), "C": set("C"), "G": set("G"), "T": set("T"), "U": set("T"),
    "R": set("AG"), "Y": set("CT"), "S": set("GC"), "W": set("AT"),
    "K": set("GT"), "M": set("AC"), "B": set("CGT"), "D": set("AGT"),
    "H": set("ACT"), "V": set("ACG"), "N": set("ACGT"),
    ".": set("ACGT"), "-": set("ACGT"),
}


def _iupac_compatible(a: str, b: str) -> bool:
    """True if two sequences are IUPAC-compatible (ambiguity codes overlap).

    Sequences of different length are not compatible. Mirrors alakazam::seqEqual
    used by plotDbOverlap when exact=FALSE.
    """
    a = str(a).upper()
    b = str(b).upper()
    if len(a) != len(b):
        return False
    for ca, cb in zip(a, b):
        if not (_IUPAC.get(ca, {ca}) & _IUPAC.get(cb, {cb})):
            return False
    return True


def _shared_count(fi: set, fj: set, exact: bool, similarity: str) -> int:
    """Number of shared features between two groups.

    exact=True  -> set intersection (clone IDs, exact sequences).
    exact=False -> IUPAC-aware: size of a maximum one-to-one compatible
                   pairing between the two sets (:func:`_max_bipartite_matching`).

    A pairing, not a greedy "does x have *some* match" scan, is required for
    the result to be symmetric. The greedy version scanned whichever set was
    smaller (arbitrarily the first argument on a tie) and counted every
    element of it that matched *anything*, so two elements of the same set
    could both claim credit for matching the *same* single element on the
    other side. Concretely, A={R, W}, B={A, C} (R/W IUPAC-compatible with A,
    not C): scanning from A counted both R and W as "matched" (both only via
    B's 'A'), giving shared=2, while scanning from B counted only 1 (B's 'A'
    matches, 'C' matches nothing) -- the same pair of groups reporting 100%
    one direction and 50% the other, for every ``similarity`` value, not just
    ``'jaccard'``.
    """
    if exact:
        return len(fi & fj)
    return _max_bipartite_matching(fi, fj)


def _max_bipartite_matching(fi: set, fj: set) -> int:
    """Largest one-to-one IUPAC-compatible pairing between two feature sets.

    ``_shared_count`` answers "how many features of the smaller set have
    *some* match" -- fine as a hit count, but wrong as a Jaccard denominator
    input, since plain ``len(fi | fj)`` treats compatible-but-unequal
    elements (e.g. IUPAC ``N`` and ``A``) as two separate union members. Two
    singletons that are fully IUPAC-compatible should union to 1 feature, not
    2 -- that is exactly what a matching gives: ``|A| + |B| - matched``.

    Kuhn's algorithm (augmenting paths) over the compatibility bipartite
    graph; fine for the feature-set sizes this module already handles
    quadratically for ``exact=False``.
    """
    a, b = list(fi), list(fj)
    adj = [[j for j, y in enumerate(b) if x == y or _iupac_compatible(x, y)]
          for x in a]
    match_b = [-1] * len(b)

    def _augment(u: int, visited: list) -> bool:
        for v in adj[u]:
            if visited[v]:
                continue
            visited[v] = True
            if match_b[v] == -1 or _augment(match_b[v], visited):
                match_b[v] = u
                return True
        return False

    matched = 0
    for u in range(len(a)):
        if _augment(u, [False] * len(b)):
            matched += 1
    return matched


def compute_overlap(
    db: pd.DataFrame,
    group: str | Sequence[str] = "sample_id",
    features: str | Sequence[str] = "clone_id",
    similarity: str | Sequence[str] = "min",
    na_rm: bool = True,
    exact: bool = True,
) -> dict:
    """Compute feature overlap matrix between groups.

    Args:
        db: Input DataFrame.
        group: Column(s) for grouping. With more than one column, each
            group's identity is the tuple of its values (not a "_".join()'d
            string), so two different combinations can never collide onto
            the same group -- e.g. ("a_b", "c") and ("a", "b_c") stay
            distinct. ``group_names`` and the matrix index/columns are then
            tuples too; :func:`plot_overlap_heatmap` formats them for
            display.
        features: Feature column(s). One feature uses the whole matrix; TWO
            features apply the first to the upper triangle and the second to the
            lower triangle (matching plotDbOverlap's two-feature mode).
        similarity: 'min' or 'jaccard'. May be a pair to use a different metric
            per triangle when two features are given.
        na_rm: Drop missing feature values before comparison. Keep this ``True``:
            ``set()`` retains ``np.nan`` and NumPy's NaN is a *singleton*, so it
            intersects with itself -- two groups that share no real clone at all
            were reported as 50% overlapping purely because both had one
            unassigned row.
        exact: If False, sequences are matched with IUPAC ambiguity codes
            (alakazam seqEqual semantics) instead of exact set intersection.

    Returns:
        dict with keys: perc_matrix, count_matrix, total_per_group, group_names.

    Rows whose grouping value is missing are dropped (with a warning) rather than
    forming a group literally named ``"nan"``.
    """
    if isinstance(group, str):
        group = [group]
    if isinstance(features, str):
        features = [features]
    if isinstance(similarity, str):
        similarity = [similarity]
    if not group:
        raise ValueError("compute_overlap: group must not be empty")
    if not features or len(features) > 2:
        raise ValueError(
            f"compute_overlap: features must have 1 or 2 entries (one feature "
            f"uses the whole matrix, two split upper/lower triangle); got "
            f"{len(features)}: {list(features)}"
        )
    if not similarity or len(similarity) > 2:
        raise ValueError(
            f"compute_overlap: similarity must have 1 or 2 entries; got "
            f"{len(similarity)}: {list(similarity)}"
        )
    # Pad similarity to match number of features.
    sims = list(similarity) + [similarity[-1]] * (len(features) - len(similarity))
    _VALID_SIMILARITY = {"min", "jaccard"}
    unknown_sim = [s for s in sims if s not in _VALID_SIMILARITY]
    if unknown_sim:
        raise ValueError(
            f"compute_overlap: unknown similarity {unknown_sim!r}; "
            f"valid values are {sorted(_VALID_SIMILARITY)}"
        )

    missing_cols = [c for c in (*group, *features) if c not in db.columns]
    if missing_cols:
        raise ValueError(
            f"compute_overlap: missing column(s): {', '.join(missing_cols)}. "
            f"Available: {', '.join(map(str, db.columns))}"
        )

    db = db.copy()
    # A missing grouping value must not become a group named "nan" -- it is an
    # unlabelled row, not a repertoire.
    incomplete = db[list(group)].isna().any(axis=1)
    if incomplete.any():
        warnings.warn(
            f"compute_overlap: dropping {int(incomplete.sum())} row(s) with a "
            f"missing value in grouping column(s) {', '.join(group)}.",
            stacklevel=2,
        )
        db = db[~incomplete]

    if len(group) == 1:
        # The raw value, not str(value): stringifying here would merge e.g.
        # the int 1 and the string "1" into one group, which is exactly the
        # collision the multi-column tuple key (below) exists to avoid.
        db["_group_"] = db[group[0]]
    else:
        # A tuple of the raw values, NOT a "_".join()'d string: joining risks
        # two different combinations colliding on the same string (e.g.
        # ("a_b", "c") and ("a", "b_c") both become "a_b_c"), which would
        # silently merge two distinct groups into one. The tuple is used as
        # the actual group identity throughout; only plot_overlap_heatmap
        # formats it into a display string, where a rare label collision is
        # cosmetic rather than a wrong merged count.
        db["_group_"] = list(db[group].itertuples(index=False, name=None))

    group_names = sorted(db["_group_"].unique(), key=str)

    # Pre-compute the unique feature set per group, per feature column.
    def _group_sets(col):
        out = {}
        for g in group_names:
            vals = db.loc[db["_group_"] == g, col].unique()
            if na_rm:
                vals = vals[~pd.isna(vals)]
            out[g] = set(vals)
        return out

    feat_upper = features[0]
    feat_lower = features[1] if len(features) > 1 else features[0]
    sets_upper = _group_sets(feat_upper)
    sets_lower = _group_sets(feat_lower) if feat_lower != feat_upper else sets_upper
    sim_upper, sim_lower = sims[0], sims[1] if len(features) > 1 else sims[0]

    # Diagonal total uses the upper-triangle feature.
    totals = {g: len(v) for g, v in sets_upper.items()}

    perc_mtx = pd.DataFrame(0.0, index=group_names, columns=group_names)
    count_mtx = pd.DataFrame(0, index=group_names, columns=group_names)

    # .at (not .loc) for these scalar cell writes: when group_names holds
    # tuples (multi-column grouping), df.loc[a_tuple, a_tuple] is ambiguous
    # -- pandas reads the two tuples as list-like row/column selectors
    # rather than as single labels -- while .at always treats each argument
    # as one atomic label.
    for i, gi in enumerate(group_names):
        for j, gj in enumerate(group_names):
            if i == j:
                perc_mtx.at[gi, gj] = np.nan
                count_mtx.at[gi, gj] = len(sets_upper[gi])
                continue
            # Upper triangle (i<j) -> feature/sim 0; lower (i>j) -> feature/sim 1.
            if i < j:
                fsets, sim = sets_upper, sim_upper
            else:
                fsets, sim = sets_lower, sim_lower
            fi, fj = fsets[gi], fsets[gj]
            shared = _shared_count(fi, fj, exact, sim)
            count_mtx.at[gi, gj] = shared
            if sim != "jaccard":
                denom = min(len(fi), len(fj))
            elif exact:
                denom = len(fi | fj)
            else:
                # Plain set union double-counts IUPAC-compatible-but-unequal
                # elements (e.g. N and A) as two features instead of one.
                # `shared` is already the matching size here (see
                # _shared_count), so reuse it instead of matching again.
                denom = len(fi) + len(fj) - shared
            perc_mtx.at[gi, gj] = round(shared / denom * 100, 1) if denom > 0 else 0.0

    return {
        "perc_matrix": perc_mtx,
        "count_matrix": count_mtx,
        "total_per_group": totals,
        "group_names": group_names,
    }


def plot_overlap_heatmap(
    perc_matrix: pd.DataFrame,
    count_matrix: pd.DataFrame,
    total_per_group: dict,
    group_names: Optional[Sequence[str]] = None,
    title: Optional[str] = None,
    cmap_low: str = "white",
    cmap_high: str = "orange",
    diag_color: str = "#cccccc",
    print_zero: bool = False,
    text_size: float = 8,
    ax: Optional[Axes] = None,
) -> Axes:
    """Plot overlap heatmap.

    Args:
        perc_matrix: Percentage overlap DataFrame (NaN on diagonal).
        count_matrix: Raw shared count DataFrame.
        total_per_group: Total features per group.
        group_names: Group names for axis labels.
        title: Plot title.
        cmap_low: Low-value color.
        cmap_high: High-value color.
        diag_color: Diagonal cell color.
        print_zero: Show label on zero-overlap cells.
        text_size: Annotation text size.
        ax: Matplotlib Axes.

    Returns:
        Matplotlib Axes.
    """
    if group_names is None:
        group_names = list(perc_matrix.index)
    n = len(group_names)

    if ax is None:
        fig, ax = plt.subplots(figsize=(max(6, n * 1.2), max(6, n * 1.2)))

    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("overlap", [cmap_low, cmap_high])

    data = perc_matrix.loc[group_names, group_names].values.astype(float)
    vmax = np.nanmax(data) if np.any(~np.isnan(data)) else 100

    # Draw cells
    for i in range(n):
        for j in range(n):
            if i == j:
                color = diag_color
            else:
                val = data[i, j]
                color = cmap(val / vmax) if not np.isnan(val) and vmax > 0 else cmap_low
            ax.add_patch(plt.Rectangle((j, n - 1 - i), 1, 1, facecolor=color, edgecolor="white", linewidth=1))

            # Annotation text
            if i == j:
                total = total_per_group.get(group_names[i], 0)
                ax.text(j + 0.5, n - 1 - i + 0.5, str(total),
                        ha="center", va="center", fontsize=text_size, color="white", rotation=45)
            else:
                # .at, not .loc: a tuple group name (multi-column grouping)
                # makes .loc[tuple, tuple] ambiguous -- see compute_overlap.
                shared = int(count_matrix.at[group_names[i], group_names[j]])
                pct = data[i, j]
                if shared == 0 and not print_zero:
                    continue
                if shared == 0:
                    txt = "0"
                else:
                    txt = f"{shared}\n({pct:.1f}%)"
                ax.text(j + 0.5, n - 1 - i + 0.5, txt,
                        ha="center", va="center", fontsize=text_size)

    # Multi-column grouping names are tuples internally (see compute_overlap);
    # format them for display here rather than baking a "_".join() into the
    # group identity, where it could collide two distinct groups together.
    display_labels = ["_".join(map(str, g)) if isinstance(g, tuple) else str(g)
                      for g in group_names]

    ax.set_xlim(0, n)
    ax.set_ylim(0, n)
    ax.set_xticks(np.arange(n) + 0.5)
    ax.set_xticklabels(display_labels, rotation=90)
    ax.set_yticks(np.arange(n) + 0.5)
    ax.set_yticklabels(display_labels[::-1])
    if title:
        ax.set_title(title)
    ax.set_aspect("equal")

    return ax
