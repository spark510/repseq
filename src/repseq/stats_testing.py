#!/usr/bin/env python3
"""Permutation-based significance testing for repertoire comparisons.

Descriptive tabulation of V/J gene usage (``repseq.vj``) and clone-size
diversity (``repseq.diversity``) already exists in this package, but neither
module tells you whether an observed difference between two (or more)
repertoires is larger than expected by chance. This module fills that gap
with distribution-free permutation tests, which make no parametric
assumption about the shape of the gene-usage or clone-size distributions.

Two comparisons are supported:

1. :func:`permutation_test_gene_usage` -- are two groups' V (or J) gene
   usage frequencies different? Test statistic = total variation distance
   (TVD) between the two groups' usage-frequency vectors,
   ``0.5 * sum(|freq_a_g - freq_b_g|)`` over genes ``g``.
2. :func:`permutation_test_clone_size` -- is one group more/less clonally
   expanded than another? Test statistic = absolute difference in Gini
   coefficient (:func:`repseq.diversity.gini_coefficient`, already used
   elsewhere in this package as the clone-size inequality metric) of the
   two groups' clone-size distributions.

:func:`differential_usage_table` runs (1) over every pair of groups and
BH-adjusts the resulting p-values.

Clone independence
-------------------
Sequences within a clone are the product of a single V(D)J recombination
event followed by clonal expansion/SHM -- they are NOT independent
observations. Naively permuting at the sequence level lets one large clone
masquerade as many independent data points and can produce spuriously
significant results. This is the same reasoning behind alakazam/shazam's
recommendation to collapse to one sequence per clone before repertoire-level
statistics (see the ``collapseClones`` step referenced for BASELINe in
``repseq/baseline.py``). Passing ``col_clone`` to
:func:`permutation_test_gene_usage` collapses each clone to a single
representative observation (first V/J call, first group label) before
computing frequencies and permuting, so permutations shuffle *clones*
rather than *sequences* between groups.
:func:`permutation_test_clone_size` operates on clone sizes directly, so it
is already clone-level by construction: each unique clone contributes
exactly one size measurement per group, and permutations shuffle which
group each clone (not each sequence) is assigned to.

Reproducibility
----------------
All randomness is drawn from a single ``numpy.random.default_rng(seed)``
instance per call, matching the convention used elsewhere in this project
(see e.g. ``repseq/vis.py``): pass ``seed`` for byte-identical results
across runs, or leave it ``None`` for non-reproducible (but still valid)
permutations.
"""

from __future__ import annotations

import logging
from itertools import combinations
from typing import Optional, Sequence

import numpy as np
import pandas as pd

from repseq.diversity import gini_coefficient
from repseq.vj import get_primary_gene

log = logging.getLogger("repseq")


def benjamini_hochberg(p_values: Sequence[float]) -> np.ndarray:
    """Benjamini-Hochberg FDR-adjusted p-values (a.k.a. BH q-values).

    Implemented directly rather than via ``statsmodels.stats.multitest``:
    statsmodels is only an optional ``[stats]`` extra in pyproject.toml, but
    every multi-group entry point here (and therefore every CLI invocation)
    needs the correction, which made a plain ``pip install repseq`` ship a
    console script that could not run at all. BH is a short, exactly
    specified procedure, so depending on an optional package for it bought
    nothing. Verified to match ``multipletests(..., method="fdr_bh")``
    exactly (see tests/test_stats_testing.py).

    Sort p ascending, scale each by n/rank, then enforce monotonicity by
    taking a running minimum from the largest p downward, and clip to 1.
    """
    p = np.asarray(p_values, dtype=float)
    n = p.size
    if n == 0:
        return p.copy()

    # A single untestable comparison must not erase the rest. NaN sorts last
    # and then propagates through the running minimum, which turned every
    # q-value in the table into NaN; correct over the usable p-values only and
    # leave the others NaN.
    usable = ~np.isnan(p)
    out = np.full(n, np.nan, dtype=float)
    if not usable.any():
        return out

    idx = np.flatnonzero(usable)
    pv = p[idx]
    m = pv.size
    order = np.argsort(pv)
    adjusted = pv[order] * m / np.arange(1, m + 1)
    # Enforce monotone non-decreasing q-values from the largest p downward.
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out[idx[order]] = np.clip(adjusted, 0.0, 1.0)
    return out


# ---------------------------------------------------------------------------
# Gene usage
# ---------------------------------------------------------------------------

def _require_columns(db: pd.DataFrame, cols: Sequence[str]) -> None:
    missing = [c for c in cols if c is not None and c not in db.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")


def _total_variation_distance(freq_a: np.ndarray, freq_b: np.ndarray) -> float:
    return float(0.5 * np.sum(np.abs(freq_a - freq_b)))


def _run_permutation_test(
    n_total: int,
    n_a: int,
    observed_mask: np.ndarray,
    stat_fn,
    n_perm: int,
    seed: Optional[int],
) -> dict:
    """Shared label-permutation driver.

    Computes ``stat_fn(mask)`` -- a bool array selecting which of the
    ``n_total`` observations belong to group A -- once on the real group
    assignment (``observed_mask``), then again on ``n_perm`` random
    relabelings that preserve the same group sizes (``n_a`` in group A,
    ``n_total - n_a`` in group B). Both :func:`permutation_test_gene_usage`
    and :func:`permutation_test_clone_size` are this exact shuffle-and-
    compare loop wrapped around a different ``stat_fn`` (total-variation
    distance on gene-usage frequencies vs. absolute Gini-coefficient
    difference on clone sizes); only the loop itself is shared here so a fix
    to the permutation/p-value logic doesn't need to be made twice.

    Returns {"statistic": observed, "p_value": ...}. NaN-valued permutation
    draws (e.g. a degenerate resample) are excluded from both the count and
    the denominator, so they cannot make an untestable comparison look more
    significant than a comparison with fewer excluded draws.
    """
    observed = stat_fn(observed_mask)
    if np.isnan(observed):
        # With no usable statistic there is nothing to test. Continuing gave
        # p = 1/(n_perm+1), so the more permutations were asked for the more
        # significant an empty comparison looked -- 0.001 at n_perm=999.
        return {"statistic": observed, "p_value": float("nan")}

    rng = np.random.default_rng(seed)
    count_ge = 0
    n_valid = 0
    for _ in range(n_perm):
        perm = rng.permutation(n_total)
        perm_mask = np.zeros(n_total, dtype=bool)
        perm_mask[perm[:n_a]] = True
        stat = stat_fn(perm_mask)
        if np.isnan(stat):
            # Dropping it from the numerator only, while keeping it in a
            # fixed n_perm+1 denominator, deflates p_value below the true 1.0
            # whenever the observed statistic is already the null's minimum
            # (e.g. two identical groups) -- every valid permutation ties it,
            # but excluded ones silently count as "less extreme".
            continue
        n_valid += 1
        if stat >= observed:
            count_ge += 1

    if n_valid == 0:
        # Every permutation was degenerate: the null distribution was never
        # actually computed, so there is no evidence either way. (1+0)/(0+1)
        # == 1.0 would report "definitely not significant", which claims the
        # opposite of "untestable".
        return {"statistic": observed, "p_value": float("nan"), "n_valid_perm": 0}

    p_value = (1 + count_ge) / (n_valid + 1)
    return {"statistic": observed, "p_value": p_value, "n_valid_perm": n_valid}


def _blocked_usage_test(work: pd.DataFrame, col_group: str, group_a, group_b,
                        col_block: str, n_perm: int, seed: Optional[int]) -> dict:
    """TVD between block-averaged usage vectors, permuting whole blocks.

    See the ``col_block`` note in :func:`permutation_test_gene_usage` for why
    the block, not the clone, has to be the unit that gets shuffled.
    """
    from itertools import combinations

    blocks = work.groupby(col_block)[col_group].agg(["nunique", "first"])
    mixed = blocks[blocks["nunique"] > 1]
    if len(mixed):
        raise ValueError(
            f"{col_block} value(s) {list(mixed.index[:5])} appear in BOTH groups. "
            f"A block must sit entirely in one group for a blocked permutation "
            f"to be meaningful -- otherwise there is nothing to reassign."
        )

    tab = pd.crosstab(work[col_block], work["_gene"])
    freq = tab.div(tab.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    grp = blocks["first"].reindex(freq.index)
    A = freq[grp == group_a].to_numpy()
    B = freq[grp == group_b].to_numpy()
    n_a, n_b = len(A), len(B)
    if n_a == 0 or n_b == 0:
        raise ValueError(f"Both groups need at least one {col_block}; "
                         f"got group_a_n={n_a}, group_b_n={n_b}")

    X = np.vstack([A, B])
    n = n_a + n_b

    def _tvd(sel: np.ndarray) -> float:
        return _total_variation_distance(X[sel].mean(axis=0), X[~sel].mean(axis=0))

    obs_mask = np.zeros(n, dtype=bool)
    obs_mask[:n_a] = True
    observed = _tvd(obs_mask)

    # Exact enumeration when the assignment space is small -- which it usually
    # is for a clinical cohort, and it removes Monte-Carlo error entirely.
    from math import comb
    n_assign = comb(n, n_a)
    if n_assign <= 200_000:
        ge = 0
        for c in combinations(range(n), n_a):
            m = np.zeros(n, dtype=bool); m[list(c)] = True
            ge += _tvd(m) >= observed
        return {"statistic": observed, "p_value": ge / n_assign,
                "n_perm": int(n_assign), "exact": True,
                "group_a_n": n_a, "group_b_n": n_b}

    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        m = np.zeros(n, dtype=bool)
        m[rng.permutation(n)[:n_a]] = True
        ge += _tvd(m) >= observed
    return {"statistic": observed, "p_value": (1 + ge) / (n_perm + 1),
            "n_perm": n_perm, "exact": False,
            "group_a_n": n_a, "group_b_n": n_b}


def permutation_test_gene_usage(
    db: pd.DataFrame,
    col_gene: str,
    col_group: str,
    group_a,
    group_b,
    n_perm: int = 10000,
    col_clone: Optional[str] = None,
    seed: Optional[int] = None,
    col_block: Optional[str] = None,
) -> dict:
    """Permutation test for a difference in gene-usage frequency between two groups.

    Test statistic is the total variation distance (TVD) between the two
    groups' gene-usage frequency vectors:
    ``0.5 * sum(|freq_a_g - freq_b_g}| for gene g)``, a standard
    distribution-free measure of divergence between categorical usage
    profiles that requires no parametric assumption.

    Args:
        db: AIRR DataFrame.
        col_gene: gene call column to test (e.g. ``v_call``, ``j_call``).
        col_group: column defining the groups (e.g. ``sample_id``).
        group_a, group_b: the two values of ``col_group`` to compare.
        n_perm: number of label permutations for the null distribution.
        col_clone: if given, collapse to one row per unique clone id
            (first gene call, first group label) before testing, so that
            permutations shuffle clones rather than sequences -- sequences
            within a clone are not independent observations (see module
            docstring).
        seed: if given, seeds ``numpy.random.default_rng`` for exactly
            reproducible results; ``None`` -> non-reproducible.
        col_block: **required whenever a group contains more than one donor**
            (e.g. comparing a treated arm against an untreated arm). Pass the
            donor/subject column.

            ``col_clone`` removes clonal pseudoreplication, but not the level
            above it: every clone of one donor carries that donor's V-usage
            bias, and those biases are large (between-donor Spearman ~0.7 on
            real 10x data). Permuting clones freely across groups destroys the
            donor block, so ordinary between-donor variation is scored as a
            group difference. Measured on the NMOSD cohort with randomly
            assigned group labels, the clone-level null rejected at p<0.05 in
            **100%** of runs (nominal 5%); with ``col_block`` it returns to 10%
            (n=20). Two clinical contrasts that looked significant at p=0.0005
            and p=0.0001 were p=0.19 and p=0.76 once blocked.

            With ``col_block`` the statistic becomes the TVD between the two
            groups' *block-averaged* usage vectors (each donor weighted equally,
            so a deeply sequenced donor cannot dominate), and permutation
            reassigns whole blocks. When the number of distinct assignments is
            small enough it is enumerated exactly instead of sampled, and
            ``n_perm`` in the result reports the enumerated count.

    Returns:
        dict with keys ``statistic`` (observed TVD), ``p_value``,
        ``n_perm``, ``group_a_n``, ``group_b_n`` (number of observations --
        sequences, clones if ``col_clone`` given, or blocks if ``col_block``
        given -- per group).
    """
    if n_perm < 1:
        raise ValueError(f"n_perm must be >= 1; got {n_perm}")
    _require_columns(db, [col_gene, col_group, col_clone, col_block])

    work = db[db[col_group].isin([group_a, group_b])].copy()
    if work.empty:
        raise ValueError(
            f"No rows found for groups {group_a!r}/{group_b!r} in column {col_group!r}"
        )

    # Drop rows with no usable gene call BEFORE tabulating. Without this,
    # ``astype(str)`` turns NaN into the literal string "nan", which get_gene
    # passes through unchanged, so missing annotations become a gene category
    # in their own right -- two groups differing only in their annotation
    # failure rate then test as differentially using the "nan gene".
    n_before = len(work)
    gene_raw = work[col_gene]
    usable = gene_raw.notna() & (gene_raw.astype(str).str.strip()
                                 .str.lower().isin(["", "nan", "none", "na", "<na>"]) == False)  # noqa: E712
    work = work[usable].copy()
    n_dropped = n_before - len(work)
    if n_dropped:
        log.warning(
            "permutation_test_gene_usage: dropped %d/%d row(s) with a missing "
            "%s value (they are not a gene category).", n_dropped, n_before, col_gene,
        )
    if work.empty:
        raise ValueError(f"No rows with a usable {col_gene!r} value.")

    # Primary call only. ``get_gene`` folds an ambiguous call into a composite
    # category ("IGHV3-23,IGHV3-23D"), which splits one real gene's counts across
    # several categories -- on real 10x data 24% of heavy rows are ambiguous, so
    # the test would compare groups on gene categories that do not exist while
    # the actual gene's frequency is understated in both.
    work["_gene"] = work[col_gene].map(get_primary_gene)
    work = work[work["_gene"].notna()].copy()

    if col_clone is not None:
        n_null_clone = int(work[col_clone].isna().sum())
        if n_null_clone:
            log.warning(
                "permutation_test_gene_usage: dropping %d row(s) with a null %s "
                "(cannot be assigned to a clone-level observation).",
                n_null_clone, col_clone,
            )
        # Collapse to one observation per (clone, group) -- NOT per clone.
        #
        # Grouping by clone alone and taking the "first" group label silently
        # (a) reassigns a clone genuinely present in BOTH groups to whichever
        # group's row happened to sort first, making the result depend on row
        # order, and (b) merges same-numbered clones from different files when
        # clone_id is only unique per-file (changeo/DefineClones numbers
        # 1..N per file), which can empty one group entirely.
        # One observation per (clone, group) says "this clone was seen in this
        # group", which is what the frequency vector is meant to count, and
        # matches how _clone_size_table already groups.
        keys = [col_clone, col_group] + ([col_block] if col_block else [])
        work = (
            work.groupby(keys, as_index=False, dropna=True)
            .agg(**{"_gene": ("_gene", "first")})
        )

    if col_block is not None:
        return _blocked_usage_test(work, col_group, group_a, group_b,
                                   col_block, n_perm, seed)

    labels = work[col_group].to_numpy()
    genes = work["_gene"].to_numpy()

    n_a = int(np.sum(labels == group_a))
    n_b = int(np.sum(labels == group_b))
    if n_a == 0 or n_b == 0:
        raise ValueError(
            f"Both groups need at least one observation; got "
            f"group_a_n={n_a}, group_b_n={n_b}"
        )

    all_genes = sorted(pd.unique(genes))
    gene_index = {g: i for i, g in enumerate(all_genes)}
    gene_codes = np.array([gene_index[g] for g in genes])
    n_genes = len(all_genes)
    n_total = len(labels)

    def _freq(codes: np.ndarray) -> np.ndarray:
        counts = np.bincount(codes, minlength=n_genes).astype(float)
        total = counts.sum()
        return counts / total if total > 0 else counts

    def _stat(mask_a: np.ndarray) -> float:
        freq_a = _freq(gene_codes[mask_a])
        freq_b = _freq(gene_codes[~mask_a])
        return _total_variation_distance(freq_a, freq_b)

    result = _run_permutation_test(
        n_total, n_a, labels == group_a, _stat, n_perm, seed
    )
    return {
        **result,
        "n_perm": n_perm,
        "group_a_n": n_a,
        "group_b_n": n_b,
    }


# ---------------------------------------------------------------------------
# Clone size
# ---------------------------------------------------------------------------

def _clone_size_table(
    db: pd.DataFrame, col_clone: str, col_group: str, group_a, group_b,
    col_count: Optional[str] = None,
) -> pd.DataFrame:
    """One row per (clone, group) with that clone's size within that group.

    Size is the number of rows by default. On input that has already been
    collapsed to one row per clone (with the real abundance kept in a count
    column such as ``duplicate_count`` / ``consensus_count``), row counts are
    all 1 and every group looks perfectly even -- pass ``col_count`` to sum
    that column instead.
    """
    work = db[db[col_group].isin([group_a, group_b])]
    grouped = work.groupby([col_clone, col_group])
    if col_count is None:
        sizes = grouped.size().reset_index(name="size")
    else:
        sizes = (
            grouped[col_count].sum(min_count=1).reset_index(name="size")
        )
    return sizes.rename(columns={col_group: "group"})


def _gini_diff_stat(sizes: np.ndarray, mask_a: np.ndarray) -> float:
    gini_a = gini_coefficient(sizes[mask_a])
    gini_b = gini_coefficient(sizes[~mask_a])
    if np.isnan(gini_a) or np.isnan(gini_b):
        return float("nan")
    return float(abs(gini_a - gini_b))


def permutation_test_clone_size(
    db: pd.DataFrame,
    col_clone: str,
    col_group: str,
    group_a,
    group_b,
    n_perm: int = 10000,
    seed: Optional[int] = None,
    col_count: Optional[str] = None,
) -> dict:
    """Permutation test for a difference in clonal expansion between two groups.

    Each group's clone-size distribution is the count of sequences per
    unique clone id, restricted to that group's rows. The test statistic is
    the absolute difference in Gini coefficient
    (:func:`repseq.diversity.gini_coefficient`) between the two groups'
    clone-size distributions -- reusing the same size-inequality metric
    already used for repertoire diversity elsewhere in this package, rather
    than inventing a new one.

    On already-collapsed input (one row per clone, abundance in a
    ``duplicate_count``-style column) row counts are all 1, so every group
    looks perfectly even and the test returns a guaranteed null result --
    pass ``col_count`` to sum that column as the clone size instead.

    The permutation null shuffles which group each *clone* (not each
    sequence) is assigned to, since clone size is already a per-clone
    quantity -- this is inherently clone-level and avoids the
    pseudoreplication that sequence-level shuffling of a clonally-expanded
    repertoire would introduce.

    Args:
        db: AIRR DataFrame.
        col_clone: clone id column.
        col_group: column defining the groups (e.g. ``sample_id``).
        group_a, group_b: the two values of ``col_group`` to compare.
        n_perm: number of label permutations for the null distribution.
        seed: if given, seeds ``numpy.random.default_rng`` for exactly
            reproducible results; ``None`` -> non-reproducible.
        col_count: optional abundance column to sum as the clone size
            instead of counting rows (see above).

    Returns:
        dict with keys ``statistic`` (observed |Gini_a - Gini_b|),
        ``p_value``, ``n_perm``, ``group_a_n``, ``group_b_n``. Note the group
        counts are (clone, group) observations, not unique clones: a clone
        seen in both groups contributes one observation to each.
    """
    if n_perm < 1:
        raise ValueError(f"n_perm must be >= 1; got {n_perm}")
    _require_columns(db, [col_clone, col_group, col_count])

    sizes_df = _clone_size_table(db, col_clone, col_group, group_a, group_b,
                                 col_count=col_count)
    if sizes_df.empty:
        raise ValueError(
            f"No rows found for groups {group_a!r}/{group_b!r} in column {col_group!r}"
        )

    labels = sizes_df["group"].to_numpy()
    sizes = sizes_df["size"].to_numpy(dtype=float)

    n_a = int(np.sum(labels == group_a))
    n_b = int(np.sum(labels == group_b))
    if n_a == 0 or n_b == 0:
        raise ValueError(
            f"Both groups need at least one clone; got group_a_n={n_a}, group_b_n={n_b}"
        )

    n_total = len(labels)

    def _stat(mask_a: np.ndarray) -> float:
        return _gini_diff_stat(sizes, mask_a)

    result = _run_permutation_test(n_total, n_a, labels == group_a, _stat, n_perm, seed)
    return {
        **result,
        "n_perm": n_perm,
        "group_a_n": n_a,
        "group_b_n": n_b,
    }


# ---------------------------------------------------------------------------
# Multi-group tidy tables
# ---------------------------------------------------------------------------

def _run_pairwise_tests(
    db: pd.DataFrame,
    col_group: str,
    pair_test_fn,
    extra_columns: dict,
    seed: Optional[int],
) -> pd.DataFrame:
    """Shared driver for running a two-group test over every pair of groups
    and BH-FDR-correcting the resulting p-values.

    :func:`differential_usage_table` and :func:`differential_clone_size_table`
    are this exact skeleton (validate col_group, get sorted distinct groups,
    require >=2, loop over every pair with an offset seed, call the
    underlying two-group test, collect a tidy record, BH-correct) around a
    different two-group test function -- shared here so the pairwise-looping
    and FDR-correction logic isn't kept in sync by hand across both.

    Args:
        pair_test_fn: called as ``pair_test_fn(group_a, group_b, seed)`` ->
            a dict with at least ``statistic``, ``p_value``, ``n_perm`` (the
            same shape returned by permutation_test_gene_usage /
            permutation_test_clone_size).
        extra_columns: literal columns to add to every output row before
            ``statistic``/``p_value``/``n_perm`` (e.g. ``{"gene_column":
            col_gene}`` for the gene-usage table; ``{}`` for clone size).
        seed: base seed; pair ``i`` (in sorted-group order) uses ``seed + i``
            so every pair is reproducible from one base seed without every
            pair drawing an identical permutation sequence.

    Returns:
        Tidy DataFrame: ``group_a``, ``group_b``, *extra_columns*,
        ``statistic``, ``p_value``, ``n_perm``, ``n_valid_perm``, ``p_adj``.
    """
    if col_group not in db.columns:
        raise ValueError(f"Missing column: {col_group}")
    # key=str: concatenating per-sample tables can leave col_group with mixed
    # types (e.g. sample_id parsed as int64 in one file and object in
    # another), where a bare sorted() dies with a raw
    # "TypeError: '<' not supported between 'str' and 'int'".
    groups = sorted(pd.unique(db[col_group].dropna()), key=str)
    if len(groups) < 2:
        raise ValueError(
            f"Need at least 2 distinct values in {col_group!r} to compare; found {len(groups)}"
        )

    records = []
    for i, (ga, gb) in enumerate(combinations(groups, 2)):
        pair_seed = None if seed is None else seed + i
        res = pair_test_fn(ga, gb, pair_seed)
        records.append({
            "group_a": ga,
            "group_b": gb,
            **extra_columns,
            "statistic": res["statistic"],
            "p_value": res["p_value"],
            "n_perm": res["n_perm"],
            # Permutations actually usable for the null distribution -- the
            # exact-enumeration path (col_block) has no degenerate draws to
            # exclude, so every enumerated assignment counts as valid there.
            "n_valid_perm": res.get("n_valid_perm", res["n_perm"]),
        })

    out = pd.DataFrame.from_records(records)
    out["p_adj"] = benjamini_hochberg(out["p_value"].to_numpy())
    return out


def differential_usage_table(
    db: pd.DataFrame,
    col_gene: str,
    col_group: str,
    n_perm: int = 10000,
    col_clone: Optional[str] = None,
    seed: Optional[int] = None,
    col_block: Optional[str] = None,
) -> pd.DataFrame:
    """Pairwise :func:`permutation_test_gene_usage` over every pair of groups.

    Runs the two-group test for every distinct pair of values in
    ``col_group`` (not just one pair), and BH (Benjamini-Hochberg) FDR
    corrects the resulting p-values across all pairs.

    Args:
        db: AIRR DataFrame.
        col_gene: gene call column to test (e.g. ``v_call``, ``j_call``).
        col_group: column defining the groups to compare pairwise.
        n_perm: number of permutations per pair.
        col_clone: if given, test at clone level (see
            :func:`permutation_test_gene_usage`).
        col_block: donor/subject column. Required when a group spans several
            donors -- see :func:`permutation_test_gene_usage`.
        seed: base seed; pair ``i`` (in sorted-group order) uses
            ``seed + i`` so every pair is reproducible from the same base
            seed without every pair drawing an identical permutation
            sequence. ``None`` -> non-reproducible.

    Returns:
        Tidy DataFrame with columns ``group_a``, ``group_b``,
        ``gene_column``, ``statistic``, ``p_value``, ``n_perm``, ``p_adj``.
    """
    def _pair(ga, gb, pair_seed):
        return permutation_test_gene_usage(
            db, col_gene=col_gene, col_group=col_group,
            group_a=ga, group_b=gb, n_perm=n_perm,
            col_clone=col_clone, seed=pair_seed, col_block=col_block,
        )

    return _run_pairwise_tests(db, col_group, _pair, {"gene_column": col_gene}, seed)


def differential_clone_size_table(
    db: pd.DataFrame,
    col_clone: str,
    col_group: str,
    n_perm: int = 10000,
    seed: Optional[int] = None,
    col_count: Optional[str] = None,
) -> pd.DataFrame:
    """Pairwise :func:`permutation_test_clone_size` over every pair of groups.

    Same tidy multi-pair / BH-FDR pattern as :func:`differential_usage_table`,
    for clonal-expansion (Gini coefficient) rather than gene usage.

    Returns:
        Tidy DataFrame with columns ``group_a``, ``group_b``, ``statistic``,
        ``p_value``, ``n_perm``, ``p_adj``.
    """
    def _pair(ga, gb, pair_seed):
        return permutation_test_clone_size(
            db, col_clone=col_clone, col_group=col_group,
            group_a=ga, group_b=gb, n_perm=n_perm, seed=pair_seed,
            col_count=col_count,
        )

    return _run_pairwise_tests(db, col_group, _pair, {}, seed)
