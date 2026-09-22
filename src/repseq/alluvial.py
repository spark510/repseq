#!/usr/bin/env python3
"""Alluvial plot preparation and paired SHM frequency analysis.

Port of old/bcr_alluvial.R functions:
  - prep_for_alluv
  - prep_for_paired_mf
  - prep_for_nonpaired_mf
  - get_stat_paired_mf
"""

from __future__ import annotations

from itertools import product
from typing import Optional, Sequence

import numpy as np
import pandas as pd
from scipy import stats


def prep_for_alluv(
    alluv_cols: Sequence[str],
    df_clone_info: pd.DataFrame,
    col_clone_id: str,
    vec_overlap_regex: Optional[Sequence[str]] = None,
) -> dict:
    """Generate an alluvial-plot-ready DataFrame.

    For each exhaustive T/F combination of labels in *alluv_cols*, counts
    the number of clones fulfilling that combination.

    Args:
        alluv_cols: Label columns (e.g. timepoint-compartment combos).
        df_clone_info: Clone summary DataFrame (from summarize_clone).
        col_clone_id: Column name for clone IDs.
        vec_overlap_regex: Regex patterns to determine overlap.

    Returns:
        dict with keys:
          - alluv_df: DataFrame (columns = alluv_cols + count + overlap).
          - alluv_lst_cl_id: list of arrays of clone IDs per row.
    """
    missing = [c for c in alluv_cols if c not in df_clone_info.columns]
    if missing:
        raise ValueError(f"Missing columns in df_clone_info: {missing}")

    # "count"/"overlap" are appended to alluv_df below, so a label column with
    # either name would be silently overwritten and every downstream consumer
    # (prep_for_paired_mf indexes alluv_df by label) would read the summary
    # numbers as if they were T/F labels.
    reserved = [c for c in alluv_cols if c in ("count", "overlap")]
    if reserved:
        raise ValueError(
            f"alluv_cols may not be named {reserved}: 'count' and 'overlap' are "
            f"reserved for the summary columns added to alluv_df."
        )

    n_cols = len(alluv_cols)
    combos = list(product([True, False], repeat=n_cols))
    assert len(combos) == 2 ** n_cols

    alluv_df = pd.DataFrame(combos, columns=list(alluv_cols))
    counts = []
    cl_ids = []

    for i, row in alluv_df.iterrows():
        if row.any():
            true_cols = [c for c in alluv_cols if row[c]]
            false_cols = [c for c in alluv_cols if not row[c]]

            bool_t = (df_clone_info[true_cols] > 0).all(axis=1)
            if false_cols:
                bool_f = (df_clone_info[false_cols] == 0).all(axis=1)
            else:
                bool_f = pd.Series(True, index=df_clone_info.index)
            mask = bool_t & bool_f
        else:
            mask = (df_clone_info[list(alluv_cols)] == 0).all(axis=1)

        counts.append(mask.sum())
        cl_ids.append(df_clone_info.loc[mask, col_clone_id].values)

    assert sum(counts) == len(df_clone_info), (
        f"Count mismatch: {sum(counts)} vs {len(df_clone_info)}"
    )

    alluv_df["count"] = counts

    if vec_overlap_regex is not None:
        overlap_bools = []
        for regex in vec_overlap_regex:
            matching = [c for c in alluv_cols if pd.Series([c]).str.contains(regex).iloc[0]]
            if len(matching) > 1:
                row_bool = alluv_df[matching].any(axis=1)
            elif len(matching) == 1:
                row_bool = alluv_df[matching[0]]
            else:
                row_bool = pd.Series(False, index=alluv_df.index)
            overlap_bools.append(row_bool)

        overlap_mtx = pd.concat(overlap_bools, axis=1)
        alluv_df["overlap"] = overlap_mtx.all(axis=1)
    else:
        alluv_df["overlap"] = pd.NA

    return {"alluv_df": alluv_df, "alluv_lst_cl_id": cl_ids}


def _warn_if_clone_ids_pooled(df_data: pd.DataFrame, col_clone_id: str) -> None:
    """Warn when ``clone_id`` alone cannot identify a clone in ``df_data``.

    Clone ids are assigned per subject and per locus, so the same string means
    different clones in different partitions. These functions select members with
    a bare ``df_data[col_clone_id] == cl``, which silently merges them: on real
    data every subject pair shares colliding ids, and heavy/light share 4560 of
    4560, shifting the per-clone median SHM for 79% of clones. Pass a table that
    is already restricted to one subject and one locus, or one whose clone ids
    are namespaced (as the pipeline's combined output is).
    """
    for col, what in (("locus", "loci"), ("subject_id", "subjects")):
        if col not in df_data.columns:
            continue
        n = df_data[col].nunique(dropna=True)
        if n > 1:
            import warnings
            warnings.warn(
                f"df_data spans {n} {what} but clones are matched on "
                f"'{col_clone_id}' alone. If those ids are not namespaced per "
                f"{col}, members of different clones will be pooled into one "
                f"median. Subset df_data by '{col}' first.",
                stacklevel=3,
            )


def prep_for_paired_mf(
    lst_pairs: Sequence[tuple[str, str]],
    alluv_cols: Sequence[str],
    alluv_df: pd.DataFrame,
    alluv_lst_cl_id: list,
    df_data: pd.DataFrame,
    col_clone_id: str,
    col_mf: str,
    col_label: str,
) -> dict:
    """Prepare DataFrame for paired within-clone SHM frequency plot.

    For clones containing BOTH labels in each pair.

    Returns:
        dict with keys: vec_facets, pairs_df_long, pairs_df_wide.
    """
    _warn_if_clone_ids_pooled(df_data, col_clone_id)
    vec_facets = [f"{a} + {b}" for a, b in lst_pairs]
    lst_long = []
    lst_wide = []

    for pair in lst_pairs:
        cur_a, cur_b = pair
        facet = f"{cur_a} + {cur_b}"

        row_idx = alluv_df.index[alluv_df[cur_a] & alluv_df[cur_b]]
        if len(row_idx) == 0:
            continue

        clones = np.concatenate([alluv_lst_cl_id[i] for i in row_idx])
        if len(clones) == 0:
            print(f"no clone containing both {cur_a} and {cur_b}; skipped.")
            continue

        long_rows = []
        wide_rows = []
        for cl in clones:
            mask_cl = df_data[col_clone_id] == cl
            a_med = df_data.loc[mask_cl & (df_data[col_label] == cur_a), col_mf].median()
            b_med = df_data.loc[mask_cl & (df_data[col_label] == cur_b), col_mf].median()

            long_rows.append({"facet": facet, "clone_id": cl, "ident": cur_a, "val": a_med})
            long_rows.append({"facet": facet, "clone_id": cl, "ident": cur_b, "val": b_med})
            wide_rows.append({
                "facet": facet, "clone_id": cl,
                "a_ident": cur_a, "b_ident": cur_b,
                "a_val": a_med, "b_val": b_med,
            })

        lst_long.append(pd.DataFrame(long_rows))
        lst_wide.append(pd.DataFrame(wide_rows))

    pairs_df_long = pd.concat(lst_long, ignore_index=True) if lst_long else pd.DataFrame()
    pairs_df_wide = pd.concat(lst_wide, ignore_index=True) if lst_wide else pd.DataFrame()

    if not pairs_df_long.empty:
        pairs_df_long["facet"] = pd.Categorical(pairs_df_long["facet"], categories=vec_facets, ordered=True)
        pairs_df_long["ident"] = pd.Categorical(pairs_df_long["ident"], categories=list(alluv_cols), ordered=True)
    if not pairs_df_wide.empty:
        pairs_df_wide["facet"] = pd.Categorical(pairs_df_wide["facet"], categories=vec_facets, ordered=True)

    return {"vec_facets": vec_facets, "pairs_df_long": pairs_df_long, "pairs_df_wide": pairs_df_wide}


def prep_for_nonpaired_mf(
    lst_pairs: Sequence[tuple[str, str]],
    alluv_cols: Sequence[str],
    alluv_df: pd.DataFrame,
    alluv_lst_cl_id: list,
    df_data: pd.DataFrame,
    col_clone_id: str,
    col_mf: str,
    col_label: str,
) -> dict:
    """Prepare DataFrame for unpaired within-clone SHM frequency plot.

    For clones containing only ONE of the two labels in each pair.

    Returns:
        dict with keys: vec_facets, pairs_df_long, pairs_df_wide.
    """
    _warn_if_clone_ids_pooled(df_data, col_clone_id)
    vec_facets = [f"{a} + {b}" for a, b in lst_pairs]
    lst_long = []
    lst_wide = []

    for pair in lst_pairs:
        cur_a, cur_b = pair
        facet = f"{cur_a} + {cur_b}"
        pair_long = []
        pair_wide = []

        for cur_ident in (cur_a, cur_b):
            if cur_ident == cur_a:
                row_idx = alluv_df.index[alluv_df[cur_a] & ~alluv_df[cur_b]]
            else:
                row_idx = alluv_df.index[~alluv_df[cur_a] & alluv_df[cur_b]]

            if len(row_idx) == 0:
                continue

            clones = np.concatenate([alluv_lst_cl_id[i] for i in row_idx])
            if len(clones) == 0:
                print(f"no clone containing only {cur_ident}; skipped.")
                continue

            for cl in clones:
                mask_cl = df_data[col_clone_id] == cl
                med_val = df_data.loc[mask_cl & (df_data[col_label] == cur_ident), col_mf].median()

                pair_long.append({"facet": facet, "clone_id": cl, "ident": cur_ident, "val": med_val})
                pair_wide.append({
                    "facet": facet, "clone_id": cl,
                    "a_ident": cur_a, "b_ident": cur_b,
                    "a_val": med_val if cur_ident == cur_a else np.nan,
                    "b_val": med_val if cur_ident == cur_b else np.nan,
                })

        if pair_long:
            lst_long.append(pd.DataFrame(pair_long))
        if pair_wide:
            lst_wide.append(pd.DataFrame(pair_wide))

    pairs_df_long = pd.concat(lst_long, ignore_index=True) if lst_long else pd.DataFrame()
    pairs_df_wide = pd.concat(lst_wide, ignore_index=True) if lst_wide else pd.DataFrame()

    if not pairs_df_long.empty:
        pairs_df_long["facet"] = pd.Categorical(pairs_df_long["facet"], categories=vec_facets, ordered=True)
        pairs_df_long["ident"] = pd.Categorical(pairs_df_long["ident"], categories=list(alluv_cols), ordered=True)
    if not pairs_df_wide.empty:
        pairs_df_wide["facet"] = pd.Categorical(pairs_df_wide["facet"], categories=vec_facets, ordered=True)

    return {"vec_facets": vec_facets, "pairs_df_long": pairs_df_long, "pairs_df_wide": pairs_df_wide}


def get_stat_paired_mf(
    vec_facets: Sequence[str],
    pairs_df_wide: pd.DataFrame,
    p_adj_method: str = "fdr_bh",
) -> dict:
    """Two-sided paired Wilcoxon signed-rank test for paired SHM frequencies.

    Args:
        vec_facets: Facet labels.
        pairs_df_wide: Wide-format DataFrame from prep_for_paired_mf. This is a
            *paired* test, so it needs rows carrying both ``a_val`` and
            ``b_val``; the output of ``prep_for_nonpaired_mf`` has exactly one
            of them NaN on every row by construction and yields no testable pairs.
        p_adj_method: Method for p-value adjustment (statsmodels-style).

    Returns:
        dict with vec_p_unadj, vec_p_adj, p_adj_method.

    Facets with fewer than one complete pair get NaN and are excluded from the
    multiple-testing correction, which is reported rather than done silently.
    """
    try:
        from statsmodels.stats.multitest import multipletests
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError(
            "statsmodels is required for get_stat_paired_mf. Install with: "
            "pip install 'repseq[stats]'  (or: pip install statsmodels)"
        ) from exc

    vec_p_unadj = {}

    for f in vec_facets:
        sub = pairs_df_wide[pairs_df_wide["facet"] == f]
        if sub.empty:
            vec_p_unadj[f] = np.nan
            continue

        a_vals = sub["a_val"].values.astype(float)
        b_vals = sub["b_val"].values.astype(float)

        # Drop incomplete pairs instead of handing them to wilcoxon, which
        # propagates a single NaN into a NaN p-value for the whole facet. The
        # previous guard only fired when a column was ENTIRELY NaN.
        complete = ~np.isnan(a_vals) & ~np.isnan(b_vals)
        n_dropped = int((~complete).sum())
        if n_dropped:
            print(f"{f}; {n_dropped}/{len(sub)} clone(s) missing one side of the "
                  f"pair; excluded from the paired test")
        a_vals, b_vals = a_vals[complete], b_vals[complete]

        if len(a_vals) == 0:
            print(f"{f}; no clone has both categories; skipped "
                  f"(excluded from {p_adj_method} correction)")
            vec_p_unadj[f] = np.nan
            continue

        if np.all(a_vals == b_vals):
            # wilcoxon raises ValueError when every pair is tied (no non-zero
            # difference to rank) -- but that is not "untestable", it is the
            # most decisive possible result: zero observed evidence of a
            # difference in any pair, hence p=1.0.
            p = 1.0
        else:
            _, p = stats.wilcoxon(a_vals, b_vals, alternative="two-sided")
        vec_p_unadj[f] = p
        print(f"{f}; n = {len(a_vals)}; unadj p = {p:.6f}")
        print(f"  median a_val: {np.median(a_vals):.3f}; median b_val: {np.median(b_vals):.3f}")

    p_values = np.array(list(vec_p_unadj.values()), dtype=float)
    mask = ~np.isnan(p_values)
    adjusted = np.full_like(p_values, np.nan)
    if mask.any():
        if (~mask).any():
            print(f"\n{int((~mask).sum())}/{len(p_values)} facet(s) were not "
                  f"testable and are excluded from the {p_adj_method} denominator.")
        _, adj, _, _ = multipletests(p_values[mask], method=p_adj_method)
        adjusted[mask] = adj

    vec_p_adj = dict(zip(vec_p_unadj.keys(), adjusted))

    print(f"\nAdjusted p-values (method={p_adj_method}):")
    for k, v in vec_p_adj.items():
        print(f"  {k}: {v:.6f}" if not np.isnan(v) else f"  {k}: NaN")

    return {"vec_p_unadj": vec_p_unadj, "vec_p_adj": vec_p_adj, "p_adj_method": p_adj_method}
