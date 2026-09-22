#!/usr/bin/env python3
"""Collapse duplicate sequences within clones.

Port of old/bcr_collapse_duplicates.R run_collapse_duplicates() logic.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pandas as pd

from repseq.utils import ACGT


_NON_INFORMATIVE = set("N-.?")


def _seq_quality_score(seq: str) -> int:
    """Count non-informative characters (N, -, ., ?) in a sequence.
    Lower score = better quality.
    """
    return sum(1 for ch in str(seq).upper() if ch not in ACGT)


def _seqs_compatible(a: str, b: str) -> bool:
    """Two sequences are duplicates if they match wherever both are informative.

    Mirrors alakazam::collapseDuplicates(ignore=c('N','-','.','?')): a
    non-informative character acts as a wildcard. Sequences of different length
    are never collapsed (R keeps them separate and warns).
    """
    a = str(a).upper()
    b = str(b).upper()
    if len(a) != len(b):
        return False
    for ca, cb in zip(a, b):
        if ca in _NON_INFORMATIVE or cb in _NON_INFORMATIVE:
            continue
        if ca != cb:
            return False
    return True


def _wildcard_cluster(seqs: list[str]) -> list[int]:
    """Cluster duplicate sequences by N-wildcard compatibility (representative-based).

    A sequence joins a cluster only if it is compatible with that cluster's
    **representative** (the highest-quality / fewest-non-informative member),
    not with *any* member. This avoids single-linkage over-collapse, where a
    wildcard-heavy sequence transitively chains together genuinely different
    sequences — e.g. ``ACGT`` + ``NNNN`` + ``ACGA`` must NOT all merge because
    ``ACGT`` and ``ACGA`` differ; the old union-find merged all three.

    Mirrors alakazam::collapseDuplicates, which assigns each sequence to a
    representative rather than taking the transitive closure. Returns a list of
    cluster labels (one per input sequence).
    """
    n = len(seqs)
    labels = [-1] * n
    reps: list[tuple[int, str]] = []  # (cluster_id, representative sequence)
    # Process best quality first (fewest N/gaps) so it becomes the representative.
    order = sorted(range(n), key=lambda i: _seq_quality_score(seqs[i]))
    next_id = 0
    for i in order:
        s = seqs[i]
        assigned = None
        for cid, rep in reps:
            if _seqs_compatible(s, rep):
                assigned = cid
                break
        if assigned is None:
            assigned = next_id
            reps.append((next_id, s))
            next_id += 1
        labels[i] = assigned
    return labels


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

    Raises:
        ValueError: a column named in ``col_distinct_vec``, ``col_preserve``,
            ``col_num_fields`` or ``col_text_fields`` is not in ``df``. These
            are user-specified, not optional discovery -- a typo (e.g.
            ``col_distinct_vec=["sampel_id"]``) used to be silently dropped,
            which for ``col_distinct_vec`` means rows that should stay
            separate (different real sample_id) get collapsed together
            instead.
    """
    work = df

    requested_missing = {
        "col_distinct_vec": [c for c in (col_distinct_vec or []) if c not in work.columns],
        "col_num_fields": [c for c in (col_num_fields or []) if c not in work.columns],
        "col_text_fields": [c for c in (col_text_fields or []) if c not in work.columns],
    }
    if col_preserve and col_preserve not in work.columns:
        requested_missing["col_preserve"] = [col_preserve]
    requested_missing = {k: v for k, v in requested_missing.items() if v}
    if requested_missing:
        raise ValueError(
            f"collapse_duplicates: requested column(s) not in the input: "
            f"{requested_missing}"
        )

    # Separate preserved rows
    preserve_df = pd.DataFrame(columns=work.columns)
    collapse_df = work
    if col_preserve and val_preserve_vec:
        keep = work[col_preserve].astype(str).isin([str(v) for v in val_preserve_vec])
        preserve_df = work.loc[keep]
        collapse_df = work.loc[~keep]

    # Base grouping key: clone + distinct columns (NOT the sequence — duplicate
    # sequences are matched within a base group via N-wildcard compatibility).
    base_keys = [col_clone] + list(col_distinct_vec or [])

    if collapse_df.empty:
        out = preserve_df.copy()
        out["collapse_count"] = 1
        return out

    grp_frame = collapse_df.copy()

    # Build aggregation dict
    num_set = set(col_num_fields) if col_num_fields else set()
    text_set = set(col_text_fields) if col_text_fields else set()
    seq_set = set(col_seq_fields) if col_seq_fields else set()
    # The primary sequence column is collapsed on, with N-wildcard representative.
    seq_set = seq_set | {col_seq}

    # A col_num_fields column that isn't already numeric dtype (e.g. read from
    # a TSV as object/string) aggregates with "sum" below, which on strings is
    # Python's + operator -- concatenation ("2" + "3" == "23"), not addition.
    # Coerced explicitly, with errors="raise", so a genuinely non-numeric
    # value in a column the caller declared numeric fails loudly instead of
    # silently producing string-concatenated garbage.
    for c in num_set:
        try:
            grp_frame[c] = pd.to_numeric(grp_frame[c])
        except (ValueError, TypeError) as e:
            raise ValueError(
                f"collapse_duplicates: col_num_fields column {c!r} contains "
                f"non-numeric value(s) and cannot be summed: {e}"
            ) from e

    # Assign a global cluster id: within each base group, cluster rows by
    # N-wildcard sequence compatibility. This is done once, then a single
    # vectorized groupby.agg collapses every cluster (far faster than a
    # per-group Python aggregation, which is dominated by pandas scalar access).
    cluster_ids = np.empty(len(grp_frame), dtype=object)
    # Group by position, never by index label. A duplicated label -- which any
    # concat with ignore_index=False produces -- makes a label-based lookup
    # return the wrong number of rows, so sequences in different clones that
    # happened to share a label were merged and the rest vanished.
    positions = np.arange(len(grp_frame))
    seq_vals = grp_frame[col_seq].astype(str).to_numpy()
    # Group by the actual base_keys columns, not a "_".join()'d string key:
    # stringifying collapsed the int 1 and the string "1" onto the same key,
    # and a real "__NA__" value in the data onto the same key as an actual
    # missing value (the sentinel used to mark it). dropna=False keeps NaN as
    # its own group without a sentinel, matching R's NA-is-a-distinct-value
    # semantics natively.
    for gkey, idx in grp_frame.groupby(
        base_keys, sort=False, dropna=False
    ).indices.items():
        idx = np.asarray(idx, dtype=int)
        labels = _wildcard_cluster([seq_vals[i] for i in idx])
        for lab, i in zip(labels, idx):
            cluster_ids[positions[i]] = (gkey, lab)
    grp_frame["__cluster__"] = cluster_ids

    # Order rows so the fewest-N representative of col_seq is first per cluster,
    # so 'first' aggregation yields the representative row's values.
    grp_frame["__qual__"] = grp_frame[col_seq].astype(str).map(_seq_quality_score)
    grp_frame = grp_frame.sort_values("__qual__", kind="stable")

    data_cols = [c for c in collapse_df.columns]

    def _join_unique(s: pd.Series) -> str:
        vals = s.dropna().astype(str)
        vals = vals[vals != ""]
        return ",".join(pd.unique(vals)) if len(vals) else ""

    def _best_quality(s: pd.Series) -> object:
        # Each sequence column picks its OWN fewest-ambiguity value, which is
        # not always the representative row's: a cluster member can carry the
        # cleanest junction and an N-riddled sequence_alignment at once. The
        # sort above only orders by col_seq, so relying on "first" for these
        # silently propagated the worse alignment into mutation/germline.
        vals = s.dropna()
        if vals.empty:
            return s.iloc[0] if len(s) else None
        return min(vals, key=lambda v: _seq_quality_score(str(v)))

    agg_map = {}
    for c in data_cols:
        if c in num_set:
            agg_map[c] = "sum"
        elif c in text_set:
            agg_map[c] = _join_unique
        elif c in seq_set and c != col_seq:
            agg_map[c] = _best_quality
        else:
            # base keys, col_seq (representative via sort), and all others
            agg_map[c] = "first"

    gb = grp_frame.groupby("__cluster__", sort=False)
    out = gb.agg(agg_map)
    out["collapse_count"] = gb.size().values
    out = out.reset_index(drop=True)

    # Recombine with preserved rows
    if not preserve_df.empty:
        preserve_df = preserve_df.assign(collapse_count=1)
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

    Raises:
        ValueError: a ``col_distinct_vec`` column is not in ``original`` --
            silently dropping it here would verify against a different
            (looser) grouping than :func:`collapse_duplicates` actually used.
    """
    missing = [c for c in (col_distinct_vec or []) if c not in original.columns]
    if missing:
        raise ValueError(f"verify_collapse: col_distinct_vec column(s) not in data: {missing}")
    base_keys = [col_clone] + list(col_distinct_vec or [])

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

    # Expected number of collapsed rows = sum over base groups of the number of
    # N-wildcard compatibility clusters (matching collapse_duplicates' grouping).
    expected = 0
    for _, group in orig_work.groupby(base_keys, sort=False, dropna=False):
        seqs = group[col_seq].astype(str).tolist()
        expected += len(set(_wildcard_cluster(seqs)))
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
