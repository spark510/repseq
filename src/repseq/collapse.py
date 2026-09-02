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
    """
    work = df

    # Separate preserved rows
    preserve_df = pd.DataFrame(columns=work.columns)
    collapse_df = work
    if col_preserve and val_preserve_vec and col_preserve in work.columns:
        keep = work[col_preserve].astype(str).isin([str(v) for v in val_preserve_vec])
        preserve_df = work.loc[keep]
        collapse_df = work.loc[~keep]

    # Base grouping key: clone + distinct columns (NOT the sequence — duplicate
    # sequences are matched within a base group via N-wildcard compatibility).
    # NaN keys are preserved (filled with a sentinel) so rows are not silently
    # dropped, matching R which treats NA as a distinct value.
    base_keys = [col_clone]
    if col_distinct_vec:
        base_keys.extend([c for c in col_distinct_vec if c in collapse_df.columns])

    if collapse_df.empty:
        out = preserve_df.copy()
        out["collapse_count"] = 1
        return out

    _NA_SENTINEL = "__NA__"
    grp_frame = collapse_df.copy()
    grp_frame["__grpkey__"] = (
        grp_frame[base_keys].astype(object).where(grp_frame[base_keys].notna(), _NA_SENTINEL)
        .astype(str).agg("\x1f".join, axis=1)
    )

    # Build aggregation dict
    num_set = set(col_num_fields) if col_num_fields else set()
    text_set = set(col_text_fields) if col_text_fields else set()
    seq_set = set(col_seq_fields) if col_seq_fields else set()
    # The primary sequence column is collapsed on, with N-wildcard representative.
    seq_set = seq_set | {col_seq}

    # Assign a global cluster id: within each base group, cluster rows by
    # N-wildcard sequence compatibility. This is done once, then a single
    # vectorized groupby.agg collapses every cluster (far faster than a
    # per-group Python aggregation, which is dominated by pandas scalar access).
    cluster_ids = np.empty(len(grp_frame), dtype=object)
    # Address rows by position, not by index label. A duplicated index -- which
    # any concat with ignore_index=False can produce -- collapsed a label to a
    # single position, leaving the other rows unlabelled and merging distinct
    # sequences into one.
    pos = pd.Series(np.arange(len(grp_frame)), index=grp_frame.index)
    for gkey, group in grp_frame.groupby("__grpkey__", sort=False, dropna=False):
        labels = _wildcard_cluster(group[col_seq].astype(str).tolist())
        positions = pos.loc[group.index]
        if isinstance(positions, pd.Series):
            positions = positions.to_numpy()
        for lab, i in zip(labels, np.atleast_1d(positions)):
            cluster_ids[int(i)] = (gkey, lab)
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

    agg_map = {}
    for c in data_cols:
        if c in num_set:
            agg_map[c] = "sum"
        elif c in text_set:
            agg_map[c] = _join_unique
        else:
            # base keys, seq columns (representative via sort), and all others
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
    """
    base_keys = [col_clone]
    if col_distinct_vec:
        base_keys.extend([c for c in col_distinct_vec if c in original.columns])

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
