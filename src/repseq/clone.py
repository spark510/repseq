#!/usr/bin/env python3
"""
Native Python clone-clustering core for BCR workflows.

This module ports the core behavior used by old/bcr_infer_clone.R:
- filter by maxmiss (non-ACGT count in sequence column)
- per-partition clustering over normalized Hamming distance
- clone IDs formatted as "<vjl_group>_<cluster_id>"

The clustering rule here matches single-linkage cut at threshold:
records are in the same clone if they are connected by edges with
distance <= threshold.
"""

from __future__ import annotations

import logging
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, Iterable, List, Tuple

import numpy as np
import pandas as pd

log = logging.getLogger("repseq")

ACGT = set("ACGT")


def _count_non_acgt(seq: str) -> int:
    s = str(seq)
    return sum(1 for ch in s if ch not in ACGT)


class _UnionFind:
    def __init__(self, n: int) -> None:
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, x: int) -> int:
        p = self.parent[x]
        if p != x:
            self.parent[x] = self.find(p)
        return self.parent[x]

    def union(self, a: int, b: int) -> None:
        ra = self.find(a)
        rb = self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            self.parent[ra] = rb
        elif self.rank[ra] > self.rank[rb]:
            self.parent[rb] = ra
        else:
            self.parent[rb] = ra
            self.rank[ra] += 1


def _single_linkage_labels_from_sequences(seqs: List[str], threshold: float) -> List[int]:
    n = len(seqs)
    if n == 0:
        return []
    if n == 1:
        return [1]

    arr = np.array([list(s) for s in seqs], dtype="<U1")
    seq_len = arr.shape[1]

    try:
        from scipy.spatial.distance import pdist
        from scipy.cluster.hierarchy import linkage as scipy_linkage, fcluster

        # Compute condensed pairwise normalized-hamming distance matrix
        dists = pdist(arr, metric=lambda u, v: np.sum(u != v) / seq_len)
        Z = scipy_linkage(dists, method="single")
        raw_labels = fcluster(Z, t=threshold, criterion="distance")

        # Re-label in first-seen order (1..K)
        seen: Dict[int, int] = {}
        next_label = 1
        labels: List[int] = []
        for lab in raw_labels:
            if lab not in seen:
                seen[lab] = next_label
                next_label += 1
            labels.append(seen[lab])
        return labels

    except ImportError:
        log.debug("scipy not available, falling back to UnionFind clustering")

    # Fallback: manual UnionFind approach
    uf = _UnionFind(n)

    for i in range(n - 1):
        diffs = (arr[i + 1 :] != arr[i]).sum(axis=1)
        norm = diffs / seq_len
        js = np.where(norm <= threshold)[0]
        for offset in js:
            uf.union(i, i + 1 + int(offset))

    root_to_label: Dict[int, int] = {}
    next_label = 1
    labels = []
    for i in range(n):
        root = uf.find(i)
        if root not in root_to_label:
            root_to_label[root] = next_label
            next_label += 1
        labels.append(root_to_label[root])
    return labels


def _mmseqs_cluster_labels(seqs: List[str], threshold: float) -> List[int]:
    """Cluster sequences using MMseqs2 easy-cluster.

    MMseqs2 uses --min-seq-id as *similarity* threshold, so we pass
    ``1 - threshold`` (our threshold is a *distance*).

    Returns labels in first-seen order (1..K), same contract as
    ``_single_linkage_labels_from_sequences``.
    """
    mmseqs_bin = shutil.which("mmseqs")
    if mmseqs_bin is None:
        raise RuntimeError("mmseqs2 binary not found in PATH")

    n = len(seqs)
    if n == 0:
        return []
    if n == 1:
        return [1]

    min_seq_id = max(0.0, 1.0 - threshold)

    with tempfile.TemporaryDirectory(prefix="repseq_mmseqs_") as tmpdir:
        fasta_path = os.path.join(tmpdir, "input.fasta")
        out_prefix = os.path.join(tmpdir, "result")
        tmp_mmseqs = os.path.join(tmpdir, "tmp")

        # Write sequences as FASTA (use index as ID)
        with open(fasta_path, "w") as fh:
            for i, seq in enumerate(seqs):
                fh.write(f">seq{i}\n{seq}\n")

        # Use high sensitivity for short CDR3 sequences (~30-90 nt)
        seq_len_est = len(seqs[0]) if seqs else 50
        kmer_size = max(5, min(7, seq_len_est // 4))

        cmd = [
            mmseqs_bin, "easy-cluster",
            fasta_path, out_prefix, tmp_mmseqs,
            "--min-seq-id", f"{min_seq_id:.4f}",
            "-c", "0.9",
            "--cov-mode", "5",       # shortest seq coverage
            "--cluster-mode", "1",   # connected component (single-linkage-like)
            "--alignment-mode", "3", # global alignment
            "--seq-id-mode", "0",    # alignment length based identity
            "-k", str(kmer_size),
            "-s", "7.5",            # max sensitivity
            "--threads", "1",
            "-v", "0",
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        # Parse cluster TSV: rep_id \t member_id
        tsv_path = out_prefix + "_cluster.tsv"
        rep_to_label: Dict[str, int] = {}
        labels_map: Dict[int, int] = {}
        next_label = 1

        with open(tsv_path) as fh:
            for line in fh:
                parts = line.strip().split("\t")
                if len(parts) < 2:
                    continue
                rep_id, member_id = parts[0], parts[1]
                if rep_id not in rep_to_label:
                    rep_to_label[rep_id] = next_label
                    next_label += 1
                member_idx = int(member_id.replace("seq", ""))
                labels_map[member_idx] = rep_to_label[rep_id]

    # Build label list in original order, re-label in first-seen order
    raw = [labels_map.get(i, 0) for i in range(n)]
    seen: Dict[int, int] = {}
    relabel_next = 1
    labels: List[int] = []
    for lab in raw:
        if lab not in seen:
            seen[lab] = relabel_next
            relabel_next += 1
        labels.append(seen[lab])
    return labels


@dataclass
class CloneResult:
    db_clust: pd.DataFrame | None
    db_fail: pd.DataFrame | None


def _cluster_one_group(
    grp_name: str,
    grp_df: pd.DataFrame,
    sequence_col: str,
    group_col: str,
    clone_col: str,
    threshold: float,
    maxmiss: int,
    engine: str = "scipy",
) -> Tuple[str, pd.DataFrame | None, pd.DataFrame | None]:
    miss = grp_df[sequence_col].astype(str).map(_count_non_acgt)
    keep = miss <= maxmiss
    fail_df = grp_df.loc[~keep].copy()
    work_df = grp_df.loc[keep].copy()

    if work_df.empty:
        return grp_name, None, (fail_df if not fail_df.empty else None)

    seqs = work_df[sequence_col].astype(str).tolist()
    seq_lens = {len(s) for s in seqs}
    if len(seq_lens) != 1 and engine != "mmseqs2":
        raise ValueError(
            f"All sequences in a partition must have equal length; group={grp_name}, lengths={sorted(seq_lens)}"
        )

    if engine == "mmseqs2":
        labels = _mmseqs_cluster_labels(seqs, threshold=threshold)
    else:
        labels = _single_linkage_labels_from_sequences(seqs, threshold=threshold)
    work_df[clone_col] = [f"{grp_name}_{lab}" for lab in labels]
    return grp_name, work_df, (fail_df if not fail_df.empty else None)


def define_clone_db(
    db: pd.DataFrame,
    sequence_column: str = "cdr3",
    vjl_group_column: str = "vjl_group",
    clone_column: str = "clone_id",
    threshold: float = 0.15,
    maxmiss: int = 0,
    linkage: str = "single",
    parallel: bool = False,
    nproc: int = 1,
    engine: str = "scipy",
) -> CloneResult:
    """
    Python port of defineCloneDb from old/bcr_infer_clone.R.

    Args:
        engine: Clustering engine. "scipy" (default) uses scipy single-linkage
                hierarchical clustering. "mmseqs2" uses MMseqs2 easy-cluster.
    Notes:
    - scipy engine supports `linkage="single"` only.
    - mmseqs2 engine uses connected-component clustering (similar to single-linkage).
    - Returned tables are concatenated across all partitions.
    """
    if engine == "scipy" and linkage != "single":
        raise NotImplementedError("Native Python currently supports linkage='single' only.")
    if not (0 <= float(threshold) <= 1):
        raise ValueError("threshold must be in [0, 1].")
    for col in (sequence_column, vjl_group_column):
        if col not in db.columns:
            raise ValueError(f"Missing required column: {col}")

    groups = list(db.groupby(vjl_group_column, sort=False))
    tasks = [
        (
            str(grp_name),
            grp_df.copy(),
            sequence_column,
            vjl_group_column,
            clone_column,
            float(threshold),
            int(maxmiss),
            engine,
        )
        for grp_name, grp_df in groups
    ]

    results: List[Tuple[str, pd.DataFrame | None, pd.DataFrame | None]] = []
    if parallel and nproc > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=nproc) as ex:
            futures = [ex.submit(_cluster_one_group, *t) for t in tasks]
            for f in futures:
                results.append(f.result())
    else:
        for t in tasks:
            results.append(_cluster_one_group(*t))

    pass_frames = [r[1] for r in results if r[1] is not None]
    fail_frames = [r[2] for r in results if r[2] is not None]

    db_clust = pd.concat(pass_frames, axis=0, ignore_index=False) if pass_frames else None
    db_fail = pd.concat(fail_frames, axis=0, ignore_index=False) if fail_frames else None
    return CloneResult(db_clust=db_clust, db_fail=db_fail)

