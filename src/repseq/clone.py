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

Supported distance methods (--method):
  nt_cdr3          : Nucleotide Hamming on CDR3 (default, classic)
  aa_cdr3          : Amino acid Hamming on CDR3 (ignores silent mutations)
  nt_cdr3_auto     : nt_cdr3 with per-subject auto threshold from DTN density
  aa_cdr3_auto     : aa_cdr3 with per-subject auto threshold
  region_weighted  : Weighted distance across V regions (FWR down, CDR up)
  hotspot_weighted : AID hotspot-aware weighted distance on CDR3

NOTE: The R source of truth (bcr_infer_clone.R) implements ONLY `nt_cdr3`
(normalized nucleotide Hamming on CDR3, single-linkage, Change-O
`--model ham --norm len --link single`). The methods aa_cdr3, nt_cdr3_auto,
aa_cdr3_auto, region_weighted, and hotspot_weighted are Python-only EXTENSIONS
that do NOT exist in the R original and are not validated against it. Use
`nt_cdr3` for behavior matching the R pipeline.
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

from repseq.utils import UMI_COUNT_COLUMNS, resolve_umi_counts

log = logging.getLogger("repseq")

ACGT = set("ACGT")

# Standard codon table
_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# AID hotspot / coldspot motifs (IUPAC: W=A/T, R=A/G, Y=C/T, S=C/G)
# WRC/GYW = AID targeting motif (hotspot)
# SYC = coldspot
_IUPAC = {"W": "AT", "R": "AG", "Y": "CT", "S": "CG", "N": "ACGT",
           "A": "A", "T": "T", "G": "G", "C": "C"}

CLONE_METHODS = [
    "nt_cdr3", "aa_cdr3", "nt_cdr3_auto", "aa_cdr3_auto",
    "region_weighted", "hotspot_weighted",
]

CLONE_ENGINES = ["scipy", "mmseqs2"]

# MMseqs2 clusters raw sequences by alignment identity, so it can only stand in
# for the plain nucleotide-Hamming methods. The other methods define a custom
# distance (amino-acid, region- or hotspot-weighted) that MMseqs2 cannot express;
# requesting them together is rejected rather than silently downgraded to scipy.
MMSEQS_COMPATIBLE_METHODS = ("nt_cdr3", "nt_cdr3_auto")


def _count_non_acgt(seq: str) -> int:
    s = str(seq)
    return sum(1 for ch in s if ch not in ACGT)


# ---------------------------------------------------------------------------
# Translation helpers
# ---------------------------------------------------------------------------

def _translate_nt(seq: str) -> str:
    """Translate nucleotide sequence to amino acids (frame 1)."""
    aa = []
    s = seq.upper()
    for i in range(0, len(s) - 2, 3):
        codon = s[i:i + 3]
        if "N" in codon or "-" in codon or "." in codon:
            aa.append("X")
        else:
            aa.append(_CODON_TABLE.get(codon, "X"))
    return "".join(aa)


# ---------------------------------------------------------------------------
# Distance functions
# ---------------------------------------------------------------------------

def _is_hotspot(seq: str, pos: int) -> bool:
    """Check if position (0-based) is in WRC or GYW AID hotspot context."""
    s = seq.upper()
    n = len(s)
    # WRC: pos is the C (mutated position), check pos-2, pos-1, pos
    if pos >= 2:
        w, r, c = s[pos - 2], s[pos - 1], s[pos]
        if w in "AT" and r in "AG" and c == "C":
            return True
    # GYW: pos is the G (complement view), check pos, pos+1, pos+2
    if pos + 2 < n:
        g, y, w = s[pos], s[pos + 1], s[pos + 2]
        if g == "G" and y in "CT" and w in "AT":
            return True
    return False


def _is_coldspot(seq: str, pos: int) -> bool:
    """Check if position (0-based) is in SYC AID coldspot context."""
    s = seq.upper()
    n = len(s)
    if pos >= 2:
        ss, y, c = s[pos - 2], s[pos - 1], s[pos]
        if ss in "CG" and y in "CT" and c == "C":
            return True
    return False


def _hotspot_weighted_distance(seq_a: str, seq_b: str,
                               w_hot: float = 0.5,
                               w_cold: float = 1.5,
                               w_neutral: float = 1.0) -> float:
    """AID hotspot-aware weighted Hamming distance.

    Mismatches at AID hotspots are weighted down (likely SHM within clone),
    mismatches at coldspots are weighted up (likely different origin).

    Note: hotspot/coldspot context is evaluated on the two *observed* sequences
    rather than the germline (which is not available at this pairwise-distance
    step). A neighbouring mutation may therefore have erased the original motif;
    this is an accepted approximation for germline-free clone clustering.
    """
    a = seq_a.upper()
    b = seq_b.upper()
    length = min(len(a), len(b))
    if length == 0:
        return float("nan")

    weighted_mismatches = 0.0
    for i in range(length):
        if a[i] == b[i]:
            continue
        if _is_hotspot(a, i) or _is_hotspot(b, i):
            w = w_hot
        elif _is_coldspot(a, i) or _is_coldspot(b, i):
            w = w_cold
        else:
            w = w_neutral
        weighted_mismatches += w

    # Normalize by max possible weighted distance
    max_weight = length * w_neutral
    return weighted_mismatches / max_weight if max_weight > 0 else 0.0


def _region_weighted_distance(
    seq_a: str, seq_b: str,
    cdr_ranges: list[tuple[int, int]] | None = None,
    w_fwr: float = 2.0,
    w_cdr: float = 0.5,
) -> float:
    """Region-weighted distance over full V alignment.

    FWR mismatches weighted up (structural difference = different clone),
    CDR mismatches weighted down (SHM accumulation = same clone).

    Args:
        seq_a, seq_b: Full sequence_alignment strings.
        cdr_ranges: List of (start, end) 0-based half-open intervals for CDR regions.
            Default uses IMGT standard approximate CDR positions.
        w_fwr: Weight for FWR mismatches.
        w_cdr: Weight for CDR mismatches.
    """
    a = seq_a.upper()
    b = seq_b.upper()
    length = min(len(a), len(b))
    if length == 0:
        return float("nan")

    # IMGT standard CDR positions (0-based, approximate for ~312 nt alignment)
    if cdr_ranges is None:
        cdr_ranges = [
            (78, 114),    # CDR1: IMGT 79-114
            (165, 195),   # CDR2: IMGT 166-195
            (312, length), # CDR3: everything after FWR3 end (~pos 312)
        ]

    cdr_positions = set()
    for start, end in cdr_ranges:
        for p in range(start, min(end, length)):
            cdr_positions.add(p)

    weighted_mismatches = 0.0
    total_positions = 0
    for i in range(length):
        if a[i] == "." or b[i] == "." or a[i] == "-" or b[i] == "-":
            continue
        total_positions += 1
        if a[i] != b[i]:
            w = w_cdr if i in cdr_positions else w_fwr
            weighted_mismatches += w

    # Normalize: max possible = total_positions * max(w_fwr, w_cdr)
    norm_factor = total_positions * max(w_fwr, w_cdr)
    return weighted_mismatches / norm_factor if norm_factor > 0 else 0.0


# ---------------------------------------------------------------------------
# Pairwise distance matrix builders for each method
# ---------------------------------------------------------------------------

def _pairwise_dist_matrix(seqs: list[str], method: str,
                          full_seqs: list[str] | None = None,
                          **kwargs) -> np.ndarray:
    """Compute pairwise normalized distance matrix using the specified method.

    Args:
        seqs: Primary sequences (CDR3 nt for most methods).
        method: One of CLONE_METHODS.
        full_seqs: Full V-region alignments (for region_weighted).
    """
    n = len(seqs)
    dist = np.zeros((n, n), dtype=np.float64)

    if method in ("nt_cdr3", "nt_cdr3_auto"):
        # Vectorized Hamming (existing fast path)
        seq_len = len(seqs[0])
        arr = np.array([list(s) for s in seqs], dtype="<U1")
        for i in range(n - 1):
            diffs = (arr[i + 1:] != arr[i]).sum(axis=1) / seq_len
            dist[i, i + 1:] = diffs
            dist[i + 1:, i] = diffs
        return dist

    elif method in ("aa_cdr3", "aa_cdr3_auto"):
        aa_seqs = [_translate_nt(s) for s in seqs]
        if not aa_seqs:
            return dist
        aa_len = len(aa_seqs[0])
        if aa_len == 0:
            return dist
        arr = np.array([list(s) for s in aa_seqs], dtype="<U1")
        for i in range(n - 1):
            diffs = (arr[i + 1:] != arr[i]).sum(axis=1) / aa_len
            dist[i, i + 1:] = diffs
            dist[i + 1:, i] = diffs
        return dist

    elif method == "hotspot_weighted":
        w_hot = kwargs.get("w_hot", 0.5)
        w_cold = kwargs.get("w_cold", 1.5)
        for i in range(n - 1):
            for j in range(i + 1, n):
                d = _hotspot_weighted_distance(seqs[i], seqs[j],
                                               w_hot=w_hot, w_cold=w_cold)
                dist[i, j] = d
                dist[j, i] = d
        return dist

    elif method == "region_weighted":
        if full_seqs is None:
            raise ValueError("region_weighted requires full_seqs (sequence_alignment)")
        w_fwr = kwargs.get("w_fwr", 2.0)
        w_cdr = kwargs.get("w_cdr", 0.5)
        cdr_ranges = kwargs.get("cdr_ranges", None)
        for i in range(n - 1):
            for j in range(i + 1, n):
                d = _region_weighted_distance(full_seqs[i], full_seqs[j],
                                              cdr_ranges=cdr_ranges,
                                              w_fwr=w_fwr, w_cdr=w_cdr)
                dist[i, j] = d
                dist[j, i] = d
        return dist

    else:
        raise ValueError(f"Unknown method: {method}")


def _relabel_first_seen(raw_labels: Iterable[int]) -> List[int]:
    """Renumber cluster labels to 1..K in order of first appearance."""
    seen: Dict[int, int] = {}
    labels: List[int] = []
    for lab in raw_labels:
        if lab not in seen:
            seen[lab] = len(seen) + 1
        labels.append(seen[lab])
    return labels


def _hierarchical_cluster_labels(seqs: List[str], threshold: float, method: str = "single") -> List[int]:
    """Cluster equal-length sequences on normalized nucleotide Hamming distance.

    Thin wrapper that builds the ``nt_cdr3`` distance matrix and defers to
    ``_cluster_from_dist_matrix`` so the scipy linkage/cut semantics live in
    exactly one place (they define the clone boundary and must not drift).
    """
    n = len(seqs)
    if n == 0:
        return []
    if n == 1:
        return [1]
    dist = _pairwise_dist_matrix(seqs, "nt_cdr3")
    return _cluster_from_dist_matrix(dist, threshold, linkage_method=method)


def _mmseqs_cluster_labels(seqs: List[str], threshold: float) -> List[int]:
    """Cluster sequences using MMseqs2 easy-cluster.

    MMseqs2 uses --min-seq-id as *similarity* threshold, so we pass
    ``1 - threshold`` (our threshold is a *distance*).

    Returns labels in first-seen order (1..K), same contract as
    ``_hierarchical_cluster_labels``.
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
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            raise RuntimeError(
                f"mmseqs easy-cluster failed (exit {result.returncode}): "
                f"{result.stderr[-2000:]}")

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
    return _relabel_first_seen(labels_map.get(i, 0) for i in range(n))


@dataclass
class CloneResult:
    db_clust: pd.DataFrame | None
    db_fail: pd.DataFrame | None


def _cluster_from_dist_matrix(
    dist_matrix: np.ndarray,
    threshold: float,
    linkage_method: str = "single",
) -> List[int]:
    """Cluster from a precomputed distance matrix using hierarchical clustering."""
    from scipy.spatial.distance import squareform
    from scipy.cluster.hierarchy import linkage as scipy_linkage, fcluster

    n = dist_matrix.shape[0]
    if n == 0:
        return []
    if n == 1:
        return [1]

    condensed = squareform(dist_matrix, checks=False)
    Z = scipy_linkage(condensed, method=linkage_method)
    raw_labels = fcluster(Z, t=threshold, criterion="distance")
    return _relabel_first_seen(raw_labels)


def _cluster_one_group(
    grp_name: str,
    grp_df: pd.DataFrame,
    sequence_col: str,
    group_col: str,
    clone_col: str,
    threshold: float,
    maxmiss: int,
    engine: str = "scipy",
    linkage: str = "single",
    method: str = "nt_cdr3",
    full_seq_col: str | None = None,
    method_kwargs: dict | None = None,
) -> Tuple[str, pd.DataFrame | None, pd.DataFrame | None]:
    miss = grp_df[sequence_col].astype(str).map(_count_non_acgt)
    keep = miss <= maxmiss
    fail_df = grp_df.loc[~keep].copy()
    work_df = grp_df.loc[keep].copy()

    if work_df.empty:
        return grp_name, None, (fail_df if not fail_df.empty else None)

    seqs = work_df[sequence_col].astype(str).tolist()
    seq_lens = {len(s) for s in seqs}
    # R source of truth (bcr_infer_clone.R:80) enforces that every CDR3 in a
    # partition has identical length. All length-normalized distance methods
    # rely on seq_len == len(seqs[0]) in _pairwise_dist_matrix, so the check
    # must apply to every such method (nt/aa, including their _auto variants).
    # mmseqs2 performs its own alignment, so it is exempt.
    _LENGTH_SENSITIVE = ("nt_cdr3", "nt_cdr3_auto", "aa_cdr3", "aa_cdr3_auto")
    if len(seq_lens) != 1 and engine != "mmseqs2" and method in _LENGTH_SENSITIVE:
        raise ValueError(
            f"All sequences in a partition must have equal length; group={grp_name}, lengths={sorted(seq_lens)}"
        )

    kw = method_kwargs or {}

    # Get full sequences for region_weighted method
    full_seqs = None
    if method == "region_weighted" and full_seq_col and full_seq_col in work_df.columns:
        full_seqs = work_df[full_seq_col].astype(str).tolist()

    if engine == "mmseqs2":
        # define_clone_db rejects mmseqs2 for methods it cannot express, so
        # reaching here with anything else means a direct/mis-wired call.
        if method not in MMSEQS_COMPATIBLE_METHODS:
            raise ValueError(
                f"engine='mmseqs2' cannot compute method='{method}' "
                f"(supported: {list(MMSEQS_COMPATIBLE_METHODS)})"
            )
        labels = _mmseqs_cluster_labels(seqs, threshold=threshold)
    else:
        # Every scipy-engine method goes through one path: build the method's
        # distance matrix, then apply the single linkage/cut implementation.
        dist_matrix = _pairwise_dist_matrix(seqs, method, full_seqs=full_seqs, **kw)
        labels = _cluster_from_dist_matrix(dist_matrix, threshold, linkage_method=linkage)

    work_df[clone_col] = [f"{grp_name}_{lab}" for lab in labels]
    return grp_name, work_df, (fail_df if not fail_df.empty else None)


def _auto_threshold_for_method(db: pd.DataFrame, method: str,
                               sequence_column: str,
                               vjl_group_column: str,
                               full_seq_col: str | None = None,
                               **method_kwargs) -> float:
    """Estimate threshold automatically from the data for the given method.

    Computes per-group nearest-neighbor distances using the specified method,
    then finds the density valley between the within-clone and between-clone peaks.
    """
    from repseq.distance import estimate_threshold

    all_dists = []
    for _, grp_df in db.groupby(vjl_group_column, sort=False):
        seqs = grp_df[sequence_column].astype(str).tolist()
        if len(seqs) < 2:
            continue

        full_seqs = None
        if method == "region_weighted" and full_seq_col and full_seq_col in grp_df.columns:
            full_seqs = grp_df[full_seq_col].astype(str).tolist()

        dist_mtx = _pairwise_dist_matrix(seqs, method, full_seqs=full_seqs, **method_kwargs)
        # Exclude identical sequences, not merely the diagonal. Duplicates of
        # one molecule sit at distance 0 and would otherwise be every copy's
        # nearest neighbour, piling mass at 0 and pulling the density valley --
        # the threshold this function exists to find -- toward zero. The
        # distance-to-nearest definition this threshold is read against
        # excludes them too.
        dist_mtx = np.where(dist_mtx == 0, np.inf, dist_mtx)
        np.fill_diagonal(dist_mtx, np.inf)
        mins = dist_mtx.min(axis=1)
        mins = mins[np.isfinite(mins)]
        all_dists.extend(mins.tolist())

    if not all_dists:
        log.warning("No distances computed for auto threshold; falling back to 0.15")
        return 0.15

    result = estimate_threshold(all_dists)
    thr = result.threshold
    if np.isnan(thr):
        log.warning("Auto threshold estimation failed; falling back to 0.15")
        return 0.15

    log.info("Auto threshold estimated: %.4f (method=%s, n_distances=%d)", thr, method, len(all_dists))
    return thr


def define_clone_db(
    db: pd.DataFrame,
    sequence_column: str = "cdr3",
    vjl_group_column: str = "vjl_group",
    clone_column: str = "clone_id",
    threshold: float | str = 0.15,
    maxmiss: int = 0,
    linkage: str = "single",
    parallel: bool = False,
    nproc: int = 1,
    engine: str = "scipy",
    method: str = "nt_cdr3",
    full_seq_col: str | None = None,
    method_kwargs: dict | None = None,
) -> CloneResult:
    """
    Python port of defineCloneDb from old/bcr_infer_clone.R.

    Args:
        engine: Clustering engine. "scipy" (default) uses scipy single-linkage
                hierarchical clustering. "mmseqs2" uses MMseqs2 easy-cluster.
        method: Distance method. Only `nt_cdr3` matches the R source of truth;
            the rest are Python-only extensions not present in the R original.
            One of:
            - nt_cdr3: Nucleotide Hamming on CDR3 (default, classic 0.15) [R parity]
            - aa_cdr3: Amino acid Hamming on CDR3 (ignores silent mutations) [extension]
            - nt_cdr3_auto: nt_cdr3 with auto threshold from DTN density [extension]
            - aa_cdr3_auto: aa_cdr3 with auto threshold [extension]
            - region_weighted: FWR/CDR weighted distance on full alignment [extension]
            - hotspot_weighted: AID hotspot-aware weighted Hamming on CDR3 [extension]
        full_seq_col: Column containing full V-region alignment
            (required for region_weighted method).
        method_kwargs: Extra keyword arguments passed to distance functions.
            - hotspot_weighted: w_hot (float), w_cold (float)
            - region_weighted: w_fwr (float), w_cdr (float), cdr_ranges (list)
    Notes:
    - scipy engine supports `linkage="single"` only.
    - mmseqs2 engine uses connected-component clustering (similar to single-linkage).
    - For *_auto methods, threshold is computed from DTN density valley.
    - Returned tables are concatenated across all partitions.
    """
    if method not in CLONE_METHODS:
        raise ValueError(f"method must be one of {CLONE_METHODS}, got '{method}'")
    if engine not in CLONE_ENGINES:
        raise ValueError(f"engine must be one of {CLONE_ENGINES}, got '{engine}'")
    # Reject rather than silently fall back to scipy: the engine choice changes
    # the clustering algorithm, so quietly ignoring it would hand back clones
    # that don't match what the caller asked for.
    if engine == "mmseqs2" and method not in MMSEQS_COMPATIBLE_METHODS:
        raise ValueError(
            f"engine='mmseqs2' supports only method in {list(MMSEQS_COMPATIBLE_METHODS)}, "
            f"got method='{method}'. MMseqs2 clusters by alignment identity and "
            f"cannot express this method's custom distance; use engine='scipy'."
        )
    valid_linkage = {"single", "complete", "average"}
    if engine == "scipy" and linkage not in valid_linkage:
        raise ValueError(f"linkage must be one of {valid_linkage}, got '{linkage}'")
    for col in (sequence_column, vjl_group_column):
        if col not in db.columns:
            raise ValueError(f"Missing required column: {col}")
    if method == "region_weighted" and (not full_seq_col or full_seq_col not in db.columns):
        raise ValueError(
            f"region_weighted requires full_seq_col (sequence_alignment) column in db. "
            f"Got full_seq_col={full_seq_col!r}"
        )

    kw = method_kwargs or {}

    # Auto threshold methods
    if method.endswith("_auto"):
        base_method = method.replace("_auto", "")
        threshold = _auto_threshold_for_method(
            db, base_method, sequence_column, vjl_group_column,
            full_seq_col=full_seq_col, **kw,
        )
        log.info("Using auto threshold=%.4f for method=%s", threshold, method)
        # Use the base method for actual clustering
        effective_method = base_method
    else:
        threshold = float(threshold)
        effective_method = method

    if not (0 <= float(threshold) <= 1):
        raise ValueError("threshold must be in [0, 1].")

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
            linkage,
            effective_method,
            full_seq_col,
            kw,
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


# ---------------------------------------------------------------------------
# Heavy -> light clone propagation (single-cell "propagate" clone mode)
# ---------------------------------------------------------------------------

# Heavy-only distance columns that are copied over as empty placeholders so the
# light table keeps a schema compatible with the heavy table.
_LIGHT_PLACEHOLDER_COLUMNS = ("dist_nearest", "cross_dist_nearest")


@dataclass
class PropagateResult:
    """Light-chain rows after inheriting clone assignments from heavy chains.

    Unlike :class:`CloneResult` (whose fields are ``None`` when empty), both
    frames here are always DataFrames — possibly empty — so callers never need
    a ``None`` check before using them.
    """
    db_light: pd.DataFrame      # light rows that had a heavy counterpart
    db_light_fail: pd.DataFrame  # light rows with no heavy in the same cell


def propagate_clones_to_light(
    db_heavy: pd.DataFrame,
    db_light: pd.DataFrame,
    col_cell: str = "cell_id",
    col_clone: str = "clone_id",
    col_vjl_group: str = "vjl_group",
) -> PropagateResult:
    """Copy heavy-chain clone assignments onto the light chains of the same cell.

    This is the ``clone_mode="propagate"`` step for single-cell data: clones are
    defined on the heavy chain only, then each light chain inherits the clone of
    the heavy chain sharing its ``cell_id``. A cell may carry several heavy
    contigs; the highest-UMI one is treated as the real BCR so the light chain
    does not inherit an arbitrary file-order pick.

    Light chains whose cell has no heavy counterpart are *not* silently dropped —
    they are returned separately in ``db_light_fail`` so callers can record them.

    Raises:
        ValueError: if ``col_cell`` is missing from either table. Propagation is
            defined per cell, so without it the request cannot be honoured, and
            failing here beats silently emitting no light output at all.
    """
    missing_in = [
        name for name, frame in (("heavy", db_heavy), ("light", db_light))
        if col_cell not in frame.columns
    ]
    if missing_in:
        raise ValueError(
            f"propagate requires the cell column {col_cell!r} in both tables; "
            f"missing from: {', '.join(missing_in)}. Propagate mode applies to "
            f"single-cell data only — use clone_mode='heavy' for bulk."
        )

    # Rows without a cell barcode cannot take part in cell-based pairing. A
    # subject may pool bulk and single-cell samples, and bulk rows carry no
    # cell_id: if they were left in, every barcode-less light row would match
    # every barcode-less heavy row (NaN == NaN under isin/drop_duplicates) and
    # inherit one arbitrary bulk clone. They are reported as unpaired instead.
    heavy_celled = db_heavy[db_heavy[col_cell].notna()]
    light_has_cell = db_light[col_cell].notna()

    # One cell can have multiple heavy contigs; keep the dominant (highest-UMI)
    # one so the light inherits the real BCR's clone.
    umi_vals, umi_col = resolve_umi_counts(heavy_celled)
    if umi_col is None:
        # Without UMI, picking a "dominant" contig among 2+ candidates would
        # depend on input row order, not biology (the same defect this fixed
        # in qc.py's chain selection). A single candidate is unambiguous
        # either way, so only cells with a real choice to make are an error.
        dup_counts = heavy_celled[col_cell].value_counts()
        ambiguous = dup_counts[dup_counts > 1]
        if len(ambiguous):
            raise ValueError(
                f"propagate: no usable UMI/count column (looked for "
                f"{', '.join(UMI_COUNT_COLUMNS)}), and {len(ambiguous)} cell(s) "
                f"have more than one heavy contig (e.g. "
                f"{ambiguous.index[:5].tolist()}) -- picking one would depend "
                f"on input row order, not the true dominant receptor. Provide "
                f"a UMI/count column, or resolve upstream to one heavy contig "
                f"per cell."
            )
        ranked_heavy = heavy_celled
    else:
        ranked_heavy = heavy_celled.assign(_umi=umi_vals).sort_values(
            "_umi", ascending=False, kind="stable"
        ).drop(columns="_umi")
    heavy_dedup = ranked_heavy.drop_duplicates(subset=col_cell, keep="first")
    cell_to_clone = heavy_dedup.set_index(col_cell)[[col_clone, col_vjl_group]].to_dict("index")

    has_heavy = light_has_cell & db_light[col_cell].isin(cell_to_clone)
    light_fail = db_light[~has_heavy].copy()
    light_pass = db_light[has_heavy].copy()

    light_pass[col_clone] = light_pass[col_cell].map(
        lambda c: cell_to_clone.get(c, {}).get(col_clone, ""))
    light_pass[col_vjl_group] = light_pass[col_cell].map(
        lambda c: cell_to_clone.get(c, {}).get(col_vjl_group, ""))

    # Keep the light table schema-compatible with heavy (these are heavy-only).
    for dc in _LIGHT_PLACEHOLDER_COLUMNS:
        if dc in db_heavy.columns and dc not in light_pass.columns:
            light_pass[dc] = pd.NA

    return PropagateResult(db_light=light_pass, db_light_fail=light_fail)

