#!/usr/bin/env python3
"""Shared utility functions for BCR/TCR pipeline modules."""

from __future__ import annotations
from typing import Sequence
import numpy as np

ACGT = set("ACGT")


def parse_bool(val) -> bool:
    """Parse a string as boolean. Accepts true/t/1/yes/y (case-insensitive)."""
    return str(val).strip().lower() in {"true", "t", "1", "yes", "y"}


def norm_hamming(a: str, b: str) -> float:
    """Normalized Hamming distance between two sequences."""
    if len(a) != len(b):
        m = min(len(a), len(b))
        if m == 0:
            return float("nan")
        return float(sum(x != y for x, y in zip(a[:m], b[:m])) / m)
    if len(a) == 0:
        return float("nan")
    return float(sum(x != y for x, y in zip(a, b)) / len(a))


def pairwise_nearest(seqs: Sequence[str]) -> np.ndarray:
    """For each sequence, find the minimum Hamming distance to any other sequence.

    Uses numpy vectorized character comparison when sequences are equal length,
    falling back to scalar loop otherwise.
    """
    n = len(seqs)
    if n == 0:
        return np.array([], dtype=float)
    if n == 1:
        return np.array([np.nan], dtype=float)

    # Check if all sequences have equal length (common case for aligned seqs)
    str_seqs = [str(s) for s in seqs]
    lengths = [len(s) for s in str_seqs]
    if len(set(lengths)) == 1 and lengths[0] > 0:
        return _pairwise_nearest_vectorized(str_seqs, lengths[0])

    # Fallback: scalar loop for unequal-length sequences
    out = np.full(n, np.inf, dtype=float)
    for i in range(n - 1):
        for j in range(i + 1, n):
            d = norm_hamming(str_seqs[i], str_seqs[j])
            if np.isfinite(d):
                if d < out[i]:
                    out[i] = d
                if d < out[j]:
                    out[j] = d
    out[np.isinf(out)] = np.nan
    return out


def _pairwise_nearest_vectorized(seqs: list[str], seq_len: int) -> np.ndarray:
    """Vectorized pairwise nearest for equal-length sequences.

    Encodes sequences as uint8 matrix and uses numpy broadcasting
    to compute all pairwise Hamming distances.
    """
    n = len(seqs)
    # Encode as uint8 matrix (n x seq_len)
    mat = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(n, seq_len)

    # For small n, compute full pairwise matrix via broadcasting
    # For large n, use chunked approach to limit memory
    CHUNK_THRESHOLD = 2000  # ~2000^2 * seq_len bytes manageable
    out = np.full(n, np.inf, dtype=np.float64)

    if n <= CHUNK_THRESHOLD:
        # (n, 1, L) != (1, n, L) -> (n, n, L) -> sum over L -> (n, n)
        diffs = (mat[:, np.newaxis, :] != mat[np.newaxis, :, :]).sum(axis=2)
        dist = diffs.astype(np.float64) / seq_len
        np.fill_diagonal(dist, np.inf)
        out = dist.min(axis=1)
    else:
        # Chunked: process rows in blocks to limit memory
        for start in range(0, n, CHUNK_THRESHOLD):
            end = min(start + CHUNK_THRESHOLD, n)
            chunk = mat[start:end]  # (chunk_size, L)
            # Distance from chunk to all sequences
            diffs = (chunk[:, np.newaxis, :] != mat[np.newaxis, :, :]).sum(axis=2)
            dist = diffs.astype(np.float64) / seq_len
            # Mask self-distances
            for ci, ri in enumerate(range(start, end)):
                dist[ci, ri] = np.inf
            chunk_min = dist.min(axis=1)
            out[start:end] = np.minimum(out[start:end], chunk_min)
            # Also update the "column" minimums for all rows
            col_min = dist.min(axis=0)
            out = np.minimum(out, col_min)

    out[np.isinf(out)] = np.nan
    return out
