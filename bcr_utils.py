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
    """For each sequence, find the minimum Hamming distance to any other sequence."""
    n = len(seqs)
    if n == 0:
        return np.array([], dtype=float)
    if n == 1:
        return np.array([np.nan], dtype=float)
    out = np.full(n, np.inf, dtype=float)
    for i in range(n - 1):
        for j in range(i + 1, n):
            d = norm_hamming(str(seqs[i]), str(seqs[j]))
            if np.isfinite(d):
                if d < out[i]:
                    out[i] = d
                if d < out[j]:
                    out[j] = d
    out[np.isinf(out)] = np.nan
    return out
