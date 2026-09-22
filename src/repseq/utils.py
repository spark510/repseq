#!/usr/bin/env python3
"""Shared utility functions for BCR/TCR pipeline modules."""

from __future__ import annotations
import os
import re
from pathlib import Path
from typing import TYPE_CHECKING, Iterable, Optional, Sequence
import numpy as np

if TYPE_CHECKING:  # pandas is a hard dependency; imported lazily to keep this
    import pandas as pd  # module importable from lightweight contexts.

ACGT = set("ACGT")


def read_airr_table(path, **kwargs) -> "pd.DataFrame":
    """Read an AIRR table, picking the delimiter from the file extension.

    The pipeline emits both TSV (per-stage output) and CSV (the combined
    mutation table), so a hardcoded ``sep="\\t"`` reads a CSV as a single
    unnamed column and every downstream lookup then fails with a confusing
    "column 'clone_id' not in data". Extension decides; anything unknown falls
    back to pandas' own sniffing.
    """
    import pandas as pd

    name = str(path).lower()
    if name.endswith((".csv", ".csv.gz")):
        sep = ","
    elif name.endswith((".tsv", ".tab", ".txt", ".tsv.gz", ".tab.gz", ".txt.gz")):
        sep = "\t"
    else:
        sep = None          # let pandas sniff
    kwargs.setdefault("low_memory", False)
    if sep is None:
        kwargs.pop("low_memory", None)      # not supported by the python engine
        return pd.read_csv(path, sep=None, engine="python", **kwargs)
    return pd.read_csv(path, sep=sep, **kwargs)


def write_airr_table(df: "pd.DataFrame", path, **kwargs) -> None:
    """Write an AIRR table, picking the delimiter from the file extension.

    The mirror of :func:`read_airr_table`. Writing tab-separated data to a
    ``.csv`` path (or vice versa) produces a file that neither this package nor
    pandas' defaults can read back -- and when the tool defaults to overwriting
    its own input, it destroys the source table.
    """
    name = str(path).lower()
    if name.endswith((".csv", ".csv.gz")):
        sep = ","
    else:
        sep = "\t"
    kwargs.setdefault("index", False)
    df.to_csv(path, sep=sep, **kwargs)


def write_or_remove_output(df: Optional["pd.DataFrame"], path, **kwargs) -> Optional[str]:
    """Write ``df`` to ``path``, or remove a stale file there when it's empty/None.

    A pipeline step that legitimately produces zero output rows must not
    leave an *earlier* run's file sitting at the same deterministic path --
    a downstream stage reading that path (or a glob over the directory)
    would then mistake the previous run's result for this one's. Writes
    atomically (temp file + ``os.replace``) so a reader never observes a
    half-written file either.

    Args:
        df: the table to write, or ``None``/empty to signal "no output".
        path: destination path. Delimiter is picked from its extension
            (see :func:`write_airr_table`).
        **kwargs: forwarded to :func:`write_airr_table`.

    Returns:
        ``str(path)`` if a file was written, ``None`` if nothing was written
        (and any stale file at ``path`` was removed).
    """
    path = Path(path)
    if df is not None and len(df) > 0:
        tmp = path.with_name(path.name + ".tmp")
        write_airr_table(df, tmp, **kwargs)
        os.replace(tmp, path)
        return str(path)
    if path.exists():
        path.unlink()
    return None


# Trailing '_contig_N' (Cell Ranger / IgBLAST contig suffix).
_CONTIG_SUFFIX = re.compile(r"_contig_\d+$")


def parse_bool(val) -> bool:
    """Parse a string as boolean. Accepts true/t/1/yes/y (case-insensitive)."""
    return str(val).strip().lower() in {"true", "t", "1", "yes", "y"}


# Per-sequence abundance columns, most trustworthy first. io.py normalizes
# vendor names onto these: "umis"/"Molecule_Count" -> umi_count (true UMI
# counts) and "reads"/"Read_Count" -> consensus_count (READ counts, not UMIs).
# Ranking contigs by reads over-weights sequencing depth, so real UMI columns
# come first. Kept in one place because both cell-level QC (qc.py) and heavy->
# light propagation (clone.py) must agree on which contig is a cell's dominant one.
UMI_COUNT_COLUMNS = ("umi_count", "umis", "duplicate_count", "consensus_count")


def resolve_umi_counts(df: "pd.DataFrame", preferred: Optional[str] = None):
    """Per-row abundance used to pick a cell's dominant contig.

    Tries ``preferred`` first (an explicit caller override), then
    :data:`UMI_COUNT_COLUMNS`, skipping any column that holds no usable numbers —
    a non-numeric column would otherwise coerce to all-zeros and silently turn
    "keep the highest-UMI contig" into "keep whichever came first in the file".

    Returns:
        ``(series, column_name)``. ``column_name`` is ``None`` when no usable
        column exists, in which case the series is all zeros and the caller
        should warn that contig ranking is arbitrary.
    """
    import pandas as pd

    seen: list[str] = []
    for col in ([preferred] if preferred else []) + list(UMI_COUNT_COLUMNS):
        if not col or col in seen:
            continue
        seen.append(col)
        if col not in df.columns:
            continue
        vals = pd.to_numeric(df[col], errors="coerce")
        if vals.notna().any():
            return vals.fillna(0), col
    return pd.Series(0.0, index=df.index), None


def require_columns(df: "pd.DataFrame", columns: Iterable[str],
                    context: str = "") -> None:
    """Raise ValueError if any of ``columns`` is absent from ``df``.

    The message lists what is missing *and* what is available, since the usual
    cause is an upstream step writing a differently-named column.

    Args:
        df: Table to check.
        columns: Column names that must be present. ``None``/empty entries are
            ignored so optional column arguments can be passed straight through.
        context: Optional prefix identifying the caller, e.g. ``"vj_usage"``.
    """
    missing = [c for c in columns if c and c not in df.columns]
    if missing:
        prefix = f"{context}: " if context else ""
        raise ValueError(
            f"{prefix}missing required column(s): {', '.join(map(str, missing))}. "
            f"Available: {', '.join(map(str, df.columns))}"
        )


def safe_int(val, default: int = 0) -> int:
    """int(val), or ``default`` when the value is missing/unparseable."""
    try:
        return int(val)
    except (TypeError, ValueError):
        return default


def safe_float(val, default: float = 0.0) -> float:
    """float(val), or ``default`` when the value is missing/unparseable."""
    try:
        return float(val)
    except (TypeError, ValueError):
        return default


def cell_id_from_seq_id(seq_id, prefix: Optional[str] = None) -> str:
    """Cell barcode from a Cell Ranger / IgBLAST contig (sequence) id.

    Strips a trailing ``_contig_N`` and keeps the rest as the barcode. Works
    regardless of whether the barcode ends in ``-1`` or already carries a sample
    prefix (unlike an anchored ``[ACGT]+-\\d+`` match, which fails on those).
    Optionally prepends ``{prefix}_`` so barcodes are unique across pooled samples.
    """
    bc = _CONTIG_SUFFIX.sub("", str(seq_id))
    return f"{prefix}_{bc}" if prefix else bc


def norm_hamming(a: str, b: str) -> float:
    """Normalized Hamming distance between two EQUAL-LENGTH sequences.

    Returns NaN for unequal lengths -- Hamming distance is undefined there.
    This previously truncated to the shorter sequence, which silently reported
    a *prefix* match as perfect identity: a 12-nt sequence against a 24-nt one
    sharing its first 12 nt scored 0.0, i.e. "same clone". Both shazam's
    ``pairwiseDist`` and this package's own clone step refuse unequal lengths
    (``clone.py`` asserts one length per group, mirroring the R reference's
    ``stopifnot(length(unique(stri_length(curJuncs))) == 1)``), so returning
    NaN -- "no comparable neighbour" -- is the honest answer and lets callers
    surface it instead of acting on a fabricated zero.
    """
    if len(a) != len(b) or len(a) == 0:
        return float("nan")
    return float(sum(x != y for x, y in zip(a, b)) / len(a))


def pairwise_nearest(seqs: Sequence[str], exclude_identical: bool = False) -> np.ndarray:
    """For each sequence, the minimum Hamming distance to another sequence.

    With ``exclude_identical=True`` the nearest *non-identical* sequence is used
    (distance 0 neighbours are ignored), matching shazam::distToNearest which
    deduplicates identical sequences before computing the nearest neighbour and
    returns NaN when a sequence has no distinct neighbour. Uses numpy vectorized
    character comparison when sequences are equal length.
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
        return _pairwise_nearest_vectorized(str_seqs, lengths[0], exclude_identical)

    # Fallback: scalar loop for unequal-length sequences
    out = np.full(n, np.inf, dtype=float)
    for i in range(n - 1):
        for j in range(i + 1, n):
            d = norm_hamming(str_seqs[i], str_seqs[j])
            if np.isfinite(d) and (not exclude_identical or d > 0):
                if d < out[i]:
                    out[i] = d
                if d < out[j]:
                    out[j] = d
    out[np.isinf(out)] = np.nan
    return out


def _pairwise_nearest_vectorized(seqs: list[str], seq_len: int,
                                 exclude_identical: bool = False) -> np.ndarray:
    """Vectorized pairwise nearest for equal-length sequences.

    Encodes sequences as uint8 matrix and uses numpy broadcasting
    to compute all pairwise Hamming distances. With ``exclude_identical`` all
    zero-distance pairs (identical sequences) are masked, so the result is the
    nearest *non-identical* distance (NaN if none).
    """
    n = len(seqs)
    # Encode as uint8 matrix (n x seq_len)
    mat = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(n, seq_len)

    # For small n, compute full pairwise matrix via broadcasting
    # For large n, use chunked approach to limit memory
    CHUNK_THRESHOLD = 2000  # ~2000^2 * seq_len bytes manageable
    out = np.full(n, np.inf, dtype=np.float64)

    def _mask(dist):
        if exclude_identical:
            dist[dist == 0.0] = np.inf  # ignore self and identical neighbours
        return dist

    if n <= CHUNK_THRESHOLD:
        # (n, 1, L) != (1, n, L) -> (n, n, L) -> sum over L -> (n, n)
        diffs = (mat[:, np.newaxis, :] != mat[np.newaxis, :, :]).sum(axis=2)
        dist = diffs.astype(np.float64) / seq_len
        np.fill_diagonal(dist, np.inf)
        dist = _mask(dist)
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
            dist = _mask(dist)
            chunk_min = dist.min(axis=1)
            out[start:end] = np.minimum(out[start:end], chunk_min)
            # Also update the "column" minimums for all rows
            col_min = dist.min(axis=0)
            out = np.minimum(out, col_min)

    out[np.isinf(out)] = np.nan
    return out
