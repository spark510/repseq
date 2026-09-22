#!/usr/bin/env python3
"""Partition sequences into VJL groups.

Port of GenePartitioner from bcr_native_ops.py.
Approximates alakazam::groupGenes() behavior.

V/J calls are normalized to the *gene* level before grouping (alleles dropped
and TRAV/DV dual-use annotations resolved to the locus-appropriate gene).

Ambiguous, comma-separated calls are handled the way ``groupGenes(first=FALSE)``
does in R: a call lists *candidate* genes, and two sequences belong to the same
VJL group if they share at least one V gene AND at least one J gene AND have the
same junction length. This is a transitive (union-find) relationship, not a
"take the first gene" collapse, which would over-split clones.
"""

from __future__ import annotations

import re
from typing import List, Optional

import pandas as pd

# IMGT "D" (duplicate/distal) designation, e.g. IGKV1D-8, IGHV1-69D, IGKV2D-30.
# alakazam::groupGenes uses getGene(strip_d=TRUE) by default, which removes this
# "D" so duplicate genes group together (IGKV1D-8 == IGKV1-8). bcr_partition.R
# relies on that default, so partitioning must strip it too. (Note: bcr_vj.R
# uses strip_d=FALSE, so VJ-usage tabulation in vj.py intentionally does NOT.)
_STRIP_D_RE = re.compile(r"(?<=\d)D(?=-|$)")


def _strip_d(gene: str) -> str:
    return _STRIP_D_RE.sub("", gene)


def _normalize_one(token: str, locus: Optional[str] = None,
                   strip_d: bool = True) -> str:
    """Normalize a single (non-ambiguous) gene token to gene level."""
    s = token.strip()
    if not s:
        return ""

    # TRAV/DV dual-use gene resolution.
    if "/DV" in s.upper():
        # e.g. 'TRAV14D-3/DV8*06' -> trav='TRAV14D-3', dv='DV8'
        slash_parts = s.split("/")
        if locus and str(locus).upper() == "TRD":
            gene = "TR" + slash_parts[1].split("*")[0]   # 'DV8' -> 'TRDV8'
        else:
            gene = slash_parts[0]                         # 'TRAV14D-3'
        gene = gene.split("*")[0]
        return _strip_d(gene) if strip_d else gene

    # Drop allele suffix, then optionally strip the IMGT "D" designation.
    gene = s.split("*")[0]
    return _strip_d(gene) if strip_d else gene


def normalize_gene_set(call: str, locus: Optional[str] = None) -> List[str]:
    """Normalize a V/J gene call into the set of candidate genes (gene level).

    Handles ambiguous, comma-separated calls by returning *all* candidate
    genes (order-preserving, de-duplicated), e.g.
    'TRBV12-3*01,TRBV12-4*01' -> ['TRBV12-3', 'TRBV12-4'].
    Alleles are dropped and TRAV/DV dual-use genes resolved via ``locus``.

    Empty / NA input maps to an empty list.
    """
    s = str(call).strip()
    if not s or s.upper() in {"NA", "NONE", "NAN"}:
        return []

    genes: List[str] = []
    seen = set()
    for tok in s.split(","):
        g = _normalize_one(tok, locus)
        if g and g not in seen:
            seen.add(g)
            genes.append(g)
    return genes


def normalize_gene(call: str, locus: Optional[str] = None) -> str:
    """Normalize a V/J gene call to a single gene-level identifier.

    Returns the first candidate gene (see :func:`normalize_gene_set`). Kept for
    callers that need a single representative gene (e.g. the per-cell signature
    in heavy-light mode); transitive ambiguous grouping uses
    :func:`normalize_gene_set` instead.
    """
    genes = normalize_gene_set(call, locus)
    return genes[0] if genes else ""


def _transitive_vjl_labels(v_sets, j_sets, lengths) -> List[int]:
    """Assign a group label per row via union-find (groupGenes first=FALSE).

    Two rows are linked iff they share >=1 V gene AND >=1 J gene AND have equal
    junction length. The relation is made transitive: e.g. if A links B and B
    links C, then A, B, C share one group even if A and C do not link directly.

    Returns a list of integer root labels (one per input row).
    """
    n = len(lengths)
    parent = list(range(n))

    def find(x):
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:
            parent[x], x = root, parent[x]
        return root

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)

    # Bucket each row under every (length, V token, J token) combination it
    # carries. Two rows land in a common bucket exactly when they share a V gene
    # AND a J gene AND a junction length — the direct-link condition — so
    # unioning within buckets yields the transitive closure of that relation.
    #
    # Doing V and J in two separate passes would be wrong: a row bridging two
    # V-disjoint rows (ambiguous calls like "IGHV1-2,IGHV3-7" are common in
    # IgBLAST output) would merge them into one V-component, after which a
    # shared J alone is enough to group rows that share no V gene at all.
    from collections import defaultdict

    vj_token_rows = defaultdict(list)
    for i in range(n):
        for v in v_sets[i]:
            for j in j_sets[i]:
                vj_token_rows[(lengths[i], v, j)].append(i)

    for rows in vj_token_rows.values():
        first = rows[0]
        for r in rows[1:]:
            union(first, r)

    return [find(i) for i in range(n)]


def partition_by_vjl(
    df: pd.DataFrame,
    col_v: str = "v_call",
    col_j: str = "j_call",
    col_seq: str = "cdr3",
    col_junc_len: Optional[str] = None,
    col_cell: Optional[str] = None,
    col_locus: Optional[str] = None,
    heavy_light: bool = False,
) -> pd.DataFrame:
    """Assign VJL group labels based on V gene, J gene, and junction length.

    In non-heavy_light mode: groups by normalized V | normalized J | length.
    In heavy_light mode: groups by per-cell signature of all chain rows.

    V/J calls are normalized to gene level via :func:`normalize_gene`.
    Junction length is taken from ``col_junc_len`` when that column is present,
    otherwise computed from ``len(col_seq)``.

    Returns dataframe with 'vjl_group' column added.
    """
    out = df.copy()

    for c in (col_v, col_j, col_seq):
        if c not in out.columns:
            raise ValueError(f"Missing column: {c}")

    # Junction length: prefer a precomputed column, fall back to sequence length.
    if col_junc_len and col_junc_len in out.columns:
        seq_len = pd.to_numeric(out[col_junc_len], errors="coerce").fillna(
            out[col_seq].astype(str).str.len()
        ).astype(int)
    else:
        seq_len = out[col_seq].astype(str).str.len()

    locus_vals = out[col_locus] if (col_locus and col_locus in out.columns) else None

    def _norm_set_col(col):
        if locus_vals is not None:
            return [normalize_gene_set(v, loc) for v, loc in zip(out[col], locus_vals)]
        return [normalize_gene_set(v) for v in out[col]]

    v_sets = _norm_set_col(col_v)
    j_sets = _norm_set_col(col_j)

    if not heavy_light:
        # groupGenes(first=FALSE): rows belong to the same VJL group if they
        # share >=1 V gene AND >=1 J gene AND have equal junction length.
        # Transitive across rows -> union-find within each length bin.
        lengths = list(seq_len)
        labels = _transitive_vjl_labels(v_sets, j_sets, lengths)
        code = pd.factorize(pd.Series(labels), sort=False)[0] + 1
        out["vjl_group"] = "G" + pd.Series(code, index=out.index).astype(str)
        return out

    # Heavy-light mode: need cell_id and locus
    if not col_cell or col_cell not in out.columns:
        raise ValueError(f"Missing cell column for heavyLight partition: {col_cell}")
    if not col_locus or col_locus not in out.columns:
        raise ValueError(f"Missing locus column for heavyLight partition: {col_locus}")

    # Rows without a cell barcode have no per-cell signature. groupby() drops
    # them, .map() then yields NaN and factorize collapses every one of them
    # into a single group regardless of V/J/length — silently clustering
    # unrelated bulk sequences as one clone. This happens when a subject pools
    # bulk and single-cell samples, so refuse instead of guessing.
    n_missing = int(out[col_cell].isna().sum())
    if n_missing:
        raise ValueError(
            f"heavyLight (clone_mode='hl') partition requires {col_cell} on every row, "
            f"but {n_missing}/{len(out)} rows have none — typically bulk samples pooled "
            f"with single-cell samples under one subject. Use clone_mode='heavy' (or "
            f"'propagate', which pairs only the barcoded rows) for such subjects."
        )

    # Per-cell signature uses a single representative gene per chain.
    v_norm = pd.Series([s[0] if s else "" for s in v_sets], index=out.index)
    j_norm = pd.Series([s[0] if s else "" for s in j_sets], index=out.index)
    norm_v_map = dict(zip(out.index, v_norm))
    norm_j_map = dict(zip(out.index, j_norm))
    len_map = dict(zip(out.index, seq_len))

    sig_per_cell = {}
    for cell, sub in out.groupby(col_cell, sort=False):
        triples = []
        for idx, r in sub.iterrows():
            triples.append((
                str(r.get(col_locus, "")),
                norm_v_map[idx],
                norm_j_map[idx],
                int(len_map[idx]),
            ))
        triples.sort()
        sig_per_cell[cell] = repr(triples)

    sig_series = out[col_cell].map(sig_per_cell)
    code = pd.factorize(sig_series, sort=False)[0] + 1
    out["vjl_group"] = "G" + pd.Series(code, index=out.index).astype(str)
    return out
