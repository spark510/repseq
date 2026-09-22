#!/usr/bin/env python3
"""V-J gene usage tabulation.

Port of old/bcr_vj.R tabulate_vj() function.
"""

from __future__ import annotations

import re
from typing import Optional, Sequence

import numpy as np
import pandas as pd


def get_gene(segment_call: str, sep: str = ",") -> str:
    """Extract gene name from allele call (drop allele, keep gene).

    E.g. 'IGHV3-23*01' -> 'IGHV3-23'
         'IGHV3-23*01,IGHV3-23*02' -> 'IGHV3-23'
    Does NOT strip D-suffix genes (IGHV3-43D != IGHV3-43).
    """
    calls = segment_call.split(sep)
    genes = []
    for c in calls:
        c = c.strip()
        if "*" in c:
            genes.append(c.split("*")[0])
        else:
            genes.append(c)
    unique_genes = sorted(set(genes))
    return sep.join(unique_genes)


# Values that mean "no call" once a call column has been stringified. ``str(np.nan)``
# is ``"nan"``, which otherwise survives :func:`get_gene` and becomes a real gene.
_MISSING_CALLS = {"", "nan", "none", "na", "n/a", "<na>", "no_contig", "."}


def get_primary_gene(segment_call, sep: str = ",") -> Optional[str]:
    """Gene name of the *primary* (first) allele call only, or ``None`` if missing.

    Unlike :func:`get_gene`, an ambiguous call is **not** turned into a composite
    label: ``'IGHV3-23*01,IGHV3-23D*01'`` -> ``'IGHV3-23'`` (not
    ``'IGHV3-23,IGHV3-23D'``). This mirrors dandelion's pseudobulk feature space
    (``base/tools/_trajectory.py``), which keeps one call per contig
    (``x.split("|")[0]``; for comma-separated AIRR calls that is the first
    element) so that ambiguity cannot invent extra gene features.

    Missing calls (``None``/``NaN``/``''``/``'None'``/``'No_contig'``) return
    ``None`` so callers can *exclude* them from a feature space instead of
    creating a bogus ``nan`` gene.
    """
    if segment_call is None:
        return None
    try:
        if pd.isna(segment_call):
            return None
    except (TypeError, ValueError):  # arrays / unhashables: not a scalar NA
        pass
    first = str(segment_call).split(sep)[0].strip()
    if first.lower() in _MISSING_CALLS:
        return None
    gene = first.split("*")[0] if "*" in first else first
    gene = gene.strip()
    return gene or None


def _resolve_genes(values: pd.Series, primary_only: bool, sep: str) -> pd.Series:
    """Map a call column to gene names, honouring the ``primary_only`` policy."""
    if primary_only:
        return values.map(lambda x: get_primary_gene(x, sep))
    genes = values.apply(lambda x: get_gene(str(x), sep))
    # ``get_gene`` happily returns "nan"/"" for a missing call; normalise those to
    # None so both policies agree on what "no gene" means.
    return genes.mask(genes.astype(str).str.lower().isin(_MISSING_CALLS), other=None)


def tabulate_vj(
    df: pd.DataFrame,
    col_v: str = "v_call",
    col_j: str = "j_call",
    col_subj: str = "subject_id",
    sep: str = ",",
    primary_only: bool = True,
) -> dict:
    """Tabulate V-J gene usage per subject.

    Args:
        df: DataFrame with V/J call and subject columns.
        col_v: Column name for V gene calls.
        col_j: Column name for J gene calls.
        col_subj: Column name for subject labels.
        sep: Delimiter for ambiguous gene calls.
        primary_only: Resolve each call to its *primary* (first) gene via
            :func:`get_primary_gene`. With ``False`` an ambiguous call
            ``"IGHV3-23*01,IGHV3-23D*01"`` becomes the composite gene
            ``"IGHV3-23,IGHV3-23D"``, which is a gene that does not exist and
            which takes its counts *away* from real genes -- on real 10x data
            ~24% of heavy rows are ambiguous and IGHV3-23, the most-used human
            V gene, then tabulates as zero in every subject.

    Returns:
        dict with keys:
          - common: dict[subject -> DataFrame with all V-J combos]
          - subj_specific: dict[subject -> DataFrame with subject-specific V-J combos]

    Rows whose V or J call is missing are excluded rather than tabulated under a
    literal ``"nan"`` gene.
    """
    required = [col_v, col_j, col_subj]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    # Extract gene-level names
    work = pd.DataFrame({
        "subj": df[col_subj].values,
        "v": _resolve_genes(df[col_v], primary_only, sep).values,
        "j": _resolve_genes(df[col_j], primary_only, sep).values,
    })
    work = work[work["v"].notna() & work["j"].notna()]

    # Global unique sorted V/J genes
    v_uniq = sorted(work["v"].unique())
    j_uniq = sorted(work["j"].unique())

    subjects = df[col_subj].unique()

    # Single vectorized count of (subj, v, j) occurrences; reused for both views.
    counts = work.groupby(["subj", "v", "j"]).size()

    common = {}
    subj_specific = {}

    for subj in subjects:
        sub = counts.loc[subj] if subj in counts.index.get_level_values(0) else pd.Series(dtype=int)
        # sub is indexed by (v, j); pivot to a v x j grid.
        grid = sub.unstack(fill_value=0) if not sub.empty else pd.DataFrame()

        # Common: full global V x J grid (zeros included), for heatmaps.
        full = grid.reindex(index=v_uniq, columns=j_uniq, fill_value=0)
        common[subj] = (
            full.stack().rename("count").reset_index()
            .rename(columns={"level_0": "v", "level_1": "j"})
            .assign(subj=subj)[["subj", "v", "j", "count"]]
        )
        common[subj]["count"] = common[subj]["count"].astype(int)

        # Subject-specific: rectangular grid over the V/J genes the subject uses
        # (internal zero combinations are KEPT, matching R bcr_vj.R which only
        # drops entirely-zero rows/cols). Since each used V/J has >=1 nonzero,
        # the used-gene grid is already minimal.
        subj_v = sorted(grid.index) if not grid.empty else []
        subj_j = sorted(grid.columns) if not grid.empty else []
        if subj_v and subj_j:
            sgrid = grid.reindex(index=subj_v, columns=subj_j, fill_value=0)
            df_subj = (
                sgrid.stack().rename("count").reset_index()
                .rename(columns={"level_0": "v", "level_1": "j"})
                .assign(subj=subj)[["subj", "v", "j", "count"]]
            )
            df_subj["count"] = df_subj["count"].astype(int)
        else:
            df_subj = pd.DataFrame(columns=["subj", "v", "j", "count"])
        subj_specific[subj] = df_subj.reset_index(drop=True)

    return {"common": common, "subj_specific": subj_specific}


# ---------------------------------------------------------------------------
# Gene-usage frequency matrix + PCA (dandelion tl.vj_usage_pca equivalent)
# ---------------------------------------------------------------------------

def gene_usage_matrix(
    df: pd.DataFrame,
    groupby: str = "sample_id",
    gene_cols: Sequence[str] = ("v_call", "j_call"),
    sep: str = ",",
    normalize: bool = True,
    min_group_size: int = 1,
    primary_only: bool = True,
    drop_missing: bool = True,
) -> pd.DataFrame:
    """Per-group gene-usage frequency matrix (rows=groups, cols=``col__gene``).

    Args:
        df: AIRR DataFrame.
        groupby: column defining a repertoire (sample/subject/metacell).
        gene_cols: call columns to tabulate (V and/or J, heavy and/or light).
        normalize: divide each column-block by the group total -> frequencies.
        min_group_size: drop groups with fewer rows than this.
        primary_only: resolve each call with :func:`get_primary_gene` instead of
            :func:`get_gene`, so an ambiguous call contributes to its primary
            gene rather than to an invented ``"IGHV3-23,IGHV3-23D"`` feature.
            Pass ``False`` only to reproduce the historical composite tabulation.
        drop_missing: exclude rows whose call is missing from **both** the
            feature set and the normalization denominator (otherwise
            ``str(np.nan) == "nan"`` becomes a ``"{col}__nan"`` gene that dilutes
            every real frequency).

    Returns:
        DataFrame (n_groups x n_features), features named ``"{col}__{gene}"``.
    """
    missing = [c for c in (groupby, *gene_cols) if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    sizes = df.groupby(groupby).size()
    keep_groups = sizes[sizes >= min_group_size].index
    work = df[df[groupby].isin(keep_groups)]
    # Group axis must not depend on which rows survive `drop_missing`, otherwise a
    # group whose calls are all missing would silently disappear from the matrix.
    group_index = pd.Index(work[groupby].dropna().unique()).sort_values()

    blocks = []
    for col in gene_cols:
        if primary_only:
            genes = work[col].map(lambda x: get_primary_gene(x, sep))
        else:
            genes = work[col].apply(lambda x: get_gene(str(x), sep))
        if drop_missing:
            keep = genes.notna() & ~genes.astype(str).str.lower().isin(_MISSING_CALLS)
            tab = pd.crosstab(work.loc[keep, groupby], genes[keep])
            tab = tab.reindex(index=group_index, fill_value=0)
        else:
            tab = pd.crosstab(work[groupby], genes)
        if normalize:
            tab = tab.div(tab.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
        tab.columns = [f"{col}__{g}" for g in tab.columns]
        blocks.append(tab)

    mat = pd.concat(blocks, axis=1).fillna(0.0)
    return mat


def vj_usage_pca(
    df: pd.DataFrame,
    groupby: str = "sample_id",
    gene_cols: Sequence[str] = ("v_call", "j_call"),
    n_pcs: int = 10,
    scale: bool = True,
    sep: str = ",",
    min_group_size: int = 1,
    primary_only: bool = True,
    drop_missing: bool = True,
) -> dict:
    """PCA of V/J gene-usage frequency vectors (one point per group).

    Pure numpy SVD (no scikit-learn dependency). Mirrors dandelion
    ``tl.vj_usage_pca``: turn each repertoire into a gene-frequency vector,
    then embed repertoires in PCA space.

    Returns dict with:
        embedding      : DataFrame (groups x PCn) of PC scores
        loadings       : DataFrame (features x PCn)
        variance_ratio : np.ndarray of explained-variance fraction per PC
        matrix         : the input frequency matrix

    Raises:
        ValueError: ``gene_cols`` is empty, ``n_pcs < 1``, or every gene call
            is missing (no usable feature to run PCA on).
    """
    if not gene_cols:
        raise ValueError("gene_cols must not be empty")
    if n_pcs < 1:
        raise ValueError(f"n_pcs must be >= 1; got {n_pcs}")
    # primary_only/drop_missing must be forwarded: with the composite-gene
    # tabulation ~12% of every sample's frequency mass lands on invented
    # "IGHV3-23,IGHV3-23D"-style features, which measurably rotates PC3 onward.
    mat = gene_usage_matrix(df, groupby=groupby, gene_cols=gene_cols, sep=sep,
                            normalize=True, min_group_size=min_group_size,
                            primary_only=primary_only, drop_missing=drop_missing)
    if mat.shape[1] == 0:
        raise ValueError(
            "vj_usage_pca: no usable gene-call feature (every value in "
            f"{list(gene_cols)} is missing) -- there is nothing to run PCA on."
        )
    X = mat.values.astype(float)
    if X.shape[0] < 2:
        raise ValueError("Need >=2 groups for PCA.")

    # center (and optionally scale) features
    X = X - X.mean(axis=0, keepdims=True)
    if scale:
        sd = X.std(axis=0, ddof=1, keepdims=True)
        sd[sd == 0] = 1.0
        X = X / sd

    n_comp = int(min(n_pcs, min(X.shape) - 1, X.shape[1]))
    U, S, Vt = np.linalg.svd(X, full_matrices=False)
    scores = U[:, :n_comp] * S[:n_comp]
    var = (S ** 2) / (X.shape[0] - 1)
    total_var = var.sum()
    if total_var == 0:
        # Every group has identical gene usage: there is no variance to
        # explain, not an unmeasured one. 0/0 gave NaN + a RuntimeWarning.
        var_ratio = np.zeros(n_comp)
    else:
        var_ratio = (var / total_var)[:n_comp]

    pcs = [f"PC{i+1}" for i in range(n_comp)]
    embedding = pd.DataFrame(scores, index=mat.index, columns=pcs)
    loadings = pd.DataFrame(Vt[:n_comp].T, index=mat.columns, columns=pcs)
    return {
        "embedding": embedding,
        "loadings": loadings,
        "variance_ratio": var_ratio,
        "matrix": mat,
    }
