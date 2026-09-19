#!/usr/bin/env python3
"""V(D)J pseudobulk aggregation (dandelion tl.setup_vdj_pseudobulk / vdj_pseudobulk).

Aggregates single-cell contigs into per-group pseudobulk profiles: gene-usage
frequency vectors plus mean SHM / isotype composition. The palantir-based
pseudotime *projection* in dandelion is intentionally out of scope (heavy
optional dependency); this provides the aggregation that feeds it.

Correspondence with dandelion (``base/tools/_trajectory.py``):

* :func:`filter_vdj_cells`        <- ``tl.setup_vdj_pseudobulk`` (a *cell filter*)
* :func:`vdj_pseudobulk`          <- ``tl.vdj_pseudobulk`` (the feature table)
* :func:`vdj_pseudobulk_anndata`  <- ``tl.vdj_pseudobulk``'s AnnData packaging
"""

from __future__ import annotations

import logging
from typing import Optional, Sequence

import numpy as np
import pandas as pd

from repseq.vj import _MISSING_CALLS, gene_usage_matrix, get_gene, get_primary_gene

log = logging.getLogger("repseq")

# Cell-identity columns, most specific first. ``cell_uid`` is repseq's
# subject-namespaced key ("<subject>@<barcode>"); the bare 10x ``cell_id``
# barcode recurs across samples, so counting/keying on it merges distinct cells.
CELL_KEY_COLUMNS = ("cell_uid", "cell_id")

HEAVY_LOCI = frozenset({"IGH", "TRB", "TRD"})


def _missing_mask(labels: pd.Series) -> pd.Series:
    """True where a resolved gene/isotype label means 'no call'."""
    return labels.isna() | labels.astype(str).str.strip().str.lower().isin(_MISSING_CALLS)


def resolve_cell_key(df: pd.DataFrame, cell_col: Optional[str] = None) -> Optional[str]:
    """Column identifying a distinct cell, or ``None`` if the table has none.

    ``cell_col`` is an explicit override and must exist. Otherwise prefers
    ``cell_uid`` over ``cell_id`` (see :data:`CELL_KEY_COLUMNS`).
    """
    if cell_col is not None:
        if cell_col not in df.columns:
            raise ValueError(
                f"cell_col '{cell_col}' not in data. Available: {', '.join(map(str, df.columns))}"
            )
        return cell_col
    for c in CELL_KEY_COLUMNS:
        if c in df.columns:
            return c
    return None


def vdj_pseudobulk(
    df: pd.DataFrame,
    groupby: str = "sample_id",
    gene_cols: Sequence[str] = ("v_call", "j_call"),
    extra_means: Optional[Sequence[str]] = None,
    isotype_col: Optional[str] = "c_call",
    min_group_size: int = 1,
    cell_col: Optional[str] = None,
    primary_only: bool = True,
    drop_missing: bool = True,
) -> pd.DataFrame:
    """Per-group pseudobulk profile.

    Columns:
      * one frequency column per V/J gene (``{call}__{gene}``)
      * ``n_cells`` (distinct cells; ``n_contigs`` if the table has no cell key)
      * mean of each column in ``extra_means`` (e.g. SHM 'nuc_RS_freq_19_312')
      * ``iso_<ISOTYPE>`` fraction columns if ``isotype_col`` present

    Args:
        df: contig-level AIRR table.
        groupby: column defining a pseudobulk (sample/subject/metacell).
        gene_cols: call columns to turn into the frequency feature space.
        extra_means: numeric columns to average per group. Groups with no
            measurement stay ``NaN`` -- never 0.0, which would read as
            "no mutation" rather than "not measured".
        isotype_col: constant-region call for the isotype composition.
        min_group_size: drop groups with fewer contigs than this.
        cell_col: explicit cell-identity column for ``n_cells``; by default
            ``cell_uid`` then ``cell_id`` (:func:`resolve_cell_key`).
        primary_only: tabulate the *primary* call only, so ambiguous calls do
            not create composite ``v_call__IGHV3-23,IGHV3-23D`` features that
            are disjoint from the clean feature space (dandelion keeps one call
            per contig, ``_trajectory.py`` ``x.split("|")[0]``).
        drop_missing: exclude missing calls from the feature set *and* from the
            normalization denominator (dandelion ``remove_missing`` /
            ``renormalise``).

    Returns a DataFrame indexed by group.
    """
    if groupby not in df.columns:
        raise ValueError(f"groupby column '{groupby}' not in data")

    mat = gene_usage_matrix(df, groupby=groupby, gene_cols=gene_cols,
                            normalize=True, min_group_size=min_group_size,
                            primary_only=primary_only, drop_missing=drop_missing)

    cell_key = resolve_cell_key(df, cell_col)
    if cell_key is not None:
        sizes = df.groupby(groupby)[cell_key].nunique().rename("n_cells")
    else:
        # No cell identity available: report honestly that this is a contig count.
        log.warning(
            "vdj_pseudobulk: no cell-identity column (%s); reporting 'n_contigs' "
            "(row count) instead of 'n_cells'.", "/".join(CELL_KEY_COLUMNS))
        sizes = df.groupby(groupby).size().rename("n_contigs")
    out = mat.join(sizes)

    if extra_means:
        for c in extra_means:
            if c in df.columns:
                m = pd.to_numeric(df[c], errors="coerce").groupby(df[groupby]).mean()
                out[f"mean_{c}"] = m

    iso_cols: list[str] = []
    iso_observed: pd.Index = pd.Index([])
    if isotype_col and isotype_col in df.columns:
        if primary_only:
            iso = df[isotype_col].map(get_primary_gene)
        else:
            iso = df[isotype_col].apply(lambda x: get_gene(str(x)))
        keep = ~_missing_mask(iso) if drop_missing else pd.Series(True, index=df.index)
        comp = pd.crosstab(df.loc[keep, groupby], iso[keep], normalize="index")
        comp.columns = [f"iso_{c}" for c in comp.columns]
        iso_cols = list(comp.columns)
        iso_observed = comp.index
        out = out.join(comp)

    out = out.loc[out.index.intersection(mat.index)]

    # Fill only what is legitimately zero: the frequency of a category that is
    # absent from a group. Aggregated means stay NaN when unmeasured, and a group
    # with *no* isotype observation at all keeps NaN rather than an all-zero
    # composition that pretends the denominator existed.
    zero_fill = [c for c in mat.columns if c in out.columns]
    if zero_fill:
        out[zero_fill] = out[zero_fill].fillna(0.0)
    if iso_cols:
        observed_rows = out.index.isin(iso_observed)
        out.loc[observed_rows, iso_cols] = out.loc[observed_rows, iso_cols].fillna(0.0)
    return out


def filter_vdj_cells(
    df: pd.DataFrame,
    gene_cols: Sequence[str] = ("v_call", "j_call"),
    locus_col: str = "locus",
    productive_col: str = "productive",
    require_productive: bool = True,
    allowed_loci: Optional[Sequence[str]] = None,
    require_vdj_cell: bool = False,
    subsetby: Optional[str] = None,
    groups: Optional[Sequence[str]] = None,
    drop_ambiguous: bool = False,
    add_main_cols: bool = True,
    cell_col: Optional[str] = None,
    sep: str = ",",
) -> pd.DataFrame:
    """Filter a contig table before pseudobulking (dandelion ``setup_vdj_pseudobulk``).

    dandelion's ``setup_vdj_pseudobulk`` is a *cell filter*, not an aggregator:
    it keeps productive chains / allowed ``chain_status``, restricts to
    ``groups`` of ``subsetby``, builds ``*_main`` primary-call columns and drops
    cells with unclear mapping. repseq had no equivalent; this is it.

    Args:
        df: contig-level AIRR table.
        gene_cols: call columns to resolve into ``{col}_main``.
        locus_col: locus column, used by ``allowed_loci`` / ``require_vdj_cell``.
        productive_col: productive flag column ('T'/'F' or bool).
        require_productive: drop non-productive contigs when the column exists.
        allowed_loci: keep only these loci (e.g. ``["IGH"]``).
        require_vdj_cell: keep only cells that have at least one heavy/VDJ
            contig (repseq has no ``chain_status`` column; this is the closest
            equivalent). Off by default because it silently empties a
            light-chain-only table.
        subsetby, groups: keep only ``df[subsetby].isin(groups)``.
        drop_ambiguous: drop contigs whose call is ambiguous (contains ``sep``).
            Off by default: :func:`vdj_pseudobulk` resolves ambiguity to the
            primary call instead of discarding the contig.
        add_main_cols: add ``{col}_main`` primary-gene columns.
        cell_col: cell-identity column (default :func:`resolve_cell_key`).
        sep: allele ambiguity separator.

    Returns a filtered copy; never mutates ``df``.
    """
    work = df.copy()
    n0 = len(work)

    if require_productive and productive_col in work.columns:
        from repseq.utils import parse_bool
        flag = work[productive_col]
        if flag.dtype == bool:
            keep = flag
        else:
            keep = flag.map(lambda v: parse_bool(v) if pd.notna(v) else False)
        work = work[keep.astype(bool).to_numpy()]
        if len(work) < n0:
            log.info("filter_vdj_cells: dropped %d non-productive contigs", n0 - len(work))

    if allowed_loci is not None and locus_col in work.columns:
        allowed = {str(x).upper() for x in allowed_loci}
        before = len(work)
        work = work[work[locus_col].astype(str).str.upper().isin(allowed)]
        if len(work) < before:
            log.info("filter_vdj_cells: dropped %d contigs outside loci %s",
                     before - len(work), sorted(allowed))

    if groups is not None and subsetby is not None:
        if subsetby not in work.columns:
            raise ValueError(f"subsetby column '{subsetby}' not in data")
        before = len(work)
        work = work[work[subsetby].isin(list(groups))]
        log.info("filter_vdj_cells: kept %d/%d contigs in %s groups %s",
                 len(work), before, subsetby, list(groups))

    cell_key = resolve_cell_key(work, cell_col)
    if require_vdj_cell:
        if locus_col not in work.columns:
            raise ValueError(f"require_vdj_cell needs a '{locus_col}' column")
        is_heavy = work[locus_col].astype(str).str.upper().isin(HEAVY_LOCI)
        before = len(work)
        if cell_key is None:
            work = work[is_heavy.to_numpy()]
        else:
            # A missing cell_key can't establish that two rows are the same
            # cell -- pandas' isin() treats NaN as matching NaN, which would
            # otherwise pair an unrelated barcode-less light chain with any
            # barcode-less heavy chain (even from a different sample). Rows
            # with no cell_key are dropped here rather than kept unmatched.
            has_key = work[cell_key].notna()
            with_vdj = set(work.loc[(is_heavy & has_key).to_numpy(), cell_key])
            keep = has_key.to_numpy() & work[cell_key].isin(with_vdj).to_numpy()
            work = work[keep]
        if len(work) < before:
            log.info("filter_vdj_cells: dropped %d contigs from cells without a VDJ chain",
                     before - len(work))

    if drop_ambiguous:
        for col in gene_cols:
            if col in work.columns:
                before = len(work)
                amb = work[col].astype(str).str.contains(sep, na=False)
                work = work[(~amb).to_numpy()]
                if len(work) < before:
                    log.info("filter_vdj_cells: dropped %d contigs with ambiguous %s",
                             before - len(work), col)

    if add_main_cols:
        for col in gene_cols:
            if col in work.columns:
                work[f"{col}_main"] = work[col].map(lambda x: get_primary_gene(x, sep))
        # A contig with no usable primary call carries no feature-space information.
        main_cols = [f"{col}_main" for col in gene_cols if f"{col}_main" in work.columns]
        if main_cols:
            before = len(work)
            keep = ~pd.concat([_missing_mask(work[c]) for c in main_cols], axis=1).any(axis=1)
            work = work[keep.to_numpy()]
            if len(work) < before:
                log.info("filter_vdj_cells: dropped %d contigs with no usable %s call",
                         before - len(work), "/".join(main_cols))

    log.info("filter_vdj_cells: kept %d/%d contigs", len(work), n0)
    return work


def _pbs_matrix(df: pd.DataFrame, groupby: str, group_index: pd.Index,
                unit_key: Optional[str]):
    """Cells x pseudobulks binary assignment matrix (dandelion ``_get_pbs``).

    Returns ``(matrix, unit_labels)`` with ``matrix.shape == (n_units, n_groups)``.
    """
    if unit_key is None:
        units = df.index.astype(str)
        assign = pd.Series(df[groupby].to_numpy(), index=units)
    else:
        # Dedupe within each group, not globally: a bare 10x cell_id barcode
        # recurs across samples (see CELL_KEY_COLUMNS), so a global
        # drop_duplicates(unit_key) keeps only the first group's row and
        # silently drops every other group's cell that happens to share it.
        one_per_unit = df.drop_duplicates([groupby, unit_key], keep="first")
        raw_ids = one_per_unit[unit_key].astype(str)
        if raw_ids.duplicated().any():
            # unit_key isn't globally unique (no cell_uid) -- qualify the
            # exposed label with its group so colliding barcodes from
            # different groups don't collapse onto one matrix row.
            log.warning(
                "_pbs_matrix: %s is not globally unique across %s groups "
                "(no cell_uid); qualifying pbs_units with the group label.",
                unit_key, groupby)
            labels = one_per_unit[groupby].astype(str) + "::" + raw_ids
        else:
            labels = raw_ids
        assign = pd.Series(one_per_unit[groupby].to_numpy(), index=labels)
    # uint16 (not the get_dummies default uint8): a pseudobulk can hold >255 cells.
    dummies = pd.get_dummies(assign, dtype="uint16")
    dummies = dummies.reindex(columns=group_index, fill_value=0)
    return dummies.to_numpy(), list(dummies.index)


def vdj_pseudobulk_anndata(
    df: pd.DataFrame,
    groupby: str = "sample_id",
    gene_cols: Sequence[str] = ("v_call", "j_call"),
    filter_cells: bool = True,
    filter_kwargs: Optional[dict] = None,
    cell_col: Optional[str] = None,
    **kwargs,
):
    """Build a pseudobulk AnnData (obs=groups, var=gene features).

    Filters the contigs first (:func:`filter_vdj_cells`, dandelion's
    ``setup_vdj_pseudobulk``), then aggregates (:func:`vdj_pseudobulk`).

    ``obsm['pbs']`` holds the pseudobulk x cell assignment matrix (dandelion
    ``vdj_pseudobulk``'s ``obsm['pbs']``) so the cell -> pseudobulk mapping stays
    recoverable; ``uns['pbs_units']`` names its columns and ``uns['pbs_unit']``
    says whether they are cells or contig rows.

    Falls back to returning the :func:`vdj_pseudobulk` DataFrame if anndata is
    not installed.
    """
    work = df
    if filter_cells:
        fkw = dict(filter_kwargs or {})
        fkw.setdefault("cell_col", cell_col)
        work = filter_vdj_cells(df, gene_cols=gene_cols, **fkw)
    if work.empty:
        raise ValueError(
            "no contigs left after filtering; relax filter_kwargs or pass filter_cells=False")

    pb = vdj_pseudobulk(work, groupby=groupby, gene_cols=gene_cols,
                        cell_col=cell_col, **kwargs)
    feature_cols = [c for c in pb.columns if "__" in c]
    try:
        import anndata
    except ImportError:
        return pb

    X = pb[feature_cols].to_numpy(dtype=float)
    obs = pb[[c for c in pb.columns if c not in feature_cols]].copy()
    obs.index = pb.index.astype(str)
    adata = anndata.AnnData(X=X, obs=obs, var=pd.DataFrame(index=feature_cols))

    unit_key = resolve_cell_key(work, cell_col)
    pbs, units = _pbs_matrix(work, groupby, pb.index, unit_key)
    # Transposed (pseudobulks x cells) so the first axis matches .obs, as dandelion does.
    pbs_t = pbs.T
    try:
        import scipy.sparse as sp
        adata.obsm["pbs"] = sp.csr_matrix(pbs_t)
    except ImportError:  # pragma: no cover - scipy is a hard dependency
        adata.obsm["pbs"] = np.asarray(pbs_t)
    adata.uns["pbs_units"] = units
    adata.uns["pbs_unit"] = unit_key or "row"
    return adata


def setup_vdj_pseudobulk(
    df: pd.DataFrame,
    groupby: str = "sample_id",
    gene_cols: Sequence[str] = ("v_call", "j_call"),
    **kwargs,
):
    """Filter contigs, then build the pseudobulk AnnData.

    Kept under its historical repseq name (and return type) for backwards
    compatibility; it is a thin wrapper over :func:`vdj_pseudobulk_anndata`.
    Note that dandelion's same-named function is only the *filter* step, which
    lives in :func:`filter_vdj_cells` here.
    """
    return vdj_pseudobulk_anndata(df, groupby=groupby, gene_cols=gene_cols, **kwargs)
