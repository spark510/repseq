#!/usr/bin/env python3
"""Transfer V(D)J metadata onto a gene-expression AnnData, and scirpy interop.

Promotes the ad-hoc merge logic (cf. flu/src/repseq_bridge.py) into a reusable
repseq function, mirroring dandelion ``tl.transfer`` / ``to_scirpy`` /
``from_scirpy``. AnnData/scanpy are imported lazily so the rest of repseq has no
hard single-cell dependency.
"""

from __future__ import annotations

import logging
from typing import Optional, Sequence, Union

import numpy as np
import pandas as pd

from repseq.utils import UMI_COUNT_COLUMNS, cell_id_from_seq_id as _barcode
from repseq.utils import resolve_umi_counts

log = logging.getLogger("repseq")

# Cell-identity columns, most specific first. ``cell_uid`` is repseq's
# subject-namespaced key ("<subject>@<barcode>"); the bare 10x ``cell_id``
# barcode recurs across samples in a pooled table, so keying on it silently
# merges (and drops) cells from different samples.
CELL_KEY_COLUMNS = ("cell_uid", "cell_id")

# Columns that carry the sample/library identity; used to detect a cell key that
# collides across samples.
_SAMPLE_COLUMNS = ("sample_id", "sample", "library_id", "subject_id")

HEAVY_LOCI = frozenset({"IGH", "TRB", "TRD"})


def resolve_cell_key(df: pd.DataFrame, cell_col: Optional[str] = None) -> Optional[str]:
    """Column identifying a distinct cell, or ``None`` if the table has none.

    ``cell_col`` is an explicit override and must exist. Otherwise prefers
    ``cell_uid`` over the bare ``cell_id`` barcode (:data:`CELL_KEY_COLUMNS`).

    Raises:
        ValueError: ``cell_col`` was given explicitly but isn't in ``df``.
            An absent explicit request used to return None here, which
            :func:`per_cell_vdj` then took as "no cell key" and silently
            derived a *different* column (from ``sequence_id``) under the
            requested name instead -- a caller asking for a specific column
            got a different one substituted with no indication.
    """
    if cell_col is not None:
        if cell_col not in df.columns:
            raise ValueError(
                f"resolve_cell_key: cell_col={cell_col!r} not in data "
                f"(have: {list(df.columns[:12])})"
            )
        return cell_col
    for c in CELL_KEY_COLUMNS:
        if c in df.columns:
            return c
    return None


def _warn_colliding_key(df: pd.DataFrame, cell_col: str) -> None:
    """Warn if ``cell_col`` maps one key to several samples (pooled barcodes)."""
    for scol in _SAMPLE_COLUMNS:
        if scol == cell_col or scol not in df.columns:
            continue
        n_samples = df.groupby(cell_col, dropna=True)[scol].nunique()
        colliding = int((n_samples > 1).sum())
        if colliding:
            log.warning(
                "per_cell_vdj: cell key '%s' is shared by cells from >1 '%s' for %d key(s); "
                "those cells will be merged into one row. Use cell_col='cell_uid' "
                "(subject-namespaced) for pooled tables.", cell_col, scol, colliding)
        return


def per_cell_vdj(
    df: pd.DataFrame,
    cell_col: Optional[str] = None,
    col_locus: str = "locus",
    col_clone: str = "clone_id",
    cols: Optional[Sequence[str]] = None,
    col_umi: Optional[str] = None,
) -> pd.DataFrame:
    """Collapse a contig-level AIRR table to one row per cell.

    Heavy (IGH/TRB/TRD) and light (IGK/IGL/TRA/TRG) calls are suffixed ``_VDJ``
    and ``_VJ``. Adds ``clone_id`` (taken from the **heavy** chain) and
    ``clone_size`` (cells per clone).

    When a cell has several contigs of the same chain type ("extra pair"), the
    highest-UMI contig wins -- not whichever row happened to come first in the
    file (see :func:`repseq.utils.resolve_umi_counts`).

    Args:
        df: contig-level AIRR table.
        cell_col: cell-identity column. Default: ``cell_uid`` if present, else
            ``cell_id``, else derived from ``sequence_id``.
        col_locus: locus column.
        col_clone: clone id column.
        cols: per-chain columns to carry over (default V/D/J/C, junction).
        col_umi: explicit abundance column for ranking contigs.

    Returns a DataFrame indexed by cell key.
    """
    # resolve_cell_key raises if cell_col is explicit but absent, so reaching
    # "resolved is None" here means no cell_col was requested AND none of the
    # default CELL_KEY_COLUMNS exist -- only then is deriving one from
    # sequence_id an implicit default rather than silently overriding a
    # specific request.
    resolved = resolve_cell_key(df, cell_col)
    if resolved is None:
        resolved = CELL_KEY_COLUMNS[-1]
        if "sequence_id" in df.columns:
            df = df.copy()
            df[resolved] = df["sequence_id"].map(_barcode)
        else:
            raise ValueError(f"no '{resolved}' or 'sequence_id' column")
    cell_col = resolved
    if cell_col != "cell_uid":
        _warn_colliding_key(df, cell_col)

    default_cols = ["v_call", "j_call", "d_call", "c_call", "junction_aa",
                    "junction_length"]
    cols = list(cols) if cols is not None else [c for c in default_cols if c in df.columns]

    work = df.copy()
    if col_locus not in work.columns:
        raise ValueError(f"no '{col_locus}' column; cannot split VDJ/VJ chains")
    work["_chain"] = np.where(
        work[col_locus].astype(str).str.upper().isin(HEAVY_LOCI), "VDJ", "VJ")

    # Rank contigs by abundance so the dominant contig of a cell wins the
    # de-duplication below. mergesort is stable, so equal-UMI ties keep file order.
    umi_vals, umi_src = resolve_umi_counts(work, col_umi)
    if umi_src is None:
        log.warning(
            "per_cell_vdj: no usable UMI/abundance column (tried %s); extra-pair "
            "contigs will be picked by row order.",
            ", ".join(dict.fromkeys([c for c in [col_umi, *UMI_COUNT_COLUMNS] if c])))
    work["_umi_rank"] = umi_vals.to_numpy()
    work = work.sort_values("_umi_rank", ascending=False, kind="mergesort")

    out = {}
    n_collapsed = 0
    for chain in ("VDJ", "VJ"):
        chain_rows = work[work["_chain"] == chain]
        sub = chain_rows.drop_duplicates(cell_col, keep="first")
        n_collapsed += len(chain_rows) - len(sub)
        sub = sub.set_index(cell_col)
        for c in cols:
            if c in sub.columns:
                out[f"{c}_{chain}"] = sub[c]
    meta = pd.DataFrame(out)
    if n_collapsed:
        log.warning(
            "per_cell_vdj: collapsed %d extra contig(s) on key '%s' (kept the "
            "highest-%s contig per cell per chain).",
            n_collapsed, cell_col, umi_src or "row-order")

    # clone id + size (per cell). The clone id must come from the HEAVY chain:
    # taking it from whichever locus appeared first makes the result depend on row
    # order, and a light-chain clone id is not the cell's clonotype.
    if col_clone in work.columns:
        vdj_rows = work[(work["_chain"] == "VDJ") & work[col_clone].notna()]
        if vdj_rows.empty and (work["_chain"] == "VDJ").sum() == 0:
            log.warning("per_cell_vdj: no VDJ (heavy) contigs; taking '%s' from the "
                        "light chain.", col_clone)
            vdj_rows = work[work[col_clone].notna()]
        clone_per_cell = (vdj_rows.drop_duplicates(cell_col, keep="first")
                          .set_index(cell_col)[col_clone])
        meta[col_clone] = clone_per_cell
        sizes = clone_per_cell.value_counts()
        meta["clone_size"] = meta[col_clone].map(sizes)
    meta.index.name = cell_col
    return meta


def _h5ad_safe_col(col: pd.Series) -> pd.Series:
    """Coerce an aligned obs column to a dtype ``write_h5ad`` accepts.

    A raw object column mixing ``str`` and ``NaN`` makes ``adata.write_h5ad()``
    raise ``TypeError: Can't implicitly convert non-string objects to strings``.
    Mirrors dandelion ``_aligned_metadata_col`` (``base/tools/_tools.py``):
    numeric-looking columns become numeric, everything else becomes explicit
    ``str`` / ``np.nan`` object (not pandas ``StringDtype``, which anndata may
    reject without ``allow_write_nullable_strings=True``).
    """
    is_bool = pd.api.types.is_bool_dtype(col.dtype)
    if pd.api.types.is_numeric_dtype(col.dtype) and not is_bool:
        return pd.to_numeric(col, errors="coerce")

    non_null = col.dropna()
    # Booleans (including an object column of Python bools) become strings, as
    # dandelion does -- silently turning them into 1.0/0.0 floats loses the type.
    all_bool = len(non_null) > 0 and non_null.map(lambda v: isinstance(v, (bool, np.bool_))).all()
    if len(non_null) > 0 and not is_bool and not all_bool:
        numeric_candidate = pd.to_numeric(non_null, errors="coerce")
        if numeric_candidate.notna().all():
            return pd.to_numeric(col, errors="coerce")

    out = col.astype(object).where(pd.notna(col), np.nan)
    return out.map(lambda v: str(v) if pd.notna(v) else np.nan)


def transfer_to_anndata(
    adata,
    vdj_df: pd.DataFrame,
    cell_col: Optional[str] = None,
    obs_barcode: Optional[str] = None,
    prefix: str = "",
    col_locus: str = "locus",
    col_clone: str = "clone_id",
    cols: Optional[Sequence[str]] = None,
    overwrite: Union[bool, str, Sequence[str]] = False,
    min_match_rate: float = 0.01,
):
    """Merge per-cell V(D)J metadata into ``adata.obs`` by barcode (in place).

    ``obs_barcode``: obs column holding the barcode; ``None`` uses ``adata.obs_names``.

    Args:
        overwrite: dandelion ``tl.transfer`` semantics -- ``False`` (default)
            never touches an obs column that already exists, ``True`` overwrites
            all of them, a str/list overwrites only those names. Without this an
            unmatched transfer would blank a pre-existing ``adata.obs['clone_id']``.
        min_match_rate: log a warning when the barcode match rate falls below this.

    Returns the same AnnData.
    """
    meta = per_cell_vdj(vdj_df, cell_col=cell_col, col_locus=col_locus,
                        col_clone=col_clone, cols=cols)
    if prefix:
        meta = meta.add_prefix(prefix)

    index = adata.obs[obs_barcode] if obs_barcode else adata.obs_names
    aligned = meta.reindex(pd.Index(index))
    aligned.index = adata.obs_names
    n_match = int(aligned.notna().any(axis=1).sum())

    if overwrite is True or overwrite is False or overwrite is None:
        explicit: set[str] = set()
    elif isinstance(overwrite, str):
        explicit = {overwrite}
    else:
        explicit = set(overwrite)

    added, skipped, replaced = [], [], []
    for c in aligned.columns:
        if c not in adata.obs.columns:
            adata.obs[c] = _h5ad_safe_col(aligned[c])
            added.append(c)
        elif overwrite is True or c in explicit:
            adata.obs[c] = _h5ad_safe_col(aligned[c])
            replaced.append(c)
        else:
            skipped.append(c)
    # Columns named in `overwrite` that the recipient does not have yet are
    # already handled by the `added` branch above.
    for c in explicit - set(aligned.columns):
        log.warning("transfer_to_anndata: overwrite column '%s' is not in the "
                    "transferred metadata; ignored.", c)

    rate = n_match / max(adata.n_obs, 1)
    msg = ("transfer_to_anndata: matched %d/%d cells (%.1f%%); added %d, "
           "overwrote %d, skipped %d existing obs column(s)")
    args = (n_match, adata.n_obs, 100 * rate, len(added), len(replaced), len(skipped))
    if rate <= min_match_rate:
        log.warning(msg + " -- barcode formats almost certainly do not match "
                    "(check cell_col/obs_barcode and any '-1' suffix or sample prefix)",
                    *args)
    else:
        log.info(msg, *args)
    if skipped:
        log.info("transfer_to_anndata: kept existing values for %s "
                 "(pass overwrite=True or a column list to replace them)",
                 ", ".join(map(str, skipped)))
    return adata


def to_scirpy(df: pd.DataFrame):
    """Return a scirpy AnnData from an AIRR contig table (requires scirpy).

    Raises on failure -- an empty ``AnnData`` fallback would look like a
    successful conversion of zero cells.
    """
    try:
        import scirpy as ir
    except ImportError as e:
        raise ImportError("scirpy is required for to_scirpy(): pip install scirpy") from e
    errors = []
    for name in ("read_airr", "from_airr_cells"):
        fn = getattr(ir.io, name, None)
        if fn is None:
            continue
        try:
            return fn(df)
        except Exception as e:  # noqa: BLE001 - try the next scirpy entry point
            errors.append(f"{name}: {e!r}")
    raise RuntimeError(
        "to_scirpy(): could not convert the AIRR table with this scirpy version. "
        "Tried " + "; ".join(errors or ["no known scirpy.io entry point"]))


def from_scirpy(adata) -> pd.DataFrame:
    """Extract an AIRR contig DataFrame from a scirpy AnnData (requires scirpy)."""
    try:
        import scirpy as ir
    except ImportError as e:
        raise ImportError("scirpy is required for from_scirpy(): pip install scirpy") from e
    fn = getattr(ir.io, "to_airr_cells", None)
    if fn is None:
        # `adata.obs` is per-cell metadata, not an AIRR contig table; returning it
        # would hand back a silently wrong object.
        raise RuntimeError(
            "from_scirpy(): this scirpy version has no scirpy.io.to_airr_cells(); "
            "cannot produce an AIRR contig table.")
    cells = fn(adata)
    if isinstance(cells, pd.DataFrame):
        return cells
    rows = [dict(chain, cell_id=cell.cell_id)
            for cell in cells for chain in getattr(cell, "chains", [])]
    return pd.DataFrame(rows)
