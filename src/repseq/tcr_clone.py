#!/usr/bin/env python3
"""TCR clone inference.

Port of old/tcr_infer_clone.R define_tcr_clone() and define_tcr_clone_helper().

TCR clones are defined by:
1. VJL grouping (V gene + J gene + junction length)
2. Within each VJL group, identical junction sequences = same clone
"""

from __future__ import annotations

import logging
from typing import Optional

import pandas as pd

from repseq.partition import partition_by_vjl

log = logging.getLogger(__name__)


def define_tcr_clone(
    df: pd.DataFrame,
    col_v: str = "v_call",
    col_j: str = "j_call",
    col_junc_len: str = "junction_length",
    col_junc: str = "junction",
    col_cell: Optional[str] = None,
    col_locus: Optional[str] = None,
    single_cell_mode: bool = False,
    use_only_vdj: bool = False,
    col_clone: str = "clone_id",
) -> tuple[pd.DataFrame, Optional[pd.DataFrame]]:
    """Infer TCR clonal relationships.

    Args:
        df: Input dataframe in long format (one row per sequence).
        col_v, col_j: V/J gene columns.
        col_junc_len: Junction length column.
        col_junc: Junction sequence column (nt or aa).
        col_cell: Cell ID column (required for single-cell mode).
        col_locus: Locus column (TRB, TRA, TRD, TRG).
        single_cell_mode: If True, requires both VDJ and VJ per cell.
        use_only_vdj: In single-cell mode, use only VDJ for clone definition.
        col_clone: Name for the output clone ID column.

    Returns:
        (db_passed, db_failed) - db_passed has clone_id added,
        db_failed contains removed cells (or None).
    """
    VDJ_LOCI = {"TRB", "TRD"}
    VJ_LOCI = {"TRA", "TRG"}

    work = df.copy()
    db_failed = None

    # Single-cell filtering: keep only cells with a complete, *matched* receptor.
    # αβ and γδ are distinct lineages — an αβ cell carries TRB (VDJ) + TRA (VJ),
    # a γδ cell carries TRD (VDJ) + TRG (VJ). A cell mixing systems (e.g. TRB+TRG)
    # is not a valid pair and must be dropped; pairing it would fabricate a clone.
    if single_cell_mode:
        if not col_cell or col_cell not in work.columns:
            raise ValueError(f"Single-cell mode requires col_cell: {col_cell}")
        if not col_locus or col_locus not in work.columns:
            raise ValueError(f"Single-cell mode requires col_locus: {col_locus}")

        cells_trb = set(work.loc[work[col_locus] == "TRB", col_cell])
        cells_tra = set(work.loc[work[col_locus] == "TRA", col_cell])
        cells_trd = set(work.loc[work[col_locus] == "TRD", col_cell])
        cells_trg = set(work.loc[work[col_locus] == "TRG", col_cell])

        if use_only_vdj:
            # Clone defined on the VDJ chain alone; require only TRB or TRD.
            cells_keep = cells_trb | cells_trd
        else:
            # Require a complete matched pair within one lineage.
            cells_ab = cells_trb & cells_tra
            cells_gd = cells_trd & cells_trg
            cells_keep = cells_ab | cells_gd

        removed_cells = set(work[col_cell].unique()) - cells_keep
        if removed_cells:
            mask_remove = work[col_cell].isin(removed_cells)
            db_failed = work[mask_remove].copy()
            work = work[~mask_remove].copy()

    # VJL grouping. The per-cell heavy_light signature embeds the locus of every
    # chain, so αβ and γδ cells fall into distinct VJL groups automatically.
    if single_cell_mode:
        # For single-cell, partition using cell-level grouping
        work = partition_by_vjl(
            work, col_v=col_v, col_j=col_j, col_seq=col_junc,
            col_junc_len=col_junc_len,
            col_cell=col_cell, col_locus=col_locus,
            heavy_light=not use_only_vdj,
        )
    else:
        work = partition_by_vjl(
            work, col_v=col_v, col_j=col_j, col_seq=col_junc,
            col_junc_len=col_junc_len,
        )

    # Clone definition: within each VJL group, identical junctions = same clone
    if single_cell_mode and not use_only_vdj:
        # Use both VDJ and VJ junctions for clone definition
        # Pivot to wide format per cell
        vdj_juncs = work.loc[work[col_locus].isin(VDJ_LOCI), [col_cell, "vjl_group", col_junc]]
        vj_juncs = work.loc[work[col_locus].isin(VJ_LOCI), [col_cell, col_junc]]

        vdj_juncs = vdj_juncs.rename(columns={col_junc: f"{col_junc}_vdj"})
        vj_juncs = vj_juncs.rename(columns={col_junc: f"{col_junc}_vj"})

        # One VDJ and one VJ row per cell (R uses match() = first match). This
        # prevents a cartesian blow-up when a cell carries multiple VDJ/VJ
        # contigs, which would otherwise corrupt the clone map.
        vdj_juncs = vdj_juncs.drop_duplicates(subset=[col_cell], keep="first")
        vj_juncs = vj_juncs.drop_duplicates(subset=[col_cell], keep="first")

        cell_df = vdj_juncs.merge(vj_juncs, on=col_cell, how="inner")

        # Group by vjl_group + both junctions
        group_keys = ["vjl_group", f"{col_junc}_vdj", f"{col_junc}_vj"]
        clone_map = _assign_clone_ids(cell_df, group_keys, col_cell, col_clone)

        # Propagate clone IDs to all rows via cell_id
        work[col_clone] = work[col_cell].map(clone_map)
    elif single_cell_mode and use_only_vdj:
        # Use only VDJ sequences
        vdj_rows = work[work[col_locus].isin(VDJ_LOCI)].copy()
        # One VDJ row per cell, exactly as the paired branch above does and
        # for the same reason: _assign_clone_ids writes a plain
        # dict[cell_id] = clone_id, so a cell carrying two distinct VDJ
        # contigs had its entry overwritten by whichever junction group was
        # processed last. Both of that cell's receptors then collapsed into
        # one clone, and a DIFFERENT cell holding an identical receptor was
        # left in another clone -- silently, with the row count unchanged.
        vdj_rows = vdj_rows.drop_duplicates(subset=[col_cell], keep="first")
        group_keys = ["vjl_group", col_junc]
        clone_map = _assign_clone_ids(vdj_rows, group_keys, col_cell, col_clone)
        work[col_clone] = work[col_cell].map(clone_map)
    else:
        # Bulk mode: group by vjl_group + junction.
        # sort=True gives deterministic, key-sorted clone numbering matching R's
        # dplyr group_keys() ordering.
        group_keys = ["vjl_group", col_junc]
        work[col_clone] = ""
        for vjl, vjl_df in work.groupby("vjl_group", sort=True):
            junc_groups = vjl_df.groupby(col_junc, sort=True)
            for i, (_, grp) in enumerate(junc_groups, 1):
                work.loc[grp.index, col_clone] = f"{vjl}_{i}"

    # Integrity: every retained row must have received a clone_id. A row can
    # miss one for a reason local to itself -- an NA/empty junction is dropped
    # by groupby's NaN-key handling, so it never joins a group -- and failing
    # the whole subject over it would discard every correctly clustered row.
    # Route the unassignable rows to db_failed instead, which is exactly what
    # that return value is for, and say how many.
    missing = work[col_clone].isna() | (work[col_clone].astype(str) == "")
    if missing.any():
        log.warning(
            "clone inference left %d row(s) without a clone_id (NA/empty "
            "junction, or an unpaired cell); moving them to db_failed.",
            int(missing.sum()),
        )
        unassigned = work[missing].copy()
        db_failed = unassigned if db_failed is None else pd.concat(
            [db_failed, unassigned], ignore_index=True
        )
        work = work[~missing].copy()

    return work, db_failed


def _assign_clone_ids(
    df: pd.DataFrame,
    group_keys: list[str],
    col_cell: str,
    col_clone: str,
) -> dict:
    """Assign clone IDs based on groupby keys. Returns cell_id -> clone_id mapping."""
    clone_map = {}
    for vjl, vjl_df in df.groupby("vjl_group", sort=True):
        # Within this VJL group, group by junction(s). sort=True -> deterministic
        # key-sorted numbering matching R's group_keys() ordering.
        junc_keys = [k for k in group_keys if k != "vjl_group"]
        groups = vjl_df.groupby(junc_keys, sort=True)
        for i, (_, grp) in enumerate(groups, 1):
            clone_id = f"{vjl}_{i}"
            for cell in grp[col_cell]:
                clone_map[cell] = clone_id
    return clone_map
