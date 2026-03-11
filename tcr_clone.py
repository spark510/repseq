#!/usr/bin/env python3
"""TCR clone inference.

Port of old/tcr_infer_clone.R define_tcr_clone() and define_tcr_clone_helper().

TCR clones are defined by:
1. VJL grouping (V gene + J gene + junction length)
2. Within each VJL group, identical junction sequences = same clone
"""

from __future__ import annotations

from typing import Optional

import pandas as pd

from bcr_partition_ops import partition_by_vjl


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

    # Single-cell filtering: keep only cells with both VDJ and VJ
    if single_cell_mode:
        if not col_cell or col_cell not in work.columns:
            raise ValueError(f"Single-cell mode requires col_cell: {col_cell}")
        if not col_locus or col_locus not in work.columns:
            raise ValueError(f"Single-cell mode requires col_locus: {col_locus}")

        cells_vdj = set(work.loc[work[col_locus].isin(VDJ_LOCI), col_cell])
        cells_vj = set(work.loc[work[col_locus].isin(VJ_LOCI), col_cell])
        cells_both = cells_vdj & cells_vj

        removed_cells = set(work[col_cell].unique()) - cells_both
        if removed_cells:
            mask_remove = work[col_cell].isin(removed_cells)
            db_failed = work[mask_remove].copy()
            work = work[~mask_remove].copy()

    # VJL grouping
    if single_cell_mode:
        # For single-cell, partition using cell-level grouping
        work = partition_by_vjl(
            work, col_v=col_v, col_j=col_j, col_seq=col_junc,
            col_cell=col_cell, col_locus=col_locus,
            heavy_light=not use_only_vdj,
        )
    else:
        work = partition_by_vjl(
            work, col_v=col_v, col_j=col_j, col_seq=col_junc,
        )

    # Clone definition: within each VJL group, identical junctions = same clone
    if single_cell_mode and not use_only_vdj:
        # Use both VDJ and VJ junctions for clone definition
        # Pivot to wide format per cell
        vdj_juncs = work.loc[work[col_locus].isin(VDJ_LOCI), [col_cell, "vjl_group", col_junc]]
        vj_juncs = work.loc[work[col_locus].isin(VJ_LOCI), [col_cell, col_junc]]

        vdj_juncs = vdj_juncs.rename(columns={col_junc: f"{col_junc}_vdj"})
        vj_juncs = vj_juncs.rename(columns={col_junc: f"{col_junc}_vj"})

        cell_df = vdj_juncs.merge(vj_juncs, on=col_cell, how="inner")

        # Group by vjl_group + both junctions
        group_keys = ["vjl_group", f"{col_junc}_vdj", f"{col_junc}_vj"]
        clone_map = _assign_clone_ids(cell_df, group_keys, col_cell, col_clone)

        # Propagate clone IDs to all rows via cell_id
        work[col_clone] = work[col_cell].map(clone_map)
    elif single_cell_mode and use_only_vdj:
        # Use only VDJ sequences
        vdj_rows = work[work[col_locus].isin(VDJ_LOCI)].copy()
        group_keys = ["vjl_group", col_junc]
        clone_map = _assign_clone_ids(vdj_rows, group_keys, col_cell, col_clone)
        work[col_clone] = work[col_cell].map(clone_map)
    else:
        # Bulk mode: group by vjl_group + junction
        group_keys = ["vjl_group", col_junc]
        work[col_clone] = ""
        for vjl, vjl_df in work.groupby("vjl_group", sort=False):
            junc_groups = vjl_df.groupby(col_junc, sort=False)
            for i, (_, grp) in enumerate(junc_groups, 1):
                work.loc[grp.index, col_clone] = f"{vjl}_{i}"

    return work, db_failed


def _assign_clone_ids(
    df: pd.DataFrame,
    group_keys: list[str],
    col_cell: str,
    col_clone: str,
) -> dict:
    """Assign clone IDs based on groupby keys. Returns cell_id -> clone_id mapping."""
    clone_map = {}
    for vjl, vjl_df in df.groupby("vjl_group", sort=False):
        # Within this VJL group, group by junction(s)
        junc_keys = [k for k in group_keys if k != "vjl_group"]
        groups = vjl_df.groupby(junc_keys, sort=False)
        for i, (_, grp) in enumerate(groups, 1):
            clone_id = f"{vjl}_{i}"
            for cell in grp[col_cell]:
                clone_map[cell] = clone_id
    return clone_map
