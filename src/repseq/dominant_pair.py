"""Dominant-pair cell QC for single-cell BCR/TCR data.

``qc.cell_level_qc`` treats the chain count as a *cell filter*: a cell with two
productive heavy contigs fails and is discarded. That conflates three different
situations, only one of which is a real doublet:

* **Ambient VDJ.** A highly expanded plasma-cell clone leaks its heavy chain
  into other droplets at 1-2 UMIs. The receiving cell has a perfectly good
  receptor of its own and is thrown away because of background.
* **True dual receptor.** Genuine allelic inclusion — rare, but real.
* **Doublet.** Two independent, comparably abundant H-L pairs in one droplet.

Because ambient contamination scales with clone size, filtering on chain count
removes plasma cells preferentially, which is exactly the population expanded
clones live in — the filter is biased against the cells the experiment is about.

This module keeps the chain count as *evidence* and decides the representative
receptor by UMI dominance instead:

    primary H/L = highest-UMI productive contig of each type
    secondary chain -> ambient candidate when it is weak or recurrent
                    -> doublet candidate when a second strong H-L pair exists

Cells are retained with their dominant pair unless the doublet evidence is
strong. Nothing is silently dropped: every judgement is written to per-cell
columns so a threshold can be revisited without re-running the pipeline.

The thresholds here are **exploratory defaults, not biological constants**. Run
:func:`second_heavy_diagnostics` on your own data and look at the distribution
before committing to a cutoff.
"""

from __future__ import annotations

import logging
from typing import Optional, Sequence, Tuple

import pandas as pd

from .utils import UMI_COUNT_COLUMNS, resolve_umi_counts

log = logging.getLogger(__name__)

__all__ = [
    "dominant_pair_qc",
    "second_heavy_diagnostics",
    "retention_by_celltype",
    "compare_with_strict",
]

# Exploratory defaults -- see module docstring.
DEFAULT_AMBIENT_RATIO = 0.1      # secondary/primary UMI below this -> ambient candidate
DEFAULT_AMBIENT_ABS_UMI = 2      # ...or secondary UMI at or below this
DEFAULT_DOUBLET_RATIO = 0.5      # both chains above this -> second pair looks real
DEFAULT_RECURRENCE_CELLS = 10    # junction primary in >= this many cells = expanded


def _chain_sets(chain_type: str) -> tuple[set[str], set[str]]:
    if chain_type == "IG":
        return {"IGH"}, {"IGK", "IGL"}
    return {"TRB", "TRD"}, {"TRA", "TRG"}


def _junction_column(df: pd.DataFrame) -> Optional[str]:
    for col in ("junction_aa", "junction", "cdr3_aa", "cdr3"):
        if col in df.columns:
            return col
    return None


def _bool_column(df: pd.DataFrame, col: Optional[str], default: bool = True) -> pd.Series:
    """Coerce a 10x-style T/TRUE/1 column to bool; all-`default` when absent."""
    if not col or col not in df.columns:
        return pd.Series(default, index=df.index)
    raw = df[col]
    if raw.dtype == bool:
        return raw
    return raw.astype(str).str.strip().str.upper().isin({"T", "TRUE", "1", "YES"})


def _expanded_junctions(
    primary_rows: pd.DataFrame,
    col_cell: str,
    jcol: Optional[str],
    min_cells: int,
) -> dict:
    """junction -> number of cells in which it is the *primary* heavy chain.

    Restricted to primary chains on purpose: a junction that many cells carry as
    their own receptor is an expanded clone, and an expanded clone is what seeds
    ambient VDJ. Counting secondary occurrences too would let contamination
    vouch for itself.
    """
    if jcol is None or primary_rows.empty:
        return {}
    counts = (
        primary_rows.dropna(subset=[jcol])
        .groupby(jcol)[col_cell]
        .nunique()
    )
    return counts[counts >= min_cells].to_dict()


def dominant_pair_qc(
    df: pd.DataFrame,
    col_cell: str = "cell_id",
    col_locus: str = "locus",
    col_umi: str = "umi_count",
    chain_type: str = "IG",
    col_productive: Optional[str] = "productive",
    col_high_confidence: Optional[str] = "high_confidence",
    ambient_ratio: float = DEFAULT_AMBIENT_RATIO,
    ambient_abs_umi: float = DEFAULT_AMBIENT_ABS_UMI,
    doublet_ratio: float = DEFAULT_DOUBLET_RATIO,
    recurrence_min_cells: int = DEFAULT_RECURRENCE_CELLS,
    drop_doublets: bool = False,
    require_light: bool = True,
    skip_cell_qc: bool = False,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Pick each cell's representative receptor by UMI dominance.

    Args:
        df: contig-level table (one row per contig), AIRR-ish columns.
        col_cell/col_locus/col_umi: column names.
        chain_type: ``"IG"`` or ``"TR"``.
        col_productive/col_high_confidence: filtered to true when present;
            a missing column is treated as all-true, so inputs lacking Cell
            Ranger's flags behave exactly as before rather than emptying.
        ambient_ratio: secondary/primary UMI ratio at or below which the
            secondary chain is called an ambient candidate.
        ambient_abs_umi: absolute UMI at or below which a secondary chain is an
            ambient candidate regardless of ratio (kills 1-2 UMI background).
        doublet_ratio: ratio above which a secondary chain counts as "strong".
            A doublet needs a strong secondary on **both** heavy and light.
        recurrence_min_cells: a secondary chain whose junction is the primary
            chain of at least this many other cells is an ambient candidate.
        drop_doublets: fail doublet candidates instead of only flagging them.
            Default ``False`` -- flag, do not filter, so the call can be
            combined with GEX evidence (Scrublet, nGenes) before removing cells.
        require_light: fail cells with no light chain. Set ``False`` to keep
            orphan heavy chains.
        skip_cell_qc: return every row unfiltered instead of raising when
            ``col_cell``/``col_locus`` are missing. Off by default -- see
            :func:`repseq.qc.cell_level_qc`'s identical parameter.

    Returns:
        ``(pass_df, fail_df, cell_stats)``.

        ``pass_df`` holds the primary heavy + primary light rows, annotated with
        the per-cell columns listed in ``cell_stats``. ``fail_df`` holds
        everything not chosen (secondary chains, non-productive contigs, cells
        that failed) with a ``dp_reason`` column. ``cell_stats`` is one row per
        cell, indexed by cell id -- the table to plot before fixing thresholds.

    Raises:
        ValueError: ``col_cell``/``col_locus`` missing and ``skip_cell_qc`` is
            False; or no usable UMI/count column exists (unconditional --
            UMI dominance is this function's entire method, not an optional
            refinement, so there is no meaningful way to "skip" it).
    """
    for col in (col_cell, col_locus):
        if col not in df.columns:
            if not skip_cell_qc:
                raise ValueError(
                    f"dominant_pair_qc: column {col!r} not found (have: "
                    f"{list(df.columns[:12])}). Pass skip_cell_qc=True to "
                    f"return all rows unfiltered instead of raising."
                )
            log.warning(
                "dominant_pair_qc skipped (skip_cell_qc=True): column %r not "
                "found (have: %s); all %d rows returned unchanged.",
                col, ", ".join(map(str, df.columns[:12])), len(df),
            )
            empty = df.iloc[0:0]
            return df, empty, pd.DataFrame()

    heavy_loci, light_loci = _chain_sets(chain_type)
    work = df.copy()
    # Every bookkeeping structure below stores index LABELS -- pass_indices,
    # fail_records, and the closing `work.index.difference(...)` sweep -- and
    # `.loc[label]` returns EVERY row sharing that label. A duplicated index
    # (which any pd.concat without ignore_index=True produces) therefore
    # duplicated rows into pass_df and made the input and output counts stop
    # reconciling. The caller's labels carry no meaning here, so replace them
    # and put the originals back at the end.
    original_index = work.index
    work.index = pd.RangeIndex(len(work))
    locus_u = work[col_locus].astype(str).str.upper()
    work["_is_heavy"] = locus_u.isin(heavy_loci)
    work["_is_light"] = locus_u.isin(light_loci)

    umi_vals, umi_src = resolve_umi_counts(work, col_umi)
    work["_umi"] = umi_vals
    if umi_src is None:
        # Dominance is the whole method -- not a refinement to fall back
        # from. Without counts every ratio is 0/0 and "the dominant contig"
        # degrades to "whichever row came first in the file".
        raise ValueError(
            "dominant_pair_qc: no usable UMI/count column (looked for "
            f"{', '.join(dict.fromkeys([col_umi, *UMI_COUNT_COLUMNS]))}). "
            "UMI dominance ranking is this function's method, not an "
            "optional input -- without it there is no principled way to "
            "choose a cell's representative chain."
        )

    work["_productive"] = _bool_column(work, col_productive)
    work["_high_conf"] = _bool_column(work, col_high_confidence)
    work["_usable"] = work["_productive"] & work["_high_conf"] & (work["_is_heavy"] | work["_is_light"])

    jcol = _junction_column(work)

    # --- pass 1: primary chains, needed before ambient recurrence can be judged
    primary_idx: dict = {}
    for cell_id, cell in work[work["_usable"]].groupby(col_cell, sort=False):
        h = cell[cell["_is_heavy"]].sort_values("_umi", ascending=False)
        l = cell[cell["_is_light"]].sort_values("_umi", ascending=False)
        primary_idx[cell_id] = (
            list(h.index[:1]) + list(l.index[:1]),
            h.index.tolist(),
            l.index.tolist(),
        )

    primary_heavy_rows = work.loc[
        [ix for _, (_, h, _) in primary_idx.items() for ix in h[:1]]
    ]
    expanded = _expanded_junctions(primary_heavy_rows, col_cell, jcol, recurrence_min_cells)

    # --- pass 2: classify each cell
    pass_indices: list = []
    fail_records: list = []
    stats: list = []

    for cell_id, (keep, h_idx, l_idx) in primary_idx.items():
        h = work.loc[h_idx]
        l = work.loc[l_idx]
        n_h, n_l = len(h), len(l)

        top_h = float(h["_umi"].iloc[0]) if n_h else 0.0
        top_l = float(l["_umi"].iloc[0]) if n_l else 0.0
        sec_h = float(h["_umi"].iloc[1]) if n_h > 1 else 0.0
        sec_l = float(l["_umi"].iloc[1]) if n_l > 1 else 0.0
        r_h = (sec_h / top_h) if top_h > 0 else 0.0
        r_l = (sec_l / top_l) if top_l > 0 else 0.0

        sec_h_junction = (
            h[jcol].iloc[1] if (n_h > 1 and jcol and jcol in h.columns) else None
        )
        sec_h_recurrent = bool(sec_h_junction in expanded) if sec_h_junction else False
        sec_h_recurrence_cells = int(expanded.get(sec_h_junction, 0)) if sec_h_junction else 0

        ambient_h = bool(
            n_h > 1 and (r_h <= ambient_ratio or sec_h <= ambient_abs_umi or sec_h_recurrent)
        )
        ambient_l = bool(n_l > 1 and (r_l <= ambient_ratio or sec_l <= ambient_abs_umi))

        # A doublet needs a second *pair*: a strong extra heavy on its own is
        # more often ambient from an expanded clone than a second whole cell.
        strong_sec_h = n_h > 1 and r_h > doublet_ratio and not sec_h_recurrent
        strong_sec_l = n_l > 1 and r_l > doublet_ratio
        doublet = bool(strong_sec_h and strong_sec_l)

        if n_h == 0:
            call, ok = "no_heavy", False
        elif require_light and n_l == 0:
            call, ok = "no_light", False
        elif doublet:
            call, ok = "doublet_candidate", not drop_doublets
        elif (n_h > 1 and not ambient_h) or (n_l > 1 and not ambient_l):
            # Extra chain too strong to call background, too weak to call a
            # second cell. Keep it, but say so.
            call, ok = "keep_flagged", True
        elif n_h > 1 or n_l > 1:
            call, ok = "keep_ambient_removed", True
        else:
            call, ok = "keep", True

        stats.append({
            col_cell: cell_id,
            "dp_call": call,
            "dp_kept": ok,
            "n_heavy": n_h,
            "n_light": n_l,
            "top_heavy_umi": top_h,
            "second_heavy_umi": sec_h,
            "top_light_umi": top_l,
            "second_light_umi": sec_l,
            "r_heavy": r_h,
            "r_light": r_l,
            "second_heavy_junction": sec_h_junction,
            "second_heavy_recurrent": sec_h_recurrent,
            "second_heavy_recurrence_cells": sec_h_recurrence_cells,
            "ambient_heavy": ambient_h,
            "ambient_light": ambient_l,
            "multi_heavy": n_h > 1,
            "multi_light": n_l > 1,
            "doublet_candidate": doublet,
        })

        cell_rows = work.index[work[col_cell] == cell_id]
        if ok:
            pass_indices.extend(keep)
            for ix in cell_rows.difference(pd.Index(keep)):
                fail_records.append((ix, "secondary_or_unusable"))
        else:
            for ix in cell_rows:
                fail_records.append((ix, call))

    # Pass 1 only sees cells with at least one usable contig, and pass 2 walks
    # that same dict -- so a cell whose contigs are ALL non-productive, low
    # confidence or off-locus was reaching neither pass_df nor fail_df nor
    # cell_stats, silently vanishing against this module's own contract that
    # every input row comes back somewhere. Fail them explicitly.
    seen = set(pass_indices) | {ix for ix, _ in fail_records}
    for ix in work.index.difference(pd.Index(list(seen))):
        fail_records.append((ix, "no_usable_contig"))

    helper_cols = ["_is_heavy", "_is_light", "_umi", "_productive", "_high_conf", "_usable"]
    pass_df = work.loc[pass_indices].drop(columns=helper_cols)
    fail_df = work.loc[[ix for ix, _ in fail_records]].drop(columns=helper_cols)
    # Hand the caller's own labels back.
    pass_df.index = original_index[pass_df.index]
    fail_df.index = original_index[fail_df.index]
    if fail_records:
        fail_df = fail_df.assign(dp_reason=[reason for _, reason in fail_records])
    else:
        fail_df = fail_df.assign(dp_reason=pd.Series(dtype=object))

    cell_stats = pd.DataFrame(stats)
    if not cell_stats.empty:
        cell_stats = cell_stats.set_index(col_cell)
        attach = cell_stats.reindex(pass_df[col_cell].values)
        attach.index = pass_df.index
        for c in attach.columns:
            pass_df[c] = attach[c]

    log.info(
        "dominant_pair_qc: %d cells -> %s",
        len(cell_stats),
        ", ".join(f"{k}={v}" for k, v in cell_stats["dp_call"].value_counts().items())
        if not cell_stats.empty else "no cells",
    )
    return pass_df, fail_df, cell_stats


def second_heavy_diagnostics(
    cell_stats: pd.DataFrame,
    bins: Sequence[float] = (0, 1, 2, 3, 5, 10, 20, 50, 1e9),
) -> dict:
    """What the extra heavy chains in this dataset actually look like.

    This is the analysis to run *before* fixing thresholds: it answers whether
    the second heavy chains are low-UMI background from expanded clones (ambient)
    or comparably abundant receptors (dual/doublet).

    Returns a dict of frames: ``umi_distribution`` (second-heavy UMI histogram),
    ``ratio_distribution`` (second/top ratio histogram) and ``recurrence``
    (how often the second heavy is another cell's primary chain).
    """
    multi = cell_stats[cell_stats.get("multi_heavy", False) == True]  # noqa: E712
    if multi.empty:
        empty = pd.DataFrame()
        return {"n_multi_heavy": 0, "umi_distribution": empty,
                "ratio_distribution": empty, "recurrence": empty}

    umi_hist = (
        pd.cut(multi["second_heavy_umi"], bins=list(bins), right=True)
        .value_counts().sort_index().rename("cells").to_frame()
    )
    ratio_hist = (
        pd.cut(multi["r_heavy"], bins=[0, .05, .1, .2, .3, .5, .75, 1.01], right=True)
        .value_counts().sort_index().rename("cells").to_frame()
    )
    n_rec = int(multi["second_heavy_recurrent"].sum())
    recurrence = pd.DataFrame({
        "cells": [n_rec, len(multi) - n_rec],
        "fraction": [n_rec / len(multi), 1 - n_rec / len(multi)],
    }, index=["second_heavy_is_expanded_clone", "second_heavy_private"])

    return {
        "n_multi_heavy": len(multi),
        "umi_distribution": umi_hist,
        "ratio_distribution": ratio_hist,
        "recurrence": recurrence,
    }


def retention_by_celltype(
    cell_stats: pd.DataFrame,
    celltype: pd.Series,
    strict_kept: Optional[pd.Index] = None,
) -> pd.DataFrame:
    """Retention per GEX cell type, dominant-pair vs strict 1H1L.

    ``celltype`` maps cell id -> label (e.g. from the GEX object). A large gap
    between the two columns for plasma cells is the signature of a chain-count
    filter discarding expanded clones rather than doublets.
    """
    ct = celltype.reindex(cell_stats.index)
    out = pd.DataFrame({"n_vdj_cells": ct.groupby(ct).size()})
    out["dominant_pair_kept"] = (
        cell_stats["dp_kept"].groupby(ct).sum().astype(int)
    )
    out["dominant_pair_retention"] = out["dominant_pair_kept"] / out["n_vdj_cells"]
    if strict_kept is not None:
        strict_flag = pd.Series(cell_stats.index.isin(strict_kept), index=cell_stats.index)
        out["strict_1H1L_kept"] = strict_flag.groupby(ct).sum().astype(int)
        out["strict_1H1L_retention"] = out["strict_1H1L_kept"] / out["n_vdj_cells"]
        out["retention_gain"] = out["dominant_pair_retention"] - out["strict_1H1L_retention"]
    return out


def compare_with_strict(
    df: pd.DataFrame,
    col_cell: str = "cell_id",
    **kwargs,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.Index]:
    """Run dominant-pair QC and strict 1H1L side by side.

    Keeps the strict result available as the sensitivity analysis the main
    method should be checked against, rather than replacing it.

    Returns ``(pass_df, fail_df, cell_stats, strict_kept_cell_ids)``.
    """
    from .qc import cell_level_qc

    pass_df, fail_df, cell_stats = dominant_pair_qc(df, col_cell=col_cell, **kwargs)

    strict_pass, _ = cell_level_qc(
        df,
        col_cell=col_cell,
        col_locus=kwargs.get("col_locus", "locus"),
        col_umi=kwargs.get("col_umi", "umi_count"),
        chain_type=kwargs.get("chain_type", "IG"),
        logic_num_hl="1H_1L",
        col_productive=kwargs.get("col_productive", "productive"),
    )
    strict_kept = pd.Index(strict_pass[col_cell].unique())
    return pass_df, fail_df, cell_stats, strict_kept
