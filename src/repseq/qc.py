#!/usr/bin/env python3
"""Quality control and database splitting for BCR/TCR sequences.

Port of old/bcr_qc.R perform_qc_seq() and split_db() logic.
"""

from __future__ import annotations
import logging
import re
from typing import Optional, Sequence, Tuple
import numpy as np
import pandas as pd

from repseq.utils import ACGT, UMI_COUNT_COLUMNS, resolve_umi_counts

log = logging.getLogger("repseq")

# Recognized cell-level H/L logic options (c2b2 bcr_qc.R perform_qc_cell).
_RECOGNIZED_HL = {"1H_1L", "1H_min1L", "1H", "1H_min1L_or_min1H_1L"}


def _detect_tr_av_dv(vg: str) -> bool:
    """Check if a TCR V gene annotation contains the TRAV/DV pattern.
    Examples: TRAV29/DV5*01, TRAV38-2/DV8*01, TRAV14D-3/DV8*06
    """
    return bool(re.match(r"^TRAV[\w-]+/DV[\w-]+\*", vg))


def _split_tr_av_dv(vg: str) -> tuple[str, str]:
    """Split a TRAV/DV annotation into (TRAV..., TRDV...) parts.
    E.g. 'TRAV14D-3/DV8*06' -> ('TRAV14D-3*06', 'TRDV8*06')
    """
    slash_parts = vg.split("/")
    star_parts = vg.split("*")
    s_av = slash_parts[0] + "*" + star_parts[1]
    s_dv = "TR" + slash_parts[1]
    return s_av, s_dv


def _extract_chain_prefix(gene: str, separator: str = ",") -> set[str]:
    """Extract 3-char chain prefixes (IGH, IGK, IGL, TRA, TRB, etc.) from gene call.
    Handles comma-separated multiple annotations.
    """
    if not gene or gene.upper() in ("", "NA", "NONE"):
        return set()
    prefixes = set()
    for part in gene.upper().split(separator):
        part = part.strip()
        m = re.search(r"[IT][GR][HKLABGD]", part)
        if m:
            prefixes.add(m.group()[:3])
    return prefixes


def _inspect_chain_consistency(vg, dg, jg, cg, chain_type="IG", separator=",") -> bool:
    """Check that all non-empty gene annotations share the same chain prefix."""
    all_prefixes = set()
    for gene in (vg, dg, jg, cg):
        if gene is None:
            continue
        s = str(gene).strip()
        if not s or s.upper() in ("NA", "NONE", "NAN"):
            continue
        prefixes = _extract_chain_prefix(s, separator)
        all_prefixes.update(prefixes)
    if len(all_prefixes) == 0:
        return True  # nothing to check
    return len(all_prefixes) == 1


def check_valid_vj(df: pd.DataFrame, col_v: str, col_j: str, chain_type: str = "IG") -> pd.Series:
    """Check that V and J calls start with the expected chain type prefix (IG or TR)."""
    pat = rf"(?:^|\s){chain_type}"
    if col_v in df.columns:
        valid_v = df[col_v].astype(str).str.upper().str.contains(pat, regex=True, na=False)
    else:
        valid_v = pd.Series(True, index=df.index)
    if col_j in df.columns:
        valid_j = df[col_j].astype(str).str.upper().str.contains(pat, regex=True, na=False)
    else:
        valid_j = pd.Series(True, index=df.index)
    return valid_v & valid_j


def check_chain_consistency(df: pd.DataFrame, col_v: str, col_d: str, col_j: str,
                            col_c: Optional[str] = None, chain_type: str = "IG") -> pd.Series:
    """Check that V/D/J/C calls all share the same chain prefix per row."""
    # Fast path for IG: vectorized prefix extraction + comparison
    if chain_type == "IG":
        pat = r"([IT][GR][HKLABGD])"
        gene_cols = [col_v, col_d, col_j]
        if col_c:
            gene_cols.append(col_c)

        all_prefixes = []
        for c in gene_cols:
            if c not in df.columns:
                continue
            s = df[c].astype(str).str.upper().str.strip()
            # Extract first chain prefix
            prefix = s.str.extract(pat, expand=False).str[:3]
            # Mark empty/NA as NaN (skip in comparison)
            skip = s.isin({"", "NA", "NONE", "NAN"}) | df[c].isna()
            prefix = prefix.where(~skip)
            all_prefixes.append(prefix)

        if not all_prefixes:
            return pd.Series(True, index=df.index)

        # All non-null prefixes must be equal
        stacked = pd.concat(all_prefixes, axis=1)
        def _all_same(row):
            vals = row.dropna().unique()
            return len(vals) <= 1
        return stacked.apply(_all_same, axis=1)

    # TCR path: keep row-wise for TRAV/DV complexity
    def _row_consistent(row):
        cols = [col_v, col_d, col_j]
        if col_c:
            cols.append(col_c)
        genes = []
        for c in cols:
            if c in row.index:
                genes.append(row.get(c))
            else:
                genes.append(None)

        vg = genes[0]
        if vg and not pd.isna(vg):
            vg_str = str(vg).upper()
            parts = vg_str.split(",")
            has_av_dv = any(_detect_tr_av_dv(p.strip()) for p in parts)
            if has_av_dv:
                av_parts = []
                dv_parts = []
                other_parts = []
                for p in parts:
                    p = p.strip()
                    if _detect_tr_av_dv(p):
                        av, dv = _split_tr_av_dv(p)
                        av_parts.append(av)
                        dv_parts.append(dv)
                    else:
                        other_parts.append(p)
                vg_av = ",".join(av_parts + other_parts)
                if _inspect_chain_consistency(vg_av, genes[1], genes[2], genes[3] if len(genes) > 3 else None, chain_type):
                    return True
                vg_dv = ",".join(dv_parts + other_parts)
                return _inspect_chain_consistency(vg_dv, genes[1], genes[2], genes[3] if len(genes) > 3 else None, chain_type)

        return _inspect_chain_consistency(*genes[:4] if len(genes) >= 4 else (*genes, *([None] * (4 - len(genes)))), chain_type=chain_type)

    return df.apply(_row_consistent, axis=1)


def check_none_empty(df: pd.DataFrame, cols: Sequence[str]) -> pd.Series:
    """Check that specified columns are not empty ('') or '[Nn]one'.

    Mirrors R inspect: ``(tolower(x) != "none" & x != "") | is.na(x)``.
    Rows that are NA for the column are skipped (pass).
    """
    keep = pd.Series(True, index=df.index)
    for c in cols:
        if c not in df.columns:
            continue
        is_na = df[c].isna()
        s = df[c].astype(str)
        s_lower = s.str.lower()
        # bad = exactly "none" (case-insensitive) or exactly empty ""
        bad = (s_lower == "none") | (s == "")
        # NA rows skipped (pass); only non-NA bad rows fail
        keep &= (~bad) | is_na
    return keep


def check_na(df: pd.DataFrame, cols: Sequence[str]) -> pd.Series:
    """Check that specified columns are not NA."""
    keep = pd.Series(True, index=df.index)
    for c in cols:
        if c in df.columns:
            keep &= ~df[c].isna()
    return keep


def check_n_count(df: pd.DataFrame, cols: Sequence[str], max_n: int = 10,
                  last_pos: Optional[Sequence[int]] = None, as_perc: bool = False,
                  col_germ: Optional[str] = None) -> pd.Series:
    """Check that N count in specified columns doesn't exceed max_n.
    Rows with empty/None/NA germline are skipped (pass by default).
    If last_pos is given, truncate to that position before counting.
    """
    keep = pd.Series(True, index=df.index)

    # Determine rows to skip (empty/None/NA germline)
    skip = pd.Series(False, index=df.index)
    if col_germ and col_germ in df.columns:
        germ = df[col_germ].astype(str).str.strip().str.upper()
        skip = df[col_germ].isna() | (germ == "") | (germ == "NONE") | (germ == "NAN")

    positions = last_pos if last_pos else [None] * len(cols)
    for i, c in enumerate(cols):
        if c not in df.columns:
            continue
        s = df[c].astype(str).str.upper()
        pos = positions[i] if i < len(positions) else None
        if pos is not None:
            s = s.str[:pos]
        n_count = s.str.count("N")
        if as_perc:
            lengths = s.str.len().replace(0, np.nan)
            n_count = n_count / lengths * 100
        keep &= (n_count <= max_n) | skip
    return keep


def check_nonatgc(df: pd.DataFrame, col_obsv: str, col_germ: Optional[str] = None,
                  max_val: int = 4, last_pos: Optional[int] = None,
                  as_perc: bool = False) -> pd.Series:
    """Check non-ATGC positions in observed sequence.
    If col_germ is given, only count positions where germline is ATGC.
    Rows with empty/None/NA germline are skipped.
    """
    if col_obsv not in df.columns:
        return pd.Series(True, index=df.index)

    skip = pd.Series(False, index=df.index)
    if col_germ and col_germ in df.columns:
        germ_raw = df[col_germ].astype(str).str.strip().str.upper()
        skip = df[col_germ].isna() | (germ_raw == "") | (germ_raw == "NONE") | (germ_raw == "NAN")

    obsv_s = df[col_obsv].astype(str).str.upper()
    if last_pos is not None:
        obsv_s = obsv_s.str[:last_pos]

    if col_germ and col_germ in df.columns:
        germ_s = df[col_germ].astype(str).str.upper()
        if last_pos is not None:
            germ_s = germ_s.str[:last_pos]
        # R behavior: drop positions where germline is non-ATGC from the
        # observed sequence, then count non-ATGC in the remainder. The
        # percentage denominator is the length AFTER dropping those positions.
        def _count_denom_row(obsv, germ):
            length = min(len(obsv), len(germ))
            count = 0
            denom = 0
            for i in range(length):
                if germ[i] in ACGT:
                    denom += 1
                    if obsv[i] not in ACGT:
                        count += 1
            return count, denom
        pairs = [_count_denom_row(o, g) for o, g in zip(obsv_s, germ_s)]
        counts = pd.Series([p[0] for p in pairs], index=df.index, dtype=float)
        if as_perc:
            denoms = pd.Series(
                [p[1] for p in pairs], index=df.index, dtype=float,
            ).replace(0, np.nan)
            counts = counts / denoms * 100
    else:
        # Simple: count non-ATGC characters
        counts = obsv_s.str.len() - obsv_s.str.count(r"[ATGC]")
        if as_perc:
            denoms = obsv_s.str.len().replace(0, np.nan)
            counts = counts / denoms * 100

    return (counts <= max_val) | skip


def check_len_mod3(df: pd.DataFrame, cols: Sequence[str],
                   col_germ: Optional[str] = None) -> pd.Series:
    """Check that string lengths in specified columns are multiples of 3.
    Rows with empty/None/NA germline are skipped.
    """
    keep = pd.Series(True, index=df.index)

    skip = pd.Series(False, index=df.index)
    if col_germ and col_germ in df.columns:
        germ_raw = df[col_germ].astype(str).str.strip().str.upper()
        skip = df[col_germ].isna() | (germ_raw == "") | (germ_raw == "NONE") | (germ_raw == "NAN")

    for c in cols:
        if c not in df.columns:
            continue
        s = df[c].astype(str)
        # skip NA/empty/None values for that column too
        col_skip = df[c].isna() | (s.str.strip() == "") | (s.str.strip().str.upper() == "NONE")
        lengths = s.str.len()
        keep &= ((lengths % 3) == 0) | skip | col_skip
    return keep


def check_locus(df: pd.DataFrame, col_v: str, col_locus: str) -> pd.Series:
    """Check that V-call prefix matches locus column value."""
    if col_v not in df.columns or col_locus not in df.columns:
        return pd.Series(True, index=df.index)

    v_upper = df[col_v].astype(str).str.upper().str.strip()
    loc_upper = df[col_locus].astype(str).str.upper().str.strip()

    # Extract 3-char chain prefix from V call
    v_prefix = v_upper.str.extract(r"([IT][GR][HKLABGD])", expand=False).str[:3]
    loc_prefix = loc_upper.str[:3]

    # Skip rows with empty/NA values
    skip = v_upper.isin({"", "NA", "NONE", "NAN"}) | loc_upper.isin({"", "NA", "NONE", "NAN"}) | v_prefix.isna()

    return (v_prefix == loc_prefix) | skip


def perform_qc(
    df: pd.DataFrame,
    chain_type: str = "IG",
    col_v: str = "v_call",
    col_d: str = "d_call",
    col_j: str = "j_call",
    col_c: Optional[str] = None,
    col_obsv: str = "sequence_alignment",
    col_germ: Optional[str] = "germline_alignment",
    col_none_empty: Optional[Sequence[str]] = None,
    col_na: Optional[Sequence[str]] = None,
    col_n: Optional[Sequence[str]] = None,
    max_n: int = 10,
    last_pos_n: Optional[Sequence[int]] = None,
    as_perc_n: bool = False,
    max_nonatgc: int = 4,
    last_pos_nonatgc: Optional[int] = None,
    as_perc_nonatgc: bool = False,
    col_len_mod3: Optional[Sequence[str]] = None,
    col_locus: Optional[str] = None,
    do_check_valid_vj: bool = True,
    do_check_chain: bool = True,
    do_check_n: bool = True,
    do_check_nonatgc: bool = True,
    do_check_none_empty: bool = True,
    do_check_na: bool = True,
    do_check_len_mod3: bool = True,
    do_check_locus: bool = False,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Perform sequence-level QC. Returns (pass_df, fail_df)."""
    keep = pd.Series(True, index=df.index)

    if do_check_valid_vj:
        keep &= check_valid_vj(df, col_v, col_j, chain_type)

    if do_check_chain:
        keep &= check_chain_consistency(df, col_v, col_d, col_j, col_c, chain_type)

    if do_check_none_empty and col_none_empty:
        keep &= check_none_empty(df, col_none_empty)

    if do_check_na and col_na:
        keep &= check_na(df, col_na)

    if do_check_n and col_n:
        keep &= check_n_count(df, col_n, max_n, last_pos_n, as_perc_n, col_germ)

    if do_check_nonatgc:
        keep &= check_nonatgc(df, col_obsv, col_germ, max_nonatgc, last_pos_nonatgc, as_perc_nonatgc)

    if do_check_len_mod3 and col_len_mod3:
        keep &= check_len_mod3(df, col_len_mod3, col_germ)

    if do_check_locus and col_locus:
        keep &= check_locus(df, col_v, col_locus)

    return df[keep].copy(), df[~keep].copy()


def split_db(
    df: pd.DataFrame,
    chain_type: str = "IG",
    col_v: str = "v_call",
    col_locus: Optional[str] = None,
    col_prod: str = "productive",
    val_prod: str = "true",
    use_locus: bool = False,
) -> dict[str, pd.DataFrame]:
    """Split database by chain type (heavy/light) and productivity.

    For BCR: heavy = IGH, light = IGK+IGL
    For TCR: vdj = TRB+TRD, vj = TRA+TRG

    Returns dict like:
      {"heavy_pr": df, "heavy_npr": df, "light_pr": df, "light_npr": df}
    Or for TCR:
      {"vdj_pr": df, "vdj_npr": df, "vj_pr": df, "vj_npr": df}
    """
    out = {}

    # Determine productivity
    if col_prod in df.columns:
        is_prod = df[col_prod].astype(str).str.strip().str.lower().isin({"true", "t", "1", "yes", "y"})
    else:
        is_prod = pd.Series(True, index=df.index)

    # Determine chain from V call or locus
    if use_locus and col_locus and col_locus in df.columns:
        chain_col = df[col_locus].astype(str).str.upper().str.strip()
    elif col_v in df.columns:
        chain_col = df[col_v].astype(str).str.upper().str.strip().str.extract(
            r"([IT][GR][HKLABGD])", expand=False
        ).str[:3].fillna("")
    else:
        out["all_pr"] = df[is_prod].copy()
        out["all_npr"] = df[~is_prod].copy()
        return out

    if chain_type == "IG":
        heavy_mask = chain_col == "IGH"
        light_mask = chain_col.isin({"IGK", "IGL"})
        out["heavy_pr"] = df[heavy_mask & is_prod].copy()
        out["heavy_npr"] = df[heavy_mask & ~is_prod].copy()
        out["light_pr"] = df[light_mask & is_prod].copy()
        out["light_npr"] = df[light_mask & ~is_prod].copy()
    else:
        vdj_mask = chain_col.isin({"TRB", "TRD"})
        vj_mask = chain_col.isin({"TRA", "TRG"})
        out["vdj_pr"] = df[vdj_mask & is_prod].copy()
        out["vdj_npr"] = df[vdj_mask & ~is_prod].copy()
        out["vj_pr"] = df[vj_mask & is_prod].copy()
        out["vj_npr"] = df[vj_mask & ~is_prod].copy()

    return out


# ---------------------------------------------------------------------------
# Single-cell QC
# ---------------------------------------------------------------------------

def _select_chain_contigs(chain_df, umi_foldchange_cutoff, ntop, has_umi=True, cell_id=None):
    """Indices to keep for one chain of one cell.

    Contigs are ranked productive-first, then by UMI descending, so a
    non-productive contig can never outrank a productive one no matter how
    many UMIs it carries (dandelion sorts by ``["productive", "umi_count"]``
    for the same reason).

    cutoff is None  -> legacy: keep the single top-ranked contig.
    cutoff is set   -> keep up to ``ntop`` contigs that clear the fold-change
                       test described below.

    Raises:
        ValueError: 2+ contigs are still tied after the productive-first sort
            (i.e. picking one would depend on row order) and ``has_umi`` is
            False, so there's no principled way to break the tie. A single
            candidate never raises, UMI or not.
    """
    if len(chain_df) == 0:
        return []
    sort_cols = ["_productive", "_umi"] if "_productive" in chain_df.columns else ["_umi"]
    ordered = chain_df.sort_values(sort_cols, ascending=False)
    if not has_umi and len(ordered) > 1:
        top_key = tuple(ordered[sort_cols].iloc[0])
        tied = (ordered[sort_cols] == top_key).all(axis=1).sum()
        if tied > 1:
            raise ValueError(
                f"cell_level_qc: {tied} equally-ranked contigs for cell "
                f"{cell_id!r} (productive status tied, no usable UMI/count "
                f"column to break the tie) -- picking one would depend on "
                f"input row order, not biology. Provide a UMI/count column, "
                f"or resolve upstream (e.g. drop to a single contig per chain)."
            )
    if umi_foldchange_cutoff is None:
        return [ordered.index[0]]

    # dandelion's rule (check_contigs): a contig is retained when its UMI count
    # is at least `cutoff`-fold the LOWEST count in the chain (capped at 3),
    # AND is at least 3 in absolute terms. Comparing against the TOP contig
    # instead -- as this did originally -- inverts the parameter's meaning: a
    # larger cutoff became more permissive rather than stricter, and a genuine
    # second chain was discarded merely because the dominant one was large
    # (e.g. UMIs [100, 49] at cutoff=2 dropped the 49). The absolute floor is
    # what removes 1-2 UMI background contigs, which the top-relative form
    # kept unconditionally.
    umis = ordered["_umi"].astype(float)
    min_umi = min(float(umis.min()), 3.0)
    kept = []
    for idx, umi in zip(ordered.index, umis):
        if len(kept) >= max(1, ntop):
            break
        if not kept:
            kept.append(idx)          # dominant contig always represents the chain
            continue
        ratio_ok = (umi / min_umi) >= umi_foldchange_cutoff if min_umi > 0 else True
        if ratio_ok and umi >= 3:
            kept.append(idx)
    return kept


def _chain_pairing_label(n_vdj: int, n_vj: int) -> str:
    """scirpy-style chain_pairing category from heavy(VDJ)/light(VJ) counts."""
    if n_vdj > 2 or n_vj > 2:
        return "multichain"           # >2 of a type = allele-impossible -> doublet
    if n_vdj >= 1 and n_vj == 0:
        return "orphan_vdj"
    if n_vdj == 0 and n_vj >= 1:
        return "orphan_vj"
    if n_vdj == 1 and n_vj == 1:
        return "single_pair"
    if n_vdj == 2 and n_vj == 2:
        return "dual_full"
    if n_vdj == 2:
        return "extra_vdj"
    if n_vj == 2:
        return "extra_vj"
    return "no_chains"


def _second_chain_fields(chain_df: pd.DataFrame, prefix: str) -> dict:
    """V/J/C/junction/UMI of the 2nd-highest-UMI contig of a chain (None if <2)."""
    out = {f"{prefix}_v_call": None, f"{prefix}_j_call": None,
           f"{prefix}_c_call": None, f"{prefix}_junction": None,
           f"{prefix}_umi": None}
    if len(chain_df) < 2:
        return out
    second = chain_df.sort_values("_umi", ascending=False).iloc[1]
    jcol = "junction_aa" if "junction_aa" in chain_df.columns else "junction"
    for key, col in [("v_call", "v_call"), ("j_call", "j_call"),
                     ("c_call", "c_call"), ("junction", jcol)]:
        if col in chain_df.columns:
            out[f"{prefix}_{key}"] = second[col]
    out[f"{prefix}_umi"] = float(second["_umi"])
    return out


def _dual_annotation(heavy: pd.DataFrame, light: pd.DataFrame) -> dict:
    """Per-cell dual-chain annotation for the primary (kept) rows."""
    n_vdj, n_vj = len(heavy), len(light)
    ann = {
        "n_vdj": n_vdj,
        "n_vj": n_vj,
        "chain_pairing": _chain_pairing_label(n_vdj, n_vj),
        "is_multichain": bool(n_vdj > 2 or n_vj > 2),
    }
    ann.update(_second_chain_fields(heavy, "vdj2"))
    ann.update(_second_chain_fields(light, "vj2"))
    return ann


def productive_ratio(
    df: pd.DataFrame,
    groupby: str = "sample_id",
    col_productive: str = "productive",
    col_locus: str = "locus",
    by_locus: bool = False,
) -> pd.DataFrame:
    """Per-group productive / non-productive contig proportions.

    Mirrors dandelion ``tl.productive_ratio``. ``productive`` is treated as
    True for {T, TRUE, True, 1} (case-insensitive).

    Returns columns: group[, locus], n_total, n_productive, n_nonproductive,
    productive_ratio.
    """
    if groupby not in df.columns:
        raise ValueError(f"groupby column '{groupby}' not in data")
    work = df.copy()
    prod = work[col_productive].astype(str).str.upper().isin({"T", "TRUE", "1", "YES"})
    work["_prod"] = prod

    keys = [groupby] + ([col_locus] if by_locus and col_locus in work.columns else [])
    g = work.groupby(keys)
    out = g["_prod"].agg(["size", "sum"]).reset_index()
    out = out.rename(columns={"size": "n_total", "sum": "n_productive"})
    out["n_productive"] = out["n_productive"].astype(int)
    out["n_nonproductive"] = out["n_total"] - out["n_productive"]
    out["productive_ratio"] = out["n_productive"] / out["n_total"].replace(0, np.nan)
    rename = {groupby: "group"}
    return out.rename(columns=rename)


def cell_level_qc(
    df: pd.DataFrame,
    col_cell: str = "cell_id",
    col_locus: str = "locus",
    # umi_count, NOT consensus_count. consensus_count is PCR read depth;
    # umi_count is the true molecule count. When a cell has competing contigs
    # of the same chain the two can rank them differently, so the default
    # decides which contig represents the cell. Both CLI entry points now
    # pass umi_count explicitly, but the signature default is what any other
    # caller silently inherits -- it must not disagree with them.
    col_umi: str = "umi_count",
    chain_type: str = "IG",
    logic_num_hl: str = "1H_min1L",
    strict_heavy: bool = False,
    umi_foldchange_cutoff: Optional[float] = None,
    ntop_heavy: int = 1,
    ntop_light: int = 1,
    annotate_dual: bool = False,
    col_productive: Optional[str] = "productive",
    skip_cell_qc: bool = False,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Cell-level QC for single-cell BCR/TCR data.

    Heavy/light count logic (``logic_num_hl``, one of the four c2b2/R options):
      * ``1H_1L``                 : exactly 1 heavy AND exactly 1 light.
      * ``1H_min1L`` (default)    : heavy condition AND >=1 light; light trimmed to best.
      * ``1H``                    : heavy condition only; **all** light kept (R behaviour).
      * ``1H_min1L_or_min1H_1L``  : (exactly 1 heavy & >=1 light) OR (>=1 heavy & exactly
                                     1 light); the >1 chain trimmed to best.
    An **unrecognized** ``logic_num_hl`` (e.g. a typo) raises ``ValueError``
    naming the valid options -- it used to skip the H/L check entirely (all
    cells pass, no trimming), which silently ran no cell-level QC at all.

    ``strict_heavy`` controls the "heavy condition" for ``1H_min1L`` / ``1H``:
      * ``False`` (default, permissive): heavy ``>= 1`` — a cell with extra heavy
        contigs is kept, collapsing to the highest-UMI heavy (recovers genuine
        single cells whose extra heavy is ambient background).
      * ``True`` (R-faithful): heavy ``== 1`` — cells with 2+ heavy are dropped
        entirely (allelic exclusion: 2 productive heavy ~ doublet). Safer for
        paired (hl/propagate) clone modes where a wrong H-L pairing corrupts results.
    (``1H_1L`` and ``1H_min1L_or_min1H_1L`` have fixed semantics independent of this.)
    When multiple contigs of a kept chain exist, the highest-UMI contig is kept
    (tie-break: file order).

    UMI fold-change retention (opt-in, dandelion ``check_contigs`` style)
    --------------------------------------------------------------------
    ``umi_foldchange_cutoff`` defaults to ``None`` -> **legacy behaviour**: keep
    exactly the single highest-UMI contig per chain (``ntop_heavy=ntop_light=1``).
    When set to a number (e.g. ``2``), a secondary contig of the same chain is
    *retained* instead of dropped only if its UMI is within ``cutoff``-fold of the
    dominant contig (i.e. ``umi >= top_umi / cutoff``), up to ``ntop_heavy`` /
    ``ntop_light`` contigs. This keeps genuine dual-light cells while still
    removing low-UMI background contigs.

    Dual-chain annotation (opt-in, scirpy ``chain_qc`` style)
    --------------------------------------------------------
    ``annotate_dual=True`` (default ``False`` -> no change) adds **informational
    columns to the kept (primary) rows** instead of silently discarding the
    secondary chain to ``fail_df``. The primary pair (highest-UMI heavy + light)
    is still what passes for downstream clone analysis, but the second chain is
    *preserved as annotation* so genuine dual-IR cells are not lost, and a
    multichain (>2 of a type = allele-impossible -> likely doublet) flag is set
    so cells can be removed later by cross-referencing GEX doublet calls.

    Columns added (per cell, on the kept rows):
      ``n_vdj`` ``n_vj``            : productive heavy / light contig counts
      ``chain_pairing``            : single_pair | orphan_vdj | orphan_vj |
                                     extra_vdj | extra_vj | dual_full | multichain
      ``is_multichain``            : n_vdj>2 or n_vj>2 (doublet candidate by allele rule)
      ``vdj2_*`` / ``vj2_*``       : 2nd heavy / 2nd light V/J/C/junction/UMI (NaN if none)

    For TCR, a cell mixing the αβ system (TRB/TRA) with the γδ system (TRD/TRG)
    is invalid and the whole cell is failed.

    Args:
        skip_cell_qc: return every row unfiltered instead of raising when
            ``col_cell``/``col_locus`` are missing. Off by default: a
            column-name typo used to silently run no cell-level QC at all,
            with the missing H/L pairing filter only showing up as odd
            counts much later. Set this only when cell-level QC is
            genuinely not applicable to the input.

    Returns: (pass_df, fail_df)
    """
    missing = [c for c in (col_cell, col_locus) if c not in df.columns]
    if missing:
        if not skip_cell_qc:
            raise ValueError(
                f"cell_level_qc: column(s) {missing} not found in input "
                f"(have: {list(df.columns[:12])}). Pass skip_cell_qc=True to "
                f"return all rows unfiltered instead of raising."
            )
        log.warning(
            "cell_level_qc skipped (skip_cell_qc=True): column(s) %s not found "
            "in input (have: %s). No H/L pairing filter was applied — all %d "
            "rows pass unchanged.",
            ", ".join(missing), ", ".join(map(str, df.columns[:12])), len(df),
        )
        return df, pd.DataFrame(columns=df.columns)

    if chain_type == "IG":
        heavy_loci = {"IGH"}
        light_loci = {"IGK", "IGL"}
    else:
        heavy_loci = {"TRB", "TRD"}
        light_loci = {"TRA", "TRG"}

    locus_upper = df[col_locus].astype(str).str.upper()
    df = df.copy()
    df["_is_heavy"] = locus_upper.isin(heavy_loci)
    df["_is_light"] = locus_upper.isin(light_loci)
    df["_locus_u"] = locus_upper

    # Productivity, used to rank contigs (see _select_chain_contigs) and to
    # count chains per cell. Without it a NON-PRODUCTIVE contig that happens to
    # carry more UMIs than the real one becomes the cell's representative
    # chain, corrupting every downstream clone and mutation result for that
    # cell -- and under strict_heavy it makes a textbook single B cell look
    # like a 2-heavy doublet and discards it outright. dandelion filters to
    # productive first (check_contigs(productive_only=True)) and, where the two
    # are compared, sorts by ["productive", "umi_count"] so a productive contig
    # always outranks a non-productive one; this mirrors that.
    # Missing/absent column -> treat everything as productive, i.e. exactly
    # the previous behaviour, so callers whose input predates the column are
    # unaffected.
    if col_productive and col_productive in df.columns:
        df["_productive"] = (
            df[col_productive].astype(str).str.upper().isin({"T", "TRUE", "1", "YES"})
        )
    else:
        df["_productive"] = True

    # UMI count for tie-breaking. When no usable abundance column exists the
    # "keep the highest-UMI contig" rule silently degrades to "keep the first
    # row", so say it out loud rather than let an arbitrary contig represent
    # the cell (10x output lacking Cell Ranger counts hits exactly this).
    umi_vals, umi_src = resolve_umi_counts(df, col_umi)
    df["_umi"] = umi_vals
    if umi_src is None:
        log.warning(
            "cell_level_qc: no usable UMI/count column (looked for %s); multi-contig "
            "cells will keep an arbitrary contig instead of the most abundant one.",
            ", ".join(dict.fromkeys([col_umi, *UMI_COUNT_COLUMNS])),
        )

    if logic_num_hl not in _RECOGNIZED_HL:
        raise ValueError(
            f"cell_level_qc: unrecognized logic_num_hl={logic_num_hl!r}; "
            f"valid options are {sorted(_RECOGNIZED_HL)}. An unrecognized "
            f"value used to skip the H/L count check entirely (every cell "
            f"passing, none trimmed), which is indistinguishable from a "
            f"typo silently disabling cell-level QC."
        )

    pass_indices: list = []
    fail_indices: list = []
    dual_annot: dict = {}   # cell_id -> annotation dict (only if annotate_dual)

    for cell_id, cell_df in df.groupby(col_cell, sort=False):
        # TCR αβ/γδ mixing. A TRD contig alongside a TRA/TRB pair is NOT a
        # doublet: TRB and TRD rearrange at the same developmental stage and
        # TRD V genes show allelic inclusion, so an αβ T cell can genuinely
        # also carry a productive TRD chain (dandelion documents exactly this
        # and classes TRB+TRD together as its "VDJ" group, surfacing the case
        # as an "-exception" chain status rather than failing the cell).
        # Failing the whole cell here threw away the perfectly good αβ pair to
        # get rid of the TRD contig. Drop only the extra γδ contigs when a
        # usable αβ pair is present; fail the cell only when the two systems
        # genuinely conflict (both sides pair up).
        if chain_type != "IG":
            loci = set(cell_df["_locus_u"])
            ab, gd = loci & {"TRB", "TRA"}, loci & {"TRD", "TRG"}
            if ab and gd:
                ab_paired = {"TRB", "TRA"} <= loci
                gd_paired = {"TRD", "TRG"} <= loci
                if ab_paired and not gd_paired:
                    drop = cell_df.index[cell_df["_locus_u"].isin({"TRD", "TRG"})]
                    fail_indices.extend(drop.tolist())
                    cell_df = cell_df.drop(index=drop)
                elif gd_paired and not ab_paired:
                    drop = cell_df.index[cell_df["_locus_u"].isin({"TRA", "TRB"})]
                    fail_indices.extend(drop.tolist())
                    cell_df = cell_df.drop(index=drop)
                else:
                    fail_indices.extend(cell_df.index.tolist())
                    continue

        # Count only PRODUCTIVE contigs toward the per-cell chain tally. A
        # non-productive contig is not a functional chain, so counting it makes
        # a normal single cell look like a 2-heavy doublet (and, under
        # strict_heavy, get discarded).
        usable = cell_df[cell_df["_productive"]]
        nonproductive_idx = cell_df.index.difference(usable.index)
        heavy = usable[usable["_is_heavy"]]
        light = usable[usable["_is_light"]]
        n_h, n_l = len(heavy), len(light)
        if len(nonproductive_idx):
            fail_indices.extend(nonproductive_idx.tolist())
            cell_df = usable

        # Heavy condition: strict_heavy -> exactly 1 (R), else >=1 (permissive).
        heavy_ok = (n_h == 1) if strict_heavy else (n_h >= 1)
        if logic_num_hl == "1H_1L":
            ok = n_h == 1 and n_l == 1
        elif logic_num_hl == "1H_min1L":
            ok = heavy_ok and n_l >= 1
        elif logic_num_hl == "1H":
            ok = heavy_ok
        else:  # "1H_min1L_or_min1H_1L" (R: fixed semantics)
            ok = (n_h == 1 and n_l >= 1) or (n_h >= 1 and n_l == 1)

        if not ok:
            fail_indices.extend(cell_df.index.tolist())
            continue

        # Keep dominant heavy; for "1H" keep ALL light (R), else trim light to best.
        #
        # Per CELL, not per table. `umi_src is not None` only says the column
        # exists somewhere; resolve_umi_counts() fills missing values with 0,
        # so a cell whose own contigs all lack a UMI got _umi = 0 across the
        # board and still counted as "has UMI" because other cells had real
        # ones. The tie check below -- which exists precisely to stop an
        # arbitrary, row-order-dependent pick -- then never fired for exactly
        # the cells that cannot be ranked.
        has_umi = umi_src is not None and bool(
            pd.to_numeric(cell_df["_umi"], errors="coerce").fillna(0).gt(0).any()
        )
        # An unbreakable tie is a property of ONE cell, so it fails that cell
        # rather than the run: aborting mid-loop would throw away every other
        # sample's completed work, and the no-UMI warning above already tells
        # the user this table cannot rank contigs. The cell goes to fail_df,
        # where its rows stay visible and countable.
        try:
            keep = list(_select_chain_contigs(heavy, umi_foldchange_cutoff, ntop_heavy,
                                              has_umi=has_umi, cell_id=cell_id))
            if logic_num_hl == "1H":
                keep += light.index.tolist()
            else:
                keep += _select_chain_contigs(light, umi_foldchange_cutoff, ntop_light,
                                              has_umi=has_umi, cell_id=cell_id)
        except ValueError as exc:
            log.warning("cell_level_qc: %s -- failing this cell", exc)
            fail_indices.extend(cell_df.index.tolist())
            continue
        pass_indices.extend(keep)
        fail_indices.extend(cell_df.index.difference(keep).tolist())

        if annotate_dual:
            dual_annot[cell_id] = _dual_annotation(heavy, light)

    drop_cols = ["_is_heavy", "_is_light", "_umi", "_locus_u", "_productive"]
    pass_df = df.loc[pass_indices].drop(columns=drop_cols)
    fail_df = df.loc[fail_indices].drop(columns=drop_cols)

    if annotate_dual and dual_annot:
        annot_df = pd.DataFrame.from_dict(dual_annot, orient="index")
        attach = annot_df.reindex(pass_df[col_cell].values)
        attach.index = pass_df.index
        for c in attach.columns:
            pass_df[c] = attach[c]

    return pass_df, fail_df


def check_cross_sample_contamination(
    dfs: dict[str, pd.DataFrame],
    col_seq: str = "sequence_alignment",
    col_umi: str = "sequence_id",
) -> pd.DataFrame:
    """Pairwise overlap between samples in (UMI, sequence) identity.

    A UMI is a random barcode attached per molecule during library prep, and
    separate samples are separate preps, so the same UMI landing on the same
    sequence in two samples is not a coincidence to be expected: it means one
    physical molecule was counted in both. That is index hopping or handling
    contamination, and it inflates apparent cross-sample clone sharing.

    Sequence identity alone proves nothing -- the same donor genuinely carries
    the same clone in several tissues -- which is why the UMI is the
    discriminator.

    ``col_umi`` must name the UMI **barcode**, not a read count. pRESTO writes
    the barcode as the consensus sequence_id, which is this default. Passing a
    count column (consensus_count) silently tests something else entirely: two
    samples sharing a sequence at the same read depth.

    Args:
        dfs: {sample_id: DataFrame}

    Returns:
        Pairwise overlap counts, empty when clean.
    """
    # The UMI column has to exist in EVERY sample. Picking one that only some
    # samples carry, and substituting "" for the rest, matches those samples on
    # sequence alone -- which the same donor shares across tissues by design, so
    # it reports genuine biology as contamination.
    umi_col = None
    # consensus_count is deliberately not a fallback: it is a read depth, and
    # using it here silently tests "same sequence at the same depth" instead of
    # "same molecule", which reports shared clones as contamination.
    for alt in [col_umi, "sequence_id", "umis"]:
        if alt and all(alt in df.columns for df in dfs.values()):
            umi_col = alt
            break
    if umi_col is None:
        log.warning(
            "check_cross_sample_contamination: no UMI column present in every "
            "sample (looked for %s); cannot distinguish a shared molecule from "
            "a shared clone, so no comparison was made",
            ", ".join(dict.fromkeys([col_umi, "sequence_id", "umis"])),
        )
        return pd.DataFrame()

    sample_keys: dict[str, set] = {}
    for sample_id, df in dfs.items():
        keys = set()
        # A missing UMI is not a UMI. Coercing NaN to the string "nan" makes
        # every unbarcoded row in one sample match every unbarcoded row in
        # another, and under drop_minor one of them is then deleted.
        bad = {"", "nan", "none", "na", "<na>"}
        for seq, umi in zip(df[col_seq], df[umi_col]):
            seq_s, umi_s = str(seq), str(umi)
            if seq_s.strip().lower() in bad or umi_s.strip().lower() in bad:
                continue
            keys.add((umi_s, seq_s))
        sample_keys[sample_id] = keys

    results = []
    sample_list = sorted(sample_keys.keys())
    for i in range(len(sample_list)):
        for j in range(i + 1, len(sample_list)):
            s1, s2 = sample_list[i], sample_list[j]
            shared = sample_keys[s1] & sample_keys[s2]
            if shared:
                results.append({
                    "sample_1": s1,
                    "sample_2": s2,
                    "n_shared": len(shared),
                    "pct_of_s1": round(len(shared) / max(len(sample_keys[s1]), 1) * 100, 2),
                    "pct_of_s2": round(len(shared) / max(len(sample_keys[s2]), 1) * 100, 2),
                })

    return pd.DataFrame(results)


def drop_contaminant_minor_copies(
    dfs: dict[str, pd.DataFrame],
    col_seq: str = "sequence_alignment",
    col_umi: str = "sequence_id",
    col_reads: str = "consensus_count",
    min_ratio: float = 10.0,
) -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    """Drop the lesser-supported copy of each cross-sample (UMI, sequence) pair.

    When one molecule shows up in two samples, only one of them actually held
    it. The read counts say which: the source sample carries the molecule at
    full depth while the receiving sample sees a trace, because index hopping
    moves very little material. Keeping the trace copy would count a molecule in
    a sample it was never in, which is exactly the error that fabricates
    cross-tissue clone sharing.

    Only pairs where the larger read count is at least ``min_ratio`` times the
    smaller are resolved; anything closer than that is left alone in both
    samples, since the evidence does not say which side is real. A pair with no
    usable read counts is likewise left alone.

    Returns ``(dfs_without_minor_copies, dropped_rows)``. ``dropped_rows``
    records what was removed and why, so the decision stays auditable.
    """
    keys: dict[str, pd.Series] = {}
    for sample_id, df in dfs.items():
        if col_seq not in df.columns or col_umi not in df.columns:
            # Skip this sample only. Returning here abandoned the whole batch
            # while the message said one sample was being skipped, so every
            # other pair silently went unchecked.
            log.warning(
                "drop_contaminant_minor_copies: %s lacks %s/%s; excluded from "
                "the comparison", sample_id, col_umi, col_seq,
            )
            continue
        # Same rule as the diagnosis: a missing UMI or sequence is not an
        # identity, and must never make two rows look like one molecule.
        umi_s = df[col_umi].astype(str)
        seq_s = df[col_seq].astype(str)
        bad = {"", "nan", "none", "na", "<na>"}
        usable = ~(umi_s.str.strip().str.lower().isin(bad)
                   | seq_s.str.strip().str.lower().isin(bad))
        keys[sample_id] = (umi_s + "|" + seq_s).where(usable)

    if len(keys) < 2:
        log.warning(
            "drop_contaminant_minor_copies: fewer than 2 usable samples; "
            "nothing to compare"
        )
        return dfs, pd.DataFrame()

    drop_idx: dict[str, set] = {s: set() for s in dfs}
    records: list[dict] = []
    samples = sorted(keys)

    for i, s1 in enumerate(samples):
        for s2 in samples[i + 1:]:
            shared = set(keys[s1].dropna()) & set(keys[s2].dropna())
            if not shared:
                continue
            m1 = dfs[s1][keys[s1].isin(shared)]
            m2 = dfs[s2][keys[s2].isin(shared)]
            k1 = keys[s1][m1.index]
            k2 = keys[s2][m2.index]
            r2 = dict(zip(k2, m2.index))
            for idx1, key in zip(m1.index, k1):
                idx2 = r2.get(key)
                if idx2 is None:
                    continue
                try:
                    n1 = float(dfs[s1].at[idx1, col_reads])
                    n2 = float(dfs[s2].at[idx2, col_reads])
                except (KeyError, TypeError, ValueError):
                    continue
                # NaN survives float() and then loses every comparison, so the
                # second sample was picked as loser unconditionally and dropped
                # with NaN recorded as its read count. Without usable counts
                # there is no evidence for which side is real: keep both.
                if not (np.isfinite(n1) and np.isfinite(n2)):
                    continue
                hi, lo = max(n1, n2), min(n1, n2)
                if lo <= 0 or hi / lo < min_ratio:
                    continue          # too close to call; keep both
                loser, loser_idx = (s1, idx1) if n1 < n2 else (s2, idx2)
                winner = s2 if loser == s1 else s1
                drop_idx[loser].add(loser_idx)
                records.append({
                    "dropped_from": loser, "kept_in": winner,
                    "umi": str(key).split("|", 1)[0],
                    "reads_dropped": lo, "reads_kept": hi,
                    "ratio": round(hi / lo, 1),
                })

    out = {
        s: (df.drop(index=list(drop_idx[s])) if drop_idx[s] else df)
        for s, df in dfs.items()
    }
    n = sum(len(v) for v in drop_idx.values())
    if n:
        log.info("cross-sample contamination: dropped %d minor copies "
                 "(read ratio >= %g)", n, min_ratio)
    return out, pd.DataFrame(records)

