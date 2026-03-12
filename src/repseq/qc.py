#!/usr/bin/env python3
"""Quality control and database splitting for BCR/TCR sequences.

Port of old/bcr_qc.R perform_qc_seq() and split_db() logic.
"""

from __future__ import annotations
import re
from typing import Optional, Sequence, Tuple
import numpy as np
import pandas as pd

from repseq.utils import ACGT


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
    def _is_valid(s, ct):
        if pd.isna(s):
            return False
        s = str(s).upper()
        return bool(re.match(rf"^{ct}", s)) or bool(re.search(rf"\s{ct}", s))

    valid_v = df[col_v].apply(lambda x: _is_valid(x, chain_type)) if col_v in df.columns else pd.Series(True, index=df.index)
    valid_j = df[col_j].apply(lambda x: _is_valid(x, chain_type)) if col_j in df.columns else pd.Series(True, index=df.index)
    return valid_v & valid_j


def check_chain_consistency(df: pd.DataFrame, col_v: str, col_d: str, col_j: str,
                            col_c: Optional[str] = None, chain_type: str = "IG") -> pd.Series:
    """Check that V/D/J/C calls all share the same chain prefix per row."""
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
        # Handle TRAV/DV for TCR
        if chain_type == "TR" and vg and not pd.isna(vg):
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
                # Try AV combination
                vg_av = ",".join(av_parts + other_parts)
                if _inspect_chain_consistency(vg_av, genes[1], genes[2], genes[3] if len(genes) > 3 else None, chain_type):
                    return True
                # Try DV combination
                vg_dv = ",".join(dv_parts + other_parts)
                return _inspect_chain_consistency(vg_dv, genes[1], genes[2], genes[3] if len(genes) > 3 else None, chain_type)

        return _inspect_chain_consistency(*genes[:4] if len(genes) >= 4 else (*genes, *([None] * (4 - len(genes)))), chain_type=chain_type)

    return df.apply(_row_consistent, axis=1)


def check_none_empty(df: pd.DataFrame, cols: Sequence[str]) -> pd.Series:
    """Check that specified columns are not empty, 'None', or 'none'."""
    keep = pd.Series(True, index=df.index)
    for c in cols:
        if c not in df.columns:
            continue
        s = df[c].astype(str).str.strip().str.lower()
        keep &= (s != "") & (s != "none") & (s != "nan") & (~df[c].isna())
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

    def _count_nonatgc(row):
        obsv = str(row.get(col_obsv, "")).upper()
        if last_pos is not None:
            obsv = obsv[:last_pos]
        if col_germ and col_germ in row.index:
            germ = str(row.get(col_germ, "")).upper()
            if last_pos is not None:
                germ = germ[:last_pos]
            length = min(len(obsv), len(germ))
            count = sum(1 for i in range(length) if germ[i] in ACGT and obsv[i] not in ACGT)
            denom = length
        else:
            count = sum(1 for ch in obsv if ch not in ACGT)
            denom = len(obsv)

        if as_perc and denom > 0:
            return count / denom * 100
        return count

    counts = df.apply(_count_nonatgc, axis=1)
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

    def _match(row):
        v = str(row.get(col_v, "")).upper().strip()
        loc = str(row.get(col_locus, "")).upper().strip()
        if not v or not loc or v in ("NA", "NONE", "NAN") or loc in ("NA", "NONE", "NAN"):
            return True  # skip
        # Extract first 3 chars of V call (IGH, IGK, etc.)
        m = re.search(r"[IT][GR][HKLABGD]", v)
        if not m:
            return True
        return m.group()[:3] == loc[:3]

    return df.apply(_match, axis=1)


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
        def _get_chain(v):
            v = str(v).upper().strip()
            m = re.search(r"[IT][GR][HKLABGD]", v)
            return m.group()[:3] if m else ""
        chain_col = df[col_v].apply(_get_chain)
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
