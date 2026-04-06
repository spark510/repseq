#!/usr/bin/env python3
"""Native germline reconstruction — replaces Change-O CreateGermlines.py dependency.

Reads AIRR-format TSV + IMGT-gapped reference FASTAs and reconstructs
germline_alignment, germline_alignment_d_mask, germline_alignment_v_region,
and germline_regions columns.
"""

from __future__ import annotations

import logging
import re
from itertools import groupby
from pathlib import Path

import pandas as pd

log = logging.getLogger("repseq")

# ---------------------------------------------------------------------------
# Gene-call parsing (ported from changeo.Gene)
# ---------------------------------------------------------------------------
_allele_re = re.compile(r"(IG[HLK]|TR[ABGD])[VDJ][A-Z0-9]+[-/\w]*\*[\.\w]+")


def _first_allele(call: str | None) -> str | None:
    """Return the first allele from a (possibly comma-separated) gene call."""
    if call is None or str(call).strip() in ("", "nan", "None", "NA"):
        return None
    m = _allele_re.search(str(call))
    return m.group(0) if m else None


# ---------------------------------------------------------------------------
# Reference FASTA reader
# ---------------------------------------------------------------------------

def read_germline_fastas(paths: list[str | Path]) -> dict[str, str]:
    """Read one or more FASTA files/directories into ``{allele: sequence}``."""
    refs: dict[str, str] = {}
    for p in paths:
        p = Path(p)
        files = sorted(p.glob("*.fasta")) if p.is_dir() else [p]
        if p.is_dir():
            files.extend(sorted(p.glob("*.fa")))
            files.extend(sorted(p.glob("*.fna")))
        for fp in files:
            name: str | None = None
            seq_parts: list[str] = []
            for line in fp.read_text().splitlines():
                line = line.strip()
                if line.startswith(">"):
                    if name is not None:
                        refs[name] = "".join(seq_parts)
                    name = line[1:].split()[0]
                    seq_parts = []
                elif name is not None:
                    seq_parts.append(line)
            if name is not None:
                refs[name] = "".join(seq_parts)
    return refs


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _safe_int(val, default: int = 0) -> int:
    try:
        return int(val)
    except (TypeError, ValueError):
        return default


# ---------------------------------------------------------------------------
# Single-record germline builder
# ---------------------------------------------------------------------------

def build_germline(
    row: pd.Series | dict,
    references: dict[str, str],
    seq_field: str = "sequence_alignment",
    v_field: str = "v_call",
    d_field: str = "d_call",
    j_field: str = "j_call",
) -> tuple[dict | None, dict | None]:
    """Build germline sequences for a single AIRR record.

    Parameters
    ----------
    row : Series or dict with AIRR fields
    references : ``{allele: IMGT-gapped sequence}``

    Returns
    -------
    (germlines, genes) where *germlines* is
    ``{full, dmask, vonly, regions}`` or ``None`` on failure.
    *genes* is ``{v, d, j}`` allele calls or ``None``.
    """
    seq = str(row.get(seq_field, ""))
    if not seq or seq in ("nan", "None", "NA"):
        return None, None

    # --- V germline ---
    vgene = _first_allele(row.get(v_field))
    vstart = _safe_int(row.get("v_germline_start"), 1) - 1  # 0-based
    vend = _safe_int(row.get("v_germline_end"), 0)
    vlen = max(vend - vstart, 0)

    if vgene is None:
        germ_v = "N" * vlen
    elif vgene in references:
        vref = references[vgene]
        germ_v = vref[vstart: vstart + vlen]
        pad = vlen - len(germ_v)
        if pad > 0:
            germ_v += "N" * pad
    else:
        log.debug("V allele %s not in references", vgene)
        return None, None

    # --- D germline ---
    dgene = _first_allele(row.get(d_field))
    dstart = _safe_int(row.get("d_germline_start"), 1) - 1
    dend = _safe_int(row.get("d_germline_end"), 0)
    dlen = max(dend - dstart, 0)

    if dgene is None:
        germ_d = ""
    elif dgene in references:
        dref = references[dgene]
        germ_d = dref[dstart: dstart + dlen]
    else:
        log.debug("D allele %s not in references", dgene)
        return None, None

    # --- J germline ---
    jgene = _first_allele(row.get(j_field))
    jstart = _safe_int(row.get("j_germline_start"), 1) - 1
    jend = _safe_int(row.get("j_germline_end"), 0)
    jlen = max(jend - jstart, 0)

    if jgene is None:
        germ_j = "N" * jlen
    elif jgene in references:
        jref = references[jgene]
        germ_j = jref[jstart: jstart + jlen]
        pad = jlen - len(germ_j)
        if pad > 0:
            germ_j += "N" * pad
    else:
        log.debug("J allele %s not in references", jgene)
        return None, None

    # --- N/P regions ---
    np1 = _safe_int(row.get("np1_length"), 0)
    np2 = _safe_int(row.get("np2_length"), 0)

    # --- Stitch full germline ---
    full = germ_v + ("N" * np1) + germ_d + ("N" * np2) + germ_j

    # Length check
    if abs(len(full) - len(seq)) > 0:
        log.debug("Germline length %d != sequence length %d", len(full), len(seq))
        return None, None

    # D-masked version: V + N-pad(middle) + J
    dmask = germ_v + ("N" * (len(full) - len(germ_v) - len(germ_j))) + germ_j

    # V-only
    vonly = germ_v

    # Region string
    regions = ("V" * len(germ_v)
               + "N" * np1
               + "D" * len(germ_d)
               + "N" * np2
               + "J" * len(germ_j))

    germlines = {
        "full": full.upper(),
        "dmask": dmask.upper(),
        "vonly": vonly.upper(),
        "regions": regions,
    }
    genes = {"v": vgene, "d": dgene, "j": jgene}
    return germlines, genes


# ---------------------------------------------------------------------------
# Clonal germline builder
# ---------------------------------------------------------------------------

def build_clonal_germline(
    rows: list[pd.Series],
    references: dict[str, str],
    seq_field: str = "sequence_alignment",
    v_field: str = "v_call",
    d_field: str = "d_call",
    j_field: str = "j_call",
) -> tuple[dict | None, dict | None]:
    """Build a consensus germline for a clone group.

    Picks the consensus V/J calls (most frequent), uses the longest
    sequence among those with consensus calls, then delegates to
    :func:`build_germline`.
    """
    if not rows:
        return None, None

    from collections import Counter

    v_counts: Counter[str | None] = Counter()
    j_counts: Counter[str | None] = Counter()
    max_len = 0

    for r in rows:
        v_counts[_first_allele(r.get(v_field))] += 1
        j_counts[_first_allele(r.get(j_field))] += 1
        slen = len(str(r.get(seq_field, "")))
        if slen > max_len:
            max_len = slen

    v_max = max(v_counts.values())
    j_max = max(j_counts.values())
    v_cons = {k for k, v in v_counts.items() if v == v_max}
    j_cons = {k for k, v in j_counts.items() if v == j_max}

    # Pick consensus record: matching V+J, longest seq
    candidates = [
        r for r in rows
        if _first_allele(r.get(v_field)) in v_cons
        and _first_allele(r.get(j_field)) in j_cons
        and len(str(r.get(seq_field, ""))) == max_len
    ]
    if not candidates:
        candidates = [
            r for r in rows
            if _first_allele(r.get(v_field)) in v_cons
            and _first_allele(r.get(j_field)) in j_cons
        ]
    if not candidates:
        return None, None

    # Resolve ties by sequence_id
    cons = sorted(candidates, key=lambda r: str(r.get("sequence_id", "")))[0]

    # Pad sequences to max_len and adjust j_germline_end
    pad_needed = max_len - len(str(cons.get(seq_field, "")))
    if pad_needed > 0:
        cons = dict(cons) if not isinstance(cons, dict) else cons
        cons[seq_field] = str(cons.get(seq_field, "")) + ("N" * pad_needed)
        cons["j_germline_end"] = _safe_int(cons.get("j_germline_end"), 0) + pad_needed

    return build_germline(cons, references, seq_field, v_field, d_field, j_field)


# ---------------------------------------------------------------------------
# High-level: process a whole DB file
# ---------------------------------------------------------------------------

def create_germlines(
    db_path: str | Path,
    ref_paths: list[str | Path],
    *,
    seq_field: str = "sequence_alignment",
    v_field: str = "v_call",
    d_field: str = "d_call",
    j_field: str = "j_call",
    clone_field: str = "clone_id",
    cloned: bool = True,
    germ_types: tuple[str, ...] = ("full", "dmask", "vonly", "regions"),
    out_dir: str | Path | None = None,
    out_name: str | None = None,
) -> dict[str, str | None]:
    """Read an AIRR TSV, reconstruct germlines, write pass/fail output.

    Returns ``{pass: path, fail: path}`` of output files.
    """
    db_path = Path(db_path)
    references = read_germline_fastas(ref_paths)
    if not references:
        raise ValueError(f"No germline references loaded from {ref_paths}")

    df = pd.read_csv(db_path, sep="\t")
    total = len(df)
    log.info("CreateGermlines: %d records from %s", total, db_path.name)

    # Prepare output columns
    germ_col_map = {}
    if "full" in germ_types:
        germ_col_map["full"] = "germline_alignment"
    if "dmask" in germ_types:
        germ_col_map["dmask"] = "germline_alignment_d_mask"
    if "vonly" in germ_types:
        germ_col_map["vonly"] = "germline_alignment_v_region"
    if "regions" in germ_types:
        germ_col_map["regions"] = "germline_regions"

    for col in germ_col_map.values():
        df[col] = ""
    if cloned:
        df["germline_v_call"] = ""
        df["germline_d_call"] = ""
        df["germline_j_call"] = ""

    pass_mask = pd.Series(False, index=df.index)

    if cloned and clone_field in df.columns:
        # Group by clone
        for clone_id, group_df in df.groupby(clone_field, sort=False):
            idxs = group_df.index.tolist()
            rows_list = [df.loc[i] for i in idxs]

            if len(rows_list) == 1:
                germlines, genes = build_germline(
                    rows_list[0], references, seq_field, v_field, d_field, j_field
                )
            else:
                germlines, genes = build_clonal_germline(
                    rows_list, references, seq_field, v_field, d_field, j_field
                )

            if germlines is not None:
                for gtype, col in germ_col_map.items():
                    df.loc[idxs, col] = germlines[gtype]
                if genes:
                    df.loc[idxs, "germline_v_call"] = genes.get("v", "")
                    df.loc[idxs, "germline_d_call"] = genes.get("d", "")
                    df.loc[idxs, "germline_j_call"] = genes.get("j", "")
                pass_mask.loc[idxs] = True
    else:
        # Per-record — collect results in bulk, then assign
        germ_results = {col: {} for col in germ_col_map.values()}
        gene_results = {"germline_v_call": {}, "germline_d_call": {}, "germline_j_call": {}}
        pass_idxs = []
        for idx, row in df.iterrows():
            germlines, genes = build_germline(
                row, references, seq_field, v_field, d_field, j_field
            )
            if germlines is not None:
                for gtype, col in germ_col_map.items():
                    germ_results[col][idx] = germlines[gtype]
                if cloned and genes:
                    gene_results["germline_v_call"][idx] = genes.get("v", "")
                    gene_results["germline_d_call"][idx] = genes.get("d", "")
                    gene_results["germline_j_call"][idx] = genes.get("j", "")
                pass_idxs.append(idx)
        # Bulk assign
        for col, vals in germ_results.items():
            if vals:
                df[col] = df[col].copy()
                df.loc[list(vals.keys()), col] = pd.Series(vals)
        for col, vals in gene_results.items():
            if vals:
                if col not in df.columns:
                    df[col] = ""
                df.loc[list(vals.keys()), col] = pd.Series(vals)
        pass_mask.loc[pass_idxs] = True

    pass_df = df[pass_mask]
    fail_df = df[~pass_mask]

    # Write output
    out_dir = Path(out_dir) if out_dir else db_path.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = out_name or db_path.stem

    result: dict[str, str | None] = {"pass": None, "fail": None}
    if len(pass_df) > 0:
        p = out_dir / f"{stem}_germ-pass.tsv"
        pass_df.to_csv(p, sep="\t", index=False)
        result["pass"] = str(p)
    if len(fail_df) > 0:
        p = out_dir / f"{stem}_germ-fail.tsv"
        fail_df.to_csv(p, sep="\t", index=False)
        result["fail"] = str(p)

    log.info("CreateGermlines done: %d pass, %d fail", len(pass_df), len(fail_df))
    return result
