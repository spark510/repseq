#!/usr/bin/env python3
"""Sequence post-processing for antibody expression prep.

Port of old/bcr_sequence_processing.R downstream helpers:
  - remove_imgt_gaps : strip in-frame IMGT '...' gaps from germ/obsv
  - clean_obsv       : IMGT-gap removal + germline patching of non-ATGC +
                       mod-3 trim + 5' spacer extraction (with review notes)
  - extract_3_prime_spacer : locus-specific 3' spacer (IGH 30 / IGK 27 / IGL 66)
  - translate_dna / translate_one_seq / translate_triplet : codon translation
    with IMGT gap handling ('...'->'.', '---'->'-') and IUPAC ambiguity
  - get_frames       : the three reading frames of a sequence

Coordinates are 1-based (as in the R original / AIRR), inclusive.
"""

from __future__ import annotations

import re
from typing import Optional

import pandas as pd


# ---------------------------------------------------------------------------
# Codon translation (standard genetic code) with IUPAC ambiguity support
# ---------------------------------------------------------------------------

_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

_ATGC = set("ATGCatgc")


def translate_triplet(triplet: str, ambiguous: bool = True) -> str:
    """Translate a single codon, mirroring the R translate_triplet.

    '...' -> '.', '---' -> '-', any other codon containing '-'/'.' -> 'X'.
    With ambiguous=True an IUPAC codon that encodes a single amino acid across
    all resolutions (e.g. GGN -> G) is translated; otherwise 'X'.
    """
    t = str(triplet).upper()
    if t == "...":
        return "."
    if t == "---":
        return "-"
    if "-" in t or "." in t:
        return "X"
    if len(t) != 3:
        return "X"
    if t in _CODON_TABLE:
        return _CODON_TABLE[t]
    if not ambiguous:
        return "X"
    # Expand IUPAC ambiguity: translate iff all resolutions agree.
    try:
        opts = [_IUPAC[c] for c in t]
    except KeyError:
        return "X"
    aas = set()
    for a in opts[0]:
        for b in opts[1]:
            for c in opts[2]:
                aas.add(_CODON_TABLE.get(a + b + c, "X"))
                if len(aas) > 1:
                    return "X"
    return aas.pop() if len(aas) == 1 else "X"


def translate_one_seq(sequence, ambiguous: bool = True):
    """Translate one nt sequence (trimmed to a multiple of 3). <3 nt -> None."""
    if sequence is None or (isinstance(sequence, float) and pd.isna(sequence)):
        return None
    s = str(sequence)
    n = len(s)
    if n < 3:
        return None
    mod3 = n % 3
    if mod3:
        s = s[: n - mod3]
    return "".join(translate_triplet(s[i:i + 3], ambiguous) for i in range(0, len(s), 3))


def translate_dna(vec_sequence, ambiguous: bool = True) -> list:
    """Translate a list/Series of nt sequences (see :func:`translate_one_seq`)."""
    return [translate_one_seq(s, ambiguous) for s in vec_sequence]


def get_frames(nt_seq: str, frames=(1, 2, 3)) -> pd.DataFrame:
    """Return the requested reading frames (1/2/3) of a sequence as a DataFrame."""
    frames = list(frames)
    if not frames or len(frames) > 3 or any(f not in (1, 2, 3) for f in frames):
        raise ValueError("frames must be a non-empty subset of {1,2,3}")
    n = len(str(nt_seq))
    rows = [{"frame": f, "seq": (str(nt_seq)[f - 1:] if f <= n else None)} for f in frames]
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# IMGT gap removal
# ---------------------------------------------------------------------------

def remove_imgt_gaps(germ: str, obsv: Optional[str] = None):
    """Remove in-frame IMGT gaps ('...') from germline and (optionally) observed.

    IMGT gaps are the triple-dot ``...`` runs in the germline; the same columns
    are removed from the observed sequence. Returns a dict with keys
    ``germ_no_gaps`` and ``obsv_no_gaps`` (obsv_no_gaps is None if obsv is None).
    """
    germ = str(germ)
    if "..." not in germ:
        return {"germ_no_gaps": germ, "obsv_no_gaps": obsv}

    # Collect the gap columns in ONE pass over the *original* germline, then drop
    # them from both strings by index. Deleting run-by-run instead shifts every
    # later coordinate left by 3 per removal while ``re.finditer`` keeps yielding
    # original-string offsets, so from the second gap onward the wrong columns are
    # cut out of the observed sequence -- on real IMGT germlines (>=2 gap runs in
    # 1086/1086 rows of a heavy chain table) the result silently diverged from the
    # true sequence and still contained literal '...'.
    gap_cols = set()
    for m in re.finditer(r"\.\.\.", germ):
        gap_cols.update(range(m.start(), m.end()))

    germ_no_gaps = "".join(c for i, c in enumerate(germ) if i not in gap_cols)
    obsv_no_gaps = obsv
    if obsv is not None:
        obsv = str(obsv)
        obsv_no_gaps = "".join(c for i, c in enumerate(obsv) if i not in gap_cols)
    return {"germ_no_gaps": germ_no_gaps, "obsv_no_gaps": obsv_no_gaps}


# ---------------------------------------------------------------------------
# clean_obsv
# ---------------------------------------------------------------------------

def clean_obsv(vdj_obsv: str, vdj_germ: str, full_seq: str,
               vdj_obsv_start: int, vdj_obsv_end: int,
               spacer_5_len: int = 9) -> dict:
    """Clean an IMGT-gapped observed VDJ sequence for expression prep.

    Steps (mirroring bcr_sequence_processing.R clean_obsv):
      1) remove IMGT gaps from obsv & germ
      2) patch non-ATGC positions in obsv with the germline base (only where the
         germline is itself ATGC); skipped positions are noted in ``review``
      3) trim to a multiple of 3
      4) extract a ``spacer_5_len``-bp 5' spacer upstream of IMGT position 1

    Returns dict: obsv_clean, germ_clean, spacer_5, obsv_end, correction, review.
    """
    vdj_obsv = str(vdj_obsv)
    vdj_germ = str(vdj_germ)
    if len(vdj_obsv) != len(vdj_germ):
        raise ValueError("vdj_obsv and vdj_germ must have equal length")

    review_parts: list[str] = []
    correction_parts: list[str] = []

    def _note(parts, msg):
        parts.append(msg)

    # 1) remove IMGT gaps
    ng = remove_imgt_gaps(germ=vdj_germ, obsv=vdj_obsv)
    obsv = ng["obsv_no_gaps"]
    germ = ng["germ_no_gaps"]
    len_obsv = len(obsv)

    # leading / trailing N or non-IMGT '.'
    m_lead = re.match(r"^[Nn.]+", obsv)
    n_lead = len(m_lead.group(0)) if m_lead else 0
    if n_lead:
        _note(review_parts, f"lead={m_lead.group(0)}")
    m_trail = re.search(r"[Nn.]+$", obsv)
    n_trail = len(m_trail.group(0)) if m_trail else 0
    if n_trail:
        _note(review_parts, f"trail={m_trail.group(0)}")

    len_ck = (vdj_obsv_end + n_trail) - (vdj_obsv_start - n_lead) + 1
    if len_obsv != len_ck:
        _note(review_parts, f"vdj_length_potential_indel={len_ck - len_obsv}")

    # 2) patch non-ATGC in obsv from germline
    if re.search(r"[^ATGCatgc]", obsv):
        obsv_c = list(obsv)
        germ_c = list(germ)
        idx_non = [i for i, ch in enumerate(obsv_c) if ch not in _ATGC]
        germ_ok = [germ_c[i] in _ATGC for i in idx_non]
        if any(germ_ok):
            if not all(germ_ok):
                bad = [i for i, ok in zip(idx_non, germ_ok) if not ok]
                _note(review_parts,
                      "germline_non-ATGC="
                      + ",".join(str(i + 1) for i in bad) + "="
                      + ",".join(germ_c[i] for i in bad))
            patch_idx = [i for i, ok in zip(idx_non, germ_ok) if ok]
            bf = [obsv_c[i] for i in patch_idx]
            af = [germ_c[i] for i in patch_idx]
            _note(correction_parts,
                  "".join(bf) + "|" + ",".join(str(i + 1) for i in patch_idx)
                  + "|" + "".join(af))
            if any(b == "-" for b in bf):
                _note(review_parts, "observed_potentital_del")
            for i, a in zip(patch_idx, af):
                obsv_c[i] = a
        else:
            _note(review_parts,
                  "germline_non-ATGC="
                  + ",".join(str(i + 1) for i in idx_non) + "="
                  + ",".join(germ_c[i] for i in idx_non))
        obsv = "".join(obsv_c)

    # 3) trim to a multiple of 3
    mod3 = len_obsv % 3
    if mod3:
        new_len = len_obsv - mod3
        correction_parts.append(
            "trim=" + ",".join(str(p) for p in range(new_len + 1, len_obsv + 1)))
        obsv = obsv[:new_len]
        germ = germ[:new_len]
        len_obsv = new_len

    # 4) 5' spacer (upstream of IMGT position 1)
    vdj_obsv_start_mod = vdj_obsv_start - n_lead
    vdj_obsv_end_mod = vdj_obsv_end + n_trail - mod3
    s5_from = vdj_obsv_start_mod - spacer_5_len  # 1-based inclusive
    s5_to = vdj_obsv_start_mod - 1
    spacer_5 = str(full_seq)[max(s5_from - 1, 0): s5_to] if s5_to >= 1 else ""
    if len(spacer_5) != spacer_5_len:
        _note(review_parts, f"spacer_5_length={len(spacer_5)}")
    if re.search(r"[^ATGCatgc]", spacer_5):
        _note(review_parts, "spacer_5_non-ATGC")

    return {
        "obsv_clean": obsv,
        "germ_clean": germ,
        "spacer_5": spacer_5,
        "obsv_end": vdj_obsv_end_mod,
        "correction": ";".join(correction_parts),
        "review": ";".join(review_parts),
    }


# ---------------------------------------------------------------------------
# 3' spacer
# ---------------------------------------------------------------------------

_SPACER_3_LEN = {"IGH": 30, "IGK": 27, "IGL": 66}


def extract_3_prime_spacer(vdj_obsv: str, vdj_obsv_end: int, full_seq: str,
                           locus: str, cdr3: str) -> dict:
    """Extract the locus-specific 3' spacer downstream of the IMGT junction.

    Total spacer length is 30/27/66 bp for IGH/IGK/IGL, measured from 4 nt past
    the CDR3 end (i.e. past the junction anchor). Returns dict:
    spacer_start (1-based, wrt vdj_obsv), pt_out (portion outside the VDJ), review.
    """
    if locus not in _SPACER_3_LEN:
        raise ValueError(f"locus must be one of {list(_SPACER_3_LEN)}; got {locus}")
    total_len = _SPACER_3_LEN[locus]
    review_parts: list[str] = []

    vdj_obsv = str(vdj_obsv)
    pos = vdj_obsv.find(str(cdr3))
    if pos < 0:
        raise ValueError("cdr3 not found in vdj_obsv")
    cdr3_end_1b = pos + len(str(cdr3))      # 1-based end of cdr3
    spacer_start = cdr3_end_1b + 4          # +4: skip anchor codon downstream
    pt_obsv = vdj_obsv[spacer_start - 1:]
    len_pt_obsv = len(pt_obsv)

    pt_out = ""
    if len_pt_obsv > total_len:
        review_parts.append(f"spacer_3_inside_vdj_length={len_pt_obsv}")
    elif len_pt_obsv < total_len:
        need = total_len - len_pt_obsv
        pt_out = str(full_seq)[vdj_obsv_end: vdj_obsv_end + need]
        if len(pt_out) != need:
            review_parts.append(f"spacer_3_outside_vdj_length={len(pt_out)}/{need}")

    if re.search(r"[^ATGCatgc]", pt_out):
        review_parts.append("spacer_3_outside_vdj_non-ATGC")

    return {"spacer_start": spacer_start, "pt_out": pt_out,
            "review": ";".join(review_parts)}
