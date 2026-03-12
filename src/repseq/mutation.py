#!/usr/bin/env python3
"""Mutation metrics calculation for BCR/TCR sequences.

Port of MutationEngine from bcr_native_ops.py with proper R/S classification.
Reference: old/bcr_mutation_functions.R (calc_aa_mutation, parse_shazam_mutation)
"""

from __future__ import annotations
from typing import Optional
import numpy as np
from repseq.utils import ACGT


# Standard genetic code
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate_sequence(nt: str) -> str:
    """Translate nucleotide sequence to amino acid sequence."""
    nt = str(nt).upper()
    aa = []
    for i in range(0, len(nt) - 2, 3):
        codon = nt[i:i + 3]
        if any(c not in ACGT for c in codon):
            aa.append("X")
        else:
            aa.append(CODON_TABLE.get(codon, "X"))
    return "".join(aa)


def _classify_mutation_at_pos(germ: str, obsv: str, pos: int) -> str:
    """Classify a nucleotide mutation as R (replacement) or S (silent).

    Determines which codon the mutated position falls in,
    translates both germline and observed codons, and compares.
    """
    codon_start = (pos // 3) * 3
    codon_end = codon_start + 3

    if codon_end > len(germ) or codon_end > len(obsv):
        return "R"  # incomplete codon, treat as replacement

    g_codon = germ[codon_start:codon_end]
    o_codon = obsv[codon_start:codon_end]

    # If either codon has non-ACGT, can't classify reliably
    if any(c not in ACGT for c in g_codon) or any(c not in ACGT for c in o_codon):
        return "R"

    g_aa = CODON_TABLE.get(g_codon, "X")
    o_aa = CODON_TABLE.get(o_codon, "X")

    if g_aa == "X" or o_aa == "X":
        return "R"

    return "S" if g_aa == o_aa else "R"


def calc_mutation_metrics(germ: str, obsv: str, lo: Optional[int] = None,
                          hi: Optional[int] = None) -> dict:
    """Calculate nucleotide and amino acid mutation metrics.

    Args:
        germ: Germline sequence
        obsv: Observed sequence
        lo: 1-based start position (inclusive). None = start of sequence.
        hi: 1-based end position (inclusive). None = end of sequence.

    Returns dict with keys:
        nuc_denom, nuc_R, nuc_S, nuc_RS, nuc_RS_freq,
        aa_denom, aa_R, aa_R_freq
    """
    g = str(germ).upper()
    o = str(obsv).upper()

    # Apply segment limits (1-based to 0-based)
    if lo is not None:
        start = max(lo - 1, 0)
        g = g[start:]
        o = o[start:]
    if hi is not None:
        end = hi if lo is None else hi - max(lo - 1, 0)
        g = g[:end]
        o = o[:end]

    m = min(len(g), len(o))
    g = g[:m]
    o = o[:m]

    # Nucleotide-level: count valid positions and mutations
    nuc_r = 0
    nuc_s = 0
    denom = 0
    for i in range(m):
        if g[i] in ACGT and o[i] in ACGT:
            denom += 1
            if g[i] != o[i]:
                rs_type = _classify_mutation_at_pos(g, o, i)
                if rs_type == "R":
                    nuc_r += 1
                else:
                    nuc_s += 1

    nuc_rs = nuc_r + nuc_s
    nuc_rs_freq = (nuc_rs / denom) if denom > 0 else np.nan

    # Amino acid level
    aa_g = translate_sequence(g)
    aa_o = translate_sequence(o)
    m2 = min(len(aa_g), len(aa_o))
    aa_valid = sum(1 for i in range(m2) if aa_g[i] != "X" and aa_o[i] != "X")
    aa_r = sum(1 for i in range(m2) if aa_g[i] != "X" and aa_o[i] != "X" and aa_g[i] != aa_o[i])
    aa_r_freq = (aa_r / aa_valid) if aa_valid > 0 else np.nan

    return {
        "nuc_denom": denom,
        "nuc_R": nuc_r,
        "nuc_S": nuc_s,
        "nuc_RS": nuc_rs,
        "nuc_RS_freq": nuc_rs_freq,
        "aa_denom": aa_valid,
        "aa_R": aa_r,
        "aa_R_freq": aa_r_freq,
    }
