#!/usr/bin/env python3
"""Mutation metrics calculation for BCR/TCR sequences.

Port of MutationEngine from bcr_native_ops.py with proper R/S classification.
Reference: old/bcr_mutation_functions.R (calc_aa_mutation, parse_shazam_mutation)
"""

from __future__ import annotations
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Optional, Sequence
import numpy as np
import pandas as pd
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


def _classify_mutation_at_pos(germ: str, obsv: str, pos: int) -> Optional[str]:
    """Classify a single nucleotide mutation as R (replacement) or S (silent).

    Matches shazam's per-mutation semantics: each mutation is judged in
    isolation by applying *only* that one position's change to the germline
    codon and asking whether the encoded amino acid changes. This avoids
    miscalling an independently-silent mutation as R when it shares a codon
    with a replacement mutation.

    Returns "R", "S", or None. None means the mutation cannot be classified
    (incomplete codon, or ambiguous/non-ACGT bases in the germline codon or at
    the mutated position) and should be excluded from the counts, matching
    shazam's behaviour rather than defaulting to R.
    """
    codon_start = (pos // 3) * 3
    codon_end = codon_start + 3

    if codon_end > len(germ) or codon_end > len(obsv):
        return None  # incomplete codon, exclude

    g_codon = germ[codon_start:codon_end]

    # Germline codon must be fully resolved to translate it.
    if any(c not in ACGT for c in g_codon):
        return None

    # The observed base at the mutated position must also be resolved.
    o_base = obsv[pos]
    if o_base not in ACGT:
        return None

    # Apply ONLY this position's change to the germline codon (isolate the
    # single mutation), then compare amino acids.
    offset = pos - codon_start
    mut_codon = g_codon[:offset] + o_base + g_codon[offset + 1:]

    g_aa = CODON_TABLE.get(g_codon, "X")
    o_aa = CODON_TABLE.get(mut_codon, "X")

    # Exclude unclassifiable codons (ambiguous -> X) and mutations involving a
    # stop codon (*). shazam does not count to/from-stop mutations as R or S.
    if g_aa in ("X", "*") or o_aa in ("X", "*"):
        return None

    return "S" if g_aa == o_aa else "R"


# NOTE: a `_codon_rs_pathaverage` helper used to live here, computing R/S for
# multi-mutation codons by averaging over all mutation orderings and claiming
# "shazam / Yaari 2013 semantics". It was never called by anything (verified by
# grep across src/ and tests/), and it disagreed with the rule actually used --
# _classify_mutation_at_pos -- on 1084 of 4547 real multi-mutation codons (24%).
# The used rule is the correct one: shazam's observedMutations judges each
# mutation independently against the GERMLINE codon, not against a partially
# mutated background. The helper was removed rather than left as a landmine for
# someone to wire up on the strength of its docstring.

def calc_mutation_metrics(germ: str, obsv: str, lo: Optional[int] = None,
                          hi: Optional[int] = None) -> dict:
    """Calculate nucleotide and amino acid mutation metrics.

    Args:
        germ: Germline sequence
        obsv: Observed sequence
        lo: 1-based start position (inclusive). None = start of sequence.
        hi: 1-based end position (inclusive). None = end of sequence.

    R/S classification assumes ``germ`` and ``obsv`` are IMGT-aligned, i.e. they
    share a coordinate frame and have equal length. A length mismatch means the
    inputs are NOT aligned (e.g. raw ``sequence`` instead of
    ``sequence_alignment``); in that case the per-position comparison and the R/S
    calls would be meaningless. We surface this rather than silently truncating:
    a one-time warning is emitted and ``nuc_aln_mismatch`` records the length
    difference so misaligned records can be filtered downstream.

    Returns dict with keys:
        nuc_denom, nuc_R, nuc_S, nuc_RS, nuc_RS_freq,
        aa_denom, aa_R, aa_R_freq, nuc_aln_mismatch
    """
    g = str(germ).upper()
    o = str(obsv).upper()

    # Apply segment limits (1-based to 0-based). Limits are applied identically
    # to both sequences, so they preserve any pre-existing length equality.
    if lo is not None:
        start = max(lo - 1, 0)
        # The codon frame is derived from position within the SLICED sequence
        # ((pos//3)*3 in _classify_mutation_at_pos), so the slice must start on
        # a codon boundary or every R/S call silently shifts frame. Measured on
        # 600 real sequences: lo=19 (in frame) gave R/(R+S)=0.661, lo=20 gave
        # 0.792 with silent mutations down 44% -- a one-character typo in
        # heavy_segment_limits produced plausible-looking but wrong numbers with
        # no warning anywhere.
        if start % 3 != 0:
            raise ValueError(
                f"segment start lo={lo} is not on a codon boundary: with 1-based "
                f"limits, (lo - 1) must be a multiple of 3 (e.g. 1, 4, ..., 19, 22). "
                f"An out-of-frame start shifts the reading frame and silently "
                f"corrupts every replacement/silent mutation call."
            )
        g = g[start:]
        o = o[start:]
    if hi is not None:
        end = hi if lo is None else hi - max(lo - 1, 0)
        g = g[:end]
        o = o[:end]

    aln_mismatch = abs(len(g) - len(o))
    if aln_mismatch > 0:
        warnings.warn(
            "germline and observed alignments differ in length; inputs may not be "
            "IMGT-aligned. R/S mutation calls are unreliable for such records "
            "(see nuc_aln_mismatch in the output).",
            stacklevel=2,
        )

    m = min(len(g), len(o))
    g = g[:m]
    o = o[:m]

    # Nucleotide-level: count valid positions and mutations.
    # Vectorize the per-position scan with numpy; classification of each
    # individual mutation is delegated to _classify_mutation_at_pos so that
    # multi-mutation codons are handled per shazam semantics.
    nuc_r = 0
    nuc_s = 0
    denom = 0
    if m > 0:
        g_arr = np.frombuffer(g.encode("ascii"), dtype="S1")
        o_arr = np.frombuffer(o.encode("ascii"), dtype="S1")
        acgt = np.array([b"A", b"C", b"G", b"T"])
        g_valid = np.isin(g_arr, acgt)
        o_valid = np.isin(o_arr, acgt)
        both_valid = g_valid & o_valid
        denom = int(both_valid.sum())
        # Candidate mutations: both bases resolved and differing. Each mutation
        # is classified by germline-context single substitution (shazam matches
        # silent counts exactly with this rule).
        mut_positions = np.nonzero(both_valid & (g_arr != o_arr))[0]
        for i in mut_positions:
            rs_type = _classify_mutation_at_pos(g, o, int(i))
            if rs_type == "R":
                nuc_r += 1
            elif rs_type == "S":
                nuc_s += 1
            # rs_type is None -> unclassifiable, excluded from counts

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
        "nuc_aln_mismatch": aln_mismatch,
    }


# ---------------------------------------------------------------------------
# Table-level API
# ---------------------------------------------------------------------------

# Applied to one row in a worker process, so it must stay importable at module
# level (ProcessPoolExecutor pickles by reference, not by value).
def _row_metrics(germ: str, obsv: str,
                 lo: Optional[int], hi: Optional[int]) -> dict:
    return calc_mutation_metrics(germ, obsv, lo=lo, hi=hi)


def add_mutation_columns(
    db: pd.DataFrame,
    col_obsv: str = "sequence_alignment",
    col_germ: str = "germline_alignment",
    limits: Sequence[tuple[Optional[int], Optional[int]]] = ((None, None),),
    nproc: int = 1,
) -> pd.DataFrame:
    """Append per-sequence mutation metrics to an AIRR table.

    For each ``(lo, hi)`` in ``limits`` the metrics from
    :func:`calc_mutation_metrics` are computed over that 1-based inclusive
    region and added as columns suffixed ``_{lo}_{hi}`` (or ``_full`` when the
    limit is ``(None, None)``) — e.g. ``nuc_RS_freq_19_312``.

    Args:
        db: AIRR table containing the observed and germline alignment columns.
        col_obsv: Column holding the observed IMGT-aligned sequence.
        col_germ: Column holding the germline IMGT-aligned sequence.
        limits: Regions to score. Defaults to the full sequence.
        nproc: Worker processes. ``1`` (default) computes in-process; higher
            values parallelise across rows.

    Returns:
        A new DataFrame: ``db`` with the metric columns appended. Input is not
        modified.

    Raises:
        ValueError: if a column name is empty or absent from ``db``.
    """
    if not col_obsv:
        raise ValueError("col_obsv must name a non-empty column (observed alignment).")
    if not col_germ:
        raise ValueError("col_germ must name a non-empty column (germline alignment).")
    missing = [c for c in (col_obsv, col_germ) if c not in db.columns]
    if missing:
        raise ValueError(
            f"required column(s) {missing} not found. Available: {list(db.columns)}"
        )

    out = db.reset_index(drop=True)
    obsv_values = out[col_obsv].astype(str).tolist()
    germ_values = out[col_germ].astype(str).tolist()

    for lo, hi in limits:
        suffix = "_full" if lo is None else f"_{lo}_{hi}"

        if nproc > 1 and len(obsv_values) > 1:
            metrics: list = [None] * len(obsv_values)
            with ProcessPoolExecutor(max_workers=nproc) as executor:
                future_to_idx = {
                    executor.submit(_row_metrics, ge, ob, lo, hi): i
                    for i, (ob, ge) in enumerate(zip(obsv_values, germ_values))
                }
                for fut in as_completed(future_to_idx):
                    metrics[future_to_idx[fut]] = fut.result()
        else:
            metrics = [
                calc_mutation_metrics(ge, ob, lo=lo, hi=hi)
                for ob, ge in zip(obsv_values, germ_values)
            ]

        mdf = pd.DataFrame(metrics)
        mdf.columns = [f"{c}{suffix}" for c in mdf.columns]
        out = pd.concat([out, mdf], axis=1)

    return out
