#!/usr/bin/env python3
"""TIgGER-equivalent V gene genotyping in pure Python.

Implements the three core steps of the TIgGER algorithm:
  1. findNovelAlleles  — detect novel alleles from consistent SNP patterns
  2. inferGenotype     — infer subject-specific V gene genotype
  3. reassignAlleles   — correct v_call based on inferred genotype

Reference: Gadala-Maria et al. (2015) PNAS; Corcoran et al. (2016) Front. Immunol.
"""

from __future__ import annotations

import logging
import re
from collections import defaultdict
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

log = logging.getLogger("repseq")

ACGT = set("ACGT")

# Positions (0-based, IMGT-aligned) covering FWR1+CDR1+FWR2+CDR2+FWR3 = pos 0..311
# We restrict SNP detection to the V-region only (exclude junction/CDR3)
V_REGION_END = 312   # IMGT position 312 (1-based) = index 311 (0-based)
MIN_SEQS_FOR_NOVEL = 5   # minimum sequences supporting a novel allele
NOVEL_SNP_FREQ_MIN = 0.25  # minimum frequency of SNP at a position to call it novel
NOVEL_SNP_FREQ_MAX = 0.75  # SNP frequency upper bound (avoid sequencing errors)
GENOTYPE_MIN_FREQ = 0.125  # (legacy) minimum allele frequency to include in genotype
UNMUTATED_MAX_DIFFS = 0    # number of allowed mismatches for "unmutated" sequences
# tigger::inferGenotype defaults (R source of truth):
GENOTYPE_FRACTION_TO_EXPLAIN = 0.875  # cumulative allele fraction to keep per gene
GENE_CUTOFF = 1e-4                     # min gene fraction of repertoire to genotype


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _strip_allele(v_call: str) -> str:
    """IGHV1-2*01,IGHV1-2*02  →  IGHV1-2  (first gene name, no allele)."""
    first = v_call.split(",")[0].strip()
    return re.sub(r"\*.*$", "", first)


# IMGT "D" (duplicate) designation, e.g. IGHV1-69D, IGHV3-23D. tigger's
# findUnmutatedCalls strips this (getAllele strip_d=TRUE default), collapsing
# D-paralogs onto the canonical gene. (The "-N" in e.g. IGHV3-30-3 is NOT a D
# suffix and is preserved.)
_STRIP_D_RE = re.compile(r"(?<=\d)D(?=-|\*|$)")


def _strip_d_allele(allele: str) -> str:
    """Remove the IMGT 'D' designation from an allele, keeping the *NN suffix."""
    return _STRIP_D_RE.sub("", allele)


def _primary_allele(v_call: str) -> str:
    """Return first allele only (handles ambiguous calls like 'IGHV1-2*01,IGHV1-2*02')."""
    return v_call.split(",")[0].strip()


def _alignment_to_flat(seq: str) -> str:
    """Remove IMGT gap characters ('.' and '-') keeping only nucleotides."""
    return seq.replace(".", "").replace("-", "")


def _count_v_mutations(seq_aln: str, germ_aln: str, v_end: int = V_REGION_END) -> int:
    """Count nucleotide mismatches in V region (IMGT-aligned, up to v_end)."""
    s = str(seq_aln).upper()[:v_end]
    g = str(germ_aln).upper()[:v_end]
    n = min(len(s), len(g))
    return sum(
        1 for i in range(n)
        if s[i] in ACGT and g[i] in ACGT and s[i] != g[i]
    )


def _unmutated_mask(
    df: pd.DataFrame,
    refs: dict[str, str],
    col_v: str,
    col_seq: str,
    col_germ: str,
    unmutated_max: int,
) -> pd.Series:
    """Boolean mask of "unmutated" V sequences.

    R tigger compares each sequence to the IMGT germline reference of its
    assigned allele. We mirror that: prefer the per-row ``col_germ`` alignment
    when present, otherwise fall back to ``refs[allele]``. If no germline source
    is available at all, the sequence is treated as unmutated (cannot detect
    mutations), so genotype inference degrades gracefully instead of crashing.
    """
    has_germ = col_germ in df.columns

    def _n_mut(r) -> int:
        germ = str(r[col_germ]) if has_germ else ""
        if not germ or germ.lower() in ("nan", "none", ""):
            allele = _primary_allele(str(r[col_v]))
            germ = refs.get(allele, "")
        if not germ:
            return 0
        return _count_v_mutations(str(r[col_seq]), germ, V_REGION_END)

    return df.apply(_n_mut, axis=1) <= unmutated_max


def _load_imgt_references(path_imgt: str | Path) -> dict[str, str]:
    """Load IMGT V-gene FASTA into {allele_name: aligned_sequence} dict.

    Accepts either a single FASTA file or a directory of FASTA files (the IMGT
    germline reference is conventionally a directory of per-gene FASTAs, as used
    by the R tigger pipeline). Directories are scanned for *.fasta/*.fa/*.fna.
    """
    from Bio import SeqIO  # type: ignore

    p = Path(path_imgt)
    if p.is_dir():
        fasta_files = sorted(
            f for ext in ("*.fasta", "*.fa", "*.fna")
            for f in p.glob(ext)
        )
    else:
        fasta_files = [p]

    refs: dict[str, str] = {}
    for fpath in fasta_files:
        for rec in SeqIO.parse(str(fpath), "fasta"):
            # IMGT header: >IGHV1-2*01 Homo sapiens ...  or  >...|IGHV1-2*01|...
            allele = rec.id.split("|")[1] if "|" in rec.id else rec.id.split()[0]
            refs[allele] = str(rec.seq).upper()
    return refs


# ---------------------------------------------------------------------------
# Step 1: findNovelAlleles
# ---------------------------------------------------------------------------

def find_novel_alleles(
    df: pd.DataFrame,
    refs: dict[str, str],
    col_v: str = "v_call",
    col_seq: str = "sequence_alignment",
    col_germ: str = "germline_alignment",
    min_seqs: int = MIN_SEQS_FOR_NOVEL,
    snp_freq_min: float = NOVEL_SNP_FREQ_MIN,
    snp_freq_max: float = NOVEL_SNP_FREQ_MAX,
    unmutated_max: int = UNMUTATED_MAX_DIFFS,
) -> dict[str, str]:
    """Detect novel alleles from consistent SNP patterns in unmutated sequences.

    For each known allele, finds sequences that:
    - Are assigned to that allele (primary v_call)
    - Are unmutated (0 differences from germline in V region)
    - Show a consistent nucleotide difference from the reference at ≥1 position

    Returns dict of {novel_allele_name: novel_sequence}.
    """
    novel: dict[str, str] = {}

    # Work with primary allele only
    df = df.copy()
    df["_v_primary"] = df[col_v].astype(str).apply(_primary_allele)
    df["_v_gene"] = df["_v_primary"].apply(_strip_allele)

    for allele, group in df.groupby("_v_primary"):
        allele = str(allele)
        if allele not in refs:
            continue
        ref_seq = refs[allele].upper()
        ref_len = min(len(ref_seq), V_REGION_END)

        # Select unmutated sequences (germline column or IMGT ref fallback)
        unmut = group[_unmutated_mask(group, refs, col_v, col_seq, col_germ, unmutated_max)]
        if len(unmut) < min_seqs:
            continue

        # Per-position frequency of each nucleotide in observed sequences
        # Only look at positions where reference is ACGT
        snp_positions: list[tuple[int, str, str]] = []  # (pos, ref_nt, novel_nt)

        for pos in range(ref_len):
            ref_nt = ref_seq[pos]
            if ref_nt not in ACGT:
                continue

            obs_nts: list[str] = []
            for _, row in unmut.iterrows():
                s = str(row[col_seq]).upper()
                if pos < len(s) and s[pos] in ACGT:
                    obs_nts.append(s[pos])

            if not obs_nts:
                continue

            counts: dict[str, int] = defaultdict(int)
            for nt in obs_nts:
                counts[nt] += 1
            total = len(obs_nts)

            for nt, cnt in counts.items():
                if nt == ref_nt:
                    continue
                freq = cnt / total
                if snp_freq_min <= freq <= snp_freq_max:
                    snp_positions.append((pos, ref_nt, nt))

        if not snp_positions:
            continue

        # Build novel allele sequence by applying SNPs to reference
        novel_seq = list(ref_seq[:ref_len])
        for pos, ref_nt, novel_nt in snp_positions:
            novel_seq[pos] = novel_nt

        novel_seq_str = "".join(novel_seq)
        if novel_seq_str == ref_seq[:ref_len]:
            continue

        # Name: e.g. IGHV1-2*01_S1_novel (SNP count suffix)
        snp_label = f"_S{len(snp_positions)}_novel"
        novel_name = f"{allele}{snp_label}"

        # Avoid duplicates with existing refs or already-found novels
        if novel_name not in refs and novel_name not in novel:
            novel[novel_name] = novel_seq_str
            log.info(
                "  [novel] %s → %s (%d SNPs, %d unmutated seqs)",
                allele, novel_name, len(snp_positions), len(unmut),
            )

    return novel


# ---------------------------------------------------------------------------
# Step 2: inferGenotype
# ---------------------------------------------------------------------------

def infer_genotype(
    df: pd.DataFrame,
    refs: dict[str, str],
    col_v: str = "v_call",
    col_seq: str = "sequence_alignment",
    col_germ: str = "germline_alignment",
    fraction_to_explain: float = GENOTYPE_FRACTION_TO_EXPLAIN,
    gene_cutoff: float = GENE_CUTOFF,
    unmutated_max: int = UNMUTATED_MAX_DIFFS,
    find_unmutated: bool = True,
    min_freq: float | None = None,  # deprecated; kept for backward compatibility
) -> dict[str, list[str]]:
    """Infer subject-specific V gene genotype from unmutated sequences.

    Mirrors tigger::inferGenotype(find_unmutated=TRUE): among unmutated
    sequences, for each V gene the alleles are sorted by descending count and
    kept until their cumulative fraction reaches ``fraction_to_explain`` (0.875
    in R). Genes representing less than ``gene_cutoff`` of the unmutated
    repertoire are skipped.

    ``min_freq`` is deprecated (the old fixed-threshold model). If provided it is
    ignored in favour of the cumulative model; pass it only for call-site
    compatibility.

    Returns dict of {gene: [allele1, allele2, ...]} where alleles are the bare
    allele numbers (e.g. "01", "04").

    Faithful port of tigger::inferGenotype(find_unmutated=TRUE):
      1. findUnmutatedCalls: a sequence is "unmutated" if it EXACTLY matches the
         IMGT germline of at least one of its (possibly ambiguous) called
         alleles; its call collapses to the subset of exactly-matched alleles.
      2. Genes with fewer than ``gene_cutoff`` (fraction of all unmutated calls,
         or an absolute count if >=1) unmutated sequences are skipped.
      3. Per gene, alleles are added greedily — each step taking the allele that
         explains the most still-unexplained unmutated sequences — until the
         cumulative explained reaches ceil(fraction_to_explain * n).
    """
    from collections import Counter
    from math import ceil

    seqs = df[col_seq].astype(str).tolist()
    calls = df[col_v].astype(str).tolist()

    # Step 1 — findUnmutatedCalls: per sequence, the alleles it matches exactly.
    # tigger compares against the full germline allele (not just the V region up
    # to 312) and strips the IMGT "D" designation (getAllele strip_d=TRUE), so
    # identical D-paralogs collapse onto the canonical gene.
    unmut_calls: list[list[str]] = []
    for call, seq in zip(calls, seqs):
        alleles = [a.strip() for a in str(call).split(",") if a.strip()]
        if not alleles:
            continue

        if not find_unmutated:
            # tigger::inferGenotype(find_unmutated=FALSE) skips the germline
            # comparison entirely and genotypes from every call, mutated or not.
            unmut_calls.append(list(dict.fromkeys(_strip_d_allele(a) for a in alleles)))
            continue

        # tigger drops a sequence entirely if ANY called allele is absent from
        # the germline reference (findUnmutatedCalls 'not_in_db' removal).
        #
        # DIVERGES FROM R, deliberately: R strips the IMGT "D" designation
        # BEFORE this lookup (getAllele defaults to strip_d=TRUE inside
        # findUnmutatedCalls), so an allele that exists only as a D-paralog --
        # IGHV3-64D*09 becomes IGHV3-64*09, which is not a germline name --
        # falls out of the genotype altogether, taking 190 sequences with it on
        # this dataset. Looking up the name as called keeps that gene in the
        # genotype and its sequences on their own germline.
        if any(a not in refs for a in alleles):
            continue
        matched = []
        seen = set()
        for a in alleles:
            if _count_v_mutations(seq, refs[a], len(refs[a])) <= unmutated_max:
                sd = _strip_d_allele(a)
                if sd not in seen:
                    seen.add(sd)
                    matched.append(sd)
        if matched:
            unmut_calls.append(matched)

    genotype: dict[str, list[str]] = {}
    n_unmut = len(unmut_calls)
    if n_unmut == 0:
        return genotype
    cutoff = n_unmut * gene_cutoff if gene_cutoff < 1 else gene_cutoff

    # Group unmutated calls by gene. An ambiguous call spanning multiple genes
    # (e.g. "IGHV3-30*04,IGHV3-30-3*03" for near-identical paralogs) contributes
    # to EVERY gene it matches, restricted to that gene's allele(s) — matching
    # tigger's per-gene grep over the allele calls.
    gene_calls: dict[str, list[list[str]]] = {}
    for matched in unmut_calls:
        by_gene: dict[str, list[str]] = {}
        for a in matched:
            by_gene.setdefault(_strip_allele(a), []).append(a)
        for g, alleles_of_g in by_gene.items():
            gene_calls.setdefault(g, []).append(alleles_of_g)

    for gene, records in gene_calls.items():
        if len(records) < cutoff:
            continue
        target = ceil(fraction_to_explain * len(records))
        # Step 3 — greedy explanation by sequences covered.
        included: list[str] = []
        remaining = list(records)
        explained = 0
        while explained < target and remaining:
            cnt: Counter = Counter()
            for rec in remaining:
                for a in rec:
                    cnt[a] += 1
            best = cnt.most_common(1)[0][0]
            included.append(best)
            kept = [rec for rec in remaining if best not in rec]
            explained += len(remaining) - len(kept)
            remaining = kept
        # Output bare allele numbers (tigger convention).
        genotype[gene] = [a.split("*")[1] if "*" in a else a for a in included]
        log.info("  [genotype] %s: %s (from %d unmutated seqs)",
                 gene, genotype[gene], len(records))

    return genotype


# ---------------------------------------------------------------------------
# Step 3: reassignAlleles
# ---------------------------------------------------------------------------

def reassign_alleles(
    df: pd.DataFrame,
    genotype: dict[str, list[str]],
    refs: dict[str, str],
    col_v: str = "v_call",
    col_seq: str = "sequence_alignment",
) -> pd.DataFrame:
    """Correct v_call based on inferred genotype.

    For each sequence:
    - If primary allele is in genotype → keep as-is
    - If primary allele's gene has a genotype → reassign to the genotype allele
      with the highest sequence similarity to the observed sequence
    - If gene not in genotype → keep original v_call (no information)

    Adds column 'v_call_genotyped'.
    """
    out = df.copy()
    v_genotyped: list[str] = []

    # Full allele names per genotype gene, resolved against the reference.
    allowed_by_gene = {
        gene: [_resolve_allele_name(gene, a, refs) for a in alleles]
        for gene, alleles in genotype.items()
    }

    for _, row in df.iterrows():
        v_orig = str(row[col_v])
        primary = _primary_allele(v_orig)
        gene = _strip_allele(primary)

        allowed = allowed_by_gene.get(gene)

        # --- Gene absent from the genotype.
        #
        # DIVERGES FROM tigger::reassignAlleles, deliberately. R assigns these
        # to the nearest allele anywhere in the genotype, across gene
        # boundaries: on this dataset it moved IGHV5-10-1*01 sequences (7
        # mismatches from their own germline) onto IGHV5-51*01 (20 mismatches),
        # nearly tripling their apparent SHM. Since the point of genotyping is
        # to measure mutation against the right germline, keeping IgBLAST's
        # call -- which is the closer one -- serves that better.
        if allowed is None:
            v_genotyped.append(v_orig)
            continue

        # --- Homozygous gene: assign by name, no sequence comparison (R does
        # the same; there is only one candidate, so distance cannot decide).
        if len(allowed) == 1:
            v_genotyped.append(allowed[0])
            continue

        # --- Heterozygous gene: nearest allele among that gene's genotype
        # alleles, ties reported comma-joined. Note this runs even when the
        # original call is already in the genotype, because a tie must still be
        # reported as a tie -- short-circuiting on the original call hid ties
        # that R reports (e.g. IGHV3-30*04,IGHV3-30*18).
        seq = str(row[col_seq])
        v_genotyped.append(_best_matching_allele(seq, allowed, refs))

    out["v_call_genotyped"] = v_genotyped
    return out


def _resolve_allele_name(gene: str, allele: str, refs: dict[str, str]) -> str:
    """Rebuild a full allele name that actually exists in the reference.

    Genotyping groups IMGT "D" paralogs onto the canonical gene (tigger's
    getAllele(strip_d=TRUE)), so the genotype for IGHV3-64D*09 is stored under
    gene IGHV3-64. Pasting the gene and allele back together then invents
    "IGHV3-64*09", which is not a germline name: CreateGermlines cannot build a
    germline for it and fails the sequence. On this dataset that silently lost
    all 70 sequences carrying it.

    So prefer the plain name, fall back to the D-paralog, and only invent a name
    when neither exists -- saying so, since it will fail downstream.
    """
    if "*" in allele:
        return allele
    plain = f"{gene}*{allele}"
    if plain in refs:
        return plain
    with_d = f"{gene}D*{allele}"
    if with_d in refs:
        return with_d
    log.warning(
        "genotype allele %s is not in the V reference (nor %s); germline "
        "reconstruction will fail for sequences assigned to it", plain, with_d,
    )
    return plain


# Positions ignored when comparing a sequence to a germline, matching
# alakazam::getMutatedPositions(ignored_regex = "[\\.N-]").
_IGNORED_CHARS = frozenset(".N-")


def _mutated_count(obs_seq: str, ref_seq: str) -> int:
    """Mismatches between a sequence and a germline, tigger's way.

    Ports getMutatedPositions: compare over min(len(obs), len(ref)), and skip a
    position when EITHER side holds an ignored character ('.', 'N', '-').

    This counts mismatches rather than matches. The two are not interchangeable
    once alleles differ in length or gap content: maximising matches favours the
    longer/less-gapped reference, so a shorter allele that fits the sequence
    perfectly could lose to a longer one that merely overlaps it in more places.
    That is what made ties resolve differently from R.
    """
    obs = obs_seq.upper()
    ref = ref_seq.upper()
    n = min(len(obs), len(ref))
    return sum(
        1 for i in range(n)
        if obs[i] not in _IGNORED_CHARS
        and ref[i] not in _IGNORED_CHARS
        and obs[i] != ref[i]
    )


def _best_matching_allele(
    obs_seq: str,
    allowed: list[str],
    refs: dict[str, str],
) -> str:
    """Allele(s) from `allowed` closest to `obs_seq`, comma-joined on a tie.

    tigger::reassignAlleles reports every allele at the minimum distance rather
    than silently picking one, so an ambiguous assignment stays visible.
    """
    best_alleles: list[str] = []
    best_dist: Optional[int] = None

    for allele in allowed:
        if allele not in refs:
            continue
        d = _mutated_count(obs_seq, refs[allele])
        if best_dist is None or d < best_dist:
            best_dist = d
            best_alleles = [allele]
        elif d == best_dist:
            best_alleles.append(allele)

    return ",".join(best_alleles) if best_alleles else allowed[0]


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def run_tigger(
    df: pd.DataFrame,
    path_imgt: str | Path,
    col_v: str = "v_call",
    col_seq: str = "sequence_alignment",
    col_germ: str = "germline_alignment",
    find_novel: bool = False,  # R pipeline infers genotype without novel alleles
    find_unmutated: bool = True,
    min_seqs_novel: int = MIN_SEQS_FOR_NOVEL,
    snp_freq_min: float = NOVEL_SNP_FREQ_MIN,
    snp_freq_max: float = NOVEL_SNP_FREQ_MAX,
    min_freq_genotype: float = GENOTYPE_MIN_FREQ,
    unmutated_max: int = UNMUTATED_MAX_DIFFS,
) -> tuple[pd.DataFrame, dict[str, list[str]], dict[str, str]]:
    """Run full TIgGER pipeline: novel allele detection → genotyping → reassignment.

    Returns:
        df_out       : input dataframe with added 'v_call_genotyped' column
        genotype     : {gene: [allele, ...]} inferred genotype
        novel_alleles: {novel_allele_name: sequence} found novel alleles
    """
    # Preprocess: tigger fails on sequences with empty/NA CDR3, so drop them
    # up front (mirrors bcr_tigger.R cdr3_length == 0 / NA removal).
    if "cdr3_length" in df.columns:
        n_before = len(df)
        df = df[pd.to_numeric(df["cdr3_length"], errors="coerce").fillna(0) > 0].copy()
        if len(df) < n_before:
            log.info("[tigger] dropped %d seqs with cdr3_length 0/NA", n_before - len(df))

    log.info("[tigger] loading IMGT references from %s", path_imgt)
    refs = _load_imgt_references(path_imgt)
    log.info("[tigger] loaded %d reference alleles", len(refs))

    novel_alleles: dict[str, str] = {}
    if find_novel:
        log.info("[tigger] step 1: findNovelAlleles")
        novel_alleles = find_novel_alleles(
            df, refs,
            col_v=col_v, col_seq=col_seq, col_germ=col_germ,
            min_seqs=min_seqs_novel,
            snp_freq_min=snp_freq_min,
            snp_freq_max=snp_freq_max,
            unmutated_max=unmutated_max,
        )
        refs.update(novel_alleles)
        log.info("[tigger] found %d novel alleles", len(novel_alleles))

    log.info("[tigger] step 2: inferGenotype")
    genotype = infer_genotype(
        df, refs,
        col_v=col_v, col_seq=col_seq, col_germ=col_germ,
        fraction_to_explain=GENOTYPE_FRACTION_TO_EXPLAIN,
        gene_cutoff=GENE_CUTOFF,
        unmutated_max=unmutated_max,
        find_unmutated=find_unmutated,
    )
    log.info("[tigger] genotype: %d genes inferred", len(genotype))

    log.info("[tigger] step 3: reassignAlleles")
    df_out = reassign_alleles(
        df, genotype, refs,
        col_v=col_v, col_seq=col_seq,
    )

    # Summary stats
    changed = (df_out["v_call_genotyped"] != df_out[col_v].apply(_primary_allele)).sum()
    log.info("[tigger] reassigned %d / %d sequences", changed, len(df_out))

    return df_out, genotype, novel_alleles


# ---------------------------------------------------------------------------
# Legacy shim (backward compatibility with old genotype_v_call callers)
# ---------------------------------------------------------------------------

def genotype_v_call(df: pd.DataFrame, col_v: str = "v_call") -> pd.DataFrame:
    """Backward-compatible shim: just copy v_call to v_call_genotyped.

    Use run_tigger() for full TIgGER functionality.
    """
    out = df.copy()
    out["v_call_genotyped"] = out[col_v].astype(str).apply(_primary_allele)
    return out
