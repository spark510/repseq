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
from typing import Optional, Sequence

import numpy as np
import pandas as pd

log = logging.getLogger("repseq")

ACGT = set("ACGT")

# Positions (0-based, IMGT-aligned) covering FWR1+CDR1+FWR2+CDR2+FWR3 = pos 0..311
# We restrict SNP detection to the V-region only (exclude junction/CDR3)
V_REGION_END = 312   # IMGT position 312 (1-based) = index 311 (0-based)
MIN_SEQS_FOR_NOVEL = 50  # sequences that must carry the candidate (tigger default)
# tigger::findNovelAlleles defaults
# 50, not tigger's 200: at 200 a low-usage IGHV never reaches the test at all,
# and those are the genes whose alleles are least well covered by IMGT. Keeping
# min_seqs at tigger's 50 holds the evidence bar for calling a polymorphism,
# so this widens what is examined without widening what is believed.
NOVEL_GERMLINE_MIN = 50
NOVEL_MUT_RANGE = (1, 10)  # total-mutation window the regression is fitted over
NOVEL_Y_INTERCEPT = 0.125  # mutation rate at zero mutations above which SHM cannot explain it
NOVEL_ALPHA = 0.05         # confidence level for the intercept bound is 1-2*alpha
NOVEL_J_MAX = 0.15         # max share of one J gene / junction length among carriers
NOVEL_MIN_FRAC = 0.75      # min fraction of sequences that must cover a position
NOVEL_SNP_FREQ_MIN = 0.25  # (unused by the regression method; kept for CLI compat)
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

def _lower_intercept_ci(rates: np.ndarray, x: np.ndarray, alpha: float) -> float:
    """Lower bound of the intercept's confidence interval from lm(rate ~ x).

    tigger's findLowerY: ``confint(lm(x ~ y), level = 1 - 2*alpha)[[1]]``. The
    level is 1-2*alpha, so each tail holds alpha and the bound is the
    (1-alpha) t-quantile below the fitted intercept.

    The intercept is the position's mutation rate extrapolated to zero
    mutations. Somatic hypermutation cannot produce a rate above zero there --
    a sequence with no mutations has nothing mutated -- so an intercept that
    stays high means the position differs in the germline itself.
    """
    from scipy import stats

    n = len(x)
    if n < 3:
        return float("-inf")          # cannot fit a line with error bars
    xm, ym = x.mean(), rates.mean()
    sxx = float(((x - xm) ** 2).sum())
    if sxx == 0:
        return float("-inf")          # every point at one mutation count
    slope = float(((x - xm) * (rates - ym)).sum() / sxx)
    intercept = float(ym - slope * xm)
    resid = rates - (intercept + slope * x)
    rss = float((resid ** 2).sum())
    s2 = rss / (n - 2)
    if s2 <= 0:
        return intercept              # perfect fit: no interval to subtract
    se_intercept = (s2 * (1.0 / n + xm ** 2 / sxx)) ** 0.5
    t = stats.t.ppf(1 - alpha, n - 2)
    return intercept - t * se_intercept


def _mutation_counts(
    seqs: list[str],
    germ: str,
    pos_from: int,
    pos_to: int,
    row_max: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Mutations per sequence within [pos_from, pos_to) (0-based, end-exclusive).

    ``row_max`` is tigger 1.1.3's ``pos_range_max``: a per-sequence upper bound,
    normally v_germline_end. Without it a V that stops short 3' has its junction
    nucleotides compared against V germline positions, and every one of those
    counts as a V mutation -- inflating the mutation count that the novel-allele
    regression is fitted against.
    """
    out = np.zeros(len(seqs), dtype=int)
    for i, sq in enumerate(seqs):
        end = pos_to if row_max is None else min(pos_to, int(row_max[i]))
        n = min(len(sq), len(germ), end)
        out[i] = sum(
            1 for j in range(pos_from, n)
            if sq[j] not in _IGNORED_CHARS and germ[j] not in _IGNORED_CHARS
            and sq[j] != germ[j]
        )
    return out


def find_novel_alleles(
    df: pd.DataFrame,
    refs: dict[str, str],
    col_v: str = "v_call",
    col_seq: str = "sequence_alignment",
    col_germ: str = "germline_alignment",
    col_j: str = "j_call",
    col_junction_length: str = "junction_length",
    germline_min: int = NOVEL_GERMLINE_MIN,
    pos_range_max: Optional[str] = "v_germline_end",
    min_seqs: int = MIN_SEQS_FOR_NOVEL,
    mut_range: tuple[int, int] = NOVEL_MUT_RANGE,
    pos_range: tuple[int, int] = (1, V_REGION_END),
    y_intercept: float = NOVEL_Y_INTERCEPT,
    alpha: float = NOVEL_ALPHA,
    j_max: float = NOVEL_J_MAX,
    min_frac: float = NOVEL_MIN_FRAC,
    **_ignored,
) -> dict[str, str]:
    """Detect germline alleles missing from the reference (tigger's method).

    A position that differs from the reference is either somatic hypermutation
    or a germline polymorphism, and the two separate by how the difference
    behaves as sequences accumulate mutations. SHM at a given position grows
    with overall mutation load and vanishes in sequences carrying none. A
    germline difference does not: it is there whether the sequence has one
    mutation or ten.

    So for each position, regress its mutation rate against the sequences'
    total mutation count and extrapolate to zero. An intercept that stays above
    ``y_intercept`` cannot be SHM, and the position is a candidate polymorphism.

    Candidates then have to survive three checks that an expanded clone would
    fail: the same SNP pattern must appear in at least ``min_seqs`` sequences
    that are otherwise unmutated, and those sequences must spread across J genes
    and junction lengths (no single J/length combination above ``j_max``). A
    clone shares its J and its junction length; a germline allele does not.

    This replaces an earlier implementation that selected unmutated sequences
    and then looked for positions where they differed from the reference --
    conditions that cannot both hold, so it returned nothing on any input.

    Returns {novel_allele_name: gapped_sequence}.
    """
    required = [col_v, col_seq]
    missing = [c for c in required if c not in df.columns]
    if missing:
        log.warning("find_novel_alleles: missing column(s) %s; skipping",
                    ", ".join(missing))
        return {}

    have_j = col_j in df.columns
    have_jl = col_junction_length in df.columns
    if not (have_j and have_jl):
        log.warning(
            "find_novel_alleles: %s missing, so the clone check (a novel allele "
            "must appear across J genes and junction lengths) cannot run; "
            "candidates will not be reported",
            " and ".join(c for c, ok in
                         [(col_j, have_j), (col_junction_length, have_jl)] if not ok),
        )
        return {}

    pos_from, pos_to = pos_range[0] - 1, pos_range[1]
    mut_span = mut_range[1] - mut_range[0]
    work = df.copy()
    work["_v_primary"] = work[col_v].astype(str).apply(_primary_allele)

    novel: dict[str, str] = {}
    for allele, group in work.groupby("_v_primary", sort=True):
        allele = str(allele)
        if allele not in refs or len(group) < germline_min:
            continue
        germ = refs[allele].upper()
        seqs_all = [str(x).upper() for x in group[col_seq]]
        row_max = None
        if pos_range_max and pos_range_max in group.columns:
            row_max = pd.to_numeric(group[pos_range_max], errors="coerce").fillna(pos_to).to_numpy()
        counts_all = _mutation_counts(seqs_all, germ, pos_from, pos_to, row_max)

        # tigger walks mut_min upward when the low range is uninformative.
        for mut_min in range(mut_range[0], mut_range[1] + 1):
            mut_max = mut_min + mut_span
            sel = np.where((counts_all >= mut_min) & (counts_all <= mut_max))[0]
            if len(sel) < min_seqs:
                continue
            seqs = [seqs_all[i] for i in sel]
            counts = counts_all[sel]
            sub = group.iloc[sel]

            # --- positions whose mutation rate survives extrapolation to zero
            n_pos = min(len(germ), pos_to)
            arr = np.array([
                [sq[j] if j < len(sq) else "-" for j in range(pos_from, n_pos)]
                for sq in seqs
            ])
            germ_arr = np.array(list(germ[pos_from:n_pos]))
            ignored = np.isin(arr, list(_IGNORED_CHARS))
            observed = ~ignored
            if row_max is not None:
                # Past v_germline_end the alignment is no longer V, so those
                # columns must not count toward a position's coverage or rate.
                limits = row_max[sel]
                col_pos = np.arange(pos_from, n_pos) + 1     # 1-based, as IMGT
                observed &= col_pos[None, :] <= limits[:, None]
            mutated = (arr != germ_arr) & observed & ~np.isin(germ_arr, list(_IGNORED_CHARS))

            # A position seen in too few sequences says nothing (leading gaps).
            pass_frac = observed.mean(axis=0) >= min_frac
            uniq_counts = np.unique(counts)
            if len(uniq_counts) < 3:
                continue

            candidates: list[int] = []
            for pi in range(arr.shape[1]):
                if not pass_frac[pi]:
                    continue
                rates = np.array([mutated[counts == c, pi].mean() for c in uniq_counts])
                if rates.max() <= y_intercept:
                    continue          # cannot clear the bar anywhere; skip the fit
                x = uniq_counts + 1 - mut_min
                if _lower_intercept_ci(rates, x.astype(float), alpha) > y_intercept:
                    candidates.append(pi + pos_from)
            if not candidates:
                continue

            # --- the SNP pattern must look like a germline, not a clone
            germ_pattern = "".join(germ[p] for p in candidates)
            patterns: dict[str, list[int]] = {}
            for row_i, sq in enumerate(seqs):
                pat = "".join(sq[p] if p < len(sq) else "-" for p in candidates)
                if pat == germ_pattern or any(ch in _IGNORED_CHARS for ch in pat):
                    continue
                patterns.setdefault(pat, []).append(row_i)

            chosen: Optional[str] = None
            for pat, rows in sorted(patterns.items(), key=lambda kv: -len(kv[1])):
                if len(rows) < min_seqs:
                    continue
                # Mutations outside the candidate positions must be absent:
                # otherwise the pattern rides on a mutated background.
                germ_masked = list(germ)
                for p in candidates:
                    germ_masked[p] = "N"
                masked = "".join(germ_masked)
                clean = [
                    r for r in rows
                    if _mutation_counts(
                        [seqs[r]], masked, pos_from, pos_to,
                        None if row_max is None else row_max[sel][[r]],
                    )[0] == 0
                ]
                if len(clean) < min_seqs:
                    continue
                combos = (
                    sub.iloc[clean]
                    .assign(_j=sub.iloc[clean][col_j].astype(str).str.split(",").str[0]
                            .str.split("*").str[0])
                    .groupby(["_j", col_junction_length]).size()
                )
                if combos.empty or (combos.max() / combos.sum()) > j_max:
                    continue          # one J/junction-length combination dominates: a clone
                chosen = pat
                break

            if chosen is None:
                continue

            novel_seq = list(germ)
            subs = []
            for p, nt in zip(candidates, chosen):
                subs.append(f"{germ[p]}{p + 1}{nt}")
                novel_seq[p] = nt
            name = f"{allele}_{'_'.join(subs)}"
            novel[name] = "".join(novel_seq)
            log.info("  [novel] %s -> %s (%d positions, mut_min=%d)",
                     allele, name, len(candidates), mut_min)
            break        # one novel allele per germline, as tigger reports

    return novel


# ---------------------------------------------------------------------------
# Step 2: inferGenotype
# ---------------------------------------------------------------------------

def _collect_genotype_calls(
    df: pd.DataFrame,
    refs: dict[str, str],
    col_v: str,
    col_seq: str,
    col_germ: str,
    unmutated_max: int,
    find_unmutated: bool,
) -> list[list[str]]:
    """Per-sequence allele calls that genotype inference is entitled to use.

    With ``find_unmutated`` the call is narrowed to the alleles the sequence
    matches exactly, which is the strong evidence: a heavily mutated sequence
    can sit closer to an allele it did not come from, so letting it vote turns
    somatic hypermutation into a genotype claim. Without it every call counts,
    mutated or not.

    Diverges from R in one place, on purpose: R strips the IMGT "D" designation
    before looking the allele up in the germline set, so an allele that exists
    only as a D-paralog (IGHV3-64D*09 -> IGHV3-64*09, not a germline name)
    fails the lookup and its sequences leave the genotype entirely. Looking the
    name up as called keeps that gene, and its sequences stay on their own
    germline instead of being reassigned to a different gene.
    """
    seqs = df[col_seq].astype(str).tolist()
    calls = df[col_v].astype(str).tolist()

    out: list[list[str]] = []
    for call, seq in zip(calls, seqs):
        alleles = [a.strip() for a in str(call).split(",") if a.strip()]
        if not alleles:
            continue
        if not find_unmutated:
            out.append(list(dict.fromkeys(_strip_d_allele(a) for a in alleles)))
            continue
        if any(a not in refs for a in alleles):
            continue
        matched, seen = [], set()
        for a in alleles:
            if _count_v_mutations(seq, refs[a], len(refs[a])) <= unmutated_max:
                sd = _strip_d_allele(a)
                if sd not in seen:
                    seen.add(sd)
                    matched.append(sd)
        if matched:
            out.append(matched)
    return out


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

    unmut_calls = _collect_genotype_calls(
        df, refs, col_v, col_seq, col_germ, unmutated_max, find_unmutated
    )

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


# tigger::inferGenotypeBayesian defaults.
BAYES_PRIORS = (0.6, 0.4, 0.4, 0.35, 0.25, 0.25, 0.25, 0.25, 0.25)
BAYES_ALPHA_DIRICHLET = (1.0, 1.0, 1.0, 1.0)   # c(0.5,0.5,0.5,0.5)*2
BAYES_EPSILON = 0.01


def _log_ddirichlet(x: np.ndarray, alpha: np.ndarray) -> float:
    """log density of Dirichlet(alpha) at x, in log10 (tigger reports log10)."""
    from scipy.special import gammaln

    x = np.clip(np.asarray(x, dtype=float), 1e-300, None)
    alpha = np.asarray(alpha, dtype=float)
    ln = gammaln(alpha.sum()) - gammaln(alpha).sum() + ((alpha - 1) * np.log(x)).sum()
    return float(ln / np.log(10.0))


def _genotype_probabilities(
    counts: Sequence[float],
    priors: Sequence[float] = BAYES_PRIORS,
    alpha_dirichlet: Sequence[float] = BAYES_ALPHA_DIRICHLET,
    epsilon: float = BAYES_EPSILON,
) -> tuple[float, float, float, float]:
    """log10 likelihood of 1, 2, 3 and 4 alleles, given the top-4 allele counts.

    Port of tigger's get_probabilites_with_priors. Each hypothesis is an
    expected allele-frequency profile -- one allele takes everything, two split
    it, and so on -- and the observed counts are scored against each as a
    Dirichlet. This is what a frequency rule cannot do: it says how much better
    two alleles explain the data than one, instead of taking the top two and
    hoping.
    """
    X = np.sort(np.asarray(counts, dtype=float))[::-1][:4]
    X = np.pad(X, (0, 4 - len(X)))
    p = list(priors)
    hyps = [
        np.array([1.0, 0.0, 0.0, 0.0]),
        np.array([p[0], p[1], 0.0, 0.0]),
        np.array([p[2], p[3], p[4], 0.0]),
        np.array([p[5], p[6], p[7], p[8]]),
    ]
    a0 = np.asarray(alpha_dirichlet, dtype=float)

    for _ in range(50):
        out = [_log_ddirichlet((h + epsilon) / (h + epsilon).sum(), a0 + X) for h in hyps]
        # tigger rescales the counts when the densities underflow to zero, so
        # the comparison stays meaningful for very deep genes.
        if sorted(out, reverse=True)[1] > -300:
            return tuple(out)          # type: ignore[return-value]
        X = X / 10.0
    return tuple(out)                  # type: ignore[return-value]


def infer_genotype_bayesian(
    df: pd.DataFrame,
    refs: dict[str, str],
    col_v: str = "v_call",
    col_seq: str = "sequence_alignment",
    col_germ: str = "germline_alignment",
    find_unmutated: bool = True,
    unmutated_max: int = UNMUTATED_MAX_DIFFS,
    priors: Sequence[float] = BAYES_PRIORS,
) -> tuple[dict[str, list[str]], pd.DataFrame]:
    """Genotype by Bayesian model comparison (tigger::inferGenotypeBayesian).

    The frequency method takes the alleles that explain 87.5% of the sequences.
    That is a rule, not a measurement: it reports the same answer whether the
    evidence was overwhelming or marginal. This scores 1/2/3/4-allele
    hypotheses against the observed counts and reports ``k_diff``, the log10
    gap between the best and second-best -- so a call on near-identical
    paralogs like IGHV3-64 and IGHV3-64D comes with a stated confidence.

    Returns ``(genotype, table)`` where genotype is {gene: [allele, ...]} as in
    infer_genotype, and table carries the per-gene counts and k values.
    """
    unmut_calls = _collect_genotype_calls(
        df, refs, col_v, col_seq, col_germ, unmutated_max, find_unmutated
    )
    genotype: dict[str, list[str]] = {}
    rows: list[dict] = []
    if not unmut_calls:
        return genotype, pd.DataFrame()

    gene_calls: dict[str, list[list[str]]] = {}
    for matched in unmut_calls:
        by_gene: dict[str, list[str]] = {}
        for a in matched:
            by_gene.setdefault(_strip_allele(a), []).append(a)
        for g, alleles_of_g in by_gene.items():
            gene_calls.setdefault(g, []).append(alleles_of_g)

    for gene, records in sorted(gene_calls.items()):
        tally: dict[str, float] = defaultdict(float)
        for rec in records:
            # An ambiguous call splits its weight, rather than crediting every
            # allele in full and inflating them all.
            for a in rec:
                tally[a] += 1.0 / len(rec)
        ordered = sorted(tally.items(), key=lambda kv: (-kv[1], kv[0]))
        counts = [c for _, c in ordered]
        kh, kd, kt, kq = _genotype_probabilities(counts, priors)
        ks = sorted([kh, kd, kt, kq], reverse=True)
        k_diff = ks[0] - ks[1]
        n_alleles = int(np.argmax([kh, kd, kt, kq])) + 1
        keep = [a for a, _ in ordered[:n_alleles]]

        genotype[gene] = [a.split("*")[1] if "*" in a else a for a in keep]
        rows.append({
            "gene": gene, "alleles": ",".join(genotype[gene]),
            "counts": ",".join(f"{c:.0f}" for c in counts[:n_alleles]),
            "total": len(records), "kh": kh, "kd": kd, "kt": kt, "kq": kq,
            "k_diff": k_diff,
        })
        log.info("  [genotype-bayes] %s: %s (k_diff=%.2f, %d unmutated seqs)",
                 gene, genotype[gene], k_diff, len(records))

    return genotype, pd.DataFrame(rows)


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
        gene: [n for a in alleles for n in _resolve_allele_names(gene, a, refs)]
        for gene, alleles in genotype.items()
    }

    for _, row in df.iterrows():
        v_orig = str(row[col_v])
        primary = _primary_allele(v_orig)
        gene = _strip_allele(primary)

        # Genotype keys have the D stripped (that is how genotyping groups
        # paralogs), so look up under the stripped name -- but keep the
        # original gene's D status for the boundary rule below.
        allowed = allowed_by_gene.get(gene) or allowed_by_gene.get(
            _strip_d_allele(gene)
        )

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



        # --- Never reassign across the IMGT "D" boundary.
        #
        # IGHV3-64 and IGHV3-64D are separate genes at duplicated loci, not
        # alleles of one another. Genotyping files them under one key, so a
        # genotype of ["09"] resolving only to IGHV3-64D*09 would drag every
        # IGHV3-64*01/*05/*07 sequence onto a different gene's germline: 52
        # sequences here, each landing further from its own germline than the
        # call IgBLAST gave it. When no candidate shares the original's D
        # status, the genotype has nothing to say about this sequence.
        want_d = _has_d_suffix(gene)
        same_locus = [a for a in allowed if _has_d_suffix(_strip_allele(a)) == want_d]
        if not same_locus:
            v_genotyped.append(v_orig)
            continue
        # A cross-locus name whose sequence is identical to one already kept is
        # not a move to another gene -- there is nothing to move. Keep it so the
        # pair is reported together, since no read can tell the two apart.
        kept_seqs = {refs[a] for a in same_locus if a in refs}
        same_locus += [
            a for a in allowed
            if a not in same_locus and a in refs and refs[a] in kept_seqs
        ]

        # --- Nearest allele among that gene's genotype alleles, ties reported
        # comma-joined. This runs even when the original call is already in the
        # genotype, because a tie must still be reported as a tie --
        # short-circuiting on the original call hid ties that R reports.
        seq = str(row[col_seq])
        v_genotyped.append(_best_matching_allele(seq, same_locus, refs))

    out["v_call_genotyped"] = v_genotyped
    return out


def _resolve_allele_names(gene: str, allele: str, refs: dict[str, str]) -> list[str]:
    """Reference names for a genotype entry -- every form that exists.

    Genotyping groups IMGT "D" paralogs onto the canonical gene (tigger's
    getAllele(strip_d=TRUE)), so the genotype for IGHV3-64D*09 is stored under
    gene IGHV3-64. Pasting the gene and allele back together invents
    "IGHV3-64*09", which is not a germline name: no germline can be built for
    it and the sequence fails silently.

    Both forms are returned when both exist, not just the first. IGHV3-23*01
    and IGHV3-23D*01 hold identical sequences, so nothing in the data can say
    which locus a read came from; naming one of them asserts something
    unknowable, and the distance test then reports the tie as a tie -- which is
    what tigger and dandelion do.
    """
    if "*" in allele:
        return [allele]
    names = [n for n in (f"{gene}*{allele}", f"{gene}D*{allele}") if n in refs]
    if not names:
        log.warning(
            "genotype allele %s*%s is not in the V reference (nor its D form); "
            "germline reconstruction will fail for sequences assigned to it",
            gene, allele,
        )
        return [f"{gene}*{allele}"]
    return names


def _has_d_suffix(gene: str) -> bool:
    return bool(re.search(r"(?<=\d)D$", gene))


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


def _offer_novel_alleles(
    df: pd.DataFrame, novel_alleles: dict[str, str], col_v: str
) -> pd.DataFrame:
    """Add each novel allele to the calls of sequences from its parent germline.

    Ports the loop tigger runs inside inferGenotype. The novel name is appended
    rather than substituted, so the unmutated test still gets to choose between
    the reference allele and the inferred one; whichever the sequence matches
    exactly is the one that votes.

    The parent is the part of the name before the substitution suffix, which is
    how find_novel_alleles builds it (IGHV1-2*02_G123A -> IGHV1-2*02).
    """
    out = df.copy()
    calls = out[col_v].astype(str)
    for novel_name in novel_alleles:
        parent = novel_name.split("_", 1)[0]
        hit = calls.str.contains(parent, regex=False)
        calls = calls.mask(hit, calls + "," + novel_name)
    out[col_v] = calls
    return out


def genotype_fasta(
    refs: dict[str, str],
    novel_alleles: Optional[dict[str, str]] = None,
) -> dict[str, str]:
    """Germline set that every name this run can emit resolves against.

    Downstream germline reconstruction looks alleles up **by name**, so any name
    genotyping puts in ``v_call_genotyped`` has to exist in the reference it is
    handed. When it does not, the sequence simply fails with no germline and no
    stated reason -- that is how 70 sequences disappeared on a real run over the
    name "IGHV3-64*09", and a novel allele would fail the same way, only in far
    greater numbers since novel alleles land on commonly used genes.

    tigger::genotypeFasta solves this by returning sequences rather than names,
    and repseq needs the same. It differs in one way: R reassigns every sequence
    into the genotype, so R can return the genotype subset alone. repseq leaves
    a gene that is absent from the genotype on its original call (see
    reassign_alleles), so those alleles must stay available too. Hence the whole
    reference plus the novel alleles, not a subset -- extra entries cost a
    lookup table, a missing one costs data.
    """
    out = dict(refs)
    for name, seq in (novel_alleles or {}).items():
        out[name] = seq
    return out


def write_genotype_fasta(
    path: str | Path,
    sequences: dict[str, str],
    line_width: int = 60,
    n_reference: Optional[int] = None,
) -> Path:
    """Write a germline set as IMGT-gapped FASTA (gaps preserved).

    Written on every run, not only when novel alleles were found. The file is
    what guarantees that every name genotyping emits has a germline downstream,
    and making that conditional puts the guarantee back at the mercy of which
    branch ran -- which is how sequences went missing before. It costs ~170 KB
    against a multi-GB run.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        for name, seq in sequences.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), line_width):
                fh.write(seq[i:i + line_width] + "\n")
    if n_reference is None:
        log.info("[tigger] genotype V germlines: %d alleles -> %s",
                 len(sequences), path.name)
    else:
        n_novel = len(sequences) - n_reference
        log.info("[tigger] genotype V germlines: %d alleles (reference %d + novel %d)"
                 " -> %s%s", len(sequences), n_reference, n_novel, path.name,
                 "  [identical to the reference]" if n_novel == 0 else "")
    return path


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
    genotype_method: str = "frequency",   # "frequency" | "bayesian"
    min_seqs_novel: int = MIN_SEQS_FOR_NOVEL,
    germline_min: int = NOVEL_GERMLINE_MIN,
    snp_freq_min: float = NOVEL_SNP_FREQ_MIN,
    snp_freq_max: float = NOVEL_SNP_FREQ_MAX,
    min_freq_genotype: float = GENOTYPE_MIN_FREQ,
    unmutated_max: int = UNMUTATED_MAX_DIFFS,
) -> tuple[pd.DataFrame, dict[str, list[str]], dict[str, str], pd.DataFrame]:
    """Run full TIgGER pipeline: novel allele detection → genotyping → reassignment.

    Returns:
        df_out       : input dataframe with added 'v_call_genotyped' column
        genotype     : {gene: [allele, ...]} inferred genotype
        novel_alleles: {novel_allele_name: sequence} found novel alleles
        genotype_table: per-gene Bayesian evidence (empty for the frequency method)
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
            germline_min=germline_min,
            snp_freq_min=snp_freq_min,
            snp_freq_max=snp_freq_max,
            unmutated_max=unmutated_max,
        )
        refs.update(novel_alleles)
        log.info("[tigger] found %d novel alleles", len(novel_alleles))

    # Genotyping reads allele names out of v_call, so a novel allele -- a name
    # IgBLAST never assigned -- can never be considered, and find_novel would
    # change nothing at all. tigger offers it by appending the novel name to
    # the call of every sequence assigned to the germline it came from, then
    # lets the unmutated test decide which of the two the sequence matches.
    #
    # Scoped to genotyping, as in R: the returned table keeps the caller's own
    # v_call, so an inferred name never masquerades as an IgBLAST assignment.
    df_geno = _offer_novel_alleles(df, novel_alleles, col_v) if novel_alleles else df

    genotype_table = pd.DataFrame()
    if genotype_method == "bayesian":
        log.info("[tigger] step 2: inferGenotypeBayesian")
        genotype, genotype_table = infer_genotype_bayesian(
            df_geno, refs,
            col_v=col_v, col_seq=col_seq, col_germ=col_germ,
            find_unmutated=find_unmutated, unmutated_max=unmutated_max,
        )
    else:
        log.info("[tigger] step 2: inferGenotype")
        genotype = infer_genotype(
            df_geno, refs,
            col_v=col_v, col_seq=col_seq, col_germ=col_germ,
            fraction_to_explain=GENOTYPE_FRACTION_TO_EXPLAIN,
            gene_cutoff=GENE_CUTOFF,
            unmutated_max=unmutated_max,
            find_unmutated=find_unmutated,
        )
    log.info("[tigger] genotype: %d genes inferred (%s)", len(genotype), genotype_method)

    log.info("[tigger] step 3: reassignAlleles")
    df_out = reassign_alleles(
        df, genotype, refs,
        col_v=col_v, col_seq=col_seq,
    )

    # Summary stats
    changed = (
        df_out["v_call_genotyped"].astype(str)
        != df_out[col_v].astype(str).apply(_primary_allele)
    ).sum()
    log.info("[tigger] reassigned %d / %d sequences", changed, len(df_out))

    return df_out, genotype, novel_alleles, genotype_table


# ---------------------------------------------------------------------------
# Legacy shim (backward compatibility with old genotype_v_call callers)
# ---------------------------------------------------------------------------

def genotype_v_call(df: pd.DataFrame, col_v: str = "v_call") -> pd.DataFrame:
    """Add ``v_call_genotyped``, filling missing calls from the gene consensus.

    A frequency surrogate for genotyping, kept for callers that predate
    :func:`run_tigger` -- which is what to use for actual TIgGER behaviour.

    A missing call is filled with the most common allele of its own gene, or
    with the repertoire's most common allele when the gene gives no clue.
    Missing values have to be handled rather than coerced: ``astype(str)``
    turns NaN into the string "None", which then flows into clone grouping and
    germline lookup as though it were an allele name.
    """
    out = df.copy()
    if col_v not in out.columns:
        out["v_call_genotyped"] = np.nan
        return out
    if out.empty:
        out["v_call_genotyped"] = pd.Series(dtype=object)
        return out

    calls = out[col_v]
    missing = calls.isna() | calls.astype(str).str.strip().isin(
        {"", "None", "nan", "NA", "NaN"}
    )
    genes = calls.where(~missing).astype(object).map(
        lambda v: _strip_allele(str(v)) if v is not None and v == v else None
    )

    present = calls[~missing].astype(str)
    consensus = {
        gene: group.value_counts().index[0]
        for gene, group in present.groupby(genes[~missing])
        if len(group)
    }
    fallback = present.value_counts().index[0] if len(present) else np.nan

    out["v_call_genotyped"] = [
        (consensus.get(g, fallback) if miss else str(v))
        for v, g, miss in zip(calls, genes, missing)
    ]
    return out
