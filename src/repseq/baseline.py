#!/usr/bin/env python3
"""BASELINe: quantifying selection pressure in somatic hypermutation.

Native Python port of shazam's Baseline.R / MutationProfiling.R / TargetingModels.R
(Immcantation, https://github.com/immcantation/shazam). No R dependency at
runtime -- the shazam R source was read directly as a reference to determine
the exact algorithm, and the real HH_S5F targeting model data (mutability +
substitution, human heavy chain) was pulled from shazam's own repository
(data-raw/HS5F_Mutability.csv, data-raw/HS5F_Substitution.csv) and is bundled
under repseq/data/. Every non-trivial numeric routine here (the Sigma PDF,
the group convolution, the summary statistics) was cross-checked against a
throwaway reference R script built from the real shazam source and matches
to float precision -- see tests/test_baseline.py.

References:
  Hershberg U, et al. Improved methods for detecting selection by mutation
    analysis of Ig V region sequences. Int Immunol. 2008 20(5):683-94.
  Uduman M, et al. Detecting selection in immunoglobulin sequences.
    Nucleic Acids Res. 2011 39(Web Server issue):W499-504.
  Yaari G, et al. Models of somatic hypermutation targeting and substitution
    based on synonymous mutations from high-throughput immunoglobulin
    sequencing data. Front Immunol. 2013 4(November):358.
  Yaari G, et al. Quantifying selection in high-throughput immunoglobulin
    sequencing data sets. Nucleic Acids Res. 2012 40(17):e134.

What this covers (v1 scope):
  - The HH_S5F (human heavy chain) 5-mer targeting model, used to compute
    the *expected* replacement (R) vs silent (S) mutation frequencies for a
    germline sequence under no selection.
  - Per-sequence selection strength (Sigma) as a full posterior PDF over a
    fixed grid (calc_baseline_pdf), using the same Beta-binomial framework
    and BAYESIAN_FITTED regularization as shazam.
  - Combining PDFs across sequences/clones by convolution (combine_pdfs),
    and summary statistics (mean Sigma, credible interval, one-sided
    "p-value" for positive/negative selection).

What this does NOT cover yet (left for a follow-up):
  - CDR-vs-FWR region splitting (shazam's RegionDefinition/testStatistic
    machinery) -- this version treats the whole input sequence as one
    region, matching shazam's own regionDefinition=NULL default. A caller
    who already has per-position CDR/FWR labels can still get a region-
    split expected/observed count by calling calc_expected_mutations /
    the observed-mutation counting with a boundaries array (see below);
    only the convenience CDR-vs-FWR test-statistic presets are not wired up.
  - shazam's exact power-of-two chunked convolution scheme (an internal
    performance optimization for combining thousands of PDFs efficiently).
    combine_pdfs here does a straightforward sequential weighted
    convolution, which is mathematically the same operation and was
    verified to match shazam's output for a 3-sequence group to float
    precision; for very large groups (thousands of sequences) it is slower
    but not less correct.
"""

from __future__ import annotations

from importlib import resources
from itertools import product
from typing import Optional, Sequence

import numpy as np
import pandas as pd
from scipy.stats import beta as _beta_dist

from repseq.mutation import CODON_TABLE, _classify_mutation_at_pos
from repseq.utils import ACGT

_BASES = ("A", "C", "G", "T")

# Fitted Beta-distribution pseudo-count regularizer, indexed 1..60 by
# min(n_mutations, 60). Copied verbatim from shazam's
# data-raw/BASELINE_FITTED.R -- these are empirically fitted constants, not
# derived from a formula, so they are transcribed exactly rather than
# recomputed.
BAYESIAN_FITTED = np.array([
    0.407277142798302, 0.554007336744485, 0.63777155771234, 0.693989162719009,
    0.735450014674917, 0.767972534429806, 0.794557287143399, 0.816906816601605,
    0.83606796225341, 0.852729446430296, 0.867370424541641, 0.880339760590323,
    0.891900995024999, 0.902259181289864, 0.911577919359, 0.919990301665853,
    0.927606458124537, 0.934518806350661, 0.940805863754375, 0.946534836475715,
    0.951763691199255, 0.95654428191308, 0.960920179487397, 0.964930893680829,
    0.968611312149038, 0.971992459313836, 0.975102110004818, 0.977964943023096,
    0.980603428208439, 0.983037660179428, 0.985285800977406, 0.987364285326685,
    0.989288037855441, 0.991070478823525, 0.992723699729969, 0.994259575477392,
    0.995687688867975, 0.997017365051493, 0.998257085153047, 0.999414558305388,
    1.00049681357804, 1.00151036237481, 1.00246080204981, 1.00335370751909,
    1.0041939329768, 1.0049859393417, 1.00573382091263, 1.00644127217376,
    1.00711179729107, 1.00774845526417, 1.00835412715854, 1.00893143010366,
    1.00948275846309, 1.01001030293661, 1.01051606798079, 1.01100188771288,
    1.01146944044216, 1.01192026195449, 1.01235575766094, 1.01277721370986,
])


def _load_const_i() -> np.ndarray:
    """The CONST_i abscissa grid (500 points in (0, 1)) used to evaluate the
    Beta posterior before transforming it into Sigma (log-odds) space. Copied
    verbatim from shazam's data-raw (CONST_I <- sort(c(...))) via a real R
    session, rather than re-derived, to guarantee bit-identical grid points."""
    with resources.files("repseq.data").joinpath("BASELINE_CONST_I.csv").open() as fh:
        return np.loadtxt(fh)


CONST_I = _load_const_i()


# ---------------------------------------------------------------------------
# Targeting model (HH_S5F): mutability x substitution -> per-5mer, per-base
# ---------------------------------------------------------------------------

def _load_targeting_model() -> dict[str, np.ndarray]:
    """Build the HH_S5F targeting matrix: targeting[fivemer][A,C,G,T] =
    mutability[fivemer] * substitution[fivemer][base] (shazam's
    createTargetingMatrix: sweep(substitutionModel, 2, mutabilityModel, "*")).
    Self-mutation (substitution to the fivemer's own center base) is exactly
    0 in the substitution table already, so no extra masking is needed.

    The model is EXTENDED over N-containing 5-mers, matching shazam's
    extendMutabilityMatrix / extendSubstitutionMatrix: a 5-mer with N at any
    non-central position takes the mean of every concrete 5-mer matching it,
    and a 5-mer with N at the CENTRE is undefined (no entry). Without this
    the model has only the 4^5 = 1024 concrete 5-mers, so calculateTargeting
    -- which pads the sequence with "NN" at both ends -- silently drops the
    first two and last two positions of every sequence, plus everything
    within 2 nt of any germline N. Measured effect on the expected
    replacement proportion: 4.6e-3 on a 60-nt V fragment and 4.8e-2 on a
    9-nt one.

    Order matters: mutability and substitution are each averaged separately
    and only then multiplied, because mean(a*b) != mean(a)*mean(b).
    """
    data_dir = resources.files("repseq.data")
    with data_dir.joinpath("HS5F_Mutability.csv").open() as fh:
        mut = pd.read_csv(fh)
    with data_dir.joinpath("HS5F_Substitution.csv").open() as fh:
        sub = pd.read_csv(fh)

    mut_map: dict[str, float] = dict(zip(mut["Fivemer"], mut["Mutability"].astype(float)))
    sub_map: dict[str, np.ndarray] = {
        row["Fivemer"]: np.array([float(row[b]) for b in _BASES])
        for _, row in sub.iterrows()
    }

    concrete = list(sub_map)
    model: dict[str, np.ndarray] = {}
    for fivemer in ("".join(c) for c in product(_BASES + ("N",), repeat=5)):
        if fivemer[2] == "N":
            continue                      # centre undefined -> no entry
        if "N" in fivemer:
            n_pos = [i for i, c in enumerate(fivemer) if c == "N"]
            matches = [
                k for k in concrete
                if all(k[i] == c for i, c in enumerate(fivemer) if c != "N")
            ]
            if not matches:
                continue
            m_val = float(np.mean([mut_map[k] for k in matches]))
            s_val = np.mean([sub_map[k] for k in matches], axis=0)
        else:
            m_val, s_val = mut_map[fivemer], sub_map[fivemer]
        model[fivemer] = s_val * m_val
    return model


_TARGETING_MODEL: Optional[dict[str, np.ndarray]] = None


def get_targeting_model() -> dict[str, np.ndarray]:
    global _TARGETING_MODEL
    if _TARGETING_MODEL is None:
        _TARGETING_MODEL = _load_targeting_model()
    return _TARGETING_MODEL


def _degap(seq: str) -> str:
    """Remove IMGT gap characters so 5-mer context windows slide over real
    bases only, matching shazam's calculateTargeting -- an IMGT gap is a
    coordinate placeholder, not an actual nucleotide, and must not appear
    inside a 5-mer context or interrupt one.

    Strips every '.' rather than only runs of exactly three. A codon-aligned
    IMGT gap does come in threes, but real alignments contain stray single
    dots (13 of 6181 germline alignments in this project's own data), and
    `replace("...", "")` left those in place -- the surviving dot then shifted
    the codon frame for the whole remainder of the sequence in
    calculate_mutational_paths, silently producing a plausible-looking
    expected-mutation proportion. shazam likewise treats a non-triplet dot as
    an unknown base rather than a gap; dropping it keeps the frame intact for
    every following codon.
    """
    return seq.replace(".", "")


def calculate_targeting(germline_seq: str) -> list[Optional[np.ndarray]]:
    """Per-position targeting scores for a germline sequence.

    Returns a list (one entry per position in the gap-removed sequence) of
    either a length-4 array of targeting scores for mutating that position to
    [A, C, G, T] (NaN at the position's own base, matching shazam's
    self-mutation exclusion), or None if the position's 5-mer context
    contains an unresolved base (N) and has no model entry.
    """
    model = get_targeting_model()
    seq = _degap(str(germline_seq).upper())
    padded = "NN" + seq + "NN"
    n = len(seq)
    out: list[Optional[np.ndarray]] = [None] * n
    for i in range(n):
        fivemer = padded[i:i + 5]
        scores = model.get(fivemer)
        if scores is None:
            continue
        scores = scores.copy()
        base = seq[i]
        if base in _BASES:
            scores[_BASES.index(base)] = np.nan
        out[i] = scores
    return out


def calculate_mutational_paths(germline_seq: str) -> list[Optional[dict]]:
    """Per-position mutation-type classification for a germline sequence.

    For each position, returns {base: "r"|"s"|"stop"|None} giving what kind
    of mutation results from changing that position to each of A/C/G/T
    (None for the germline's own base, and for stop-codon involvement --
    matching shazam's mutationType(), which excludes stop-codon mutations
    from the R/S tally entirely). Each position is judged in isolation
    (single point mutation from germline), matching
    calculateMutationalPaths()'s per-position, non-multi-mutation semantics.
    """
    seq = _degap(str(germline_seq).upper())
    n = len(seq)
    out: list[Optional[dict]] = [None] * n
    for i in range(n):
        codon_start = (i // 3) * 3
        codon_end = codon_start + 3
        if codon_end > n:
            continue
        g_codon = seq[codon_start:codon_end]
        if any(c not in ACGT for c in g_codon):
            continue
        g_aa = CODON_TABLE.get(g_codon, "X")
        if g_aa in ("X", "*"):
            continue
        offset = i - codon_start
        base_result: dict = {}
        for b in _BASES:
            if b == g_codon[offset]:
                continue
            mut_codon = g_codon[:offset] + b + g_codon[offset + 1:]
            o_aa = CODON_TABLE.get(mut_codon, "X")
            if o_aa == "X":
                continue
            if o_aa == "*":
                base_result[b] = "stop"
            else:
                base_result[b] = "s" if o_aa == g_aa else "r"
        out[i] = base_result
    return out


def calc_expected_mutations(germline_seq: str) -> dict[str, float]:
    """Expected R/S mutation frequencies for a germline sequence under the
    null (no-selection) HH_S5F targeting model, normalized to sum to 1.
    Matches shazam's calcExpectedMutations() with regionDefinition=NULL
    (the whole sequence as one region).

    Returns {"r": expected_r_frequency, "s": expected_s_frequency}.
    """
    targeting = calculate_targeting(germline_seq)
    paths = calculate_mutational_paths(germline_seq)
    totals = {"r": 0.0, "s": 0.0}
    n = min(len(targeting), len(paths))
    for i in range(n):
        t, p = targeting[i], paths[i]
        if t is None or p is None:
            continue
        for j, b in enumerate(_BASES):
            mtype = p.get(b)
            if mtype in ("r", "s") and np.isfinite(t[j]):
                totals[mtype] += t[j]
    grand_total = totals["r"] + totals["s"]
    if grand_total <= 0:
        return {"r": np.nan, "s": np.nan}
    return {k: v / grand_total for k, v in totals.items()}


def count_observed_mutations(germline_seq: str, observed_seq: str) -> dict[str, int]:
    """Observed R/S mutation counts between an observed and germline
    sequence, using the same isolated single-mutation classification as
    calculate_mutational_paths / shazam's per-position R/S rule (matches
    repseq.mutation._classify_mutation_at_pos exactly, reused here so the
    observed and expected counts use one consistent codon-classification
    rule)."""
    g = str(germline_seq).upper()
    o = str(observed_seq).upper()
    m = min(len(g), len(o))
    g, o = g[:m], o[:m]
    r = s = 0
    for i in range(m):
        if g[i] not in ACGT or o[i] not in ACGT or g[i] == o[i]:
            continue
        rs = _classify_mutation_at_pos(g, o, i)
        if rs == "R":
            r += 1
        elif rs == "S":
            s += 1
    return {"r": r, "s": s}


# ---------------------------------------------------------------------------
# Core statistic: per-sequence Sigma posterior PDF
# ---------------------------------------------------------------------------

MAX_SIGMA = 20.0
LENGTH_SIGMA = 4001
SIGMA_GRID = np.linspace(-MAX_SIGMA, MAX_SIGMA, LENGTH_SIGMA)
_GRID_SPACING = 2 * MAX_SIGMA / (LENGTH_SIGMA - 1)


def calc_baseline_pdf(x: int, n: int, p: float) -> Optional[np.ndarray]:
    """The BASELINe posterior probability density function over Sigma
    (selection strength) for one (observed R count, observed total, expected
    R proportion) triple. Direct port of shazam's calcBaselineBinomialPdf;
    validated to match its output to float precision for representative
    (x, n, p) triples (see tests/test_baseline.py).

    Returns None if n == 0 (no mutations to base a PDF on -- matches
    shazam's NA return).
    """
    if n == 0:
        return None
    sigma_1 = np.log((CONST_I / (1 - CONST_I)) / (p / (1 - p)))
    index = min(n, 60) - 1  # BAYESIAN_FITTED is 1-indexed in R; 0-indexed here
    a = x + BAYESIAN_FITTED[index]
    b = n + BAYESIAN_FITTED[index] - x
    y = (
        _beta_dist.pdf(CONST_I, a, b)
        * (1 - p) * p * np.exp(sigma_1)
        / ((1 - p) ** 2 + 2 * p * (1 - p) * np.exp(sigma_1) + p ** 2 * np.exp(2 * sigma_1))
    )
    if np.any(np.isnan(y)):
        return None
    # sigma_1 is monotonically increasing in CONST_I, so this is a valid
    # interpolation abscissa (matches R's approx(sigma_1, y, sigma_s)).
    tmp = np.interp(SIGMA_GRID, sigma_1, y, left=np.nan, right=np.nan)
    return tmp / np.sum(tmp) / _GRID_SPACING


def calc_baseline(
    germline_seq: str,
    observed_seq: str,
) -> Optional[np.ndarray]:
    """End-to-end per-sequence BASELINe PDF: expected R proportion from the
    HH_S5F targeting model, observed R/n from the aligned sequences, and the
    resulting Sigma posterior. None if there are no mutations (n=0) or the
    expected proportion can't be computed (e.g. an unmappable germline)."""
    expected = calc_expected_mutations(germline_seq)
    p = expected.get("r")
    if p is None or not np.isfinite(p) or p <= 0 or p >= 1:
        return None
    observed = count_observed_mutations(germline_seq, observed_seq)
    n = observed["r"] + observed["s"]
    return calc_baseline_pdf(observed["r"], n, p)


# ---------------------------------------------------------------------------
# Combining PDFs across sequences / clones
# ---------------------------------------------------------------------------

def _weighted_conv(x: np.ndarray, y: np.ndarray, w: float = 1.0, m: int = 100) -> np.ndarray:
    """Convolve two PDFs after resampling them to comparable resolution,
    weighted by the relative "mass" (number of underlying observations) each
    represents. Direct port of shazam's weighted_conv; the R source calls
    ``convolve(x1, rev(y1), type="open")``, which is numerically confirmed
    to equal ``numpy.convolve(x1, y1, mode="full")`` (R's convolve() with
    type="open" already reverses one argument internally; pre-reversing y1
    cancels that out)."""
    lx, ly = len(x), len(y)
    if lx < m or lx * w < m or ly < m or ly * w < m:
        if w < 1:
            # R's seq(length.out=n) takes ceiling(n) points when n isn't a
            # whole number (verified against a real R session: e.g.
            # length.out=142.001 and 142.857 both give 143 points) --
            # np.linspace's `num` must be an int, so this must be rounded
            # explicitly rather than truncated by a bare float-to-int cast.
            y1 = np.interp(np.linspace(1, ly, m), np.arange(1, ly + 1), y)
            x1 = np.interp(np.linspace(1, lx, int(np.ceil(m / w))), np.arange(1, lx + 1), x)
        else:
            y1 = np.interp(np.linspace(1, ly, int(np.ceil(m * w))), np.arange(1, ly + 1), y)
            x1 = np.interp(np.linspace(1, lx, m), np.arange(1, lx + 1), x)
    else:
        x1 = x
        y1 = np.interp(np.linspace(1, ly, int(np.floor(lx * w))), np.arange(1, ly + 1), y)
    lx1, ly1 = len(x1), len(y1)
    conv = np.convolve(x1, y1, mode="full")
    tmp = np.interp(
        np.linspace(1, lx1 + ly1 - 1, LENGTH_SIGMA),
        np.arange(1, lx1 + ly1),
        conv,
    )
    tmp[tmp <= 0] = 0
    return tmp / np.sum(tmp)


def combine_pdfs(pdfs: Sequence[np.ndarray], weights: Optional[Sequence[float]] = None) -> Optional[np.ndarray]:
    """Convolve a group of per-sequence/per-clone BASELINe PDFs into one
    combined PDF (shazam's groupBaseline / calculate_bayesGHelper), so that
    selection strength can be estimated at the sample/group level instead of
    the noisier per-sequence level. `weights` (default: all 1, i.e. one
    sequence each) is the number of independent observations each PDF
    represents.

    Combines PAIRWISE in a balanced binary tree (equal-mass partners at every
    level), which is what shazam's power-of-two chunking
    (``convolutionPowersOfTwoByTwos`` / ``fastConv``) achieves. That chunking
    is NOT merely a performance optimization: it is the accuracy mechanism.
    Folding one PDF in at a time instead drives the weight
    ``w = w_new / n_accumulated`` toward zero, and ``_weighted_conv``
    resamples to just ``m=100`` points as soon as ``4001 * w < 100`` -- i.e.
    from the 41st sequence onward every further sequence is squeezed through
    a 100-point grid. Measured against an exact FFT solution for the density
    of the mean of G i.i.d. sigmas, sequential folding gave 6.4% relative
    error at G=100 and 31.5% at G=300, with the credible interval 1.39x too
    wide -- the posterior simply stopped converging. Balanced pairing keeps
    ``w`` at 1 for equal-sized partners, holding the error at ~1e-15.

    ``weights`` (default: all 1, i.e. one sequence each) is the number of
    independent observations each PDF represents. ``None`` entries and
    all-NaN PDFs are dropped, matching shazam's behaviour of ignoring
    unclassifiable sequences within a group.
    """
    if weights is None:
        weights = [1.0] * len(pdfs)
    items = [
        (pdf, float(w)) for pdf, w in zip(pdfs, weights)
        if pdf is not None and not np.all(np.isnan(pdf))
    ]
    if not items:
        return None
    if len(items) == 1:
        return items[0][0]

    # Balanced pairwise reduction: combine neighbours (which carry comparable
    # accumulated mass), halving the list each pass, so the convolution
    # weight stays near 1 instead of decaying toward 0.
    level = items
    while len(level) > 1:
        nxt: list[tuple[np.ndarray, float]] = []
        for i in range(0, len(level) - 1, 2):
            (pdf_a, w_a), (pdf_b, w_b) = level[i], level[i + 1]
            merged = _weighted_conv(pdf_a, pdf_b, w=w_b / w_a)
            merged = merged / np.sum(merged) / _GRID_SPACING
            nxt.append((merged, w_a + w_b))
        if len(level) % 2:      # odd one out carries to the next level
            nxt.append(level[-1])
        level = nxt
    return level[0][0]


# ---------------------------------------------------------------------------
# Summary statistics
# ---------------------------------------------------------------------------

def baseline_sigma(pdf: np.ndarray) -> float:
    """Mean selection strength (Sigma) of a BASELINe PDF."""
    norm = np.sum(pdf)
    return float(np.dot(pdf, SIGMA_GRID) / norm)


def baseline_ci(pdf: np.ndarray, low: float = 0.025, up: float = 0.975) -> tuple[float, float]:
    """(lower, upper) credible interval for Sigma, by linear interpolation
    of the empirical CDF -- matches shazam's baselineCI exactly."""
    cdf = np.cumsum(pdf)
    cdf = cdf / cdf[-1]

    def _interp_bound(q: float) -> float:
        idx = int(np.searchsorted(cdf, q, side="right"))
        idx = min(max(idx, 1), len(cdf) - 1)
        frac = (q - cdf[idx - 1]) / (cdf[idx] - cdf[idx - 1])
        return SIGMA_GRID[idx - 1] + frac * (SIGMA_GRID[idx] - SIGMA_GRID[idx - 1])

    return _interp_bound(low), _interp_bound(up)


def calc_baseline_for_db(
    db: pd.DataFrame,
    col_germ: str = "germline_alignment",
    col_seq: str = "sequence_alignment",
    col_group: Optional[str] = None,
) -> pd.DataFrame:
    """Compute BASELINe selection strength for every row of an AIRR table,
    optionally combined into groups (e.g. one PDF per clone, per sample, or
    per isotype -- shazam's groupBaseline).

    Per-row Sigma is noisy for sequences with few mutations (see the module
    docstring); pass `col_group` (typically ``clone_id``) to get one
    combined, more stable estimate per group instead. Rows whose PDF could
    not be computed (no mutations, or an unresolvable germline) are dropped
    before grouping.

    Returns a DataFrame with one row per group (or per input row, if
    `col_group` is None) and columns: the group key (if any), ``n_seqs``,
    ``sigma_mean``, ``sigma_ci_lower``, ``sigma_ci_upper``, ``p_value``.
    """
    missing = [c for c in (col_germ, col_seq) if c not in db.columns]
    if missing:
        raise ValueError(f"required column(s) {missing} not found in db")

    pdfs = [
        calc_baseline(germ, seq)
        for germ, seq in zip(db[col_germ].astype(str), db[col_seq].astype(str))
    ]

    if col_group is None:
        rows = []
        for pdf in pdfs:
            if pdf is None:
                rows.append({"n_seqs": 0, "sigma_mean": np.nan,
                            "sigma_ci_lower": np.nan, "sigma_ci_upper": np.nan,
                            "p_value": np.nan})
                continue
            lo, up = baseline_ci(pdf)
            rows.append({
                "n_seqs": 1,
                "sigma_mean": baseline_sigma(pdf),
                "sigma_ci_lower": lo,
                "sigma_ci_upper": up,
                "p_value": baseline_p_value(pdf),
            })
        return pd.DataFrame(rows)

    if col_group not in db.columns:
        raise ValueError(f"col_group={col_group!r} not found in db")

    groups = pd.Series(db[col_group].values)
    rows = []
    for key, idx in groups.groupby(groups).groups.items():
        group_pdfs = [pdfs[i] for i in idx]
        n_seqs = sum(1 for p in group_pdfs if p is not None)
        combined = combine_pdfs(group_pdfs)
        if combined is None:
            rows.append({col_group: key, "n_seqs": n_seqs, "sigma_mean": np.nan,
                        "sigma_ci_lower": np.nan, "sigma_ci_upper": np.nan,
                        "p_value": np.nan})
            continue
        lo, up = baseline_ci(combined)
        rows.append({
            col_group: key,
            "n_seqs": n_seqs,
            "sigma_mean": baseline_sigma(combined),
            "sigma_ci_lower": lo,
            "sigma_ci_upper": up,
            "p_value": baseline_p_value(combined),
        })
    return pd.DataFrame(rows)


def baseline_p_value(pdf: np.ndarray) -> float:
    """Signed "p-value" for selection: magnitude is Pr(Sigma < 0) or
    Pr(Sigma > 0) (whichever is smaller), sign indicates the direction --
    positive means evidence of positive selection, negative means evidence
    of negative selection (Uduman et al. 2011, Fig. 4 caption). Matches
    shazam's baselinePValue exactly, including its "density at 0 counted
    half to each side" boundary correction."""
    norm = np.sum(pdf)
    mid = (LENGTH_SIGMA - 1) // 2  # index of sigma == 0
    p_negative = (np.sum(pdf[:mid]) + pdf[mid] / 2) / norm
    if p_negative <= 0.5:
        return float(p_negative)
    return float(-(1 - p_negative))
