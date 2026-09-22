#!/usr/bin/env python3
"""N-linked glycosylation sequons in the V region, and which ones SHM created.

An N-linked glycan *can* be attached at ``N-X-S/T`` where X is any residue
except proline. Germline V genes carry very few such sequons, but somatic
hypermutation can create new ones. Sequence alone identifies a candidate
attachment site; it does not establish that the antibody actually carries a
glycan, which requires protein-level evidence.

Why this is worth measuring
---------------------------
* Follicular lymphoma: ~80-90% of cases carry acquired V-region sequons versus
  ~10-15% of normal B cells. The (mannose-terminating) glycans engage lectins
  such as DC-SIGN and drive antigen-independent BCR signalling.
* Rheumatoid arthritis ACPA: ~90% of the autoantibody IgG carries Fab glycans
  against ~15% of total IgG, from sequons introduced by SHM, and they alter
  antigen binding and B-cell selection.
* So an acquired sequon is a case of SHM changing antibody *function*, not just
  affinity -- a selectable trait rather than a neutral byproduct.
* Practically it also matters for expression: Fab glycans add heterogeneity to
  a recombinant mAb, and a sequon inside a CDR can move antigen binding.

Why it can be answered cleanly here
-----------------------------------
``sequence_alignment`` and ``germline_alignment`` are both IMGT-gapped and the
same length, so codon *i* is IMGT amino-acid position *i* in both. A sequon is
"acquired" when it appears at an IMGT position in the observed sequence and not
at that same position in the germline -- no alignment step required, and it does
not matter whether the creating mutation hit the N, the X (removing a proline),
or the S/T.
"""

from __future__ import annotations

import logging
import re
from typing import Iterable, Optional, Sequence

import numpy as np
import pandas as pd

from repseq.mutation import CODON_TABLE
from repseq.utils import resolve_umi_counts

log = logging.getLogger("repseq")

# IMGT unique numbering: amino-acid position -> region. Ranges are inclusive.
IMGT_REGIONS: tuple[tuple[str, int, int], ...] = (
    ("fwr1", 1, 26), ("cdr1", 27, 38), ("fwr2", 39, 55), ("cdr2", 56, 65),
    ("fwr3", 66, 104), ("cdr3", 105, 117), ("fwr4", 118, 128),
)

GAP = "."          # a codon that is entirely IMGT gap
UNKNOWN = "X"      # a codon containing an ambiguous base


def imgt_region(pos: int) -> str:
    """Region name for an IMGT amino-acid position (``'beyond'`` past FR4)."""
    for name, lo, hi in IMGT_REGIONS:
        if lo <= pos <= hi:
            return name
    return "beyond"


def translate_imgt(nt: str) -> str:
    """Translate an IMGT-gapped nucleotide alignment, one letter per codon.

    Unlike a plain translation this preserves the position mapping: the residue
    at index ``i`` is IMGT amino-acid position ``i + 1``, because IMGT gaps are
    inserted in whole codons. A fully-gapped codon becomes ``'.'`` and a codon
    with any ambiguous or partially-gapped content becomes ``'X'``, so neither
    can be mistaken for a real residue.

    A trailing partial codon is dropped -- the 3' end of these alignments
    routinely stops mid-codon (only ~2% of real rows are a multiple of 3).
    """
    nt = str(nt).upper()
    out = []
    for i in range(0, len(nt) - 2, 3):
        codon = nt[i:i + 3]
        if codon == "...":
            out.append(GAP)
        elif set(codon) <= {"A", "C", "G", "T"}:
            out.append(CODON_TABLE.get(codon, UNKNOWN))
        else:
            out.append(UNKNOWN)
    return "".join(out)


# N, then anything that is a real residue and not proline, then S or T.
# '.' (gap), 'X' (ambiguous) and '*' (stop) must not satisfy the middle or third
# position, otherwise a gap in one sequence invents a sequon difference.
_REAL = "ACDEFGHIKLMNQRSTVWY"      # 20 aa minus P, used for the X position
_SEQUON = re.compile(f"(?=(N[{_REAL}P][ST]))")

# Any translated residue at all (the 20 aa, P included this time) -- used to
# tell "translated to an evaluable sequence" from "translated to nothing but
# gap/ambiguous codons" (e.g. an all-'.' placeholder alignment).
_REAL_AA = re.compile(f"[{_REAL}P]")

# Case-insensitive literal placeholders that mean "no value", seen in the
# wild in alignment columns instead of a real NaN (e.g. written out by a
# spreadsheet export). isinstance(x, str) and non-empty both pass for these,
# so without this check they translate to codons and read as "0 sequons"
# rather than "could not be evaluated".
_MISSING_SENTINELS = frozenset({"nan", "na", "n/a", "none", "null", "."})


def _looks_missing(s: str) -> bool:
    return s.strip().strip(".").lower() in _MISSING_SENTINELS or not s.strip().strip(".")


def find_sequons(aa: str, include_nxc: bool = False) -> list[tuple[int, str]]:
    """N-X-S/T sequons in an IMGT-numbered amino-acid string.

    Returns ``[(imgt_position_of_N, motif), ...]``, 1-based.

    ``X`` may not be proline (the classic rule), nor a gap/ambiguous/stop
    character. ``include_nxc`` additionally reports the rare, much weaker
    ``N-X-C`` sequon; off by default because it is not reliably glycosylated.
    """
    aa = str(aa)
    hits = []
    third = "STC" if include_nxc else "ST"
    for i in range(len(aa) - 2):
        n, x, s = aa[i], aa[i + 1], aa[i + 2]
        if n != "N" or s not in third:
            continue
        if x == "P" or x not in _REAL:
            continue
        hits.append((i + 1, f"{n}{x}{s}"))
    return hits


def compare_sequons(germline_aa: str, observed_aa: str,
                    include_nxc: bool = False) -> dict:
    """Sequons gained, lost, and retained between germline and observed.

    Compared by IMGT position, so a sequon counts as retained even if the motif
    itself changed (e.g. ``NLT`` -> ``NLS``).
    """
    g = dict(find_sequons(germline_aa, include_nxc))
    o = dict(find_sequons(observed_aa, include_nxc))
    gained, lost, retained = [], [], []
    for p in sorted(set(g) | set(o)):
        if p in o and p not in g:
            gained.append({"position": p, "region": imgt_region(p), "motif": o[p],
                           "germline_motif": germline_aa[p - 1:p + 2]})
        elif p in g and p not in o:
            lost.append({"position": p, "region": imgt_region(p), "motif": g[p],
                         "observed_motif": observed_aa[p - 1:p + 2]})
        else:
            retained.append({"position": p, "region": imgt_region(p), "motif": o[p]})
    return {"gained": gained, "lost": lost, "retained": retained}


def _fmt(items: Sequence[dict]) -> str:
    """'NLT@58(cdr2)' style summary, empty string when there are none."""
    return ";".join(f"{d['motif']}@{d['position']}({d['region']})" for d in items)


def annotate_sequons(
    db: pd.DataFrame,
    col_germ: str = "germline_alignment",
    col_seq: str = "sequence_alignment",
    include_nxc: bool = False,
    prefix: str = "nglyc",
) -> pd.DataFrame:
    """Add per-row acquired/lost/retained sequon columns to an AIRR table.

    Adds ``{prefix}_n_gained``, ``_n_lost``, ``_n_retained``, ``_gained``,
    ``_lost``, ``_gained_cdr`` (gained sequons that fall in a CDR, where they
    are most likely to move antigen binding), and ``_gained_regions``.

    Rows with a missing or unusable alignment get NaN counts rather than 0, so
    "no sequon" and "could not be evaluated" stay distinguishable.
    """
    for c in (col_germ, col_seq):
        if c not in db.columns:
            raise ValueError(f"annotate_sequons: missing column {c!r}")

    out = db.copy()
    n_gained, n_lost, n_ret = [], [], []
    s_gained, s_lost, s_cdr, s_reg = [], [], [], []
    n_skipped = 0

    for g_nt, o_nt in zip(out[col_germ].astype(object), out[col_seq].astype(object)):
        if (not isinstance(g_nt, str) or not isinstance(o_nt, str) or not g_nt or not o_nt
                or _looks_missing(g_nt) or _looks_missing(o_nt)):
            n_skipped += 1
            n_gained.append(np.nan); n_lost.append(np.nan); n_ret.append(np.nan)
            s_gained.append(None); s_lost.append(None); s_cdr.append(None); s_reg.append(None)
            continue
        if len(g_nt) != len(o_nt):
            # Unequal lengths mean the two are not on a common IMGT frame, so
            # position-wise comparison would be meaningless rather than merely
            # imprecise.
            n_skipped += 1
            n_gained.append(np.nan); n_lost.append(np.nan); n_ret.append(np.nan)
            s_gained.append(None); s_lost.append(None); s_cdr.append(None); s_reg.append(None)
            continue

        germ_aa, obs_aa = translate_imgt(g_nt), translate_imgt(o_nt)
        if not _REAL_AA.search(germ_aa) or not _REAL_AA.search(obs_aa):
            # No real residue survived translation (e.g. an all-gap "..."
            # placeholder) -- there is nothing to evaluate, not "no sequon".
            n_skipped += 1
            n_gained.append(np.nan); n_lost.append(np.nan); n_ret.append(np.nan)
            s_gained.append(None); s_lost.append(None); s_cdr.append(None); s_reg.append(None)
            continue

        cmp = compare_sequons(germ_aa, obs_aa, include_nxc)
        gained = cmp["gained"]
        n_gained.append(len(gained))
        n_lost.append(len(cmp["lost"]))
        n_ret.append(len(cmp["retained"]))
        s_gained.append(_fmt(gained))
        s_lost.append(_fmt(cmp["lost"]))
        cdr = [d for d in gained if d["region"].startswith("cdr")]
        s_cdr.append(_fmt(cdr))
        s_reg.append(";".join(sorted({d["region"] for d in gained})))

    if n_skipped:
        log.warning("annotate_sequons: %d/%d row(s) had a missing or "
                    "length-mismatched alignment and were left as NaN",
                    n_skipped, len(out))

    out[f"{prefix}_n_gained"] = pd.array(n_gained, dtype="Int64")
    out[f"{prefix}_n_lost"] = pd.array(n_lost, dtype="Int64")
    out[f"{prefix}_n_retained"] = pd.array(n_ret, dtype="Int64")
    out[f"{prefix}_gained"] = s_gained
    out[f"{prefix}_lost"] = s_lost
    out[f"{prefix}_gained_cdr"] = s_cdr
    out[f"{prefix}_gained_regions"] = s_reg
    return out


def summarize_sequons(
    db: pd.DataFrame,
    groupby: Optional[str] = None,
    col_clone: Optional[str] = "clone_id",
    prefix: str = "nglyc",
    col_count: Optional[str] = None,
    col_variant: Optional[str] = "sequence_alignment",
) -> pd.DataFrame:
    """Summarise predicted acquired N-glycosylation sequons.

    A sequon (N-X-S/T) is a *predicted attachment site*, not evidence that a
    glycan is actually present.  Somatic hypermutation can also create or remove
    the motif in only one branch of a clone, so collapsing a clone to one
    arbitrary representative loses real intraclonal heterogeneity.

    When ``col_clone`` is present, the primary result is therefore
    ``mean_clone_sequon_positive_fraction``: for each clone, calculate the
    fraction of its observed sequences/cells with >=1 acquired sequon, then
    average those fractions with one vote per clone.  Two complementary binary
    summaries are returned alongside it:

    * ``pct_clones_any_sequon_positive`` -- at least one observed member is
      positive (sensitive to sampling depth);
    * ``pct_clones_dominant_sequon_positive`` -- the most abundant variant is
      positive.  This is ``NaN`` when no usable abundance column exists, or
      when equally abundant top variants disagree, rather than being decided by
      a sequence identifier.

    ``col_count`` explicitly selects the abundance column used for dominant and
    abundance-weighted summaries.  With ``None``, the standard UMI/count columns
    are auto-detected by :func:`repseq.utils.resolve_umi_counts`.

    ``col_variant`` identifies a distinct sequence within a clone (default
    ``sequence_alignment``).  "Dominant" is by construction a property of a
    *variant*, not a row: three rows of the same variant at abundance 1 each
    outweigh one row of a different variant at abundance 2, so abundance is
    summed per ``col_variant`` before picking the top one. Pass ``None`` (or
    an absent column) to fall back to per-row abundance, which is only
    correct when each row already is a distinct variant.

    Historical columns (``n``, ``n_with_gained``, ``pct_with_gained``, etc.)
    remain as compatibility aliases; ``pct_with_gained`` means the percentage
    of clones with *any* positive member.
    """
    col = f"{prefix}_n_gained"
    if col not in db.columns:
        raise ValueError(f"summarize_sequons: run annotate_sequons first ({col} missing)")
    if groupby and groupby not in db.columns:
        raise ValueError(f"summarize_sequons: missing groupby column {groupby!r}")
    if col_clone and col_clone not in db.columns:
        raise ValueError(f"summarize_sequons: missing clone column {col_clone!r}")
    if col_count and col_count not in db.columns:
        raise ValueError(f"summarize_sequons: missing abundance column {col_count!r}")

    work = db[db[col].notna()].copy()
    if col_clone and col_clone in work.columns:
        keys = [col_clone] + ([groupby] if groupby else [])
        counts, count_source = resolve_umi_counts(work, col_count)
        if count_source is not None and (
            (~np.isfinite(counts)).any() or (counts < 0).any()
        ):
            raise ValueError(
                f"summarize_sequons: abundance column {count_source!r} contains "
                "negative or non-finite values"
            )
        work["__abundance"] = counts
        work["__sequon_positive"] = work[col] > 0

        clone_rows = []
        for key, clone in work.groupby(keys, sort=False, dropna=True):
            if not isinstance(key, tuple):
                key = (key,)
            rec = dict(zip(keys, key))
            positive = clone["__sequon_positive"].astype(bool)
            abundance = clone["__abundance"].astype(float)
            total_abundance = float(abundance.sum())

            dominant_positive = pd.NA
            if count_source is not None and len(clone):
                if col_variant and col_variant in clone.columns:
                    # Sum abundance per distinct variant first -- several rows
                    # of the same (negative) variant must outweigh one row of
                    # a rarer (positive) variant with a higher single-row
                    # abundance, not lose to it.
                    variant_key = clone[col_variant]
                    variant_abundance = abundance.groupby(variant_key).sum()
                    variant_positive = positive.groupby(variant_key).first()
                    top_variants = variant_abundance.index[
                        variant_abundance == variant_abundance.max()]
                    top = variant_positive.loc[top_variants]
                else:
                    top = positive[abundance == abundance.max()]
                # A tie whose variants disagree has no defensible dominant
                # status.  Never break it with sequence_id or input row order.
                if top.nunique() == 1:
                    dominant_positive = bool(top.iloc[0])

            rec.update({
                "n_sequences": int(len(clone)),
                "sequon_positive_fraction": float(positive.mean()),
                "abundance_weighted_sequon_positive_fraction": (
                    float(np.average(positive.astype(float), weights=abundance))
                    if count_source is not None and total_abundance > 0 else np.nan
                ),
                "any_sequon_positive": bool(positive.any()),
                "dominant_sequon_positive": dominant_positive,
                "mean_acquired_sequons": float(clone[col].mean()),
                "any_cdr_sequon_positive": bool(
                    clone[f"{prefix}_gained_cdr"].fillna("").ne("").any()
                ),
                "any_sequon_lost": bool((clone[f"{prefix}_n_lost"] > 0).any()),
            })
            clone_rows.append(rec)
        clone_columns = [
            *keys, "n_sequences", "sequon_positive_fraction",
            "abundance_weighted_sequon_positive_fraction",
            "any_sequon_positive", "dominant_sequon_positive",
            "mean_acquired_sequons", "any_cdr_sequon_positive",
            "any_sequon_lost",
        ]
        # Explicit columns preserve the empty-input contract: an input with no
        # evaluable alignments should yield a zero/NaN summary, not a KeyError
        # from trying to aggregate a column-less DataFrame.
        work = pd.DataFrame.from_records(clone_rows, columns=clone_columns)
        unit = "clones"
    else:
        count_source = None
        work["__sequon_positive"] = work[col] > 0
        unit = "sequences"

    def _agg(g):
        if unit == "clones":
            dominant = g["dominant_sequon_positive"].dropna().astype(bool)
            any_positive = g["any_sequon_positive"].astype(bool)
            result = {
                "n_clones": int(len(g)),
                "n_sequences": int(g["n_sequences"].sum()),
                "mean_clone_sequon_positive_fraction": round(
                    float(g["sequon_positive_fraction"].mean()), 4),
                "mean_clone_abundance_weighted_sequon_positive_fraction": round(
                    float(g["abundance_weighted_sequon_positive_fraction"].mean()), 4),
                "n_clones_any_sequon_positive": int(any_positive.sum()),
                "pct_clones_any_sequon_positive": round(100 * float(any_positive.mean()), 2),
                "n_clones_dominant_status_available": int(len(dominant)),
                "pct_clones_dominant_sequon_positive": (
                    round(100 * float(dominant.mean()), 2) if len(dominant) else np.nan
                ),
                # Backward-compatible names.  These deliberately use `any`,
                # while the explicitly named fraction above is the primary
                # heterogeneity-preserving result.
                "n": int(len(g)),
                "n_with_gained": int(any_positive.sum()),
                "pct_with_gained": round(100 * float(any_positive.mean()), 2),
                "mean_gained": round(float(g["mean_acquired_sequons"].mean()), 3),
                "n_with_cdr_gained": int(g["any_cdr_sequon_positive"].sum()),
                "n_with_lost": int(g["any_sequon_lost"].sum()),
            }
            return pd.Series(result)

        positive = g["__sequon_positive"].astype(bool)
        return pd.Series({
            "n_sequences": int(len(g)),
            "sequence_sequon_positive_fraction": round(float(positive.mean()), 4),
            "n": int(len(g)),
            "n_with_gained": int(positive.sum()),
            "pct_with_gained": round(100 * float(positive.mean()), 2),
            "mean_gained": round(float(g[col].mean()), 3),
            "n_with_cdr_gained": int(g[f"{prefix}_gained_cdr"].fillna("").ne("").sum()),
            "n_with_lost": int((g[f"{prefix}_n_lost"] > 0).sum()),
        })

    if groupby:
        res = work.groupby(groupby).apply(_agg).reset_index()
    else:
        res = _agg(work).to_frame().T
    res.attrs["unit"] = unit
    res.attrs["primary_metric"] = (
        "mean_clone_sequon_positive_fraction"
        if unit == "clones" else "sequence_sequon_positive_fraction"
    )
    res.attrs["dominant_abundance_column"] = count_source
    return res
