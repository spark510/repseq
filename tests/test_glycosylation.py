"""Tests for repseq.glycosylation: N-linked sequons and the ones SHM created.

Run with: python -m pytest tests/test_glycosylation.py -v
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from repseq.glycosylation import (
    IMGT_REGIONS,
    annotate_sequons,
    compare_sequons,
    find_sequons,
    imgt_region,
    summarize_sequons,
    translate_imgt,
)


# --------------------------------------------------------------------------
# find_sequons
# --------------------------------------------------------------------------

def test_basic_sequon():
    assert find_sequons("AAANLTAAA") == [(4, "NLT")]
    assert find_sequons("AAANLSAAA") == [(4, "NLS")]


def test_proline_blocks_the_sequon():
    """N-P-S/T is not glycosylated -- the classic exception."""
    assert find_sequons("AAANPTAAA") == []
    assert find_sequons("AAANPSAAA") == []


def test_nxc_is_opt_in():
    """N-X-C is real but weak, so it must not be counted by default."""
    assert find_sequons("AAANLCAAA") == []
    assert find_sequons("AAANLCAAA", include_nxc=True) == [(4, "NLC")]


@pytest.mark.parametrize("seq", ["AAAN.TAAA", "AAANXTAAA", "AAAN*TAAA"])
def test_gap_ambiguous_and_stop_never_fill_the_X_position(seq):
    """Otherwise a gap in one sequence invents a germline/observed difference."""
    assert find_sequons(seq) == []


def test_third_position_must_be_a_real_ST():
    assert find_sequons("AAANL.AAA") == []
    assert find_sequons("AAANLXAAA") == []


def test_overlapping_sequons_are_both_reported():
    assert find_sequons("AANNTTAA") == [(3, "NNT"), (4, "NTT")]


def test_sequon_cannot_run_off_the_end():
    assert find_sequons("AAAN") == []
    assert find_sequons("AAANL") == []


# --------------------------------------------------------------------------
# translate_imgt
# --------------------------------------------------------------------------

def test_gap_codon_keeps_the_position_mapping():
    """IMGT gaps are whole codons, so residue i must stay at IMGT position i."""
    aa = translate_imgt("CAGGTGCAG" + "..." + "CTACAA")
    assert aa == "QVQ.LQ"
    assert aa[3] == "."


def test_trailing_partial_codon_is_dropped():
    """These alignments routinely end mid-codon at the 3' end."""
    assert translate_imgt("CAGGTGCAGCT") == "QVQ"


def test_ambiguous_codon_becomes_X_not_a_residue():
    assert translate_imgt("CAGNTGCAG") == "QXQ"


def test_partially_gapped_codon_is_not_a_gap():
    """'C..' is neither a clean gap nor a translatable codon."""
    assert translate_imgt("CAGC..CAG") == "QXQ"


# --------------------------------------------------------------------------
# compare_sequons
# --------------------------------------------------------------------------

def test_gained_records_the_germline_motif_it_replaced():
    out = compare_sequons("AAAAAAKLTAAA", "AAAAAANLTAAA")
    assert [d["position"] for d in out["gained"]] == [7]
    assert out["gained"][0]["motif"] == "NLT"
    assert out["gained"][0]["germline_motif"] == "KLT"
    assert out["lost"] == [] and out["retained"] == []


def test_lost_sequon():
    out = compare_sequons("AAANLTAAA", "AAAKLTAAA")
    assert [d["position"] for d in out["lost"]] == [4]
    assert out["gained"] == []


@pytest.mark.parametrize("germ,obs", [
    ("AAAKLTAAA", "AAANLTAAA"),   # mutation at the N
    ("AAANPTAAA", "AAANLTAAA"),   # mutation removing the blocking proline
    ("AAANLAAAA", "AAANLTAAA"),   # mutation at the S/T
])
def test_any_of_the_three_positions_can_create_a_sequon(germ, obs):
    assert len(compare_sequons(germ, obs)["gained"]) == 1


def test_motif_change_at_the_same_position_is_retained_not_gained():
    """NLT -> NLS is still a sequon, so nothing was acquired."""
    out = compare_sequons("AAANLTAAA", "AAANLSAAA")
    assert out["gained"] == [] and out["lost"] == []
    assert [d["position"] for d in out["retained"]] == [4]


def test_region_is_reported_for_gained():
    # position 58 falls in CDR2 (56-65)
    germ = "A" * 57 + "KLT" + "A" * 10
    obs = "A" * 57 + "NLT" + "A" * 10
    g = compare_sequons(germ, obs)["gained"][0]
    assert g["position"] == 58 and g["region"] == "cdr2"


# --------------------------------------------------------------------------
# imgt_region
# --------------------------------------------------------------------------

def test_region_boundaries_are_inclusive_and_contiguous():
    for name, lo, hi in IMGT_REGIONS:
        assert imgt_region(lo) == name and imgt_region(hi) == name
    assert imgt_region(129) == "beyond"


# --------------------------------------------------------------------------
# annotate_sequons
# --------------------------------------------------------------------------

def _codons(aa_like: str) -> str:
    """Cheap reverse translation for fixtures (one unambiguous codon per aa)."""
    back = {"A": "GCT", "N": "AAT", "L": "CTT", "T": "ACT", "K": "AAA",
            "S": "TCT", "P": "CCT", "Q": "CAA"}
    return "".join(back[c] for c in aa_like)


def test_annotate_adds_counts_and_strings():
    germ = _codons("AAAAAAKLTAAA")
    obs = _codons("AAAAAANLTAAA")
    df = pd.DataFrame({"germline_alignment": [germ], "sequence_alignment": [obs]})
    out = annotate_sequons(df)
    assert out.loc[0, "nglyc_n_gained"] == 1
    assert out.loc[0, "nglyc_n_lost"] == 0
    assert "NLT@7(fwr1)" == out.loc[0, "nglyc_gained"]
    assert out.loc[0, "nglyc_gained_cdr"] == ""          # fwr1, not a CDR
    assert out.loc[0, "nglyc_gained_regions"] == "fwr1"


def test_annotate_marks_unusable_rows_nan_not_zero():
    """'no sequon' and 'could not be evaluated' must stay distinguishable."""
    ok = _codons("AAAAAANLTAAA")
    df = pd.DataFrame({
        "germline_alignment": [_codons("AAAAAAKLTAAA"), None, "GCTGCT"],
        "sequence_alignment": [ok, ok, ok],          # row 2 length-mismatched
    })
    out = annotate_sequons(df)
    assert out.loc[0, "nglyc_n_gained"] == 1
    assert pd.isna(out.loc[1, "nglyc_n_gained"])
    assert pd.isna(out.loc[2, "nglyc_n_gained"])


def test_annotate_requires_the_columns():
    with pytest.raises(ValueError, match="missing column"):
        annotate_sequons(pd.DataFrame({"a": [1]}))


def test_annotate_does_not_mutate_the_input():
    df = pd.DataFrame({"germline_alignment": [_codons("AAANLTAAA")],
                       "sequence_alignment": [_codons("AAANLTAAA")]})
    before = list(df.columns)
    annotate_sequons(df)
    assert list(df.columns) == before


# --------------------------------------------------------------------------
# summarize_sequons
# --------------------------------------------------------------------------

def test_summary_counts_clones_not_sequences():
    """The primary metric gives each clone one vote without losing heterogeneity."""
    germ, obs = _codons("AAAAAAKLTAAA"), _codons("AAAAAANLTAAA")
    plain = _codons("AAAAAAKLTAAA")
    df = pd.DataFrame({
        "sequence_id": [f"s{i}" for i in range(11)],
        "clone_id": ["big"] * 10 + ["small"],
        "germline_alignment": [germ] * 11,
        "sequence_alignment": [obs] * 10 + [plain],
    })
    s = summarize_sequons(annotate_sequons(df))
    assert int(s.iloc[0]["n"]) == 2                      # 2 clones, not 11 rows
    assert int(s.iloc[0]["n_with_gained"]) == 1
    assert s.iloc[0]["pct_with_gained"] == 50.0
    assert s.iloc[0]["mean_clone_sequon_positive_fraction"] == 0.5
    assert s.iloc[0]["pct_clones_any_sequon_positive"] == 50.0


def test_summary_retains_intraclonal_fraction_and_has_no_arbitrary_dominant():
    """Without abundance, IDs must not decide a clone's dominant status."""
    db = pd.DataFrame({
        "sequence_id": ["z", "a"],
        "clone_id": ["c1", "c1"],
        "nglyc_n_gained": [0, 1],
        "nglyc_n_lost": [0, 0],
        "nglyc_gained_cdr": ["", "CDR3"],
    })
    out = summarize_sequons(db)
    assert out.loc[0, "mean_clone_sequon_positive_fraction"] == 0.5
    assert out.loc[0, "pct_clones_any_sequon_positive"] == 100.0
    assert out.loc[0, "n_clones_dominant_status_available"] == 0
    assert pd.isna(out.loc[0, "pct_clones_dominant_sequon_positive"])

    renamed = db.assign(sequence_id=["a", "z"])
    pd.testing.assert_frame_equal(out, summarize_sequons(renamed))


def test_summary_reports_dominant_and_weighted_fraction_from_abundance():
    db = pd.DataFrame({
        "clone_id": ["c1", "c1"],
        "nglyc_n_gained": [0, 1],
        "nglyc_n_lost": [0, 0],
        "nglyc_gained_cdr": ["", "CDR3"],
        "duplicate_count": [3, 1],
    })
    out = summarize_sequons(db)
    assert out.loc[0, "mean_clone_sequon_positive_fraction"] == 0.5
    assert out.loc[0, "mean_clone_abundance_weighted_sequon_positive_fraction"] == 0.25
    assert out.loc[0, "n_clones_dominant_status_available"] == 1
    assert out.loc[0, "pct_clones_dominant_sequon_positive"] == 0.0


def test_summary_marks_conflicting_dominant_tie_unavailable():
    db = pd.DataFrame({
        "clone_id": ["c1", "c1"],
        "nglyc_n_gained": [0, 1],
        "nglyc_n_lost": [0, 0],
        "nglyc_gained_cdr": ["", "CDR3"],
        "duplicate_count": [2, 2],
    })
    out = summarize_sequons(db)
    assert out.loc[0, "n_clones_dominant_status_available"] == 0
    assert pd.isna(out.loc[0, "pct_clones_dominant_sequon_positive"])


def test_empty_evaluable_input_returns_zero_nan_summary():
    db = pd.DataFrame({
        "clone_id": ["c1"],
        "nglyc_n_gained": [pd.NA],
        "nglyc_n_lost": [pd.NA],
        "nglyc_gained_cdr": [None],
    })
    out = summarize_sequons(db)
    assert out.loc[0, "n_clones"] == 0
    assert out.loc[0, "n_sequences"] == 0
    assert pd.isna(out.loc[0, "mean_clone_sequon_positive_fraction"])


def test_negative_abundance_is_rejected():
    db = pd.DataFrame({
        "clone_id": ["c1"],
        "nglyc_n_gained": [1],
        "nglyc_n_lost": [0],
        "nglyc_gained_cdr": ["CDR3"],
        "duplicate_count": [-1],
    })
    with pytest.raises(ValueError, match="negative or non-finite"):
        summarize_sequons(db)


def test_summary_needs_annotate_first():
    with pytest.raises(ValueError, match="annotate_sequons first"):
        summarize_sequons(pd.DataFrame({"clone_id": ["a"]}))
