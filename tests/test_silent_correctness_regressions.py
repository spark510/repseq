"""Regressions for defects that silently produced a wrong number instead of
an error -- found by review, reproduced here before the fix.
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest


# --- 1. overlap.py: composite group keys must not collide -------------------

def test_composite_group_keys_do_not_collide():
    """Regression: joining group columns with "_" let two different
    combinations collapse onto the same group, e.g. ("a_b", "c") and
    ("a", "b_c") both became "a_b_c" -- merging two distinct repertoires.
    """
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({
        "g1": ["a_b", "a"],
        "g2": ["c", "b_c"],
        "clone_id": ["clone1", "clone2"],
    })
    res = compute_overlap(db, group=["g1", "g2"], features="clone_id")
    assert len(res["group_names"]) == 2
    assert set(res["total_per_group"].values()) == {1, 1}


def test_composite_group_keys_survive_the_heatmap(tmp_path):
    """The tuple group identity must still render (display collisions are a
    cosmetic tradeoff, not a crash)."""
    from repseq.overlap import compute_overlap, plot_overlap_heatmap
    import matplotlib.pyplot as plt

    db = pd.DataFrame({
        "g1": ["a_b", "a", "a_b", "a"],
        "g2": ["c", "b_c", "c", "b_c"],
        "clone_id": ["c1", "c2", "c1b", "c2b"],
    })
    res = compute_overlap(db, group=["g1", "g2"], features="clone_id")
    fig, ax = plt.subplots()
    plot_overlap_heatmap(res["perc_matrix"], res["count_matrix"],
                         res["total_per_group"], group_names=res["group_names"], ax=ax)
    plt.close(fig)


# --- 2. overlap.py: fuzzy Jaccard denominator must use matching, not the ---
#        raw exact-string union

def test_fuzzy_jaccard_uses_matching_not_exact_union():
    """Regression: two fully IUPAC-compatible singletons (N vs A) reported
    50% overlap because the Jaccard denominator was len({N, A}) == 2 -- a
    plain string-set union that does not know N and A are compatible.
    """
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({"sample": ["s1", "s2"], "seq": ["N", "A"]})
    res = compute_overlap(db, group="sample", features="seq",
                          similarity="jaccard", exact=False)
    assert res["perc_matrix"].loc["s1", "s2"] == 100.0


def test_exact_jaccard_is_unaffected_by_the_fuzzy_fix():
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({"sample": ["s1", "s2"], "seq": ["N", "A"]})
    res = compute_overlap(db, group="sample", features="seq",
                          similarity="jaccard", exact=True)
    assert res["perc_matrix"].loc["s1", "s2"] == 0.0


def test_fuzzy_shared_count_is_direction_independent():
    """Regression: _shared_count greedily scanned whichever set was passed
    first on a size tie, so two elements of that set could both claim credit
    for matching the SAME single element on the other side.

    A={R, W} (both IUPAC-compatible with A, not C), B={A, C}: scanning from
    A counted 2 "matches" (R->A, W->A, double-counting the single 'A'), while
    scanning from B counted 1 (only 'A' matches; 'C' matches nothing) -- the
    same pair of groups reporting a different overlap in each direction, for
    every similarity metric, not just jaccard.
    """
    from repseq.overlap import _shared_count

    a_to_b = _shared_count({"R", "W"}, {"A", "C"}, exact=False, similarity="min")
    b_to_a = _shared_count({"A", "C"}, {"R", "W"}, exact=False, similarity="min")
    assert a_to_b == b_to_a == 1


def test_compute_overlap_min_similarity_is_symmetric_for_equal_size_sets():
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({"sample": ["A", "A", "B", "B"], "seq": ["R", "W", "A", "C"]})
    res = compute_overlap(db, group="sample", features="seq",
                          similarity="min", exact=False)
    assert res["perc_matrix"].loc["A", "B"] == res["perc_matrix"].loc["B", "A"]
    assert res["count_matrix"].loc["A", "B"] == res["count_matrix"].loc["B", "A"]


# --- overlap.py: input validation -------------------------------------------

def test_unknown_similarity_is_rejected():
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({"g": ["x", "y"], "clone_id": ["c1", "c2"]})
    with pytest.raises(ValueError, match="similarity"):
        compute_overlap(db, group="g", features="clone_id", similarity="dice")


def test_empty_features_is_rejected():
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({"g": ["x", "y"], "clone_id": ["c1", "c2"]})
    with pytest.raises(ValueError, match="features"):
        compute_overlap(db, group="g", features=[])


def test_empty_group_is_rejected():
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({"g": ["x", "y"], "clone_id": ["c1", "c2"]})
    with pytest.raises(ValueError, match="group"):
        compute_overlap(db, group=[], features="clone_id")


def test_group_values_of_different_types_do_not_collide():
    """Regression: db[group].astype(str) merged the int 1 and the string "1"
    into one group.
    """
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({"g": [1, "1"], "clone_id": ["c1", "c2"]})
    res = compute_overlap(db, group="g", features="clone_id")
    assert len(res["group_names"]) == 2


def test_more_than_two_features_is_rejected():
    """Regression: compute_overlap only ever reads features[0]/features[1]
    (upper/lower triangle), so a third+ entry was silently ignored instead
    of raising.
    """
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({"g": ["x", "y"], "a": ["c1", "c2"],
                       "b": ["c1", "c2"], "c": ["c1", "c2"]})
    with pytest.raises(ValueError, match="features"):
        compute_overlap(db, group="g", features=["a", "b", "c"])


def test_more_than_two_similarity_values_is_rejected():
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({"g": ["x", "y"], "a": ["c1", "c2"]})
    with pytest.raises(ValueError, match="similarity"):
        compute_overlap(db, group="g", features="a",
                        similarity=["min", "jaccard", "min"])


def test_empty_similarity_is_rejected():
    """Regression: similarity=[] reached similarity[-1] while padding,
    raising a bare unexplained IndexError.
    """
    from repseq.overlap import compute_overlap

    db = pd.DataFrame({"g": ["x", "y"], "a": ["c1", "c2"]})
    with pytest.raises(ValueError, match="similarity"):
        compute_overlap(db, group="g", features="a", similarity=[])


# --- 3. glycosylation.py: dominant variant by summed abundance, not one row -

def test_dominant_variant_uses_summed_abundance_per_sequence():
    """Regression: the dominant-variant call compared single-row abundance
    values, so 3 rows of a negative variant (abundance 1 each, total 3) lost
    to 1 row of a positive variant (abundance 2), calling the clone 100%
    dominant-positive when the truly dominant variant is negative.
    """
    from repseq.glycosylation import summarize_sequons

    db = pd.DataFrame({
        "sequence_id": ["s1", "s2", "s3", "s4"],
        "clone_id": ["c1"] * 4,
        "sequence_alignment": ["AAA", "AAA", "AAA", "CCC"],
        "nglyc_n_gained": [0, 0, 0, 1],
        "nglyc_n_lost": [0, 0, 0, 0],
        "nglyc_gained_cdr": ["", "", "", "CDR3"],
        "duplicate_count": [1, 1, 1, 2],
    })
    r = summarize_sequons(db, col_count="duplicate_count")
    assert r.loc[0, "pct_clones_dominant_sequon_positive"] == 0.0


# --- 4. glycosylation.py: literal missing sentinels are not "0 sequons" ----

@pytest.mark.parametrize("sentinel", ["nan", "NA", "...", "None", "null", "N/A"])
def test_literal_missing_sentinels_are_not_evaluated_as_zero(sentinel):
    """Regression: "nan"/"NA"/"..." are real (non-empty) strings, so they
    skipped the missing-value check, translated to gap/unknown codons, and
    reported n_gained=0 -- indistinguishable from a real negative result.
    """
    from repseq.glycosylation import annotate_sequons

    db = pd.DataFrame({"germline_alignment": [sentinel], "sequence_alignment": [sentinel]})
    out = annotate_sequons(db)
    assert pd.isna(out["nglyc_n_gained"].iloc[0])


def test_real_alignment_is_still_evaluated():
    from repseq.glycosylation import annotate_sequons

    db = pd.DataFrame({"germline_alignment": ["ACGACGACG"],
                       "sequence_alignment": ["AATACGACG"]})
    out = annotate_sequons(db)
    assert out["nglyc_n_gained"].iloc[0] == 1


# --- 5. diversity.py: dropna must actually reach value_counts ---------------

def test_diversity_dropna_false_actually_keeps_missing_clones():
    """Regression: value_counts() defaults to dropna=True internally, so
    passing dropna=False to clone_diversity/clone_rarefaction had no effect
    at all -- the option was silently a no-op.
    """
    from repseq.diversity import clone_diversity

    db = pd.DataFrame({"clone_id": ["c1", np.nan]})
    r_true = clone_diversity(db, dropna=True, metrics=["richness"])
    r_false = clone_diversity(db, dropna=False, metrics=["richness"])
    assert r_true.loc[0, "richness"] == 1
    assert r_false.loc[0, "richness"] == 2


def test_rarefaction_dropna_false_actually_keeps_missing_clones():
    from repseq.diversity import clone_rarefaction

    db = pd.DataFrame({"clone_id": ["c1"] * 3 + [np.nan] * 3})
    # Richness at full depth (N) is the true category count.
    r_true = clone_rarefaction(db, dropna=True, n_points=6)
    r_false = clone_rarefaction(db, dropna=False, n_points=6)
    assert r_true["richness"].iloc[-1] == pytest.approx(1.0)
    assert r_false["richness"].iloc[-1] == pytest.approx(2.0)


# --- 6. stats_testing.py: zero valid permutations is untestable, not p=1.0 -

def test_zero_valid_permutations_gives_nan_not_p_equals_one():
    """Regression: (1 + 0) / (0 + 1) == 1.0 reported "definitely not
    significant" when actually zero permutations of the null distribution
    could be computed at all -- no evidence either way.
    """
    from repseq.stats_testing import _run_permutation_test

    mask = np.array([True] * 5 + [False] * 5)
    calls = {"n": 0}

    def stat_fn(m):
        calls["n"] += 1
        return 0.5 if calls["n"] == 1 else float("nan")

    r = _run_permutation_test(10, 5, mask, stat_fn, 50, 0)
    assert np.isnan(r["p_value"])
    assert r["n_valid_perm"] == 0


def test_n_valid_perm_is_reported_when_permutations_are_usable():
    from repseq.stats_testing import _run_permutation_test

    mask = np.array([True] * 5 + [False] * 5)
    r = _run_permutation_test(10, 5, mask, lambda m: 0.0, 20, 0)
    assert r["n_valid_perm"] == 20


def test_negative_n_perm_is_rejected_instead_of_returning_nan():
    """Regression: n_perm=-2 made range(-2) empty, silently returning
    p_value=NaN as if the null distribution were merely degenerate, instead
    of rejecting the nonsensical input.
    """
    from repseq.stats_testing import permutation_test_clone_size

    db = pd.DataFrame({"clone_id": ["c1", "c1", "c2"], "sample": ["A", "A", "B"]})
    with pytest.raises(ValueError, match="n_perm"):
        permutation_test_clone_size(db, "clone_id", "sample", "A", "B", n_perm=-2)


# --- diversity.py: input validation -----------------------------------------

def test_unknown_metric_name_is_rejected():
    """Regression: metrics=["shanonn"] (typo) silently produced an output
    with no metric columns at all instead of raising.
    """
    from repseq.diversity import clone_diversity

    db = pd.DataFrame({"clone_id": ["c1", "c1", "c2", "c3"]})
    with pytest.raises(ValueError, match="shanonn"):
        clone_diversity(db, metrics=["shanonn"])


def test_n_boot_zero_with_min_size_is_rejected():
    from repseq.diversity import clone_diversity

    db = pd.DataFrame({"clone_id": ["c1", "c1", "c2", "c3"]})
    with pytest.raises(ValueError, match="n_boot"):
        clone_diversity(db, min_size=2, n_boot=0, metrics=["richness"])


def test_rarefaction_n_points_zero_is_rejected():
    from repseq.diversity import clone_rarefaction

    db = pd.DataFrame({"clone_id": ["c1", "c1", "c2", "c3"]})
    with pytest.raises(ValueError, match="n_points"):
        clone_rarefaction(db, n_points=0)


def test_rarefaction_missing_groupby_column_raises_clearly():
    """Regression: an absent groupby column reached work.groupby(groupby)
    directly, raising a bare unexplained KeyError.
    """
    from repseq.diversity import clone_rarefaction

    db = pd.DataFrame({"clone_id": ["c1", "c1", "c2", "c3"]})
    with pytest.raises(ValueError, match="nonexistent"):
        clone_rarefaction(db, groupby="nonexistent")
