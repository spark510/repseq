"""Regressions for defects found by review, outside the contamination path."""

import numpy as np
import pandas as pd
import pytest


def test_collapse_keeps_rows_when_the_index_repeats():
    """Regression: rows were addressed by index label, not position.

    A duplicated index -- which any concat with ignore_index=False produces --
    collapsed to one position, so distinct sequences merged into a single row
    and the rest vanished.
    """
    from repseq.collapse import collapse_duplicates

    df = pd.DataFrame(
        {"sequence_alignment": ["AAAA", "AAAT"], "clone_id": [1, 1],
         "sequence_id": ["a", "b"], "duplicate_count": [1, 1]},
        index=[0, 0],
    )
    out = collapse_duplicates(df, col_id="sequence_id",
                              col_seq="sequence_alignment", col_clone="clone_id")
    assert len(out) == 2
    assert set(out["sequence_alignment"]) == {"AAAA", "AAAT"}


def test_format_clones_survives_all_missing_metadata():
    """Regression: mode() of an all-NaN column is empty, so .iloc[0] raised.

    V/J/junction length are descriptive here, so a clone missing them should
    still produce a tree rather than end the run.
    """
    from repseq.trees import format_clones

    df = pd.DataFrame({
        "clone_id": [1, 1], "sequence_id": ["a", "b"],
        "sequence_alignment": ["ACGT", "ACGT"],
        "germline_alignment": ["ACGT", "ACGT"],
        "v_call": [np.nan, np.nan], "j_call": [np.nan, np.nan],
        "junction_length": [np.nan, np.nan],
    })
    clones = format_clones(df)
    assert len(clones) == 1
    assert clones[0].v_gene == "" and clones[0].junction_length == 0


def test_tree_summary_pairs_each_tree_with_its_own_clone():
    """Regression: the summary zipped all clones against surviving trees.

    get_trees drops a clone whose build failed, so from the first failure on,
    every tree was described by the wrong clone's metadata.
    """
    import inspect
    from repseq import trees

    src = inspect.getsource(trees)
    assert "zip(clones, trees)" not in src, (
        "the summary must match trees to clones by clone_id, not by position"
    )


def test_collapse_keeps_rows_when_clones_share_an_index_label():
    """Regression: a label-based lookup returned the wrong number of rows.

    The earlier fix addressed only duplicates inside one clone; two clones
    sharing a label still merged, losing one sequence entirely.
    """
    from repseq.collapse import collapse_duplicates

    df = pd.DataFrame(
        {"sequence_alignment": ["AAAA", "TTTT"], "clone_id": [1, 2],
         "sequence_id": ["a", "b"], "duplicate_count": [1, 1]},
        index=[0, 0],
    )
    out = collapse_duplicates(df, col_id="sequence_id",
                              col_seq="sequence_alignment", col_clone="clone_id")
    assert len(out) == 2
    assert set(out["sequence_alignment"]) == {"AAAA", "TTTT"}


def test_untestable_comparison_is_not_significant():
    """Regression: a NaN statistic still produced p = 1/(n_perm+1).

    Asking for more permutations then made an empty comparison look more
    significant -- 0.001 at n_perm=999.
    """
    from repseq.stats_testing import _run_permutation_test

    mask = np.array([True] * 5 + [False] * 5)
    for n_perm in (99, 999):
        r = _run_permutation_test(10, 5, mask, lambda m: float("nan"), n_perm, 0)
        assert np.isnan(r["p_value"])


def test_one_nan_does_not_erase_every_q_value():
    """Regression: NaN propagated through the running minimum in BH."""
    from repseq.stats_testing import benjamini_hochberg

    q = benjamini_hochberg([0.01, np.nan, 0.5])
    assert np.isnan(q[1])
    assert not np.isnan(q[0]) and not np.isnan(q[2])
    # the usable p-values are corrected among themselves (n = 2)
    assert q[0] == pytest.approx(0.02)
    assert q[2] == pytest.approx(0.5)


def test_benjamini_hochberg_all_nan():
    from repseq.stats_testing import benjamini_hochberg
    assert np.isnan(benjamini_hochberg([np.nan, np.nan])).all()


def test_auto_threshold_ignores_identical_sequences():
    """Duplicates of one molecule must not be each other's nearest neighbour.

    They sit at distance 0 and would pile mass there, dragging the density
    valley -- the threshold being searched for -- toward zero. The
    distance-to-nearest definition this is read against excludes them.
    """
    import inspect
    from repseq import clone

    src = inspect.getsource(clone)
    assert "np.where(dist_mtx == 0, np.inf, dist_mtx)" in src


def test_duplicate_sequence_ids_do_not_erase_sequences():
    """Regression: sequences were keyed by id, so a repeat overwrote the first.

    A two-row clone could then fall under min_seq and disappear.
    """
    from repseq.trees import format_clones

    df = pd.DataFrame({
        "clone_id": [1, 1], "sequence_id": ["same", "same"],
        "sequence_alignment": ["ACGTACGT", "TTTTTTTT"],
        "germline_alignment": ["ACGTACGT"] * 2,
        "v_call": ["IGHV1-2*01"] * 2, "j_call": ["IGHJ4*02"] * 2,
        "junction_length": [30, 30],
    })
    clones = format_clones(df)
    assert len(clones) == 1
    assert len(clones[0].sequences) == 2
    assert set(clones[0].sequences.values()) == {"ACGTACGT", "TTTTTTTT"}
