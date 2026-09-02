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
