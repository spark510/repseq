"""Tests for cross-sample contamination diagnosis and minor-copy removal."""

import pandas as pd
import pytest

from repseq.qc import check_cross_sample_contamination, drop_contaminant_minor_copies


def row(umi, seq, reads):
    return {"sequence_id": umi, "sequence_alignment": seq,
            "consensus_count": reads, "duplicate_count": 1}


def test_shared_umi_and_sequence_is_reported():
    a = pd.DataFrame([row("AAA", "ACGT", 200), row("BBB", "TTTT", 50)])
    b = pd.DataFrame([row("AAA", "ACGT", 2), row("CCC", "GGGG", 80)])
    res = check_cross_sample_contamination({"s1": a, "s2": b})

    assert len(res) == 1
    assert res.iloc[0]["n_shared"] == 1


def test_same_sequence_different_umi_is_not_contamination():
    """The same donor genuinely carries a clone in several tissues."""
    a = pd.DataFrame([row("AAA", "ACGT", 200)])
    b = pd.DataFrame([row("ZZZ", "ACGT", 180)])
    assert check_cross_sample_contamination({"s1": a, "s2": b}).empty


def test_same_umi_different_sequence_is_not_contamination():
    a = pd.DataFrame([row("AAA", "ACGT", 200)])
    b = pd.DataFrame([row("AAA", "TTTT", 180)])
    assert check_cross_sample_contamination({"s1": a, "s2": b}).empty


def test_clean_samples_give_empty_result():
    a = pd.DataFrame([row("AAA", "ACGT", 10)])
    b = pd.DataFrame([row("BBB", "TTTT", 10)])
    assert check_cross_sample_contamination({"s1": a, "s2": b}).empty


def test_minor_copy_is_dropped_from_the_trace_sample():
    a = pd.DataFrame([row("AAA", "ACGT", 200), row("BBB", "TTTT", 50)])
    b = pd.DataFrame([row("AAA", "ACGT", 2), row("CCC", "GGGG", 80)])
    out, dropped = drop_contaminant_minor_copies({"s1": a, "s2": b})

    assert len(out["s1"]) == 2, "the source sample keeps its molecule"
    assert len(out["s2"]) == 1, "the trace copy is removed"
    assert dropped.iloc[0]["dropped_from"] == "s2"
    assert dropped.iloc[0]["kept_in"] == "s1"
    assert dropped.iloc[0]["ratio"] == 100.0


def test_comparable_read_counts_are_left_alone():
    """Without a clear winner the evidence does not say which side is real."""
    a = pd.DataFrame([row("AAA", "ACGT", 100)])
    b = pd.DataFrame([row("AAA", "ACGT", 90)])
    out, dropped = drop_contaminant_minor_copies({"s1": a, "s2": b})

    assert len(out["s1"]) == 1 and len(out["s2"]) == 1
    assert dropped.empty


def test_min_ratio_is_honoured():
    a = pd.DataFrame([row("AAA", "ACGT", 100)])
    b = pd.DataFrame([row("AAA", "ACGT", 20)])          # 5x apart

    _, strict = drop_contaminant_minor_copies({"s1": a, "s2": b}, min_ratio=10)
    assert strict.empty

    out, loose = drop_contaminant_minor_copies({"s1": a, "s2": b}, min_ratio=4)
    assert len(loose) == 1 and out["s2"].empty


def test_uncontaminated_rows_are_untouched():
    a = pd.DataFrame([row("AAA", "ACGT", 200), row("BBB", "TTTT", 50)])
    b = pd.DataFrame([row("CCC", "GGGG", 80)])
    out, dropped = drop_contaminant_minor_copies({"s1": a, "s2": b})

    assert dropped.empty
    assert out["s1"].equals(a) and out["s2"].equals(b)


def test_missing_columns_are_a_no_op(caplog):
    a = pd.DataFrame([{"sequence_id": "AAA"}])
    with caplog.at_level("WARNING"):
        out, dropped = drop_contaminant_minor_copies({"s1": a})
    assert dropped.empty and out["s1"].equals(a)


def test_read_count_column_is_not_mistaken_for_the_umi():
    """Regression: the default used consensus_count, a read depth, as the UMI.

    Two samples sharing a sequence at the same depth would then look like
    contamination even with completely different barcodes.
    """
    a = pd.DataFrame([row("AAA", "ACGT", 100)])
    b = pd.DataFrame([row("ZZZ", "ACGT", 100)])
    assert check_cross_sample_contamination({"s1": a, "s2": b}).empty


def test_one_sample_without_the_columns_does_not_abort_the_batch():
    """Regression: the check returned from inside the per-sample loop.

    That abandoned every other pair while the message said one sample was
    being skipped, so contamination between the usable samples went unseen.
    """
    a = pd.DataFrame([row("AAA", "ACGT", 200)])
    b = pd.DataFrame([row("AAA", "ACGT", 2)])
    broken = pd.DataFrame([{"something_else": 1}])

    out, dropped = drop_contaminant_minor_copies({"s1": a, "s2": b, "bad": broken})
    assert len(dropped) == 1, "s1/s2 must still be compared"
    assert len(out["s2"]) == 0 and len(out["s1"]) == 1
    assert out["bad"].equals(broken), "the unusable sample is passed through"


def test_umi_column_must_exist_in_every_sample(caplog):
    """Regression: a column present in only some samples was accepted.

    The others then matched on sequence alone, which one donor shares across
    tissues by design -- reporting real biology as contamination.
    """
    a = pd.DataFrame([{"sequence_id": "AAA", "sequence_alignment": "ACGT"}])
    b = pd.DataFrame([{"sequence_alignment": "ACGT"}])          # no sequence_id

    with caplog.at_level("WARNING"):
        res = check_cross_sample_contamination({"s1": a, "s2": b})
    assert res.empty
    assert "no UMI column present in every sample" in caplog.text


import numpy as np


def test_missing_umi_is_not_an_identity():
    """Regression: NaN became the string "nan" and matched across samples.

    Every unbarcoded row in one sample then looked like the same molecule as
    every unbarcoded row in another, and drop_minor deleted one of them.
    """
    a = pd.DataFrame([{"sequence_id": np.nan, "sequence_alignment": "ACGT",
                       "consensus_count": 100}])
    b = pd.DataFrame([{"sequence_id": np.nan, "sequence_alignment": "ACGT",
                       "consensus_count": 1}])

    assert check_cross_sample_contamination({"s1": a, "s2": b}).empty
    out, dropped = drop_contaminant_minor_copies({"s1": a, "s2": b})
    assert dropped.empty
    assert len(out["s1"]) == 1 and len(out["s2"]) == 1


def test_missing_sequence_is_not_an_identity():
    a = pd.DataFrame([{"sequence_id": "AAA", "sequence_alignment": np.nan,
                       "consensus_count": 100}])
    b = pd.DataFrame([{"sequence_id": "AAA", "sequence_alignment": np.nan,
                       "consensus_count": 1}])
    assert check_cross_sample_contamination({"s1": a, "s2": b}).empty


def test_missing_read_count_keeps_both_copies():
    """Regression: float(NaN) does not raise, and then loses every comparison.

    The second sample was picked as loser unconditionally and dropped, with
    NaN recorded as the read count that justified it -- while the docstring
    promised both copies would be kept.
    """
    a = pd.DataFrame([row("AAA", "ACGT", np.nan)])
    b = pd.DataFrame([row("AAA", "ACGT", 2)])

    out, dropped = drop_contaminant_minor_copies({"s1": a, "s2": b})
    assert dropped.empty
    assert len(out["s1"]) == 1 and len(out["s2"]) == 1
