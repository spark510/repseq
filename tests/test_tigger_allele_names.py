"""Tests for genotype allele-name resolution."""
import pandas as pd
import pytest

from repseq.tigger import _resolve_allele_names, reassign_alleles

REFS = {
    "IGHV3-64*01": "ACGT" * 20,
    "IGHV3-64*07": "ACGT" * 20,
    "IGHV3-64D*09": "TTGT" + "ACGT" * 19,
    "IGHV1-2*02": "GGGG" * 20,
}


def test_plain_allele_preferred_when_present():
    assert _resolve_allele_names("IGHV3-64", "01", REFS) == ["IGHV3-64*01"]


def test_falls_back_to_the_d_paralog():
    """Genotyping strips the D, so the rebuilt name must find it again.

    Pasting gene+allele produced 'IGHV3-64*09', which is not a germline name:
    CreateGermlines could not build a germline and dropped every sequence
    assigned to it.
    """
    assert _resolve_allele_names("IGHV3-64", "09", REFS) == ["IGHV3-64D*09"]


def test_unknown_allele_warns_and_keeps_plain_name(caplog):
    with caplog.at_level("WARNING"):
        assert _resolve_allele_names("IGHV3-64", "99", REFS) == ["IGHV3-64*99"]
    assert "not in the V reference" in caplog.text


def test_already_full_name_passes_through():
    assert _resolve_allele_names("IGHV3-64", "IGHV3-64D*09", REFS) == ["IGHV3-64D*09"]


def test_reassign_uses_a_name_that_exists_in_the_reference():
    """A D-paralog sequence reaches the D form of its genotype allele."""
    df = pd.DataFrame([{
        "sequence_id": "s1",
        "v_call": "IGHV3-64D*08",
        "sequence_alignment": "TTGT" + "ACGT" * 19,
    }])
    out = reassign_alleles(df, {"IGHV3-64": ["09"]}, REFS)
    assigned = out.loc[0, "v_call_genotyped"]

    assert assigned == "IGHV3-64D*09"
    assert assigned in REFS, "assigned allele must exist in the germline reference"


def test_non_d_sequence_is_not_dragged_onto_the_d_paralog():
    """The same genotype must not move IGHV3-64*07 to IGHV3-64D*09.

    They are different genes, and the D form sits further from the sequence
    than the call IgBLAST already made.
    """
    df = pd.DataFrame([{
        "sequence_id": "s1",
        "v_call": "IGHV3-64*07",
        "sequence_alignment": "TTGT" + "ACGT" * 19,
    }])
    out = reassign_alleles(df, {"IGHV3-64": ["09"]}, REFS)
    assert out.loc[0, "v_call_genotyped"] == "IGHV3-64*07"


def test_identical_paralogs_are_both_reported():
    """IGHV3-23*01 and IGHV3-23D*01 hold the same sequence.

    Nothing in the data says which locus a read came from, so naming one of
    them asserts something unknowable; tigger and dandelion report both.
    """
    refs = {"IGHV3-23*01": "ACGT" * 20, "IGHV3-23D*01": "ACGT" * 20}
    assert _resolve_allele_names("IGHV3-23", "01", refs) == [
        "IGHV3-23*01", "IGHV3-23D*01"
    ]

    df = pd.DataFrame([{
        "sequence_id": "s1", "v_call": "IGHV3-23*01",
        "sequence_alignment": "ACGT" * 20,
    }])
    out = reassign_alleles(df, {"IGHV3-23": ["01"]}, refs)
    assert out.loc[0, "v_call_genotyped"] == "IGHV3-23*01,IGHV3-23D*01"


def test_reassignment_never_crosses_the_d_boundary():
    """IGHV3-64 and IGHV3-64D are separate genes, not alleles of each other.

    A genotype of ["09"] that resolves only to the D form must not drag
    IGHV3-64*01 onto it -- that is a different gene's germline, and further
    from the sequence than the call IgBLAST gave it.
    """
    refs = {
        "IGHV3-64*01": "ACGT" * 20,
        "IGHV3-64D*09": "TTTT" + "ACGT" * 19,
    }
    df = pd.DataFrame([{
        "sequence_id": "s1", "v_call": "IGHV3-64*01",
        "sequence_alignment": "ACGT" * 20,
    }])
    out = reassign_alleles(df, {"IGHV3-64": ["09"]}, refs)
    assert out.loc[0, "v_call_genotyped"] == "IGHV3-64*01", "kept its own call"


def test_d_paralog_sequences_still_reach_their_own_genotype_allele():
    refs = {"IGHV3-64*01": "ACGT" * 20, "IGHV3-64D*09": "TTTT" + "ACGT" * 19}
    df = pd.DataFrame([{
        "sequence_id": "s1", "v_call": "IGHV3-64D*06",
        "sequence_alignment": "TTTT" + "ACGT" * 19,
    }])
    out = reassign_alleles(df, {"IGHV3-64": ["09"]}, refs)
    assert out.loc[0, "v_call_genotyped"] == "IGHV3-64D*09"
