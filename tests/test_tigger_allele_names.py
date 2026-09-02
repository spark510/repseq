"""Tests for genotype allele-name resolution."""
import pandas as pd
import pytest

from repseq.tigger import _resolve_allele_name, reassign_alleles

REFS = {
    "IGHV3-64*01": "ACGT" * 20,
    "IGHV3-64*07": "ACGT" * 20,
    "IGHV3-64D*09": "TTGT" + "ACGT" * 19,
    "IGHV1-2*02": "GGGG" * 20,
}


def test_plain_allele_preferred_when_present():
    assert _resolve_allele_name("IGHV3-64", "01", REFS) == "IGHV3-64*01"


def test_falls_back_to_the_d_paralog():
    """Genotyping strips the D, so the rebuilt name must find it again.

    Pasting gene+allele produced 'IGHV3-64*09', which is not a germline name:
    CreateGermlines could not build a germline and dropped every sequence
    assigned to it.
    """
    assert _resolve_allele_name("IGHV3-64", "09", REFS) == "IGHV3-64D*09"


def test_unknown_allele_warns_and_keeps_plain_name(caplog):
    with caplog.at_level("WARNING"):
        assert _resolve_allele_name("IGHV3-64", "99", REFS) == "IGHV3-64*99"
    assert "not in the V reference" in caplog.text


def test_already_full_name_passes_through():
    assert _resolve_allele_name("IGHV3-64", "IGHV3-64D*09", REFS) == "IGHV3-64D*09"


def test_reassign_uses_a_name_that_exists_in_the_reference():
    df = pd.DataFrame([{
        "sequence_id": "s1",
        "v_call": "IGHV3-64*07",
        "sequence_alignment": "TTGT" + "ACGT" * 19,
    }])
    out = reassign_alleles(df, {"IGHV3-64": ["09"]}, REFS)
    assigned = out.loc[0, "v_call_genotyped"]

    assert assigned == "IGHV3-64D*09"
    assert assigned in REFS, "assigned allele must exist in the germline reference"
