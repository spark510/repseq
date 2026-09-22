"""genotype_v_call: the frequency surrogate kept for pre-run_tigger callers."""

import numpy as np
import pandas as pd
import pytest

from repseq.tigger import genotype_v_call


def test_missing_call_is_filled_from_the_gene_consensus():
    """The behaviour the function is named for, and the reason it exists."""
    df = pd.DataFrame({"v_call": [
        "IGHV1-2*02", "IGHV1-2*02", "IGHV1-2*05", np.nan,
    ]})
    out = genotype_v_call(df)
    assert out.loc[3, "v_call_genotyped"] == "IGHV1-2*02"


def test_nan_does_not_become_the_string_none():
    """Regression: astype(str) turned NaN into "None".

    That string then travels into clone grouping and germline lookup as if it
    were an allele name, where nothing recognises it as missing.
    """
    out = genotype_v_call(pd.DataFrame({"v_call": [np.nan]}))
    assert out.loc[0, "v_call_genotyped"] not in ("None", "nan")


def test_float_nan_does_not_raise():
    """Regression: .apply(_primary_allele) hit 'float' has no attribute 'split'."""
    df = pd.DataFrame({"v_call": ["IGHV1-2*02", float("nan"), "IGHV1-2*02"]})
    out = genotype_v_call(df)          # must not raise
    assert out.loc[1, "v_call_genotyped"] == "IGHV1-2*02"


@pytest.mark.parametrize("blank", ["", "   ", "None", "NA", "nan"])
def test_blank_and_sentinel_strings_count_as_missing(blank):
    df = pd.DataFrame({"v_call": ["IGHV3-23*01", "IGHV3-23*01", blank]})
    out = genotype_v_call(df)
    assert out.loc[2, "v_call_genotyped"] == "IGHV3-23*01"


def test_unknown_gene_falls_back_to_the_repertoire_consensus():
    """A missing call with no gene of its own still has to get something."""
    df = pd.DataFrame({"v_call": ["IGHV3-23*01", "IGHV3-23*01", "IGHV4-39*01", None]})
    out = genotype_v_call(df)
    assert out.loc[3, "v_call_genotyped"] == "IGHV3-23*01"


def test_present_calls_are_left_alone():
    calls = ["IGHV1-2*02", "IGHV3-23*01,IGHV3-23*04"]
    out = genotype_v_call(pd.DataFrame({"v_call": calls}))
    assert list(out["v_call_genotyped"]) == calls


def test_missing_column_returns_nan_column_not_keyerror():
    """Regression: KeyError: 'v_call'."""
    out = genotype_v_call(pd.DataFrame({"other": [1, 2]}))
    assert "v_call_genotyped" in out.columns
    assert out["v_call_genotyped"].isna().all()


def test_empty_frame():
    out = genotype_v_call(pd.DataFrame({"v_call": []}))
    assert "v_call_genotyped" in out.columns and out.empty


def test_all_missing_frame_does_not_raise():
    out = genotype_v_call(pd.DataFrame({"v_call": [np.nan, None]}))
    assert out["v_call_genotyped"].isna().all()


def test_input_is_not_modified():
    df = pd.DataFrame({"v_call": ["IGHV1-2*02", np.nan]})
    genotype_v_call(df)
    assert "v_call_genotyped" not in df.columns
