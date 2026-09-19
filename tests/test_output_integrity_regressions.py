"""Regressions for defects found by review: stale output files left behind,
and reference/config integrity violations that only produced a warning.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


# --- 1. write_or_remove_output: the shared stale-file-cleanup helper -------

def test_write_or_remove_output_removes_stale_file_on_empty_result():
    from repseq.utils import write_or_remove_output

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "out.tsv"
        p.write_text("stale\ndata\n")
        assert write_or_remove_output(None, p) is None
        assert not p.exists()

        p.write_text("stale\ndata\n")
        assert write_or_remove_output(pd.DataFrame(), p) is None
        assert not p.exists()


def test_write_or_remove_output_writes_atomically_no_tmp_leftover():
    from repseq.utils import write_or_remove_output

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "out.tsv"
        df = pd.DataFrame({"a": [1, 2]})
        result = write_or_remove_output(df, p)
        assert result == str(p)
        assert p.is_file()
        assert not (Path(tmp) / "out.tsv.tmp").exists()


def test_create_germlines_stale_pass_file_is_removed(tmp_path):
    """Regression: CreateGermlines cleaned up a stale *_germ-fail.tsv on a
    zero-fail rerun, but not a stale *_germ-pass.tsv on a zero-pass rerun.
    """
    from repseq.germline import create_germlines

    ref = tmp_path / "ref.fasta"
    ref.write_text(">IGHV1-2*01\nACGTACGTACGTACGTACGTACGTACGTACGT\n")
    db = tmp_path / "db.tsv"
    pd.DataFrame({
        "sequence_id": ["s1"],
        "sequence_alignment": ["ACGTACGTACGTACGTACGTACGTACGTACGT"],
        "v_call": ["IGHV9-99*01"],  # not in reference -> every row fails
        "d_call": [""], "j_call": [""], "clone_id": [1],
    }).to_csv(db, sep="\t", index=False)

    stale_pass = tmp_path / "db_germ-pass.tsv"
    stale_pass.write_text("sequence_id\nold_stale_row\n")

    res = create_germlines(str(db), [str(ref)], cloned=True, out_dir=str(tmp_path))
    assert res["pass"] is None
    assert not stale_pass.exists()


# --- 2. collapse.py: requested columns must exist ---------------------------

def test_collapse_col_distinct_vec_typo_raises():
    """Regression: a typo'd col_distinct_vec entry was silently dropped,
    merging rows from different real sample_id values into one.
    """
    from repseq.collapse import collapse_duplicates

    db = pd.DataFrame({
        "sequence_id": ["a", "b"], "sequence_alignment": ["ACGT", "ACGT"],
        "clone_id": [1, 1], "sample_id": ["S1", "S2"],
    })
    with pytest.raises(ValueError, match="sampel_id"):
        collapse_duplicates(db, col_id="sequence_id", col_seq="sequence_alignment",
                            col_clone="clone_id", col_distinct_vec=["sampel_id"])


def test_collapse_col_distinct_vec_correct_keeps_rows_separate():
    from repseq.collapse import collapse_duplicates

    db = pd.DataFrame({
        "sequence_id": ["a", "b"], "sequence_alignment": ["ACGT", "ACGT"],
        "clone_id": [1, 1], "sample_id": ["S1", "S2"],
    })
    out = collapse_duplicates(db, col_id="sequence_id", col_seq="sequence_alignment",
                              col_clone="clone_id", col_distinct_vec=["sample_id"])
    assert len(out) == 2


def test_collapse_col_preserve_typo_raises():
    from repseq.collapse import collapse_duplicates

    db = pd.DataFrame({
        "sequence_id": ["a"], "sequence_alignment": ["ACGT"], "clone_id": [1],
    })
    with pytest.raises(ValueError, match="seq_tpye"):
        collapse_duplicates(db, col_id="sequence_id", col_seq="sequence_alignment",
                            col_clone="clone_id", col_preserve="seq_tpye",
                            val_preserve_vec=["mAb"])


def test_collapse_col_num_fields_typo_raises():
    from repseq.collapse import collapse_duplicates

    db = pd.DataFrame({
        "sequence_id": ["a"], "sequence_alignment": ["ACGT"], "clone_id": [1],
    })
    with pytest.raises(ValueError, match="cuont"):
        collapse_duplicates(db, col_id="sequence_id", col_seq="sequence_alignment",
                            col_clone="clone_id", col_num_fields=["cuont"])


# --- 3. collapse.py: group key collisions -----------------------------------

def test_collapse_int_and_string_distinct_value_do_not_collide():
    """Regression: astype(str) merged the int 1 and the string "1" onto the
    same grouping key.
    """
    from repseq.collapse import collapse_duplicates

    db = pd.DataFrame({
        "sequence_id": ["a", "b"], "sequence_alignment": ["ACGT", "ACGT"],
        "clone_id": [1, 1], "grp": [1, "1"],
    })
    out = collapse_duplicates(db, col_id="sequence_id", col_seq="sequence_alignment",
                              col_clone="clone_id", col_distinct_vec=["grp"])
    assert len(out) == 2


def test_collapse_literal_na_sentinel_does_not_collide_with_real_nan():
    """Regression: the literal string "__NA__" (used as the NaN sentinel)
    collided with an actually-missing value in the same column.
    """
    from repseq.collapse import collapse_duplicates

    db = pd.DataFrame({
        "sequence_id": ["a", "b"], "sequence_alignment": ["ACGT", "ACGT"],
        "clone_id": [1, 1], "grp": ["__NA__", np.nan],
    })
    out = collapse_duplicates(db, col_id="sequence_id", col_seq="sequence_alignment",
                              col_clone="clone_id", col_distinct_vec=["grp"])
    assert len(out) == 2


# --- 4. collapse.py: numeric fields must sum, not concatenate --------------

def test_collapse_string_numeric_field_sums_not_concatenates():
    """Regression: col_num_fields=["count"] with string values "2"/"3"
    aggregated via pandas "sum" on object dtype, which concatenates ("23")
    instead of adding (5).
    """
    from repseq.collapse import collapse_duplicates

    db = pd.DataFrame({
        "sequence_id": ["a", "b"], "sequence_alignment": ["ACGT", "ACGN"],
        "clone_id": [1, 1], "count": ["2", "3"],
    })
    out = collapse_duplicates(db, col_id="sequence_id", col_seq="sequence_alignment",
                              col_clone="clone_id", col_num_fields=["count"])
    assert out["count"].iloc[0] == 5


def test_collapse_non_numeric_num_field_raises():
    from repseq.collapse import collapse_duplicates

    db = pd.DataFrame({
        "sequence_id": ["a", "b"], "sequence_alignment": ["ACGT", "ACGN"],
        "clone_id": [1, 1], "count": ["2", "not_a_number"],
    })
    with pytest.raises(ValueError, match="count"):
        collapse_duplicates(db, col_id="sequence_id", col_seq="sequence_alignment",
                            col_clone="clone_id", col_num_fields=["count"])


# --- 5. clone.py: UMI-less multi-heavy propagation must not depend on order

def _heavy_df(order):
    rows = {
        "A": {"cell_id": "c1", "sequence_id": "A", "clone_id": "clone-A", "vjl_group": "g1"},
        "B": {"cell_id": "c1", "sequence_id": "B", "clone_id": "clone-B", "vjl_group": "g1"},
    }
    return pd.DataFrame([rows[k] for k in order])


def test_propagate_ambiguous_multi_heavy_without_umi_raises():
    """Regression: [A,B] propagated clone-A, [B,A] propagated clone-B for the
    exact same underlying data -- only a warning was logged, not an error.
    """
    from repseq.clone import propagate_clones_to_light

    light = pd.DataFrame({"cell_id": ["c1"], "sequence_id": ["L1"]})
    for order in (["A", "B"], ["B", "A"]):
        with pytest.raises(ValueError, match="more than one heavy contig"):
            propagate_clones_to_light(_heavy_df(order), light)


def test_propagate_single_heavy_without_umi_is_fine():
    from repseq.clone import propagate_clones_to_light

    heavy = pd.DataFrame([{"cell_id": "c1", "sequence_id": "A",
                          "clone_id": "clone-A", "vjl_group": "g1"}])
    light = pd.DataFrame({"cell_id": ["c1"], "sequence_id": ["L1"]})
    res = propagate_clones_to_light(heavy, light)
    assert res.db_light["clone_id"].tolist() == ["clone-A"]


# --- 6. germline.py: cloned=True must not silently fall back to per-record -

def test_create_germlines_cloned_true_without_clone_field_raises(tmp_path):
    from repseq.germline import create_germlines

    ref = tmp_path / "ref.fasta"
    ref.write_text(">IGHV1-2*01\nACGTACGTACGTACGTACGTACGTACGTACGT\n")
    db = tmp_path / "db.tsv"
    pd.DataFrame({
        "sequence_id": ["s1"],
        "sequence_alignment": ["ACGTACGTACGTACGTACGTACGTACGTACGT"],
        "v_call": ["IGHV1-2*01"], "d_call": [""], "j_call": [""],
        # no clone_id column
    }).to_csv(db, sep="\t", index=False)

    with pytest.raises(ValueError, match="clone_id"):
        create_germlines(str(db), [str(ref)], cloned=True, out_dir=str(tmp_path))


# --- 7. Genotype/germline reference conflicts must raise, not warn ---------

def test_read_germline_fastas_conflicting_sequence_raises():
    from repseq.germline import read_germline_fastas

    with tempfile.TemporaryDirectory() as tmp:
        f1, f2 = Path(tmp) / "a.fasta", Path(tmp) / "b.fasta"
        f1.write_text(">IGHV1-2*01\nACGTACGT\n")
        f2.write_text(">IGHV1-2*01\nTTTTTTTT\n")
        with pytest.raises(ValueError, match="IGHV1-2"):
            read_germline_fastas([str(f1), str(f2)])


def test_read_germline_fastas_identical_duplicate_is_fine():
    from repseq.germline import read_germline_fastas

    with tempfile.TemporaryDirectory() as tmp:
        f1, f2 = Path(tmp) / "a.fasta", Path(tmp) / "b.fasta"
        f1.write_text(">IGHV1-2*01\nACGTACGT\n")
        f2.write_text(">IGHV1-2*01\nACGTACGT\n")
        refs = read_germline_fastas([str(f1), str(f2)])
        assert refs == {"IGHV1-2*01": "ACGTACGT"}


def test_load_imgt_references_conflicting_sequence_raises():
    from repseq.tigger import _load_imgt_references

    with tempfile.TemporaryDirectory() as tmp:
        f1, f2 = Path(tmp) / "a.fasta", Path(tmp) / "b.fasta"
        f1.write_text(">IGHV1-2*01\nACGTACGT\n")
        f2.write_text(">IGHV1-2*01\nTTTTTTTT\n")
        with pytest.raises(ValueError, match="IGHV1-2"):
            _load_imgt_references(str(tmp))


def test_germline_v_reference_conflict_across_subjects_raises(tmp_path):
    """Regression: two subjects' genotype FASTAs naming the same allele with
    different sequences only logged a warning ("the last one read wins")
    before merging -- corrupting every OTHER subject's germline silently.
    """
    from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow

    cfg = WorkflowConfig(run_id="t", dataset_root=tmp_path, run_tigger=True)
    tigger_dir = cfg.data_dir() / "tigger"
    tigger_dir.mkdir(parents=True)
    (tigger_dir / "genotype_v_heavy_subjA.fasta").write_text(">IGHV1-2*01_S1\nACGTACGT\n")
    (tigger_dir / "genotype_v_heavy_subjB.fasta").write_text(">IGHV1-2*01_S1\nTTTTTTTT\n")

    wf = BCRWorkflow(cfg)
    with pytest.raises(ValueError, match="differ between subjects"):
        wf._germline_v_reference()


# --- 8. makedb.py: unknown validate mode must not fall back to strict ------

def test_make_db_unknown_validate_is_rejected():
    from repseq.makedb import _VALIDATORS

    assert "typo" not in _VALIDATORS


def test_make_db_validate_typo_raises(tmp_path):
    from repseq.makedb import make_db

    # A minimal-but-real igblast fmt7-ish input would be a lot of fixture
    # work; the validate check happens before any of that is touched, so a
    # deliberately-bogus aligner file is enough to prove the check fires
    # first (a later stage would fail differently -- on parsing -- if this
    # check were not reached).
    aligner = tmp_path / "igblast.fmt7"
    aligner.write_text("# IGBLASTN 1.22.0\n")
    seq = tmp_path / "seqs.fasta"
    seq.write_text(">s1\nACGT\n")
    ref = tmp_path / "ref.fasta"
    ref.write_text(">IGHV1-2*01\nACGT\n")

    with pytest.raises(ValueError, match="typo"):
        make_db(str(aligner), str(seq), [str(ref)], validate="typo")
