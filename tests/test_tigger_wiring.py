"""Genotype method selection and the germline set handed to create_germlines."""

import numpy as np
import pandas as pd
import pytest

from repseq.tigger import (
    _genotype_probabilities,
    _lower_intercept_ci,
    genotype_fasta,
    write_genotype_fasta,
)


# --- statistics -------------------------------------------------------------

def test_intercept_bound_matches_r():
    """findLowerY, checked against R tigger 1.1.3 on the same input."""
    rates = np.array([0.90, 0.88, 0.92, 0.85, 0.91])
    x = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    assert _lower_intercept_ci(rates, x, 0.05) == pytest.approx(0.8160424, abs=1e-6)


def test_intercept_bound_needs_three_points():
    assert _lower_intercept_ci(np.array([1.0, 1.0]), np.array([1.0, 2.0]), 0.05) == float("-inf")


def test_intercept_bound_needs_spread_in_x():
    """Every observation at one mutation count cannot define a slope."""
    r = np.array([0.5, 0.6, 0.7])
    assert _lower_intercept_ci(r, np.array([2.0, 2.0, 2.0]), 0.05) == float("-inf")


def test_one_dominant_allele_favours_the_single_model():
    kh, kd, kt, kq = _genotype_probabilities([100, 1, 0, 0])
    assert kh == max(kh, kd, kt, kq)


def test_two_balanced_alleles_favour_the_two_allele_model():
    kh, kd, kt, kq = _genotype_probabilities([50, 45, 0, 0])
    assert kd == max(kh, kd, kt, kq)


# --- germline set -----------------------------------------------------------

def test_genotype_fasta_keeps_the_reference_and_adds_novel():
    """Genes left on their original call still need their germline present."""
    refs = {"IGHV1-2*01": "ACGT", "IGHV5-10-1*01": "TTTT"}
    novel = {"IGHV1-2*01_G1A": "TCGT"}
    out = genotype_fasta(refs, novel)

    assert set(out) == {"IGHV1-2*01", "IGHV5-10-1*01", "IGHV1-2*01_G1A"}
    assert out["IGHV1-2*01_G1A"] == "TCGT"


def test_genotype_fasta_without_novel_is_the_reference():
    refs = {"IGHV1-2*01": "ACGT"}
    assert genotype_fasta(refs) == refs
    assert genotype_fasta(refs, {}) == refs


def test_written_fasta_round_trips_with_gaps(tmp_path):
    from repseq.tigger import _load_imgt_references

    seqs = {"IGHV1-2*01": "ACGT...ACGT" * 8, "IGHV1-2*01_G1A": "TCGT...ACGT" * 8}
    path = write_genotype_fasta(tmp_path / "g.fasta", seqs)
    assert _load_imgt_references(path) == seqs, "IMGT gaps must survive the round trip"


# --- pipeline wiring --------------------------------------------------------

def test_create_germlines_uses_the_genotype_fasta(tmp_path):
    from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow

    cfg = WorkflowConfig()
    cfg.dataset_root = tmp_path
    cfg.run_id = "r"
    wf = BCRWorkflow(cfg)

    stock = wf._germline_v_reference()
    assert stock.name == cfg.imgt_v_concat, "no tigger output yet -> stock reference"

    tig = cfg.data_dir() / "tigger"
    tig.mkdir(parents=True, exist_ok=True)
    (tig / "genotype_v_heavy_SUBJ.fasta").write_text(">a\nACGT\n")
    assert wf._germline_v_reference().name == "genotype_v_heavy_SUBJ.fasta"


def test_stock_reference_when_tigger_is_off(tmp_path):
    from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow

    cfg = WorkflowConfig()
    cfg.dataset_root = tmp_path
    cfg.run_id = "r"
    cfg.run_tigger = False
    tig = cfg.data_dir() / "tigger"
    tig.mkdir(parents=True, exist_ok=True)
    (tig / "genotype_v_heavy_SUBJ.fasta").write_text(">a\nACGT\n")

    assert BCRWorkflow(cfg)._germline_v_reference().name == cfg.imgt_v_concat


def _tigger_cmd(cfg):
    """The tigger command the pipeline would run, captured without running it."""
    from repseq.cli.pipeline import BCRWorkflow

    wf, captured = BCRWorkflow(cfg), []
    wf._run_cmd = lambda cmd, dry_run=False: captured.append(cmd)
    wf.tigger(dry_run=True)
    return captured[0] if captured else []


def test_pipeline_defaults_match_tiggers_own():
    from repseq.cli.pipeline import WorkflowConfig

    cfg = WorkflowConfig()
    assert cfg.tigger_genotype_method == "frequency"
    # TRUE is tigger's default, this repo's original R wrapper's default, and
    # the CLI's; only the pipeline used to hardcode FALSE, and never passed it.
    assert cfg.tigger_find_unmutated is True

    cmd = _tigger_cmd(cfg)
    assert cmd[cmd.index("--genotypeMethod") + 1] == "frequency"
    assert cmd[cmd.index("--findUnmutated") + 1] == "TRUE"


def test_pipeline_forwards_bayesian_and_find_unmutated():
    from repseq.cli.pipeline import WorkflowConfig

    cfg = WorkflowConfig()
    cfg.tigger_genotype_method = "bayesian"
    cfg.tigger_find_unmutated = False

    cmd = _tigger_cmd(cfg)
    assert cmd[cmd.index("--genotypeMethod") + 1] == "bayesian"
    assert cmd[cmd.index("--findUnmutated") + 1] == "FALSE"
