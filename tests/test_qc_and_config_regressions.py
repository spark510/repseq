"""Regressions for defects found by review: QC/config/demux paths that
silently proceeded with wrong or arbitrary behavior instead of raising.
"""

from __future__ import annotations

import tempfile
import textwrap
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import pytest


# --- 1. cell_level_qc / dominant_pair_qc: missing columns & bad options ----

def test_cell_level_qc_missing_columns_raises_by_default():
    from repseq.qc import cell_level_qc

    with pytest.raises(ValueError, match="cell_id"):
        cell_level_qc(pd.DataFrame({"x": [1]}))


def test_cell_level_qc_skip_cell_qc_bypasses():
    from repseq.qc import cell_level_qc

    df = pd.DataFrame({"x": [1]})
    pass_df, fail_df = cell_level_qc(df, skip_cell_qc=True)
    assert len(pass_df) == 1


def test_cell_level_qc_unrecognized_logic_raises():
    """Regression: a typo'd logic_num_hl used to skip the whole H/L check
    (every cell passing, none trimmed) instead of raising.
    """
    from repseq.qc import cell_level_qc

    df = pd.DataFrame([
        {"cell_id": "c1", "locus": "IGH", "sequence_id": "H1", "productive": "T"},
        {"cell_id": "c1", "locus": "IGK", "sequence_id": "L1", "productive": "T"},
    ])
    with pytest.raises(ValueError, match="logic_num_hl"):
        cell_level_qc(df, logic_num_hl="1H_minIL")


def test_dominant_pair_qc_missing_columns_raises_by_default():
    from repseq.dominant_pair import dominant_pair_qc

    with pytest.raises(ValueError, match="cell_id"):
        dominant_pair_qc(pd.DataFrame({"x": [1]}))


def test_dominant_pair_qc_skip_cell_qc_bypasses():
    from repseq.dominant_pair import dominant_pair_qc

    df = pd.DataFrame({"x": [1]})
    pass_df, fail_df, stats = dominant_pair_qc(df, skip_cell_qc=True)
    assert len(pass_df) == 1


# --- 2. UMI-less tie-breaking must not depend on row order -----------------

def _two_heavy_one_light(order):
    rows = {
        "H1": {"cell_id": "c1", "locus": "IGH", "sequence_id": "H1", "productive": "T"},
        "H2": {"cell_id": "c1", "locus": "IGH", "sequence_id": "H2", "productive": "T"},
        "L1": {"cell_id": "c1", "locus": "IGK", "sequence_id": "L1", "productive": "T"},
    }
    return pd.DataFrame([rows[k] for k in order])


def test_cell_level_qc_ambiguous_tie_without_umi_fails_the_cell():
    """Regression: with no UMI column, which of two equally-ranked heavy
    contigs got kept depended on input row order -- H1 vs H2 respectively
    for [H1,H2,L1] vs [H2,H1,L1], the same underlying data.

    The tie is unresolvable, so the cell is QC-failed either way -- and, the
    point of the regression, identically either way. It fails the CELL rather
    than the run: one ambiguous cell must not discard every other sample's
    completed work.
    """
    from repseq.qc import cell_level_qc

    results = []
    for order in (["H1", "H2", "L1"], ["H2", "H1", "L1"]):
        pass_df, fail_df = cell_level_qc(
            _two_heavy_one_light(order), col_umi="nonexistent_col"
        )
        assert pass_df.empty, "an unresolvable tie must not be silently resolved"
        results.append(set(fail_df["sequence_id"]))

    assert results[0] == results[1] == {"H1", "H2", "L1"}


def test_cell_level_qc_single_candidate_without_umi_is_fine():
    from repseq.qc import cell_level_qc

    df = pd.DataFrame([
        {"cell_id": "c1", "locus": "IGH", "sequence_id": "H1", "productive": "T"},
        {"cell_id": "c1", "locus": "IGK", "sequence_id": "L1", "productive": "T"},
    ])
    pass_df, _ = cell_level_qc(df, col_umi="nonexistent_col")
    assert set(pass_df["sequence_id"]) == {"H1", "L1"}


def test_dominant_pair_qc_requires_umi_unconditionally():
    """Regression: dominant_pair_qc's entire method is UMI-dominance ranking;
    without a usable UMI column it degraded to "first row wins" with only a
    warning, not an error.
    """
    from repseq.dominant_pair import dominant_pair_qc

    df = pd.DataFrame([
        {"cell_id": "c1", "locus": "IGH", "sequence_id": "H1", "productive": "T"},
        {"cell_id": "c1", "locus": "IGK", "sequence_id": "L1", "productive": "T"},
    ])
    with pytest.raises(ValueError, match="UMI"):
        dominant_pair_qc(df, col_umi="nonexistent_col")


# --- 3. WorkflowConfig: YAML typos and out-of-range values ------------------

def _write_yaml(tmp_path, **kv):
    p = tmp_path / "cfg.yml"
    body = "\n".join(f"{k}: {v}" for k, v in kv.items())
    p.write_text(textwrap.dedent(body))
    return p


def test_unknown_yaml_key_raises(tmp_path):
    """Regression: clone_thresold (typo) was dropped with a warning, and the
    run silently proceeded with the default clone_threshold instead.
    """
    from repseq.cli.pipeline import WorkflowConfig

    p = _write_yaml(tmp_path, run_id="t", dataset_root=str(tmp_path), clone_thresold="0.42")
    with pytest.raises(ValueError, match="clone_thresold"):
        WorkflowConfig.from_yaml(p)


def test_unknown_input_type_is_rejected(tmp_path):
    from repseq.cli.pipeline import WorkflowConfig

    p = _write_yaml(tmp_path, run_id="t", dataset_root=str(tmp_path), input_type="10X")
    with pytest.raises(ValueError, match="input_type"):
        WorkflowConfig.from_yaml(p)


def test_nproc_zero_is_rejected(tmp_path):
    from repseq.cli.pipeline import WorkflowConfig

    p = _write_yaml(tmp_path, run_id="t", dataset_root=str(tmp_path), nproc="0")
    with pytest.raises(ValueError, match="nproc"):
        WorkflowConfig.from_yaml(p)


def test_valid_yaml_config_still_loads(tmp_path):
    from repseq.cli.pipeline import WorkflowConfig

    p = _write_yaml(tmp_path, run_id="t", dataset_root=str(tmp_path))
    cfg = WorkflowConfig.from_yaml(p)
    assert cfg.clone_threshold == "0.15"


# --- 4. start_from/stop_after must exist in the run's actual step list -----

def test_start_from_step_not_in_this_run_raises():
    """Regression: --start-from tigger on a locus="TR" run (which uses
    tcr_clone instead) silently ran zero steps and exited 0.
    """
    from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow

    with tempfile.TemporaryDirectory() as tmp:
        cfg = WorkflowConfig(run_id="t", dataset_root=Path(tmp), locus="TR", run_tigger=False)
        wf = BCRWorkflow(cfg)
        with mock.patch.object(wf, "preflight"), mock.patch.object(wf, "write_run_manifest"):
            with pytest.raises(ValueError, match="tigger"):
                wf.run(dry_run=True, start_from="tigger")


def test_stop_after_step_not_in_this_run_raises():
    """Regression: --stop-after tigger on a TR run never matched, so the
    whole pipeline ran instead of stopping early.
    """
    from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow

    with tempfile.TemporaryDirectory() as tmp:
        cfg = WorkflowConfig(run_id="t", dataset_root=Path(tmp), locus="TR", run_tigger=False)
        wf = BCRWorkflow(cfg)
        with mock.patch.object(wf, "preflight"), mock.patch.object(wf, "write_run_manifest"):
            with pytest.raises(ValueError, match="tigger"):
                wf.run(dry_run=True, stop_after="tigger")


def test_valid_start_from_for_this_run_is_accepted():
    from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow

    with tempfile.TemporaryDirectory() as tmp:
        cfg = WorkflowConfig(run_id="t", dataset_root=Path(tmp), locus="TR", run_tigger=False)
        wf = BCRWorkflow(cfg)
        with mock.patch.object(wf, "preflight"), mock.patch.object(wf, "write_run_manifest"):
            wf.run(dry_run=True, start_from="tcr_clone")  # must not raise


# --- 5. demux.py data integrity -------------------------------------------

def test_vireo_missing_donor_is_excluded_not_kept_as_nan_subject():
    from repseq.demux import parse_vireo

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "donor_ids.tsv"
        pd.DataFrame({"cell": ["bc1", "bc2"], "donor_id": ["donor0", None]}).to_csv(
            p, sep="\t", index=False)
        out = parse_vireo(p)
    assert list(out["barcode"]) == ["bc1"]
    assert "nan" not in out["subject_id"].tolist()


def test_souporcell_missing_assignment_is_excluded():
    from repseq.demux import parse_souporcell

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "clusters.tsv"
        pd.DataFrame({"barcode": ["bc1", "bc2"], "status": ["singlet", "singlet"],
                     "assignment": ["0", None]}).to_csv(p, sep="\t", index=False)
        out = parse_souporcell(p)
    assert list(out["barcode"]) == ["bc1"]


def test_vireo_missing_columns_raises_clearly():
    from repseq.demux import parse_vireo

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "donor_ids.tsv"
        pd.DataFrame({"foo": ["bc1"], "bar": ["donor0"]}).to_csv(p, sep="\t", index=False)
        with pytest.raises(ValueError, match="cell"):
            parse_vireo(p)


def test_conflicting_barcode_assignment_raises():
    """Regression: the same barcode assigned to two different subjects in
    demux_df silently kept only the later one via dict overwrite.
    """
    from repseq.demux import split_contigs_by_subject

    with tempfile.TemporaryDirectory() as tmp:
        fasta = Path(tmp) / "contigs.fasta"
        fasta.write_text(">BC1-1_contig_1\nACGT\n")
        demux_df = pd.DataFrame({"barcode": ["BC1-1", "BC1-1"], "subject_id": ["S1", "S2"]})
        with pytest.raises(ValueError, match="conflicting"):
            split_contigs_by_subject(fasta, None, demux_df, tmp, "sample1")


def test_contig_annotation_missing_barcode_column_raises():
    from repseq.demux import split_contigs_by_subject

    with tempfile.TemporaryDirectory() as tmp:
        fasta = Path(tmp) / "contigs.fasta"
        fasta.write_text(">BC1-1_contig_1\nACGT\n")
        annot = Path(tmp) / "annot.csv"
        pd.DataFrame({"onlycol": ["x"]}).to_csv(annot, index=False)
        demux_df = pd.DataFrame({"barcode": ["BC1-1"], "subject_id": ["S1"]})
        with pytest.raises(ValueError, match="barcode"):
            split_contigs_by_subject(fasta, annot, demux_df, tmp, "sample1")


def test_empty_contig_annotation_raises_not_zerodivision():
    from repseq.demux import validate_demux

    with tempfile.TemporaryDirectory() as tmp:
        annot = Path(tmp) / "annot.csv"
        pd.DataFrame({"barcode": [], "chain": []}).to_csv(annot, index=False)
        demux_file = Path(tmp) / "demux.tsv"
        pd.DataFrame({"barcode": ["a"], "donor_id": ["d1"]}).to_csv(
            demux_file, sep="\t", index=False)
        with pytest.raises(ValueError, match="no rows"):
            validate_demux(annot, demux_file)


# --- medium priority: vj_usage_pca input validation -------------------------

def test_vj_usage_pca_all_missing_gene_calls_raises_clearly():
    from repseq.vj import vj_usage_pca

    db = pd.DataFrame({"sample_id": ["A", "A", "B", "B"],
                       "v_call": [None] * 4, "j_call": [None] * 4})
    with pytest.raises(ValueError, match="no usable"):
        vj_usage_pca(db)


def test_vj_usage_pca_n_pcs_zero_is_rejected():
    from repseq.vj import vj_usage_pca

    db = pd.DataFrame({"sample_id": ["A", "B"], "v_call": ["IGHV1-2*01", "IGHV3-23*01"],
                       "j_call": ["IGHJ4*02", "IGHJ4*02"]})
    with pytest.raises(ValueError, match="n_pcs"):
        vj_usage_pca(db, n_pcs=0)


def test_vj_usage_pca_empty_gene_cols_is_rejected():
    from repseq.vj import vj_usage_pca

    db = pd.DataFrame({"sample_id": ["A", "B"], "v_call": ["IGHV1-2*01", "IGHV3-23*01"]})
    with pytest.raises(ValueError, match="gene_cols"):
        vj_usage_pca(db, gene_cols=[])


# --- medium priority: resolve_cell_key must not silently substitute --------

def test_resolve_cell_key_wrong_column_raises():
    """Regression: an explicit but absent cell_col returned None, which
    per_cell_vdj then took as "derive a new column from sequence_id" under
    the SAME (wrong) name the caller asked for -- silently analyzing a
    different key than the one requested.
    """
    from repseq.anndata_io import per_cell_vdj

    df = pd.DataFrame({
        "sequence_id": ["subj1@BC1-1_contig_1"],
        "locus": ["IGH"],
        "v_call": ["IGHV1-2*01"],
        "j_call": ["IGHJ4*02"],
    })
    with pytest.raises(ValueError, match="my_typo_col"):
        per_cell_vdj(df, cell_col="my_typo_col")


def test_resolve_cell_key_default_fallback_still_works():
    from repseq.anndata_io import per_cell_vdj

    df = pd.DataFrame({
        "sequence_id": ["subj1@BC1-1_contig_1"],
        "locus": ["IGH"],
        "v_call": ["IGHV1-2*01"],
        "j_call": ["IGHJ4*02"],
    })
    out = per_cell_vdj(df)
    assert list(out.index) == ["subj1@BC1-1"]


# --- medium priority: get_stat_paired_mf all-tied pairs ---------------------

def test_all_tied_pairs_give_p_one_not_an_exception():
    """Regression: scipy's wilcoxon raises ValueError when every paired
    difference is exactly zero, instead of the well-defined p=1.0.
    """
    from repseq.alluvial import get_stat_paired_mf

    df = pd.DataFrame({"facet": ["f1"] * 3, "a_val": [0.1, 0.2, 0.3], "b_val": [0.1, 0.2, 0.3]})
    r = get_stat_paired_mf(["f1"], df)
    assert r["vec_p_unadj"]["f1"] == 1.0


# --- medium priority: get_bcr_network threshold validation ------------------

def test_negative_threshold_is_rejected():
    from repseq.graphs import get_bcr_network

    db = pd.DataFrame({"clone_id": ["c1", "c1"], "junction": ["ACGTACGT", "ACGTACGA"]})
    with pytest.raises(ValueError, match="threshold"):
        get_bcr_network(db, "clone_id", "junction", threshold=-1)


def test_nan_threshold_is_rejected():
    from repseq.graphs import get_bcr_network

    db = pd.DataFrame({"clone_id": ["c1", "c1"], "junction": ["ACGTACGT", "ACGTACGA"]})
    with pytest.raises(ValueError, match="threshold"):
        get_bcr_network(db, "clone_id", "junction", threshold=float("nan"))


# --- WorkflowConfig.validate: presto_min_reads must be 1 or 2 --------------

def test_presto_min_reads_3_is_rejected():
    """Regression: validate() only checked >= 1, so presto_min_reads=3 (or
    anything besides 1/2) passed validation and only failed much later in
    _annotate_csv_row -- often after preprocess had already run.
    """
    from repseq.cli.pipeline import WorkflowConfig

    cfg = WorkflowConfig(run_id="t", dataset_root=Path("/tmp/x"), presto_min_reads=3)
    with pytest.raises(ValueError, match="presto_min_reads"):
        cfg.validate()


def test_presto_min_reads_1_and_2_are_valid():
    from repseq.cli.pipeline import WorkflowConfig

    for v in (1, 2):
        WorkflowConfig(run_id="t", dataset_root=Path("/tmp/x"), presto_min_reads=v).validate()


def test_a_cell_with_no_usable_umi_fails_even_when_other_cells_have_one():
    """has_umi was a property of the TABLE, not of the cell.

    resolve_umi_counts() fills missing values with 0, so a cell whose own
    contigs all lack a UMI ranked them all at 0 -- yet still counted as "has
    UMI" because some other cell in the table had real values. The tie check,
    which exists to stop an arbitrary row-order-dependent pick, then never
    fired for exactly the cells that cannot be ranked, and which heavy contig
    survived depended on file order.
    """
    import pandas as pd

    from repseq.qc import cell_level_qc

    def table(heavy_order):
        recs = []
        for sid, umi in heavy_order:                       # c1's two heavies
            recs.append(dict(sequence_id=sid, cell_id="c1", locus="IGH",
                             productive="T", umi_count=umi))
        recs.append(dict(sequence_id="c1_l", cell_id="c1", locus="IGK",
                         productive="T", umi_count=None))
        recs.append(dict(sequence_id="c2_h", cell_id="c2", locus="IGH",
                         productive="T", umi_count=10))     # c2 HAS a real UMI
        recs.append(dict(sequence_id="c2_l", cell_id="c2", locus="IGK",
                         productive="T", umi_count=7))
        return pd.DataFrame(recs)

    kept = []
    for order in ((("c1_h1", None), ("c1_h2", None)),
                  (("c1_h2", None), ("c1_h1", None))):
        passed, failed = cell_level_qc(
            table(order), col_cell="cell_id", col_locus="locus",
            logic_num_hl="1H_min1L", col_umi="umi_count")
        # c2 is rankable and must survive either way -- otherwise this test
        # would pass for the wrong reason (e.g. every cell failing).
        assert "c2" in set(passed["cell_id"])
        kept.append(set(passed.loc[passed.cell_id.eq("c1"), "sequence_id"]))

    # c1 cannot be ranked, so it must resolve identically under both orders.
    # Before the fix it kept whichever heavy came first in the file.
    assert kept[0] == kept[1], f"row order decided c1's contig: {kept}"


# ------------------------------------------------------- config inheritance
# Six subject configs differed in two keys out of twenty-nine; everything that
# decides the science was copied into each. A setting added to five of six and
# forgotten in the sixth runs that subject on a different basis, silently.


def _write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return p


def test_a_child_config_inherits_and_overrides(tmp_path):
    from repseq.cli.pipeline import WorkflowConfig

    _write(tmp_path, "base.yml", """
run_type: bulk
input_type: fastq
clone_threshold: "0.15"
imgt_release: IMGT_release_A
nproc: 4
""")
    child = _write(tmp_path, "child.yml", """
extends: base.yml
run_id: subj01
nproc: 16
""")
    c = WorkflowConfig.from_yaml(child)
    assert c.run_id == "subj01"
    assert c.clone_threshold == "0.15"        # inherited
    assert c.imgt_release == "IMGT_release_A"  # inherited
    assert c.nproc == 16                       # child wins


def test_inherited_keys_count_as_explicitly_set(tmp_path):
    """_explicit_keys decides whether a default-override may fire.

    A key set in the shared basis is still the user asking for it; treating
    only the child's own keys as explicit would let the 10x auto-disable
    silently overrule a run_tigger the basis had set.
    """
    from repseq.cli.pipeline import WorkflowConfig

    _write(tmp_path, "base.yml", "run_type: bulk\ninput_type: fastq\nrun_tigger: true\n")
    child = _write(tmp_path, "child.yml", "extends: base.yml\nrun_id: s1\n")

    c = WorkflowConfig.from_yaml(child)
    assert "run_tigger" in c._explicit_keys
    assert "run_id" in c._explicit_keys


def test_preprocess_is_merged_one_level_deep(tmp_path):
    """Overriding sample_workers must not drop the primers with it."""
    from repseq.cli.pipeline import WorkflowConfig

    _write(tmp_path, "base.yml", """
run_type: bulk
input_type: fastq
preprocess:
  protocol: abseq
  primer_r1: /ref/p1.fasta
  sample_workers: 1
""")
    child = _write(tmp_path, "child.yml", """
extends: base.yml
run_id: s1
preprocess:
  sample_workers: 8
""")
    c = WorkflowConfig.from_yaml(child)
    assert c.preprocess["sample_workers"] == 8
    assert c.preprocess["primer_r1"] == "/ref/p1.fasta"
    assert c.preprocess["protocol"] == "abseq"


def test_a_circular_extends_is_an_error_not_a_hang(tmp_path):
    from repseq.cli.pipeline import WorkflowConfig

    _write(tmp_path, "a.yml", "extends: b.yml\nrun_id: s1\n")
    _write(tmp_path, "b.yml", "extends: a.yml\n")
    with pytest.raises(ValueError, match="circular extends"):
        WorkflowConfig.from_yaml(tmp_path / "a.yml")


def test_a_missing_parent_names_what_it_looked_for(tmp_path):
    from repseq.cli.pipeline import WorkflowConfig

    child = _write(tmp_path, "child.yml", "extends: nope.yml\nrun_id: s1\n")
    with pytest.raises(ValueError, match="does not exist"):
        WorkflowConfig.from_yaml(child)


def test_the_real_adto_configs_all_resolve_to_one_basis():
    """The six shipped configs must differ only in run_id and samplesheet."""
    import dataclasses
    import glob

    from repseq.cli.pipeline import WorkflowConfig

    files = sorted(glob.glob("pipeline_config_snu*_ownmab_v2.yml"))
    assert len(files) == 6, files
    seen = []
    for f in files:
        c = WorkflowConfig.from_yaml(f)
        d = dataclasses.asdict(c)
        for k in ("run_id", "samplesheet", "_explicit_keys", "_config_dir"):
            d.pop(k, None)
        seen.append(d)
    assert all(d == seen[0] for d in seen), "the six configs drifted apart"
