"""Tests for dominant-pair cell QC.

The scenarios mirror the cases the method is meant to separate: ambient VDJ
from an expanded clone, a genuine doublet, and an ambiguous middle ground.
"""

import pandas as pd
import pytest

from repseq.dominant_pair import (
    compare_with_strict,
    dominant_pair_qc,
    retention_by_celltype,
    second_heavy_diagnostics,
)


def contig(cell, locus, umi, junction="CARX", productive="TRUE", high_conf="TRUE"):
    return {
        "cell_id": cell,
        "locus": locus,
        "umi_count": umi,
        "junction_aa": junction,
        "productive": productive,
        "high_confidence": high_conf,
        "v_call": f"{locus}V1-1*01",
        "j_call": f"{locus}J1*01",
    }


def test_ambient_second_heavy_keeps_cell():
    """120/2 UMI heavy: the 2-UMI contig is background, the cell is real."""
    df = pd.DataFrame([
        contig("c1", "IGH", 120, "CAR_REAL"),
        contig("c1", "IGH", 2, "CAR_AMBIENT"),
        contig("c1", "IGK", 80, "CQQ_REAL"),
    ])
    pass_df, _, stats = dominant_pair_qc(df)

    assert stats.loc["c1", "dp_kept"]
    assert stats.loc["c1", "dp_call"] == "keep_ambient_removed"
    assert stats.loc["c1", "ambient_heavy"]
    assert not stats.loc["c1", "doublet_candidate"]
    # the representative receptor is the dominant pair, not the ambient contig
    assert set(pass_df["junction_aa"]) == {"CAR_REAL", "CQQ_REAL"}
    assert stats.loc["c1", "r_heavy"] == pytest.approx(2 / 120)


def test_two_strong_pairs_flagged_as_doublet():
    """45/40 heavy AND 38/32 light: two independent receptors."""
    df = pd.DataFrame([
        contig("c1", "IGH", 45, "CAR_A"),
        contig("c1", "IGH", 40, "CAR_B"),
        contig("c1", "IGK", 38, "CQQ_A"),
        contig("c1", "IGL", 32, "CQQ_B"),
    ])
    _, _, stats = dominant_pair_qc(df)

    assert stats.loc["c1", "doublet_candidate"]
    assert stats.loc["c1", "dp_call"] == "doublet_candidate"
    # flagged but retained by default -- removal is opt-in
    assert stats.loc["c1", "dp_kept"]


def test_doublet_dropped_when_requested():
    df = pd.DataFrame([
        contig("c1", "IGH", 45, "CAR_A"),
        contig("c1", "IGH", 40, "CAR_B"),
        contig("c1", "IGK", 38, "CQQ_A"),
        contig("c1", "IGL", 32, "CQQ_B"),
    ])
    pass_df, fail_df, stats = dominant_pair_qc(df, drop_doublets=True)

    assert not stats.loc["c1", "dp_kept"]
    assert pass_df.empty
    assert set(fail_df["dp_reason"]) == {"doublet_candidate"}


def test_strong_extra_heavy_alone_is_not_a_doublet():
    """A doublet needs a second pair; a lone strong heavy stays ambiguous."""
    df = pd.DataFrame([
        contig("c1", "IGH", 40, "CAR_A"),
        contig("c1", "IGH", 30, "CAR_B"),
        contig("c1", "IGK", 32, "CQQ_A"),
    ])
    _, _, stats = dominant_pair_qc(df)

    assert not stats.loc["c1", "doublet_candidate"]
    assert stats.loc["c1", "dp_call"] == "keep_flagged"
    assert stats.loc["c1", "dp_kept"]


def test_recurrent_second_heavy_is_ambient_even_when_abundant():
    """A second heavy shared with an expanded clone is contamination, not a cell.

    The extra chain would clear the ratio test on its own, but it is the primary
    receptor of many other cells, which is what ambient VDJ looks like.
    """
    rows = []
    # 12 plasma cells all carrying the same expanded heavy chain
    for i in range(12):
        rows.append(contig(f"pc{i}", "IGH", 200, "CAR_EXPANDED"))
        rows.append(contig(f"pc{i}", "IGK", 150, f"CQQ_PC{i}"))
    # a memory B cell that also picked up the expanded chain, strongly
    rows.append(contig("mem", "IGH", 35, "CAR_MEM"))
    rows.append(contig("mem", "IGH", 25, "CAR_EXPANDED"))
    rows.append(contig("mem", "IGK", 28, "CQQ_MEM"))

    pass_df, _, stats = dominant_pair_qc(pd.DataFrame(rows), recurrence_min_cells=10)

    assert stats.loc["mem", "second_heavy_recurrent"]
    assert stats.loc["mem", "second_heavy_recurrence_cells"] == 12
    assert stats.loc["mem", "ambient_heavy"]
    assert not stats.loc["mem", "doublet_candidate"]
    kept_mem = pass_df[pass_df["cell_id"] == "mem"]
    assert set(kept_mem["junction_aa"]) == {"CAR_MEM", "CQQ_MEM"}


def test_non_productive_and_low_confidence_contigs_excluded():
    df = pd.DataFrame([
        contig("c1", "IGH", 500, "CAR_JUNK", productive="FALSE"),
        contig("c1", "IGH", 300, "CAR_LOWCONF", high_conf="FALSE"),
        contig("c1", "IGH", 30, "CAR_REAL"),
        contig("c1", "IGK", 25, "CQQ_REAL"),
    ])
    pass_df, _, stats = dominant_pair_qc(df)

    assert stats.loc["c1", "n_heavy"] == 1
    assert stats.loc["c1", "dp_call"] == "keep"
    assert set(pass_df["junction_aa"]) == {"CAR_REAL", "CQQ_REAL"}


def test_missing_flag_columns_treated_as_usable():
    """Inputs without Cell Ranger's flags must not silently empty out."""
    df = pd.DataFrame([
        {"cell_id": "c1", "locus": "IGH", "umi_count": 10, "junction_aa": "CAR"},
        {"cell_id": "c1", "locus": "IGK", "umi_count": 8, "junction_aa": "CQQ"},
    ])
    pass_df, _, stats = dominant_pair_qc(df)

    assert stats.loc["c1", "dp_call"] == "keep"
    assert len(pass_df) == 2


def test_orphan_heavy_handling():
    df = pd.DataFrame([contig("c1", "IGH", 30, "CAR")])

    _, _, strict = dominant_pair_qc(df)
    assert strict.loc["c1", "dp_call"] == "no_light"
    assert not strict.loc["c1", "dp_kept"]

    _, _, loose = dominant_pair_qc(df, require_light=False)
    assert loose.loc["c1", "dp_kept"]


def test_missing_column_raises_by_default():
    df = pd.DataFrame([{"barcode": "c1", "locus": "IGH", "umi_count": 5}])
    with pytest.raises(ValueError, match="cell_id"):
        dominant_pair_qc(df)


def test_missing_column_returns_input_unchanged_when_skipped():
    df = pd.DataFrame([{"barcode": "c1", "locus": "IGH", "umi_count": 5}])
    pass_df, fail_df, stats = dominant_pair_qc(df, skip_cell_qc=True)

    assert len(pass_df) == 1
    assert fail_df.empty
    assert stats.empty


def test_plasma_cell_retention_gain_versus_strict():
    """The bias this method exists to remove, measured end to end."""
    rows = []
    # naive B cells: clean single pairs, both methods keep them
    for i in range(10):
        rows.append(contig(f"nv{i}", "IGH", 30, f"CAR_NV{i}"))
        rows.append(contig(f"nv{i}", "IGK", 25, f"CQQ_NV{i}"))
    # plasma cells: real pair plus 1-UMI ambient heavy from the expanded clone
    for i in range(10):
        rows.append(contig(f"pc{i}", "IGH", 300, "CAR_EXPANDED"))
        rows.append(contig(f"pc{i}", "IGH", 1, "CAR_LEAK"))
        rows.append(contig(f"pc{i}", "IGK", 200, f"CQQ_PC{i}"))
    df = pd.DataFrame(rows)

    _, _, stats, strict_kept = compare_with_strict(df)
    celltype = pd.Series(
        {**{f"nv{i}": "Naive" for i in range(10)},
         **{f"pc{i}": "Plasma" for i in range(10)}}
    )
    table = retention_by_celltype(stats, celltype, strict_kept=strict_kept)

    # strict 1H1L discards every plasma cell over a 1-UMI contig
    assert table.loc["Plasma", "strict_1H1L_retention"] == 0.0
    assert table.loc["Plasma", "dominant_pair_retention"] == 1.0
    # naive cells are unaffected, so the difference is specific to plasma cells
    assert table.loc["Naive", "strict_1H1L_retention"] == 1.0
    assert table.loc["Naive", "retention_gain"] == 0.0
    assert table.loc["Plasma", "retention_gain"] == 1.0


def test_second_heavy_diagnostics_summarises_multi_heavy_cells():
    rows = []
    for i in range(5):
        rows.append(contig(f"c{i}", "IGH", 100, f"CAR_{i}"))
        rows.append(contig(f"c{i}", "IGH", 2, "CAR_BG"))
        rows.append(contig(f"c{i}", "IGK", 80, f"CQQ_{i}"))
    rows.append(contig("clean", "IGH", 50, "CAR_C"))
    rows.append(contig("clean", "IGK", 40, "CQQ_C"))

    _, _, stats = dominant_pair_qc(pd.DataFrame(rows))
    diag = second_heavy_diagnostics(stats)

    assert diag["n_multi_heavy"] == 5
    assert diag["umi_distribution"]["cells"].sum() == 5
    assert diag["ratio_distribution"]["cells"].sum() == 5
    assert diag["recurrence"].loc["second_heavy_private", "cells"] == 5


def test_diagnostics_on_dataset_without_multi_heavy():
    df = pd.DataFrame([contig("c1", "IGH", 10), contig("c1", "IGK", 8)])
    _, _, stats = dominant_pair_qc(df)
    diag = second_heavy_diagnostics(stats)
    assert diag["n_multi_heavy"] == 0


# --- pipeline wiring -------------------------------------------------------

def test_pipeline_defaults_to_chain_count():
    """The new method is opt-in; existing runs must be unaffected."""
    from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow

    cmd = BCRWorkflow(WorkflowConfig())._annotate_cmd("10x")
    assert "--cell-qc-method" in cmd
    assert cmd[cmd.index("--cell-qc-method") + 1] == "chain_count"
    # no dominant-pair thresholds leak into a chain_count run
    assert not [x for x in cmd if x.startswith("--dp-")]


def test_pipeline_forwards_only_configured_thresholds():
    """Unset thresholds stay with repseq.dominant_pair, not a stale copy."""
    from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow

    cfg = WorkflowConfig()
    cfg.cell_qc_method = "dominant_pair"
    cfg.dp_ambient_ratio = 0.15
    cfg.dp_drop_doublets = True
    cmd = BCRWorkflow(cfg)._annotate_cmd("10x")

    assert cmd[cmd.index("--cell-qc-method") + 1] == "dominant_pair"
    assert cmd[cmd.index("--dp-ambient-ratio") + 1] == "0.15"
    assert cmd[cmd.index("--dp-drop-doublets") + 1] == "true"
    assert "--dp-doublet-ratio" not in cmd
    assert "--dp-recurrence-min-cells" not in cmd


def test_annotate_cli_accepts_dominant_pair_flags():
    from repseq.cli.annotate import parse_args

    required = []
    for flag in ("--project-id", "--run-type", "--annotator", "--top-dir",
                 "--bool-ig", "--bool-mk", "--bool-qc", "--bool-sp",
                 "--path-igdata", "--path-igblastn", "--path-refs",
                 "--ig-organism", "--ig-seqtype", "--ig-vdb", "--ig-ddb",
                 "--ig-jdb", "--bool-align-c", "--ig-cdb", "--ig-format",
                 "--mk-10x", "--mk-format", "--path-qc-wrapper",
                 "--path-qc-helper"):
        required += [flag, "x"]
    required += ["--nproc", "1"]

    assert parse_args(required).cell_qc_method == "chain_count"

    args = parse_args(required + ["--cell-qc-method", "dominant_pair",
                                  "--dp-ambient-ratio", "0.15"])
    assert args.cell_qc_method == "dominant_pair"
    assert args.dp_ambient_ratio == 0.15
    assert args.dp_doublet_ratio is None


# --- reuse safety ----------------------------------------------------------

def _annotate_args(**overrides):
    from repseq.cli.annotate import parse_args

    required = []
    for flag in ("--project-id", "--run-type", "--annotator", "--top-dir",
                 "--bool-ig", "--bool-mk", "--bool-qc", "--bool-sp",
                 "--path-igdata", "--path-igblastn", "--path-refs",
                 "--ig-organism", "--ig-seqtype", "--ig-vdb", "--ig-ddb",
                 "--ig-jdb", "--bool-align-c", "--ig-cdb", "--ig-format",
                 "--mk-10x", "--mk-format", "--path-qc-wrapper",
                 "--path-qc-helper"):
        required += [flag, "x"]
    required += ["--nproc", "1"]
    for flag, val in overrides.items():
        required += [flag, val]
    return parse_args(required)


def test_fingerprint_detects_changed_cell_qc_method(tmp_path):
    """The failure mode the fingerprint exists to stop."""
    from repseq.cli.annotate import (
        annotate_fingerprint, fingerprint_diff, fingerprint_hash,
    )

    src = tmp_path / "in.fasta"
    src.write_text(">a\nACGT\n")

    before = annotate_fingerprint(_annotate_args(), src)
    after = annotate_fingerprint(
        _annotate_args(**{"--cell-qc-method": "dominant_pair"}), src)

    assert fingerprint_hash(before) != fingerprint_hash(after)
    assert any("cell_qc_method" in line for line in fingerprint_diff(before, after))


def test_fingerprint_detects_changed_threshold_and_reference(tmp_path):
    from repseq.cli.annotate import annotate_fingerprint, fingerprint_hash

    src = tmp_path / "in.fasta"
    src.write_text(">a\nACGT\n")
    base = _annotate_args(**{"--cell-qc-method": "dominant_pair"})

    tweaked = _annotate_args(**{"--cell-qc-method": "dominant_pair",
                                "--dp-ambient-ratio": "0.2"})
    assert fingerprint_hash(annotate_fingerprint(base, src)) != \
        fingerprint_hash(annotate_fingerprint(tweaked, src))

    other_ref = _annotate_args(**{"--cell-qc-method": "dominant_pair",
                                  "--ig-vdb": "other_reference"})
    assert fingerprint_hash(annotate_fingerprint(base, src)) != \
        fingerprint_hash(annotate_fingerprint(other_ref, src))


def test_fingerprint_ignores_nproc(tmp_path):
    """Parallelism cannot change the result, so it must not force a re-run."""
    from repseq.cli.annotate import annotate_fingerprint, fingerprint_hash

    src = tmp_path / "in.fasta"
    src.write_text(">a\nACGT\n")
    a = _annotate_args()
    b = _annotate_args()
    b.nproc = 16
    assert fingerprint_hash(annotate_fingerprint(a, src)) == \
        fingerprint_hash(annotate_fingerprint(b, src))


def test_fingerprint_detects_changed_input_file(tmp_path):
    from repseq.cli.annotate import annotate_fingerprint, fingerprint_hash

    src = tmp_path / "in.fasta"
    src.write_text(">a\nACGT\n")
    before = fingerprint_hash(annotate_fingerprint(_annotate_args(), src))
    src.write_text(">a\nACGT\n>b\nTTTT\n")
    after = fingerprint_hash(annotate_fingerprint(_annotate_args(), src))
    assert before != after


def test_fingerprint_roundtrip_and_missing_file(tmp_path):
    from repseq.cli.annotate import (
        annotate_fingerprint, fingerprint_hash, read_fingerprint, write_fingerprint,
    )

    src = tmp_path / "in.fasta"
    src.write_text(">a\nACGT\n")
    params = annotate_fingerprint(_annotate_args(), src)
    fp = tmp_path / "sample_annotate-params.json"

    assert read_fingerprint(fp) is None          # nothing recorded yet -> re-run
    write_fingerprint(fp, params)
    assert read_fingerprint(fp)["hash"] == fingerprint_hash(params)


def test_fingerprint_detects_same_size_different_content(tmp_path):
    """Regression: path + byte size only, so a same-size file swap at the
    same path (e.g. an upstream step re-run with different sequences) went
    undetected -- the cache reused a stale result for genuinely new data.
    """
    from repseq.cli.annotate import annotate_fingerprint, fingerprint_hash

    src = tmp_path / "in.fasta"
    src.write_text(">seq1\nACGTACGTAC\n")
    before = fingerprint_hash(annotate_fingerprint(_annotate_args(), src))

    src.write_text(">seq2\nTTTTTTTTTT\n")  # same byte length, different content
    assert src.stat().st_size == len(">seq1\nACGTACGTAC\n")
    after = fingerprint_hash(annotate_fingerprint(_annotate_args(), src))

    assert before != after


def test_fingerprint_includes_code_version(tmp_path):
    """Regression: the fingerprint had no signal for "the code itself
    changed" -- only CLI args and the input file -- so a bug fix with no
    matching arg change left old cached output looking perfectly valid.
    """
    from repseq.cli.annotate import annotate_fingerprint

    src = tmp_path / "in.fasta"
    src.write_text(">a\nACGT\n")
    params = annotate_fingerprint(_annotate_args(), src)
    assert params.get("_code_version")


def test_fingerprint_corrupt_file_forces_rerun(tmp_path):
    from repseq.cli.annotate import read_fingerprint

    fp = tmp_path / "sample_annotate-params.json"
    fp.write_text("not json")
    assert read_fingerprint(fp) is None          # corrupt -> re-run, not crash


# --- annotate input selection ----------------------------------------------

def test_annotate_input_does_not_depend_on_what_is_on_disk(tmp_path):
    """Regression: the CSV is written before pRESTO runs.

    Choosing by file existence made a fresh run fall back to the unfiltered
    FASTA while a re-run of the same config picked the atleast-2 subset, so the
    same config analysed a different set of sequences depending on whether the
    run had been executed before.
    """
    from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow

    cfg = WorkflowConfig()
    cfg.dataset_root = tmp_path
    cfg.run_id = "r"
    wf = BCRWorkflow(cfg)
    row = {"sample_id": "S1"}

    before = wf._annotate_csv_row(row, "fastq")

    # Materialise both candidate files, as a completed preprocess would.
    presto = cfg.data_dir() / "presto" / "S1"
    presto.mkdir(parents=True, exist_ok=True)
    (presto / "S1-final_collapse-unique.fasta").write_text(">a\nACGT\n")
    (presto / "S1-final_collapse-unique_atleast-2.fasta").write_text(">a\nACGT\n")

    assert wf._annotate_csv_row(row, "fastq") == before


def test_presto_min_reads_selects_the_input():
    from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow

    cfg = WorkflowConfig()
    assert cfg.presto_min_reads == 2
    row = {"sample_id": "S1"}

    path = BCRWorkflow(cfg)._annotate_csv_row(row, "fastq")[1]
    assert path.endswith("S1-final_collapse-unique_atleast-2.fasta")

    cfg.presto_min_reads = 1
    path = BCRWorkflow(cfg)._annotate_csv_row(row, "fastq")[1]
    assert path.endswith("S1-final_collapse-unique.fasta")
