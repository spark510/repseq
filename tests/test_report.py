"""Tests for repseq.report: self-contained HTML pipeline-run summary.

Builds a small synthetic AIRR-like combined mutation table plus a fake run
directory structure (real repseq run layout, see repseq/report.py's module
docstring) under tempfile.mkdtemp(), then checks build_run_report(...)
completes and produces a real, non-trivial HTML report -- including the
graceful-degradation path for partial/malformed runs.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from repseq.report import build_run_report

# A known-good 60nt IGHV-like germline/observed pair (also used by
# tests/test_baseline.py) -- guarantees calc_baseline() actually returns a
# real PDF for these rows instead of None, so the BASELINe code path is
# exercised for real rather than just "not available".
GERM = "GAGGTGCAGCTGGTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTC"
OBS1 = "GAGGTGCAGCTGGTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGCGTCCCTGAGACTC"
OBS2 = "GAGGTGCAGCTGGTGGAGTCTGGGGGAGGCTTGGTACAACCTGGGGCGTCCCTGAGACTC"


def _make_combined_df(n_per_clone: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(0)
    clones = ["clone1", "clone2", "clone3"]
    subjects = ["subjA", "subjA", "subjB"]
    samples = ["sampleA1", "sampleA2", "sampleB1"]
    v_calls = ["IGHV1-2*02", "IGHV3-23*01", "IGHV4-34*01"]
    j_calls = ["IGHJ4*02", "IGHJ6*02", "IGHJ3*02"]
    c_calls = ["IGHM", "IGHG1", "IGHA1"]
    obs_choices = [GERM, OBS1, OBS2]

    rows = []
    seq_i = 0
    for ci, clone in enumerate(clones):
        for k in range(n_per_clone):
            rows.append({
                "subject_id": subjects[ci],
                "sample_id": samples[ci],
                "sequence_id": f"seq{seq_i}",
                "clone_id": clone,
                "v_call": v_calls[ci],
                "j_call": j_calls[ci],
                "c_call": c_calls[ci],
                "germline_alignment": GERM,
                "sequence_alignment": obs_choices[k % len(obs_choices)],
                "nuc_RS_freq_1_60": float(rng.uniform(0.0, 0.1)),
                "aa_R_freq_1_60": float(rng.uniform(0.0, 0.1)),
            })
            seq_i += 1
    return pd.DataFrame(rows)


def _write_tsv(path: Path, n_rows: int) -> None:
    tiny = pd.DataFrame({
        "sequence_id": [f"s{i}" for i in range(n_rows)],
        "sequence": ["ACGT"] * n_rows,
    })
    tiny.to_csv(path, sep="\t", index=False)


def _build_run_dir(tmp_path: Path, df: pd.DataFrame) -> Path:
    """A fake but real-shaped run dir: {run_dir}/data/{stage}/... """
    run_dir = tmp_path / "run_test"
    data_dir = run_dir / "data"

    combined_dir = data_dir / "combined"
    combined_dir.mkdir(parents=True)
    df.to_csv(combined_dir / "mu_freq_heavy_all_subjects.csv", index=False)

    # annotate stage: real layout is data/annotate_{run_type}/{sample_id}/...
    annotate_dir = data_dir / "annotate_bulk"
    for sample in df["sample_id"].unique():
        sdir = annotate_dir / sample
        sdir.mkdir(parents=True)
        n = int((df["sample_id"] == sample).sum())
        _write_tsv(sdir / f"{sample}_db-pass.tsv", n + 2)
        _write_tsv(sdir / f"{sample}_qc-pass.tsv", n)

    # mutation stage: data/mutation/mu_freq_{chain}_{subject}.tsv
    mutation_dir = data_dir / "mutation"
    mutation_dir.mkdir(parents=True)
    for subject in df["subject_id"].unique():
        n = int((df["subject_id"] == subject).sum())
        _write_tsv(mutation_dir / f"mu_freq_heavy__{subject}.tsv", n)

    return run_dir


class TestBuildRunReportHappyPath:
    def test_completes_and_writes_nontrivial_html(self, tmp_path):
        df = _make_combined_df()
        run_dir = _build_run_dir(tmp_path, df)
        out_html = run_dir / "report.html"

        build_run_report(run_dir, out_html)

        assert out_html.exists()
        assert out_html.stat().st_size > 1024

    def test_contains_expected_section_headers(self, tmp_path):
        df = _make_combined_df()
        run_dir = _build_run_dir(tmp_path, df)
        out_html = run_dir / "report.html"

        build_run_report(run_dir, out_html)
        html = out_html.read_text(encoding="utf-8")

        for expected in ("Pipeline Funnel", "Repertoire Summary", "Somatic Hypermutation"):
            assert expected in html

    def test_embeds_at_least_one_plot(self, tmp_path):
        df = _make_combined_df()
        run_dir = _build_run_dir(tmp_path, df)
        out_html = run_dir / "report.html"

        build_run_report(run_dir, out_html)
        html = out_html.read_text(encoding="utf-8")

        assert "data:image/png;base64," in html

    def test_funnel_reflects_per_sample_and_per_subject_detail(self, tmp_path):
        df = _make_combined_df()
        run_dir = _build_run_dir(tmp_path, df)
        out_html = run_dir / "report.html"

        build_run_report(run_dir, out_html)
        html = out_html.read_text(encoding="utf-8")

        # per-sample annotate detail
        assert "sampleA1" in html
        assert "sampleB1" in html
        # per-subject mutation detail (stem after "mu_freq_")
        assert "subjA" in html

    def test_baseline_table_present_with_real_mutations(self, tmp_path):
        # Enough rows with real, previously-validated germline/observed pairs
        # that calc_baseline() returns actual PDFs -- so this should produce
        # a real BASELINe table, not a "not available" note.
        df = _make_combined_df(n_per_clone=8)
        run_dir = _build_run_dir(tmp_path, df)
        out_html = run_dir / "report.html"

        build_run_report(run_dir, out_html)
        html = out_html.read_text(encoding="utf-8")

        assert "BASELINe selection strength" in html
        assert "sigma_mean" in html

    def test_custom_run_id_and_limits_do_not_raise(self, tmp_path):
        df = _make_combined_df()
        run_dir = _build_run_dir(tmp_path, df)
        out_html = run_dir / "custom_report.html"

        build_run_report(run_dir, out_html, run_id="my-custom-run",
                          baseline_max_rows=5, top_n_genes=2)

        assert out_html.exists()
        html = out_html.read_text(encoding="utf-8")
        assert "my-custom-run" in html


class TestGracefulDegradation:
    def test_missing_run_dir_contents_still_produces_report(self, tmp_path):
        # No data/ directory at all -- e.g. a run that was configured but
        # never started.
        run_dir = tmp_path / "empty_run"
        run_dir.mkdir()
        out_html = run_dir / "report.html"

        build_run_report(run_dir, out_html)

        assert out_html.exists()
        html = out_html.read_text(encoding="utf-8")
        assert "Pipeline Funnel" in html
        assert "Somatic Hypermutation" in html
        assert "not available" in html.lower()
        # No plots should have been fabricated from nothing.
        assert "data:image/png;base64," not in html

    def test_partial_pipeline_run_stop_after_partition(self, tmp_path):
        # Only the annotate stage ran (e.g. --stop-after partition before
        # partition itself produced output) -- no mutation/combined table yet.
        run_dir = tmp_path / "partial_run"
        annotate_dir = run_dir / "data" / "annotate_bulk" / "sampleX"
        annotate_dir.mkdir(parents=True)
        _write_tsv(annotate_dir / "sampleX_db-pass.tsv", 10)
        _write_tsv(annotate_dir / "sampleX_qc-pass.tsv", 8)
        out_html = run_dir / "report.html"

        build_run_report(run_dir, out_html)

        assert out_html.exists()
        html = out_html.read_text(encoding="utf-8")
        assert "sampleX" in html
        assert "Repertoire Summary" in html
        assert "Somatic Hypermutation" in html
        assert "not available" in html.lower()

    def test_sparse_combined_table_missing_columns(self, tmp_path):
        # A combined table missing clone_id / c_call / alignment columns
        # entirely -- every downstream section should degrade to a note
        # rather than raising.
        run_dir = tmp_path / "sparse_run"
        combined_dir = run_dir / "data" / "combined"
        combined_dir.mkdir(parents=True)
        sparse = pd.DataFrame({
            "subject_id": ["s1", "s1", "s2"],
            "sample_id": ["a", "a", "b"],
            "sequence_id": ["x1", "x2", "x3"],
            "v_call": ["IGHV1-2*01", None, "IGHV3-23*01"],
        })
        sparse.to_csv(combined_dir / "mu_freq_heavy_all_subjects.csv", index=False)
        out_html = run_dir / "report.html"

        build_run_report(run_dir, out_html)

        assert out_html.exists()
        html = out_html.read_text(encoding="utf-8")
        assert "not available" in html.lower()
        assert "BASELINe" in html

    def test_empty_dataframe_does_not_raise(self, tmp_path):
        run_dir = tmp_path / "truly_empty"
        combined_dir = run_dir / "data" / "combined"
        combined_dir.mkdir(parents=True)
        pd.DataFrame(columns=["subject_id", "sample_id", "sequence_id"]).to_csv(
            combined_dir / "mu_freq_heavy_all_subjects.csv", index=False)
        out_html = run_dir / "report.html"

        build_run_report(run_dir, out_html)

        assert out_html.exists()
        assert out_html.stat().st_size > 512
