"""Regressions for error-handling defects found by review: exception paths
that made a failure look like success, or a partial result like a complete
one.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import pytest


def _load_fetch_imgt():
    spec = importlib.util.spec_from_file_location(
        "fetch_imgt", Path(__file__).resolve().parents[1] / "scripts" / "fetch_imgt.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# --- 1. cellranger_vdj.py: a failed sample must not exit 0 ------------------

def test_cellranger_failure_is_not_silently_ignored(tmp_path, monkeypatch):
    """Regression: check=False meant a non-zero cellranger exit was ignored,
    cleanup ran on the failed sample's (nonexistent) output, and the run
    ended by logging ALL DONE with exit code 0.
    """
    from repseq.cli import cellranger_vdj

    root = tmp_path
    proj = root / "proj"
    aux = proj / "aux"
    aux.mkdir(parents=True)
    (aux / "cr_list_bcr_proj.txt").write_text("sample1;fastq1\n")

    argv = [
        "cellranger_vdj.py", "-J", "proj", "-K", "bcr", "-T", str(root),
        "-L", "True", "-F", str(tmp_path), "-R", str(tmp_path / "ref"),
    ]
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.setattr(cellranger_vdj.shutil, "which", lambda x: "/usr/bin/cellranger")

    with mock.patch.object(cellranger_vdj.subprocess, "run") as run:
        run.return_value = mock.Mock(returncode=1, stdout="", stderr="")
        with pytest.raises(SystemExit):
            cellranger_vdj.main()


# --- 2. fetch_imgt.py: detection failure must not silently substitute a ----
#        hardcoded release

def test_fetch_current_release_raises_instead_of_hardcoded_fallback(monkeypatch):
    """Regression: any exception (network, HTML change, bug) fell back to a
    hardcoded DEFAULT_RELEASE, which had itself already turned out to be a
    mislabeled archive once (git history).
    """
    fetch_imgt = _load_fetch_imgt()

    def _boom(*a, **k):
        raise fetch_imgt.URLError("network unreachable")

    monkeypatch.setattr(fetch_imgt, "urlopen", _boom)
    with pytest.raises(RuntimeError):
        fetch_imgt.fetch_current_release()


# --- 3. diversity/stats_testing CLI: a missing -i pattern must not silently
#        drop out of the comparison

def test_diversity_cli_load_aborts_on_missing_input_by_default(tmp_path):
    from repseq.cli.diversity import _load

    present = tmp_path / "a.tsv"
    present.write_text("sequence_id\tclone_id\n1\tc1\n")
    with pytest.raises(SystemExit):
        _load([str(present), str(tmp_path / "typo_subject.tsv")])


def test_diversity_cli_load_skip_missing_proceeds(tmp_path):
    from repseq.cli.diversity import _load

    present = tmp_path / "a.tsv"
    present.write_text("sequence_id\tclone_id\n1\tc1\n")
    df = _load([str(present), str(tmp_path / "typo_subject.tsv")], skip_missing=True)
    assert len(df) == 1


def test_stats_testing_cli_load_aborts_on_missing_input_by_default(tmp_path):
    from repseq.cli.stats_testing import _load

    present = tmp_path / "a.tsv"
    present.write_text("sequence_id\tclone_id\n1\tc1\n")
    with pytest.raises(SystemExit):
        _load([str(present), str(tmp_path / "typo_subject.tsv")])


# --- 4/5/12. trees.py: narrower exceptions, visible failures, no ZeroDivisionError

def test_get_trees_empty_list_is_a_clean_noop():
    """Regression: get_trees([]) raised ZeroDivisionError (nproc // 0)."""
    from repseq.trees import get_trees
    assert get_trees([]) == []


def test_get_trees_rejects_bad_nproc():
    from repseq.trees import get_trees, CloneData
    with pytest.raises(ValueError):
        get_trees([CloneData(clone_id="c1", sequences={"a": "ACGT"}, germline="ACGT")], nproc=0)


def test_build_one_tree_propagates_unexpected_bugs():
    """Regression: `except Exception` turned a real programming bug (e.g. a
    KeyError from a code regression) into an indistinguishable "this clone
    failed to build" outcome.
    """
    from repseq.trees import _build_one_tree, CloneData

    clone = CloneData(clone_id="c1", sequences={"a": "ACGT"}, germline="ACGT")

    def _bug(*a, **k):
        raise KeyError("not a tree-building failure")

    with mock.patch("repseq.trees.build_parsimony", side_effect=_bug):
        with pytest.raises(KeyError):
            _build_one_tree((clone, "parsimony", None, 1, "/tmp/x", {}))


def test_build_one_tree_reports_expected_failures_as_a_result():
    from repseq.trees import _build_one_tree, CloneData, TreeBuildError

    clone = CloneData(clone_id="c1", sequences={"a": "ACGT"}, germline="ACGT")

    def _fail(*a, **k):
        raise TreeBuildError("igphyml not found")

    with mock.patch("repseq.trees.build_igphyml", side_effect=_fail):
        result = _build_one_tree((clone, "igphyml", None, 1, "/tmp/x", {}))
    assert result.status == "failed" and result.tree is None


def test_build_igphyml_raises_instead_of_silent_parsimony_fallback():
    """Regression: an IgPhyML stage failure silently substituted a parsimony
    tree, so a caller who explicitly asked for method="igphyml" could get a
    different method back with only a log line (easy to miss) as evidence.
    """
    from repseq.trees import build_igphyml, CloneData, TreeBuildError

    clone = CloneData(clone_id="c1", sequences={"a": "ACGT", "b": "ACGA"}, germline="ACGT")
    fake_result = mock.Mock(returncode=1, stderr="fatal error")
    with mock.patch("repseq.trees.shutil.which", return_value="/usr/bin/igphyml"):
        with mock.patch("repseq.trees.subprocess.run", return_value=fake_result):
            with pytest.raises(TreeBuildError):
                build_igphyml(clone, tmpdir="/tmp/nonexistent_repseq_test")


def test_build_igphyml_explicit_fallback_records_the_substitution(tmp_path):
    """fallback_method='parsimony' is still available, opt-in, and now
    visible on the returned tree's parameters.
    """
    # Force scipy's lazy submodule init (used by build_parsimony's fallback)
    # to happen now, outside the subprocess.run mock below -- scipy's first
    # import triggers its own internal `subprocess.run(["lscpu"], ...)` CPU
    # feature probe, which would otherwise pick up our fake igphyml result.
    import scipy.spatial.distance   # noqa: F401
    import scipy.cluster.hierarchy  # noqa: F401
    from repseq.trees import build_igphyml, CloneData

    clone = CloneData(clone_id="c1", sequences={"a": "ACGT", "b": "ACGA"}, germline="ACGT")
    fake_result = mock.Mock(returncode=1, stdout="", stderr="fatal error")
    with mock.patch("repseq.trees.shutil.which", return_value="/usr/bin/igphyml"):
        with mock.patch("repseq.trees.subprocess.run", return_value=fake_result):
            tree = build_igphyml(clone, tmpdir=str(tmp_path), fallback_method="parsimony")
    assert tree.parameters["requested_method"] == "igphyml"
    assert tree.parameters["actual_method"] == "upgma_parsimony"
    assert "fallback_reason" in tree.parameters


def test_get_trees_allow_partial_false_raises_but_keeps_successes():
    from repseq.trees import get_trees, CloneData, PartialTreeBuildError, TreeBuildError

    ok_clone = CloneData(clone_id="ok", sequences={"a": "ACGT", "b": "ACGA"}, germline="ACGT")
    bad_clone = CloneData(clone_id="bad", sequences={"a": "ACGT", "b": "ACGA"}, germline="ACGT")

    real_build_parsimony = __import__("repseq.trees", fromlist=["build_parsimony"]).build_parsimony

    def _maybe_fail(clone, tmpdir=None):
        if clone.clone_id == "bad":
            raise TreeBuildError("boom")  # an expected tree-building failure
        return real_build_parsimony(clone, tmpdir=tmpdir)

    with mock.patch("repseq.trees.build_parsimony", side_effect=_maybe_fail):
        # allow_partial=True (default): lenient, matches old behaviour.
        trees = get_trees([ok_clone, bad_clone], method="parsimony", nproc=1)
        assert len(trees) == 1 and trees[0].clone_id == "ok"

        # allow_partial=False: raises but the successful tree is recoverable.
        with pytest.raises(PartialTreeBuildError) as exc_info:
            get_trees([ok_clone, bad_clone], method="parsimony", nproc=1, allow_partial=False)
    err = exc_info.value
    assert len(err.trees) == 1 and err.trees[0].clone_id == "ok"
    assert len(err.failures) == 1 and err.failures[0].clone_id == "bad"


# --- 6. setup.py: a broken C-region download must not look like success ----

def test_c_region_setup_raises_on_download_failure(tmp_path):
    from repseq.cli.setup import _setup_c_region, CRegionSetupError

    with mock.patch("repseq.cli.setup.urlopen", side_effect=OSError("network down")):
        with pytest.raises(CRegionSetupError):
            _setup_c_region(tmp_path, igblast_share=None)


def test_c_region_setup_verifies_files_actually_landed(tmp_path):
    """Regression: tarfile.extractall() "succeeding" was taken as proof the
    DB exists; an archive whose layout changed could extract cleanly while
    producing no ncbi_human_c_genes* files at all.
    """
    import io
    import tarfile

    from repseq.cli.setup import _setup_c_region, CRegionSetupError

    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w") as tf:
        data = b"unrelated content"
        info = tarfile.TarInfo(name="unrelated_file.txt")
        info.size = len(data)
        tf.addfile(info, io.BytesIO(data))
    tar_bytes = buf.getvalue()

    # _setup_c_region calls urlopen(...).read() directly (no context manager).
    reader = mock.Mock()
    reader.read.return_value = tar_bytes
    with mock.patch("repseq.cli.setup.urlopen", return_value=reader):
        with pytest.raises(CRegionSetupError, match="no ncbi_human_c_genes"):
            _setup_c_region(tmp_path, igblast_share=None)


# --- 7. blastn/mmseqs: stderr must reach the exception message -------------

def test_isotype_blastn_failure_message_includes_stderr(tmp_path):
    from repseq import isotype

    df = pd.DataFrame({"sequence_id": ["s1"], "sequence": ["ACGT"]})
    fake_result = mock.Mock(returncode=2, stdout="", stderr="BLAST database error: corrupt")
    with mock.patch.object(isotype.shutil, "which", return_value="/usr/bin/blastn"):
        with mock.patch.object(isotype.subprocess, "run", return_value=fake_result):
            with pytest.raises(RuntimeError, match="corrupt"):
                isotype.assign_isotype_blastn(df, blastdb="fake_db")


# --- 8. isotype.py: clear, typed errors for bad input -----------------------

def test_isotype_missing_fasta_path_raises_file_not_found():
    from repseq import isotype
    with mock.patch.object(isotype.shutil, "which", return_value="/usr/bin/blastn"):
        with pytest.raises(FileNotFoundError):
            isotype.assign_isotype_blastn("/no/such/file.fasta", blastdb="fake_db")


def test_isotype_missing_columns_raise_value_error():
    from repseq import isotype
    df = pd.DataFrame({"sequence_id": ["s1"]})  # no "sequence" column
    with mock.patch.object(isotype.shutil, "which", return_value="/usr/bin/blastn"):
        with pytest.raises(ValueError, match="sequence"):
            isotype.assign_isotype_blastn(df, blastdb="fake_db")


def test_isotype_wrong_type_raises_type_error():
    from repseq import isotype
    with mock.patch.object(isotype.shutil, "which", return_value="/usr/bin/blastn"):
        with pytest.raises(TypeError):
            isotype.assign_isotype_blastn(12345, blastdb="fake_db")


# --- 9. demux.py: parser errors must not collapse into one generic message -

def test_parse_hashtag_missing_file_raises_file_not_found():
    from repseq.demux import parse_hashtag
    with pytest.raises(FileNotFoundError):
        parse_hashtag("/no/such/demux_file.tsv")


def test_parse_hashtag_rejects_single_column_result(tmp_path):
    """Regression: a 1-column read (wrong delimiter) still set df, so the
    real cause was masked by a later 'cannot auto-detect columns' error.
    """
    from repseq.demux import parse_hashtag

    f = tmp_path / "demux.txt"
    f.write_text("just_one_column_with_no_delimiter\nrow1\nrow2\n")
    with pytest.raises(ValueError, match="Could not parse"):
        parse_hashtag(f)


# --- 10. presto_cleanup.py: a scan error must gate --clean, not just log ---

def test_count_seqs_reports_error_instead_of_minus_one(tmp_path):
    from repseq.cli.presto_cleanup import count_seqs

    bad = tmp_path / "corrupt.fastq.gz"
    bad.write_bytes(b"not actually gzip data")
    n, error = count_seqs(bad)
    assert n == 0
    assert error is not None


def test_presto_cleanup_aborts_clean_on_scan_error(tmp_path, capsys):
    from repseq.cli.presto_cleanup import main

    sample_dir = tmp_path / "sample1"
    sample_dir.mkdir()
    (sample_dir / "corrupt-final_collapse-unique_atleast-2.fastq.gz").write_bytes(b"not gzip")

    with mock.patch("sys.argv", ["presto_cleanup.py", str(tmp_path), "--clean"]):
        with pytest.raises(SystemExit) as exc_info:
            main()
    assert exc_info.value.code == 1
    # The unreadable file must still exist -- cleanup must not have run.
    assert (sample_dir / "corrupt-final_collapse-unique_atleast-2.fastq.gz").exists()


# --- 11. distance.py: narrower KDE fallback, with the reason recorded ------

def test_density_threshold_records_fallback_reason():
    from repseq import distance

    rng = np.random.default_rng(0)
    arr = rng.uniform(0, 1, 50)
    with mock.patch.object(distance, "_ucv_bandwidth", side_effect=ValueError("degenerate")):
        result = distance.estimate_threshold(arr)
    assert result.used_histogram_fallback is True
    assert "degenerate" in result.fallback_reason


def test_density_threshold_unexpected_bug_is_not_relabeled_as_kde_failure():
    """A real programming bug in the KDE step (e.g. a NameError from a
    regression) must propagate, not be silently downgraded to the histogram
    fallback as if it were an expected numeric failure.
    """
    from repseq import distance

    rng = np.random.default_rng(0)
    arr = rng.uniform(0, 1, 50)
    with mock.patch.object(distance, "_ucv_bandwidth", side_effect=NameError("bug")):
        with pytest.raises(NameError):
            distance.estimate_threshold(arr)
