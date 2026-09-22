"""Preprocess must not delete reusable pRESTO output before recomputing it.

process_one_sample() rmtree()s a sample's output folder as its first act, so a
re-run destroys the previous result before producing anything. These runs
routinely point data/presto at an archived copy shared with other runs, which
makes that deletion reach the archive.
"""

import argparse
from pathlib import Path

import pytest

from repseq.cli.annotate import write_fingerprint
from repseq.cli.bulk_abseq import (
    PRESTO_FINGERPRINT_SUFFIX,
    presto_fingerprint,
    process_one_sample,
)

SAMPLE = "S1"


def _args(**over):
    base = dict(skip_existing="TRUE", nproc=1, sample_workers=1, top_dir="/t",
                samplesheet=None, project_id="p", coord="illumina",
                mp_uidlen=17, cs_keep="false", fs_qual=20)
    base.update(over)
    return argparse.Namespace(**base)


def _finished_output(outdir: Path, args, r1: Path, r2: Path):
    """A complete, fingerprinted pRESTO result for SAMPLE."""
    outdir.mkdir(parents=True, exist_ok=True)
    for name in (
        f"{SAMPLE}-final_collapse-unique_atleast-2.fasta",
        f"{SAMPLE}-final_collapse-unique_atleast-2.fastq.gz",
        f"{SAMPLE}-final_collapse-unique.fasta",
        f"{SAMPLE}-final_total.fastq.gz",
    ):
        (outdir / name).write_text("kept")
    write_fingerprint(outdir / f"{SAMPLE}{PRESTO_FINGERPRINT_SUFFIX}",
                      presto_fingerprint(args, r1, r2))


def _run(tmp_path, args, monkeypatch):
    """Call process_one_sample with pRESTO itself stubbed out."""
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    # Only seed reads the caller has not written. Overwriting them here threw
    # away the "same size, different bases" setup a caller had just built, so
    # the recompute it observed was driven by a size change and the test could
    # not tell a content hash from a size check at all.
    if not r1.exists():
        r1.write_text("@r1")
    if not r2.exists():
        r2.write_text("@r2")

    ran = []

    def fake_presto(**kw):
        # The real one creates its output directory; the fingerprint is
        # written into it afterwards.
        Path(kw["outdir"]).mkdir(parents=True, exist_ok=True)
        ran.append(kw)

    monkeypatch.setattr("repseq.cli.bulk_abseq.run_presto_abseq", fake_presto)
    monkeypatch.setattr("repseq.cli.bulk_abseq.fastq_to_fasta",
                        lambda *a, **k: None)

    pa = tmp_path / "run" / "presto"
    pa.parent.mkdir(parents=True, exist_ok=True)
    process_one_sample(
        1, SAMPLE, raw, r1.name, r2.name,
        path_log=tmp_path / "log.txt", path_aux=tmp_path,
        path_output_pr=tmp_path / "pr", path_output_pa=pa,
        path_run_root=tmp_path / "run",
        run_phix=False, phix_exists=False, run_presto=True,
        primer_r1=tmp_path / "p1", primer_r2=tmp_path / "p2",
        path_ic=tmp_path / "ic", ref_v=tmp_path / "v", script_q2a=None,
        args=args,
    )
    return pa / SAMPLE, ran, (r1, r2)


def test_unchanged_sample_is_reused_not_deleted(tmp_path, monkeypatch):
    args = _args()
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")
    _finished_output(tmp_path / "run" / "presto" / SAMPLE, args, r1, r2)

    outdir, ran, _ = _run(tmp_path, args, monkeypatch)

    assert ran == [], "pRESTO re-ran on unchanged input"
    kept = outdir / f"{SAMPLE}-final_collapse-unique_atleast-2.fasta"
    assert kept.read_text() == "kept", "existing output was deleted"


def test_changed_reads_force_a_recompute(tmp_path, monkeypatch):
    """Same filename, different content -- a resequenced sample must not reuse."""
    args = _args()
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@old")
    r2.write_text("@r2")
    _finished_output(tmp_path / "run" / "presto" / SAMPLE, args, r1, r2)
    r1.write_text("@new")  # same size, different bases

    _, ran, _ = _run(tmp_path, args, monkeypatch)
    assert len(ran) == 1


def test_changed_parameter_forces_a_recompute(tmp_path, monkeypatch):
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")
    _finished_output(tmp_path / "run" / "presto" / SAMPLE, _args(mp_uidlen=17), r1, r2)

    _, ran, _ = _run(tmp_path, _args(mp_uidlen=15), monkeypatch)
    assert len(ran) == 1


def test_incomplete_output_is_not_reused(tmp_path, monkeypatch):
    """Only some of the required files present -- an interrupted run.

    This never reaches the fingerprint check: the missing-output branch
    answers first. The fingerprint-absent case is a different path and is
    covered separately below.
    """
    args = _args()
    outdir = tmp_path / "run" / "presto" / SAMPLE
    outdir.mkdir(parents=True)
    (outdir / f"{SAMPLE}-final_collapse-unique_atleast-2.fasta").write_text("x")

    _, ran, _ = _run(tmp_path, args, monkeypatch)
    assert len(ran) == 1


def test_reuse_survives_a_different_run_id(tmp_path, monkeypatch):
    """Sharing one presto copy between runs is the point of the symlink.

    Keying reuse on project_id would make every shared-copy run a cache miss --
    and a miss here deletes the copy the other runs are pointing at.
    """
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")
    _finished_output(tmp_path / "run" / "presto" / SAMPLE, _args(project_id="run_a"), r1, r2)

    outdir, ran, _ = _run(tmp_path, _args(project_id="run_b"), monkeypatch)
    assert ran == []
    assert (outdir / f"{SAMPLE}-final_collapse-unique_atleast-2.fasta").read_text() == "kept"


def test_skip_existing_off_still_recomputes(tmp_path, monkeypatch):
    """The guard is opt-in at the CLI; the old behaviour stays reachable."""
    args = _args(skip_existing="FALSE")
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")
    _finished_output(tmp_path / "run" / "presto" / SAMPLE, _args(), r1, r2)

    _, ran, _ = _run(tmp_path, args, monkeypatch)
    assert len(ran) == 1


# ------------------------------------------------------- writes that escape
# The symlink case that actually destroyed an archive: data/presto pointed at
# another run's copy, so "delete and regenerate" reached across into it.


def _shared_layout(tmp_path, args, *, link_root=True):
    """A run whose presto dir (or one sample of it) lives in an archive."""
    archive = tmp_path / "archive" / "presto"
    (archive / SAMPLE).mkdir(parents=True)
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")
    _finished_output(archive / SAMPLE, args, r1, r2)

    pa = tmp_path / "run" / "presto"
    pa.parent.mkdir(parents=True, exist_ok=True)
    if link_root:
        pa.symlink_to(archive)
    else:
        pa.mkdir()
        (pa / SAMPLE).symlink_to(archive / SAMPLE)
    return archive, (r1, r2)


@pytest.mark.parametrize("link_root", [True, False])
def test_recompute_through_a_symlink_is_refused(tmp_path, monkeypatch, link_root):
    """Changed parameters would normally justify deleting -- not here.

    The output is not this run's to delete: every run pointing at the archive
    loses it, and the run that does the deleting cannot tell from the path.
    """
    _shared_layout(tmp_path, _args(mp_uidlen=17), link_root=link_root)

    with pytest.raises(SystemExit) as exc:
        _run(tmp_path, _args(mp_uidlen=15), monkeypatch)

    assert "outside this run's own directory" in str(exc.value)
    kept = tmp_path / "archive" / "presto" / SAMPLE / \
        f"{SAMPLE}-final_collapse-unique_atleast-2.fasta"
    assert kept.read_text() == "kept", "archived output was deleted anyway"


def test_reuse_through_a_symlink_is_still_allowed(tmp_path, monkeypatch):
    """Sharing a copy is the normal case -- only *destroying* it is guarded."""
    _shared_layout(tmp_path, _args())

    _, ran, _ = _run(tmp_path, _args(), monkeypatch)
    assert ran == []


def test_external_delete_is_possible_when_asked_for(tmp_path, monkeypatch):
    """An explicit opt-in stays available for a deliberate archive refresh."""
    _shared_layout(tmp_path, _args(mp_uidlen=17))

    _, ran, _ = _run(
        tmp_path,
        _args(mp_uidlen=15, allow_external_output="TRUE"),
        monkeypatch,
    )
    assert len(ran) == 1


def test_local_recompute_is_unaffected(tmp_path, monkeypatch):
    """A run that owns its presto dir still recomputes without a flag."""
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")
    _finished_output(tmp_path / "run" / "presto" / SAMPLE, _args(mp_uidlen=17), r1, r2)

    _, ran, _ = _run(tmp_path, _args(mp_uidlen=15), monkeypatch)
    assert len(ran) == 1


def test_an_unrelated_commit_does_not_invalidate_the_cache(tmp_path, monkeypatch):
    """The fingerprint must not key on the repo's git revision.

    It used to include _code_version() -- the HEAD sha plus "-dirty" -- so any
    commit anywhere invalidated every sample at once. For a run whose
    data/presto is a symlink to an archived copy, "recompute" is then refused
    outright by _escapes_run_dir, and the pipeline never passes
    --allow-external-output: committing would leave that run unable to
    preprocess at all.
    """
    from repseq.cli import bulk_abseq

    args = _args()
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")

    before = bulk_abseq.presto_fingerprint(args, r1, r2)
    assert "_code_version" not in before
    # bulk_abseq no longer imports _code_version at all, so monkeypatching it
    # proves nothing -- the real assertion is that the recorded key is the
    # driver hash and that it does not move when git does.
    assert "_presto_code" in before
    assert "-dirty" not in before["_presto_code"]
    import subprocess
    head = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True,
                          text=True, cwd="/home/scpark/repseq").stdout.strip()
    assert head and head[:8] not in before["_presto_code"]


def test_editing_the_presto_driver_does_invalidate_the_cache(tmp_path, monkeypatch):
    """Its hardcoded parameters (fs_qual, bc_mincount, ap_maxerr ...) are in
    neither argv nor a "<sha>-dirty" string, so they changed the output
    without changing the fingerprint."""
    from repseq.cli import bulk_abseq

    args = _args()
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")

    before = bulk_abseq.presto_fingerprint(args, r1, r2)
    monkeypatch.setattr(bulk_abseq, "_presto_code_version", lambda: "changed")
    assert bulk_abseq.presto_fingerprint(args, r1, r2) != before


def _with_files(tmp_path, **paths):
    args = _args(**{k: str(v) for k, v in paths.items()})
    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")
    return args, r1, r2


def test_a_primer_file_edited_in_place_invalidates_the_cache(tmp_path):
    """Path-only fingerprinting reused output computed with different primers.

    Rebuilding the IMGT V reference at the same path (setup_igblast.py) is the
    same story, and routine.
    """
    from repseq.cli.bulk_abseq import presto_fingerprint

    primer = tmp_path / "p1.fasta"
    primer.write_text(">a\nACGT\n")
    args, r1, r2 = _with_files(tmp_path, primer_r1=primer)

    before = presto_fingerprint(args, r1, r2)
    primer.write_text(">a\nTTTT\n")          # same path, different content
    assert presto_fingerprint(args, r1, r2) != before


def test_deleting_the_internal_c_region_file_invalidates_the_cache(tmp_path):
    """path_ic.exists() switches a whole MaskPrimers step and CollapseSeq's
    --uf key on and off, so presence has to be part of the fingerprint."""
    from repseq.cli.bulk_abseq import presto_fingerprint

    ic = tmp_path / "ic.fasta"
    ic.write_text(">c\nACGT\n")
    args, r1, r2 = _with_files(tmp_path, path_ic=ic)

    before = presto_fingerprint(args, r1, r2)
    ic.unlink()                               # path string unchanged
    assert presto_fingerprint(args, r1, r2) != before


def test_boolean_spelling_does_not_invalidate_the_cache(tmp_path):
    """YAML `cs_keep: true` and `cs_keep: "true"` reach argv as "True"/"true".

    Both parse_bool to the same thing, so a recompute here is spurious -- and
    on a shared archived copy a spurious recompute is the escape-guard
    SystemExit, not merely wasted time.
    """
    from repseq.cli.bulk_abseq import presto_fingerprint

    raw = tmp_path / "raw"
    raw.mkdir(exist_ok=True)
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")

    a = presto_fingerprint(_args(cs_keep="true"), r1, r2)
    b = presto_fingerprint(_args(cs_keep="TRUE"), r1, r2)
    c = presto_fingerprint(_args(cs_keep="True"), r1, r2)
    assert a == b == c
    assert presto_fingerprint(_args(cs_keep="false"), r1, r2) != a


def test_a_symlinked_sample_dir_is_actually_cleared(tmp_path, monkeypatch):
    """rmtree() no-ops on a symlink and ignore_errors=True hid it.

    The log said "Removed pre-existing folder" while the previous run's files
    stayed put, the new run's files landed beside them, and the fingerprint
    written afterwards certified the mixture.
    """
    # Inside the PRESTO ROOT, not merely inside the run: a sample dir linked
    # to a run sibling is indistinguishable from data/presto/S1 -> data/raw/S1
    # and is refused. This test is about rmtree's symlink behaviour alone.
    pa = tmp_path / "run" / "presto"
    real = pa / f"{SAMPLE}_actual"
    real.mkdir(parents=True)
    (real / f"{SAMPLE}-final_collapse-unique_atleast-2.fasta").write_text("stale")
    (pa / SAMPLE).symlink_to(real)

    _, ran, _ = _run(tmp_path, _args(skip_existing="FALSE"), monkeypatch)
    assert len(ran) == 1
    outdir = pa / SAMPLE
    leftover = outdir / f"{SAMPLE}-final_collapse-unique_atleast-2.fasta"
    assert not leftover.exists(), "run 1's output survived into run 2's folder"


# ----------------------------------------------- the other bulk protocols
# The guard has to live where every protocol reaches it. bulk_abseq had it;
# bulk_dual_primer / bulk_no_umi / bulk_single_end route through the shared
# drivers in _bulk_common, which kept the original unconditional rmtree -- so
# the incident that motivated all this was still reachable through them, and
# the pipeline does invoke bulk_dual_primer.


def test_every_protocol_goes_through_the_guarded_clear():
    """No driver may call rmtree on a sample directory on its own."""
    import re
    from pathlib import Path

    import ast

    for name in ("bulk_abseq.py", "_bulk_common.py"):
        src = Path("src/repseq/cli") / name
        tree = ast.parse(src.read_text())
        # Parsed, not grepped. Splitting the text at "def clear_sample_outdir"
        # and treating everything after it as allowed exempted every function
        # defined later in the file -- which for _bulk_common.py is
        # run_paired_end_cli and run_single_end_cli, i.e. exactly the drivers
        # this test exists to police. A literal string match also missed any
        # aliased import of shutil.
        for node in ast.walk(tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            if node.name == "clear_sample_outdir":
                continue
            calls = [c for c in ast.walk(node)
                     if isinstance(c, ast.Call)
                     and isinstance(c.func, ast.Attribute)
                     and c.func.attr == "rmtree"]
            assert not calls, (
                f"{name}::{node.name} calls rmtree directly (line "
                f"{calls[0].lineno}); it must go through clear_sample_outdir")


def test_shared_clear_refuses_to_delete_outside_the_run(tmp_path):
    from repseq.cli._bulk_common import clear_sample_outdir

    archive = tmp_path / "archive" / "S1"
    archive.mkdir(parents=True)
    kept = archive / "result.fasta"
    kept.write_text("kept")

    run = tmp_path / "run"
    (run / "presto").mkdir(parents=True)
    link = run / "presto" / "S1"
    link.symlink_to(archive)

    with pytest.raises(SystemExit) as exc:
        clear_sample_outdir(link, run, run / "presto", "S1", lambda line: None)
    assert "outside this run's own directory" in str(exc.value)
    assert kept.read_text() == "kept"


def test_shared_clear_follows_a_symlink_inside_the_run(tmp_path):
    """rmtree no-ops on a symlink; the link's target has to go too."""
    from repseq.cli._bulk_common import clear_sample_outdir

    run = tmp_path / "run"
    real = run / "presto" / "S1_actual"
    real.mkdir(parents=True)
    (real / "stale.fasta").write_text("stale")
    link = run / "presto" / "S1"
    link.symlink_to(real)

    clear_sample_outdir(link, run, run / "presto", "S1", lambda line: None)
    assert not link.exists() and not link.is_symlink()
    assert not (real / "stale.fasta").exists()


def test_shared_clear_is_a_noop_when_there_is_nothing_there(tmp_path):
    """Nothing to delete means nothing happens -- and nothing is logged.

    Asserting only "does not raise" made this unfailable: the code downstream
    is tolerant enough (non-strict resolve, ignore_errors) that removing the
    early return changed nothing observable.
    """
    from repseq.cli._bulk_common import clear_sample_outdir

    run = tmp_path / "run"
    presto = run / "presto"
    presto.mkdir(parents=True)
    sibling = presto / "S2"
    sibling.mkdir()
    (sibling / "keep.fasta").write_text("another sample")

    lines = []
    clear_sample_outdir(presto / "S1", run, presto, "S1", lines.append)

    assert lines == [], "logged a removal with nothing to remove"
    assert not (presto / "S1").exists()
    assert (sibling / "keep.fasta").read_text() == "another sample"


# --------------------------------- following a symlink is not a free action
# Fixing "rmtree no-ops on a symlink" by resolving the link and deleting the
# target replaced a silent no-op with a silent recursive delete: an
# inside-the-run test calls run/presto/S1 -> run "safe", and the delete then
# takes aux/, every other sample, everything.


def test_a_sample_link_to_the_run_root_does_not_delete_the_run(tmp_path):
    from repseq.cli._bulk_common import clear_sample_outdir

    run = tmp_path / "run"
    (run / "aux").mkdir(parents=True)
    precious = run / "aux" / "precious.log"
    precious.write_text("keep me")
    other = run / "presto" / "S2"
    other.mkdir(parents=True)
    (other / "result.fasta").write_text("another sample")

    link = run / "presto" / "S1"
    link.symlink_to(run)

    with pytest.raises(SystemExit) as exc:
        clear_sample_outdir(link, run, run / "presto", "S1", lambda line: None)
    assert "other than this sample's output" in str(exc.value)
    assert precious.read_text() == "keep me"
    assert (other / "result.fasta").exists()


def test_a_sample_link_to_a_sibling_directory_is_refused(tmp_path):
    from repseq.cli._bulk_common import clear_sample_outdir

    run = tmp_path / "run"
    phix = run / "phix"
    phix.mkdir(parents=True)
    victim = phix / "S1_R1_nophix_selected.fastq"
    victim.write_text("phix output")
    (run / "presto").mkdir(parents=True)
    link = run / "presto" / "S1"
    link.symlink_to(phix)

    with pytest.raises(SystemExit):
        clear_sample_outdir(link, run, run / "presto", "S1", lambda line: None)
    assert victim.exists()


def test_the_removal_is_logged_only_after_it_happens(tmp_path):
    """A log line written first is a log line that lies when the delete raises."""
    from repseq.cli._bulk_common import clear_sample_outdir

    run = tmp_path / "run"
    (run / "presto").mkdir(parents=True)
    link = run / "presto" / "S1"
    link.symlink_to(run)

    lines = []
    with pytest.raises(SystemExit):
        clear_sample_outdir(link, run, run / "presto", "S1", lines.append)
    assert lines == [], "logged a removal that did not happen"


def test_the_read_path_is_not_part_of_the_fingerprint(tmp_path):
    """Identity by content, not by directory.

    With phix removal on, the presto input lives under
    <top_dir>/<project_id>/data/phix/, so hashing the path string smuggled
    project_id back into the fingerprint -- the exact key
    PRESTO_FINGERPRINT_IGNORE excludes at the front door, and the reason two
    runs sharing one archived copy could never get a cache hit. Every such
    miss on a shared copy is a refusal, not a recompute.
    """
    from repseq.cli.bulk_abseq import presto_fingerprint

    a_dir = tmp_path / "run_a" / "data" / "phix"
    b_dir = tmp_path / "run_b" / "data" / "phix"
    prints = []
    for d in (a_dir, b_dir):
        d.mkdir(parents=True)
        r1, r2 = d / "S1_R1_nophix.fastq", d / "S1_R2_nophix.fastq"
        r1.write_text("@same")
        r2.write_text("@same2")
        prints.append(presto_fingerprint(_args(), r1, r2))
    assert prints[0] == prints[1]
    assert not any(k.endswith("_path") for k in prints[0])


def test_a_tilde_path_is_still_content_hashed(tmp_path, monkeypatch):
    """main() expands these; the fingerprint did not.

    A "~" primer path hashed as None, which looks like "no such file" -- so
    editing that primer FASTA in place went unnoticed exactly as before the
    fix, and silently.
    """
    from repseq.cli.bulk_abseq import presto_fingerprint

    home = tmp_path / "home"
    (home / "protocols").mkdir(parents=True)
    primer = home / "protocols" / "p1.fasta"
    primer.write_text(">a\nACGT\n")
    monkeypatch.setenv("HOME", str(home))

    raw = tmp_path / "raw"
    raw.mkdir()
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")

    args = _args(primer_r1="~/protocols/p1.fasta")
    before = presto_fingerprint(args, r1, r2)
    assert before["_primer_r1_hash"] is not None
    primer.write_text(">a\nTTTT\n")
    assert presto_fingerprint(args, r1, r2) != before


def test_a_sample_link_to_the_raw_reads_is_refused(tmp_path):
    """The name-only fallback was checking the basename and nothing else.

    data/presto/S1 -> data/raw/S1 passed both the inside-the-run test and the
    "named after the sample" test, and the delete then took the raw reads. The
    fallback exists only for a per-sample symlink into an ARCHIVE, which has
    already had to pass --allow-external-output.
    """
    from repseq.cli._bulk_common import clear_sample_outdir

    run = tmp_path / "run"
    raw = run / "data" / "raw" / "S1"
    raw.mkdir(parents=True)
    reads = raw / "R1.fastq"
    reads.write_text("the actual sequencing reads")
    presto = run / "data" / "presto"
    presto.mkdir(parents=True)
    (presto / "S1").symlink_to(raw)

    with pytest.raises(SystemExit):
        clear_sample_outdir(presto / "S1", run, presto, "S1", lambda line: None)
    assert reads.read_text() == "the actual sequencing reads"


def test_a_per_sample_archive_link_still_works_with_the_opt_in(tmp_path):
    """The one shape the name fallback is for."""
    from repseq.cli._bulk_common import clear_sample_outdir

    archive = tmp_path / "archive" / "S1"
    archive.mkdir(parents=True)
    (archive / "o.fasta").write_text("archived")
    run = tmp_path / "run"
    presto = run / "data" / "presto"
    presto.mkdir(parents=True)
    (presto / "S1").symlink_to(archive)

    with pytest.raises(SystemExit):        # refused without the opt-in
        clear_sample_outdir(presto / "S1", run, presto, "S1", lambda line: None)
    assert (archive / "o.fasta").exists()

    clear_sample_outdir(presto / "S1", run, presto, "S1", lambda line: None,
                        allow_external=True)
    assert not archive.exists()


def test_an_unfingerprinted_archive_is_reused_with_a_warning(tmp_path, monkeypatch, capsys):
    """The motivating incident's own shape, and nothing covered it.

    An archive written before fingerprints existed has complete output and no
    fingerprint. Recomputing it is refused (it is not ours to delete), so
    refusing to reuse it too would leave the run with nothing it can do --
    every existing shared copy unusable AND unrecomputable at once. "Cannot
    prove it matches" is not "known to differ", so it is reused, loudly.
    """
    args = _args()
    archive = tmp_path / "archive" / SAMPLE
    archive.mkdir(parents=True)
    for suffix in ("-final_collapse-unique_atleast-2.fasta",
                   "-final_collapse-unique_atleast-2.fastq.gz",
                   "-final_collapse-unique.fasta",
                   "-final_total.fastq.gz"):
        (archive / f"{SAMPLE}{suffix}").write_text("archived")
    # no *_presto-params.json anywhere

    pa = tmp_path / "run" / "presto"
    pa.mkdir(parents=True)
    (pa / SAMPLE).symlink_to(archive)

    _, ran, _ = _run(tmp_path, args, monkeypatch)

    assert ran == [], "recomputed into an archive it does not own"
    assert (archive / f"{SAMPLE}-final_total.fastq.gz").exists()
    assert "without verifying" in capsys.readouterr().out


def test_a_fingerprint_MISMATCH_on_an_archive_still_refuses(tmp_path, monkeypatch):
    """Unknowable and known-wrong deserve different answers.

    A missing fingerprint is reused; one that is present and does not match
    says the output IS stale, and reusing it would be reporting the wrong
    result rather than merely an unverified one.
    """
    from repseq.cli.annotate import write_fingerprint
    from repseq.cli.bulk_abseq import presto_fingerprint

    archive = tmp_path / "archive" / SAMPLE
    archive.mkdir(parents=True)
    raw = tmp_path / "raw"
    raw.mkdir()
    r1, r2 = raw / "S1_1.fastq.gz", raw / "S1_2.fastq.gz"
    r1.write_text("@r1")
    r2.write_text("@r2")
    _finished_output(archive, _args(mp_uidlen=17), r1, r2)

    pa = tmp_path / "run" / "presto"
    pa.mkdir(parents=True)
    (pa / SAMPLE).symlink_to(archive)

    with pytest.raises(SystemExit) as exc:
        _run(tmp_path, _args(mp_uidlen=15), monkeypatch)
    assert "outside this run's own directory" in str(exc.value)
    assert (archive / f"{SAMPLE}-final_total.fastq.gz").exists()
