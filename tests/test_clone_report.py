"""clone_report: sharing tables, and the assumptions it must NOT bake in."""

import pandas as pd
import pytest

from repseq.cli.clone_report import (
    colors_for,
    compartments_of,
    overlap_tables,
)


def table(rows):
    """rows: (clone, tissue, cell_type) or (clone, tissue, cell_type, seq_type)."""
    return pd.DataFrame(
        [{"clone_id": r[0], "tissue": r[1], "cell_type": r[2],
          "seq_type": r[3] if len(r) > 3 else "bulk",
          "sequence_id": f"s{i}"} for i, r in enumerate(rows)]
    )


def read_matrix(tmp_path, subject="S"):
    return pd.read_csv(tmp_path / f"{subject}_clone_overlap_matrix.csv")


def test_compartments_come_from_the_data(tmp_path):
    """A dataset with different cell types must not silently yield zeros.

    The compartment list used to be a module constant (GC/MBC/PC). Anything
    else produced a table of the right shape full of zeros -- worse than no
    table, because it reads as "no sharing".
    """
    df = table([
        ("c1", "gut", "naive", ), ("c1", "gut", "plasmablast"),
        ("c2", "gut", "naive"),
    ])
    overlap_tables(df, "S", tmp_path)
    m = read_matrix(tmp_path)

    assert set(m["of_compartment"]) == {"naive", "plasmablast"}
    naive = m[m.of_compartment == "naive"].iloc[0]
    assert naive["n_clones"] == 2
    assert naive["plasmablast_shared"] == 1
    assert naive["plasmablast_pct"] == 50.0


def test_known_compartments_keep_their_order(tmp_path):
    df = table([("c1", "t", "PC"), ("c1", "t", "GC"), ("c1", "t", "MBC")])
    assert compartments_of(df) == ["GC", "MBC", "PC"]


def test_unknown_compartments_still_get_distinct_colours():
    colors = colors_for(["GC", "naive", "plasmablast"])
    assert colors["GC"] == "#2E6F8E"          # known keeps its colour
    assert len(set(colors.values())) == 3      # and the rest do not collide


def test_three_way_breakdown_is_disjoint_and_sums(tmp_path):
    """n_only_this + n_with_1_other + n_with_2_others == n_clones.

    The <X>_shared columns each include the three-way clones, so they overlap
    and cannot be added up; this breakdown is what can.
    """
    df = table([
        ("all3", "t", "GC"), ("all3", "t", "MBC"), ("all3", "t", "PC"),
        ("gc_mbc", "t", "GC"), ("gc_mbc", "t", "MBC"),
        ("gc_only", "t", "GC"),
    ])
    overlap_tables(df, "S", tmp_path)
    m = read_matrix(tmp_path).set_index("of_compartment")

    gc = m.loc["GC"]
    assert gc["n_clones"] == 3
    assert gc["MBC_shared"] == 2          # all3 + gc_mbc, i.e. includes the triple
    assert gc["n_with_2_others"] == 1     # all3 only
    assert gc["n_with_1_other"] == 1      # gc_mbc only
    assert gc["n_only_this"] == 1         # gc_only
    assert (m.n_only_this + m.n_with_1_other + m.n_with_2_others == m.n_clones).all()


def test_direction_matters(tmp_path):
    """The same shared count over two different denominators.

    A single symmetric "overlap %" would hide which compartment the sharing is
    concentrated in, which is the whole reason both directions are kept.
    """
    df = table([("c1", "t", "GC"), ("c1", "t", "MBC")]
               + [(f"m{i}", "t", "MBC") for i in range(3)])
    overlap_tables(df, "S", tmp_path)
    m = read_matrix(tmp_path).set_index("of_compartment")

    assert m.loc["GC", "MBC_shared"] == m.loc["MBC", "GC_shared"] == 1
    assert m.loc["GC", "MBC_pct"] == 100.0    # 1 of GC's 1 clone
    assert m.loc["MBC", "GC_pct"] == 25.0     # 1 of MBC's 4


def test_mab_rows_are_excluded_from_the_repertoire_counts(tmp_path):
    """The panel declares itself adenoid/PC and would inflate that one cell."""
    df = table([
        ("c1", "adenoid", "PC"), ("c1", "adenoid", "GC"),
        ("c2", "adenoid", "PC", "mAb"),
    ])
    overlap_tables(df, "S", tmp_path)
    m = read_matrix(tmp_path).set_index("of_compartment")
    assert m.loc["PC", "n_clones"] == 1        # c2 not counted
    summary = pd.read_csv(tmp_path / "S_clone_overlap_summary.csv")
    assert summary.loc[0, "n_shared_mab"] == 0


def test_tissues_are_kept_separate(tmp_path):
    """A clone in GC of one organ and PC of another is not within-organ sharing."""
    df = table([("c1", "adenoid", "GC"), ("c1", "tonsil", "PC")])
    overlap_tables(df, "S", tmp_path)
    m = read_matrix(tmp_path)
    assert set(m["tissue"]) == {"adenoid", "tonsil"}
    # The clone reaches one compartment per tissue, so within a tissue it
    # shares with nothing. The breakdown columns run to the number of
    # compartments seen (here GC and PC, so only k=0 and k=1 exist).
    assert "n_with_2_others" not in m.columns
    for _, row in m.iterrows():
        assert row["n_only_this"] == row["n_clones"]
        assert row["n_with_1_other"] == 0


def test_circos_output_is_reproducible(tmp_path):
    """The same input must give the same figure, run to run.

    The shared-clone set was iterated directly and Python randomises string
    hashing per process, so ribbon draw order changed every run. The ribbons
    are alpha-blended and overlap, which makes that order visible: on real
    data two runs produced figures differing in ~4% of their pixels, so a
    published figure could not be regenerated.

    Clone sizes have to VARY for this to bite -- with every ribbon the same
    shape, reordering them produces the same picture and the bug hides.
    """
    import hashlib
    import os
    import random
    import subprocess
    import sys

    pytest.importorskip("pycirclize")

    rng = random.Random(0)
    rows = ["clone_id\tsample\thas_mab"]
    for i in range(60):
        for s in ("A", "B", "C"):
            for _ in range(rng.randint(1, 12)):
                rows.append(f"clone_{i}\t{s}\t{i % 9 == 0}")
    tsv = tmp_path / "in.tsv"
    tsv.write_text("\n".join(rows) + "\n")

    digests = set()
    for seed in ("0", "12345", "777"):
        out = tmp_path / f"{seed}.png"
        subprocess.run(
            [sys.executable, "-m", "repseq.cli.circos", "-i", str(tsv),
             "-o", str(out), "--clone-col", "clone_id", "--sector-col", "sample",
             "--highlight-col", "has_mab", "--no-eps", "--dpi", "60"],
            check=True, capture_output=True,
            env={**os.environ, "PYTHONHASHSEED": seed},
        )
        digests.add(hashlib.md5(out.read_bytes()).hexdigest())
    assert len(digests) == 1, "circos output depends on the hash seed"


# ------------------------------------------- TIgGER gating for 10x batches


def _workflow(tmp_path, rows, *, input_type, explicit=(), **cfg_kw):
    from repseq.cli.pipeline import BCRWorkflow, WorkflowConfig

    cfg = WorkflowConfig(run_id="run", run_type="bulk", dataset_root=tmp_path,
                         input_type=input_type, **cfg_kw)
    cfg._explicit_keys = frozenset(explicit)
    pipe = BCRWorkflow.__new__(BCRWorkflow)
    pipe.config = cfg
    pipe._samplesheet_rows = rows
    return pipe


def _row(sample, **kw):
    base = {"sample_id": sample, "filename_R1": "", "filename_R2": "",
            "filename": "", "subject_id": "S", "single_cell": "FALSE"}
    base.update(kw)
    return base


def _tenx(sample):
    # row_input_type() calls a row 10x from single_cell, not from the batch
    # default -- a filename alone is an assembled-bulk FASTA.
    return _row(sample, filename=f"{sample}/outs", single_cell="TRUE")


def test_tigger_is_switched_off_for_an_all_10x_batch(tmp_path):
    """findNovelAlleles needs bulk per-V-gene depth that 10x does not reach.

    Left on, it produces a thin genotype that every later step then trusts as
    if it were well-powered.
    """
    pipe = _workflow(tmp_path, [_tenx("c1"), _tenx("c2")], input_type="10x")
    assert pipe.config.run_tigger is True
    pipe._auto_disable_tigger_for_10x()
    assert pipe.config.run_tigger is False
    # the redirect has to follow, or later steps ask for a column nothing writes
    assert pipe.config.col_v_genotyped == "v_call"


def test_an_explicit_run_tigger_is_not_overruled(tmp_path):
    """A deep, unsorted 10x library is a real case; the config wins."""
    pipe = _workflow(tmp_path, [_tenx("c1")], input_type="10x",
                     explicit=["run_tigger"])
    pipe._auto_disable_tigger_for_10x()
    assert pipe.config.run_tigger is True
    assert pipe.config.col_v_genotyped == "v_call_genotyped"


def test_bulk_batches_are_untouched(tmp_path):
    pipe = _workflow(tmp_path, [_row("s1", filename_R1="a_1.fq.gz",
                                     filename_R2="a_2.fq.gz")],
                     input_type="fastq")
    pipe._auto_disable_tigger_for_10x()
    assert pipe.config.run_tigger is True


def test_a_mixed_batch_keeps_tigger(tmp_path):
    """The bulk rows still supply the depth tigger keys on."""
    pipe = _workflow(tmp_path, [_row("s1", filename_R1="a_1.fq.gz",
                                     filename_R2="a_2.fq.gz"),
                                _tenx("c1")],
                     input_type="fastq")
    pipe._auto_disable_tigger_for_10x()
    assert pipe.config.run_tigger is True


def test_a_mixed_batch_reports_its_composition(tmp_path, caplog):
    """Row counts are a poor proxy for depth, so say what is in the batch.

    One bulk sample is millions of reads and one 10x sample a few thousand
    cells, so "has a bulk row" does not mean "has bulk depth". A batch that is
    mostly 10x with a token bulk sample yields what is effectively a 10x
    genotype, and nothing else in the run would say so.
    """
    import logging

    pipe = _workflow(tmp_path, [_row("s1", filename_R1="a_1.fq.gz",
                                     filename_R2="a_2.fq.gz")]
                               + [_tenx(f"c{i}") for i in range(5)],
                     input_type="fastq")
    with caplog.at_level(logging.INFO, logger="repseq"):
        pipe._auto_disable_tigger_for_10x()

    assert pipe.config.run_tigger is True
    msg = "\n".join(r.getMessage() for r in caplog.records)
    assert "mixed batch" in msg
    assert "10x=5 sample(s)" in msg and "bulk=1 sample(s)" in msg


def test_only_the_requested_subject_is_reported(tmp_path):
    """combine_mutation pools every subject into one table.

    Without filtering, another donor's clones land in this subject's counts.
    clone_id is namespaced per subject ("S1@G1"), so the mixing does not even
    look wrong in the output -- the numbers are just too big.
    """
    import subprocess
    import sys

    rows = []
    for subj, n_gc in (("S1", 2), ("S2", 7)):
        for i in range(n_gc):
            rows.append({"subject_id": subj, "clone_id": f"{subj}@c{i}",
                         "sequence_id": f"{subj}_s{i}", "tissue": "t",
                         "cell_type": "GC", "seq_type": "bulk"})
    src = tmp_path / "combined.csv"
    pd.DataFrame(rows).to_csv(src, index=False)

    out = tmp_path / "rpt"
    subprocess.run(
        [sys.executable, "-m", "repseq.cli.clone_report", "-i", str(src),
         "-o", str(out), "--subject", "S1", "--no-circos", "--no-honeycomb"],
        check=True, capture_output=True,
    )
    m = pd.read_csv(out / "S1_clone_overlap_matrix.csv")
    assert m.loc[m.of_compartment == "GC", "n_clones"].iloc[0] == 2, \
        "S2's clones leaked into S1's report"


def test_an_unknown_subject_is_an_error_not_an_empty_report(tmp_path):
    import subprocess
    import sys

    src = tmp_path / "combined.csv"
    pd.DataFrame([{"subject_id": "S1", "clone_id": "S1@c1",
                   "sequence_id": "s1", "tissue": "t", "cell_type": "GC",
                   "seq_type": "bulk"}]).to_csv(src, index=False)

    r = subprocess.run(
        [sys.executable, "-m", "repseq.cli.clone_report", "-i", str(src),
         "-o", str(tmp_path / "rpt"), "--subject", "NOPE",
         "--no-circos", "--no-honeycomb"],
        capture_output=True, text=True,
    )
    assert r.returncode != 0
    assert "NOPE" in r.stderr


def test_a_single_compartment_still_produces_a_table(tmp_path):
    """No pairs to report does not mean nothing to report.

    The matrix used to be derived from the pair rows, so a subject whose data
    has one cell type produced an empty frame and then a KeyError on
    groupby("tissue") -- the whole report died on a dataset that is perfectly
    valid, just not comparative.
    """
    df = table([("c1", "t", "GC"), ("c2", "t", "GC")])
    overlap_tables(df, "S", tmp_path)

    m = read_matrix(tmp_path)
    assert list(m["of_compartment"]) == ["GC"]
    assert m.loc[0, "n_clones"] == 2
    assert m.loc[0, "n_only_this"] == 2
    summary = pd.read_csv(tmp_path / "S_clone_overlap_summary.csv")
    assert summary.empty


def test_four_compartments_still_sum_to_n_clones(tmp_path):
    """The breakdown must be disjoint for any number of compartments.

    It was computed as "the intersection of ALL compartments" for the top
    bucket. With three compartments that happens to equal "in both others";
    with four it does not, and the buckets stopped summing to n_clones.
    """
    df = table(
        [("quad", "t", c) for c in ("GC", "MBC", "PC", "naive")]
        + [("tri", "t", c) for c in ("GC", "MBC", "PC")]
        + [("duo", "t", c) for c in ("GC", "MBC")]
        + [("solo", "t", "GC")]
    )
    overlap_tables(df, "S", tmp_path)
    m = read_matrix(tmp_path).set_index("of_compartment")

    buckets = [c for c in m.columns if c.startswith("n_") and c != "n_clones"]
    assert m[buckets].sum(axis=1).equals(m["n_clones"])

    gc = m.loc["GC"]
    assert gc["n_clones"] == 4
    assert gc["n_with_3_others"] == 1      # quad
    assert gc["n_with_2_others"] == 1      # tri
    assert gc["n_with_1_other"] == 1       # duo
    assert gc["n_only_this"] == 1          # solo


def test_an_mab_panel_does_not_make_a_10x_batch_look_mixed(tmp_path):
    """A panel is a reference spike-in, not repertoire depth.

    Panels arrive as FASTA, so classifying by file format grouped a 10x batch
    carrying one as {"10x", "fasta"} and read it as "bulk supplies the depth" --
    then genotyped the donor from 10x contigs plus a few hundred cloned,
    hypermutated antibodies.
    """
    rows = [_tenx("c1"), _tenx("c2"),
            _row("panel", filename="panel.fasta", seq_type="mAb")]
    pipe = _workflow(tmp_path, rows, input_type="10x")
    pipe._auto_disable_tigger_for_10x()
    assert pipe.config.run_tigger is False
    assert pipe.config.col_v_genotyped == "v_call"


def test_contamination_classifies_each_row_on_its_own(tmp_path, monkeypatch):
    """The batch default is only a fallback for rows that declare nothing.

    Using it classified a single_cell row as bulk whenever the batch looked
    like fastq -- feeding 10x into the (UMI, sequence) test, which is the
    data-loss path the gate exists to close.
    """
    from repseq.cli.pipeline import _resolve_seq_type, row_input_type

    tenx = {"sample_id": "t", "filename_R1": "", "filename_R2": "",
            "filename": "c/outs", "single_cell": "TRUE"}
    bulk = {"sample_id": "b", "filename_R1": "a_1.fq.gz",
            "filename_R2": "a_2.fq.gz", "single_cell": "FALSE"}

    for batch in ("fastq", "10x"):
        assert _resolve_seq_type(tenx, row_input_type(tenx, batch)) == "10x"
        assert _resolve_seq_type(bulk, row_input_type(bulk, batch)) == "bulk"


def test_clone_report_will_not_report_on_a_previous_runs_table(tmp_path):
    """combine_mutation can legitimately write nothing.

    It ignores per-subject files an earlier, differently-configured run left
    behind, then returns early. Globbing the combined directory at that point
    handed clone_report the PREVIOUS run's table, which it then reported on
    under this run's name -- no error, no warning, wrong figures.
    """
    from repseq.cli.pipeline import BCRWorkflow, WorkflowConfig

    cfg = WorkflowConfig(run_id="run", run_type="bulk", dataset_root=tmp_path,
                         input_type="fastq")
    cfg.clone_report = True
    combined = cfg.data_dir() / "combined"
    combined.mkdir(parents=True)
    stale = combined / "mu_freq_heavy_all_subjects.csv"
    stale.write_text("subject_id\nS1\n")          # left by an earlier run

    pipe = BCRWorkflow.__new__(BCRWorkflow)
    pipe.config = cfg
    pipe._combined_written = []                   # combine wrote nothing
    pipe._skipped_steps = []                      # and it DID run
    ran = []
    pipe._run_cmd = lambda cmd, **kw: ran.append(cmd)

    # dry_run=False: a dry run previews from disk on purpose (nothing is
    # written in one, so "this run wrote nothing" would always be true there).
    pipe.clone_report(dry_run=False)
    assert ran == [], "reported on a table this run did not write"


def test_start_from_clone_report_still_uses_the_file_on_disk(tmp_path):
    """Skipping combine_mutation is the user saying "use what is there"."""
    from repseq.cli.pipeline import BCRWorkflow, WorkflowConfig

    cfg = WorkflowConfig(run_id="run", run_type="bulk", dataset_root=tmp_path,
                         input_type="fastq")
    cfg.clone_report = True
    combined = cfg.data_dir() / "combined"
    combined.mkdir(parents=True)
    (combined / "mu_freq_heavy_all_subjects.csv").write_text("subject_id\nS1\n")

    pipe = BCRWorkflow.__new__(BCRWorkflow)
    pipe.config = cfg
    pipe._combined_written = []
    pipe._skipped_steps = ["mutation", "combine_mutation"]
    ran = []
    pipe._run_cmd = lambda cmd, **kw: ran.append(cmd)

    pipe.clone_report(dry_run=False)
    assert len(ran) == 1 and "--subject" in ran[0]


def test_a_dry_run_still_previews_clone_report(tmp_path):
    """Nothing is written in a dry run, so the freshness check cannot apply.

    Keying the preview on "did this run write a combined table" made the last
    step of the pipeline unpreviewable and printed a warning that was simply
    untrue.
    """
    from repseq.cli.pipeline import BCRWorkflow, WorkflowConfig

    cfg = WorkflowConfig(run_id="run", run_type="bulk", dataset_root=tmp_path,
                         input_type="fastq")
    cfg.clone_report = True
    combined = cfg.data_dir() / "combined"
    combined.mkdir(parents=True)
    (combined / "mu_freq_heavy_all_subjects.csv").write_text("subject_id\nS1\n")

    pipe = BCRWorkflow.__new__(BCRWorkflow)
    pipe.config = cfg
    ran = []
    pipe._run_cmd = lambda cmd, **kw: ran.append(cmd)

    # No _combined_written / _skipped_steps at all: the harness builds the
    # workflow with __new__, exactly as the repo's other tests do.
    pipe.clone_report(dry_run=True)
    assert len(ran) == 1


def test_the_two_figure_families_share_one_palette(tmp_path, monkeypatch):
    """The honeycomb and the circos are meant to be read side by side.

    They each derived a palette from a different frame -- the honeycomb from
    the mAb-containing clones, circos from every repertoire row -- and
    FALLBACK_COLORS is consumed in name order, so a compartment present in one
    frame and not the other shifted every colour after it. The same colour
    then meant a different compartment in the two figures.
    """
    from repseq.cli import clone_report as cr

    rows = []
    # DZ exists only outside the mAb clone, so it is in `rep` and not in `hc`.
    for cell in ("naive", "plasmablast"):
        rows.append(("mabclone", "t", cell))
    rows.append(("mabclone", "t", "plasmablast", "mAb"))
    rows.append(("other", "t", "DZ"))
    df = table(rows)
    df["mab_decision"] = "P"

    seen = {}
    monkeypatch.setattr(cr, "draw_honeycombs",
                        lambda *a, **kw: seen.setdefault("hc", kw["cell_color"]))
    monkeypatch.setattr(cr, "draw_circos",
                        lambda *a, **kw: seen.setdefault("circos", kw["cell_color"]))
    src = tmp_path / "t.csv"
    df.to_csv(src, index=False)
    cr.main(["-i", str(src), "-o", str(tmp_path / "out"), "--subject", "S"])

    assert seen["hc"] == seen["circos"]
    assert len(set(seen["hc"].values())) == len(seen["hc"]), "colours collided"


def test_circos_says_which_rows_lack_tissue_or_cell_type(tmp_path):
    """It used to build a NaN sector name and die comparing str to float."""
    from repseq.cli.clone_report import draw_circos

    df = table([("c1", "t", "GC"), ("c2", "t", None)])
    with pytest.raises(SystemExit) as exc:
        draw_circos(df, "S", tmp_path, ["png"], "tissue", "r", 60)
    assert "lack tissue or cell_type" in str(exc.value)


def test_an_unknown_decision_code_is_refused(tmp_path):
    """.map() gives NaN, which renders as a grey almost identical to
    repertoire -- the antibody the figure exists to show vanishes into it."""
    from repseq.cli.clone_report import draw_honeycombs

    df = table([("c1", "adenoid", "PC"), ("c1", "adenoid", "PC", "mAb")])
    df["mab_decision"] = ["U", "x"]
    with pytest.raises(SystemExit) as exc:
        draw_honeycombs(df, "S", "all_mab", tmp_path, ["png"], 60)
    assert "'x'" in str(exc.value) or "['x']" in str(exc.value)


def test_a_decision_table_that_matches_nothing_is_refused(tmp_path):
    """fillna("U") cannot tell "absent from the panel file" from "unpurified",
    so the wrong panel version rendered every antibody as grey Unpurified --
    which reads as a real result -- and exited 0."""
    import subprocess
    import sys

    df = table([("c1", "adenoid", "PC"), ("c1", "adenoid", "PC", "mAb")])
    df["subject_id"] = "S"
    src = tmp_path / "t.csv"
    df.to_csv(src, index=False)
    dec = tmp_path / "wrong.tsv"
    dec.write_text("sequence_id\tmab_decision\nSOMEONE_ELSE\tS\n")

    r = subprocess.run(
        [sys.executable, "-m", "repseq.cli.clone_report", "-i", str(src),
         "-o", str(tmp_path / "out"), "--subject", "S",
         "--mab-decision", str(dec), "--no-circos"],
        capture_output=True, text=True)
    assert r.returncode != 0
    assert "wrong decision" in r.stderr


def test_an_unknown_scope_is_refused(tmp_path):
    import subprocess
    import sys

    df = table([("c1", "adenoid", "PC")])
    df["subject_id"] = "S"
    src = tmp_path / "t.csv"
    df.to_csv(src, index=False)

    r = subprocess.run(
        [sys.executable, "-m", "repseq.cli.clone_report", "-i", str(src),
         "-o", str(tmp_path / "out"), "--subject", "S",
         "--scopes", "all-mab", "--no-circos"],
        capture_output=True, text=True)
    assert r.returncode != 0 and "unknown --scopes" in r.stderr


# ------------------------------------------------- circos config robustness


def test_a_same_type_pair_accepts_the_r_spelling():
    """R writes paste(sort(c(t_i, t_j)), collapse="@") with no dedup, so a
    link between two sectors of the same type is "GC@GC" there -- which in
    this project is the obvious case (Ad_GC <-> To_GC). Deduplicating turned
    it into "GC", so a colour vector copied from R matched nothing and the
    ribbons quietly took the default colour."""
    from repseq.cli.circos import lookup_overlap, overlap_def

    assert overlap_def(["GC", "GC"]) == "GC@GC"
    assert overlap_def(["GC", "GC"], dedup=True) == "GC"
    for spelling in ("GC@GC", "GC"):
        color, key = lookup_overlap({spelling: "#00FF00"}, ("GC", "GC"))
        assert color == "#00FF00", spelling
    # a genuine two-type pair is unaffected
    assert overlap_def(["PC", "GC"]) == "GC@PC"
    assert lookup_overlap({"GC@PC": "#111"}, ("GC", "PC"))[0] == "#111"


def test_config_keys_that_match_nothing_are_reported(tmp_path):
    """Silently uncoloured ribbons look identical to a deliberate default.

    --sector-fill/--sector-type are meant to be written once and reused across
    tissues, so an absent sector is normal and must not be fatal -- but a typo
    is the same signature, and R hard-fails on it.
    """
    import subprocess
    import sys

    pytest.importorskip("pycirclize")
    tsv = tmp_path / "in.tsv"
    tsv.write_text("clone_id\tsample\nC1\tAd_GC\nC1\tTo_GC\n")

    r = subprocess.run(
        [sys.executable, "-m", "repseq.cli.circos", "-i", str(tsv),
         "-o", str(tmp_path / "o.png"), "--clone-col", "clone_id",
         "--sector-col", "sample", "--sector-type", "Ad_GCC=GC,To_GC=GC",
         "--overlap-color", "GC@PC=#00FF00", "--no-eps", "--dpi", "60"],
        capture_output=True, text=True, check=True)

    assert "--sector-type names 1 sector(s) not in this input" in r.stdout
    assert "Ad_GCC" in r.stdout
    assert "--overlap-color definition(s) GC@PC matched no ribbon" in r.stdout
