"""Regressions for defects found by review, outside the contamination path."""

import numpy as np
import pandas as pd
import pytest


def test_collapse_keeps_rows_when_the_index_repeats():
    """Regression: rows were addressed by index label, not position.

    A duplicated index -- which any concat with ignore_index=False produces --
    collapsed to one position, so distinct sequences merged into a single row
    and the rest vanished.
    """
    from repseq.collapse import collapse_duplicates

    df = pd.DataFrame(
        {"sequence_alignment": ["AAAA", "AAAT"], "clone_id": [1, 1],
         "sequence_id": ["a", "b"], "duplicate_count": [1, 1]},
        index=[0, 0],
    )
    out = collapse_duplicates(df, col_id="sequence_id",
                              col_seq="sequence_alignment", col_clone="clone_id")
    assert len(out) == 2
    assert set(out["sequence_alignment"]) == {"AAAA", "AAAT"}


def test_format_clones_survives_all_missing_metadata():
    """Regression: mode() of an all-NaN column is empty, so .iloc[0] raised.

    V/J/junction length are descriptive here, so a clone missing them should
    still produce a tree rather than end the run.
    """
    from repseq.trees import format_clones

    df = pd.DataFrame({
        "clone_id": [1, 1], "sequence_id": ["a", "b"],
        "sequence_alignment": ["ACGT", "ACGT"],
        "germline_alignment": ["ACGT", "ACGT"],
        "v_call": [np.nan, np.nan], "j_call": [np.nan, np.nan],
        "junction_length": [np.nan, np.nan],
    })
    clones = format_clones(df)
    assert len(clones) == 1
    assert clones[0].v_gene == "" and clones[0].junction_length == 0


def test_tree_summary_pairs_each_tree_with_its_own_clone():
    """Regression: the summary zipped all clones against surviving trees.

    get_trees drops a clone whose build failed, so from the first failure on,
    every tree was described by the wrong clone's metadata.
    """
    import inspect
    from repseq import trees

    src = inspect.getsource(trees)
    assert "zip(clones, trees)" not in src, (
        "the summary must match trees to clones by clone_id, not by position"
    )


def test_collapse_keeps_rows_when_clones_share_an_index_label():
    """Regression: a label-based lookup returned the wrong number of rows.

    The earlier fix addressed only duplicates inside one clone; two clones
    sharing a label still merged, losing one sequence entirely.
    """
    from repseq.collapse import collapse_duplicates

    df = pd.DataFrame(
        {"sequence_alignment": ["AAAA", "TTTT"], "clone_id": [1, 2],
         "sequence_id": ["a", "b"], "duplicate_count": [1, 1]},
        index=[0, 0],
    )
    out = collapse_duplicates(df, col_id="sequence_id",
                              col_seq="sequence_alignment", col_clone="clone_id")
    assert len(out) == 2
    assert set(out["sequence_alignment"]) == {"AAAA", "TTTT"}


def test_untestable_comparison_is_not_significant():
    """Regression: a NaN statistic still produced p = 1/(n_perm+1).

    Asking for more permutations then made an empty comparison look more
    significant -- 0.001 at n_perm=999.
    """
    from repseq.stats_testing import _run_permutation_test

    mask = np.array([True] * 5 + [False] * 5)
    for n_perm in (99, 999):
        r = _run_permutation_test(10, 5, mask, lambda m: float("nan"), n_perm, 0)
        assert np.isnan(r["p_value"])


def test_one_nan_does_not_erase_every_q_value():
    """Regression: NaN propagated through the running minimum in BH."""
    from repseq.stats_testing import benjamini_hochberg

    q = benjamini_hochberg([0.01, np.nan, 0.5])
    assert np.isnan(q[1])
    assert not np.isnan(q[0]) and not np.isnan(q[2])
    # the usable p-values are corrected among themselves (n = 2)
    assert q[0] == pytest.approx(0.02)
    assert q[2] == pytest.approx(0.5)


def test_benjamini_hochberg_all_nan():
    from repseq.stats_testing import benjamini_hochberg
    assert np.isnan(benjamini_hochberg([np.nan, np.nan])).all()


def test_auto_threshold_ignores_identical_sequences():
    """Duplicates of one molecule must not be each other's nearest neighbour.

    They sit at distance 0 and would pile mass there, dragging the density
    valley -- the threshold being searched for -- toward zero. The
    distance-to-nearest definition this is read against excludes them.
    """
    import inspect
    from repseq import clone

    src = inspect.getsource(clone)
    assert "np.where(dist_mtx == 0, np.inf, dist_mtx)" in src


def test_duplicate_sequence_ids_do_not_erase_sequences():
    """Regression: sequences were keyed by id, so a repeat overwrote the first.

    A two-row clone could then fall under min_seq and disappear.
    """
    from repseq.trees import format_clones

    df = pd.DataFrame({
        "clone_id": [1, 1], "sequence_id": ["same", "same"],
        "sequence_alignment": ["ACGTACGT", "TTTTTTTT"],
        "germline_alignment": ["ACGTACGT"] * 2,
        "v_call": ["IGHV1-2*01"] * 2, "j_call": ["IGHJ4*02"] * 2,
        "junction_length": [30, 30],
    })
    clones = format_clones(df)
    assert len(clones) == 1
    assert len(clones[0].sequences) == 2


def test_permutation_null_is_not_deflated_by_excluded_draws():
    """Regression: excluded (NaN) permutations shrank count_ge but not n_perm.

    When the observed statistic already sits at the null's minimum, every
    valid permutation must tie it, so p should be exactly 1.0 regardless of
    how many draws got excluded as degenerate.
    """
    from repseq.stats_testing import permutation_test_clone_size

    rows = []
    cid = 0
    for g in ("A", "B"):
        for _ in range(40):
            rows.append({"clone_id": f"c{cid}", "sample": g, "cnt": 0}); cid += 1
        for _ in range(2):
            rows.append({"clone_id": f"c{cid}", "sample": g, "cnt": 1}); cid += 1
    db = pd.DataFrame(rows)

    r = permutation_test_clone_size(db, "clone_id", "sample", "A", "B",
                                    n_perm=999, seed=0, col_count="cnt")
    assert r["statistic"] == 0.0
    assert r["p_value"] == 1.0


def test_glycosylation_clone_summary_is_order_independent():
    """IDs must affect neither within-clone fraction nor dominant status."""
    from repseq.glycosylation import summarize_sequons

    db = pd.DataFrame({
        "sequence_id": ["seqA", "seqB"],
        "clone_id": ["c1", "c1"],
        "nglyc_n_gained": [0, 1],
        "nglyc_n_lost": [0, 0],
        "nglyc_gained_cdr": ["", "CDR3"],
        "duplicate_count": [5, 3],
    })
    r1 = summarize_sequons(db)

    db2 = db.copy()
    db2["sequence_id"] = ["seqZ", "seqA"]
    r2 = summarize_sequons(db2)

    # Compatibility alias: this clone has at least one positive member.
    assert r1.loc[0, "pct_with_gained"] == r2.loc[0, "pct_with_gained"] == 100.0
    assert r1.loc[0, "mean_clone_sequon_positive_fraction"] == 0.5
    assert r2.loc[0, "mean_clone_sequon_positive_fraction"] == 0.5
    assert r1.loc[0, "pct_clones_dominant_sequon_positive"] == 0.0
    assert r2.loc[0, "pct_clones_dominant_sequon_positive"] == 0.0


def test_pbs_matrix_keeps_both_groups_when_barcodes_collide():
    """Regression: a bare 10x cell_id barcode recurring across samples made
    the global drop_duplicates(unit_key) keep only the first sample's cell.
    """
    from repseq.pseudobulk import _pbs_matrix, resolve_cell_key

    df = pd.DataFrame({"cell_id": ["BC-1", "BC-1"], "sample_id": ["A", "B"]})
    unit_key = resolve_cell_key(df, None)
    mat, units = _pbs_matrix(df, "sample_id", pd.Index(["A", "B"]), unit_key)
    assert mat.sum(axis=0).tolist() == [1, 1]


def test_require_vdj_cell_does_not_pair_unrelated_barcode_less_rows():
    """Regression: NaN cell_id matched any other NaN cell_id via isin(), so an
    unrelated barcode-less light chain from a different sample was kept as if
    it were the light-chain partner of a barcode-less heavy chain.
    """
    from repseq.pseudobulk import filter_vdj_cells

    df = pd.DataFrame({
        "cell_id": [None, None, "BC-3", "BC-3"],
        "sample_id": ["A", "B", "C", "C"],
        "locus": ["IGH", "IGK", "IGH", "IGK"],
        "v_call": ["IGHV1-2*02", "IGKV2-30*01", "IGHV1-2*02", "IGKV1-5*01"],
        "j_call": ["IGHJ4*02", "IGKJ1*01", "IGHJ4*02", "IGKJ2*01"],
        "productive": ["T", "T", "T", "T"],
    })
    out = filter_vdj_cells(df, require_vdj_cell=True)
    assert set(out["sample_id"]) == {"C"}
    assert len(out) == 2


def test_vj_usage_pca_identical_groups_returns_zero_not_nan():
    """Regression: two groups with identical usage gave 0/0 -> NaN + a
    RuntimeWarning instead of the well-defined "nothing to explain" case.
    """
    from repseq.vj import vj_usage_pca

    rows = []
    for s in ("A", "B"):
        for _ in range(20):
            rows.append({"sample_id": s, "v_call": "IGHV1-2*02", "j_call": "IGHJ4*02"})
    db = pd.DataFrame(rows)

    with np.errstate(invalid="raise"):
        r = vj_usage_pca(db)
    assert not np.isnan(r["variance_ratio"]).any()


def test_a_dual_vdj_cell_does_not_merge_its_two_receptors():
    """_assign_clone_ids writes a plain dict[cell_id] = clone_id.

    In use_only_vdj mode the VDJ rows were not deduplicated to one per cell
    (the paired branch does exactly that, for exactly this reason), so a cell
    with two distinct VDJ contigs had its map entry overwritten by whichever
    junction group came last. Both of its receptors collapsed into one clone,
    and a different cell holding an identical receptor was left in another --
    silently, with the row count unchanged.
    """
    import pandas as pd

    from repseq.tcr_clone import define_tcr_clone

    db = pd.DataFrame([
        # c1 carries two different TRB receptors
        dict(sequence_id="c1a", cell_id="c1", locus="TRB", v_call="TRBV1",
             j_call="TRBJ1", junction="TGTAAAA", productive="T"),
        dict(sequence_id="c1b", cell_id="c1", locus="TRB", v_call="TRBV2",
             j_call="TRBJ2", junction="TGTCCCCCC", productive="T"),
        # c2's receptor is identical to c1's FIRST one
        dict(sequence_id="c2a", cell_id="c2", locus="TRB", v_call="TRBV1",
             j_call="TRBJ1", junction="TGTAAAA", productive="T"),
    ])
    db["junction_length"] = db["junction"].str.len()
    out, _failed = define_tcr_clone(
        db, col_cell="cell_id", col_locus="locus",
        single_cell_mode=True, use_only_vdj=True)
    by_id = dict(zip(out["sequence_id"], out["clone_id"]))

    # c1's first contig and c2 are the same receptor, so they share a clone.
    assert by_id["c1a"] == by_id["c2a"], (
        f"identical receptors split across clones: {by_id}")


def test_dominant_pair_reconciles_rows_under_a_duplicated_index():
    """Every bookkeeping structure stored index LABELS, and .loc[label]
    returns every row sharing it -- so a concatenated table (pd.concat without
    ignore_index) came back with rows duplicated and the counts no longer
    reconciling."""
    import pandas as pd

    from repseq.dominant_pair import dominant_pair_qc

    def cell(cid, n):
        return [dict(sequence_id=f"{cid}_h", cell_id=cid, locus="IGH",
                     productive="T", umi_count=10 * n, v_call="IGHV1",
                     j_call="IGHJ4", junction="TGT"),
                dict(sequence_id=f"{cid}_l", cell_id=cid, locus="IGK",
                     productive="T", umi_count=5 * n, v_call="IGKV1",
                     j_call="IGKJ1", junction="TGT")]

    df = pd.DataFrame(cell("c1", 1) + cell("c2", 2))
    df.index = [0, 1, 0, 1]                      # what concat leaves behind

    passed, failed, _stats = dominant_pair_qc(df, col_cell="cell_id")
    assert len(passed) + len(failed) == len(df), (
        f"{len(df)} rows in, {len(passed)}+{len(failed)} out")


def test_a_literal_nan_in_the_samplesheet_is_not_a_category(tmp_path):
    """DataFrame.to_csv() writes missing values as the text "nan".

    That string is truthy, so it was written into tissue/cell_type for every
    row of that sample and flowed on into collapse's grouping and every report
    keyed on those columns -- a fake compartment that looks like a real one.
    """
    import pandas as pd

    from repseq.cli.pipeline import BCRWorkflow, WorkflowConfig

    ann = tmp_path / "data" / "annotate_fastq" / "S1"
    ann.mkdir(parents=True)
    pd.DataFrame([{"sequence_id": "r1", "locus": "IGH", "cdr3": "AAA"}]).to_csv(
        ann / "S1_qc-pass.tsv", sep="\t", index=False)

    cfg = WorkflowConfig(run_id="run", run_type="bulk", dataset_root=tmp_path,
                         input_type="fastq")
    cfg.data_dir = lambda: tmp_path / "data"
    pipe = BCRWorkflow.__new__(BCRWorkflow)
    pipe.config = cfg
    pipe._samplesheet_rows = [{
        "sample_id": "S1", "subject_id": "SUBJ",
        # what a round-tripped samplesheet actually contains
        "tissue": "nan", "celltype": "GC", "sex": "None",
    }]

    out = pipe._concat_tsvs_for_subject(
        "SUBJ", ["S1"], [tmp_path / "data" / "annotate_fastq"],
        "_qc-pass.tsv", tmp_path / "out", "annotate_heavy")

    # keep_default_na=False: read_csv turns the literal text "nan" back into
    # NaN, so an isna() assertion cannot tell "the column was never written"
    # from "the column holds the string 'nan'" -- which is the whole question.
    df = pd.read_csv(out, sep="\t", keep_default_na=False, dtype=str)
    for col in ("tissue", "sex"):
        assert col not in df.columns or (df[col] == "").all(), \
            f"a missing value became a real {col}: {df[col].tolist()}"
    # a real value still comes through
    assert df["cell_type"].eq("GC").all()
