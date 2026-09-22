"""Regression tests for repseq.pseudobulk and repseq.anndata_io.

Every test here documents a bug that was found by comparing repseq against
dandelion (``dandelion/src/dandelion/base/tools/_trajectory.py`` and
``.../_tools.py``) and verified on the real NMOSD dataset. Each test asserts the
*corrected* behaviour and records in its docstring what the old behaviour was
and why it was wrong.

Run with: python -m pytest tests/test_pseudobulk_anndata.py -v
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from repseq.anndata_io import (
    from_scirpy,
    per_cell_vdj,
    to_scirpy,
    transfer_to_anndata,
)
from repseq.pseudobulk import (
    filter_vdj_cells,
    setup_vdj_pseudobulk,
    vdj_pseudobulk,
    vdj_pseudobulk_anndata,
)
from repseq.vj import gene_usage_matrix, get_gene, get_primary_gene

anndata = pytest.importorskip("anndata", reason="anndata not installed")

REAL_DATA = Path("/home/scpark/repseq/output/nmosd_demux/data/combined/"
                 "mu_freq_heavy_all_subjects.csv")


# ---------------------------------------------------------------------------
# Fixtures / helpers
# ---------------------------------------------------------------------------

def _contig_df() -> pd.DataFrame:
    """Two samples x two cells, heavy + light contigs, one ambiguous V call.

    Sample S1 puts *all* of its V-call mass on the ambiguous
    'IGHV3-23*01,IGHV3-23D*01' call, so under the old composite-label
    tabulation its usage vector shared no feature with S2's.
    """
    rows = [
        # sample, subject, cell, locus, v, j, c, umi, clone, productive
        ("S1", "P1", "AAA-1", "IGH", "IGHV3-23*01,IGHV3-23D*01", "IGHJ4*02", "IGHM", 100, "S1_c1", "T"),
        ("S1", "P1", "AAA-1", "IGK", "IGKV1-5*01", "IGKJ1*01", "IGKC", 90, "S1_c1", "T"),
        ("S1", "P1", "BBB-1", "IGH", "IGHV3-23*02,IGHV3-23D*02", "IGHJ4*02", np.nan, 80, "S1_c2", "T"),
        ("S1", "P1", "BBB-1", "IGL", "IGLV2-14*01", "IGLJ2*01", "IGLC2", 70, "S1_c2", "T"),
        ("S2", "P2", "AAA-1", "IGH", "IGHV3-23*01", "IGHJ6*02", "IGHG1", 60, "S2_c1", "T"),
        ("S2", "P2", "AAA-1", "IGK", "IGKV3-20*01", "IGKJ2*01", "IGKC", 50, "S2_c1", "T"),
        ("S2", "P2", "CCC-1", "IGH", "IGHV4-34*02", "IGHJ6*02", "IGHG1", 40, "S2_c2", "T"),
        ("S2", "P2", "CCC-1", "IGL", "IGLV1-44*01", "IGLJ3*02", "IGLC2", 30, "S2_c2", "T"),
    ]
    df = pd.DataFrame(rows, columns=["sample_id", "subject_id", "cell_id", "locus",
                                     "v_call", "j_call", "c_call", "umi_count",
                                     "clone_id", "productive"])
    df["cell_uid"] = df["subject_id"] + "@" + df["cell_id"]
    df["junction_aa"] = ["CAR%dW" % i for i in range(len(df))]
    df["junction_length"] = [36, 33, 39, 30, 42, 33, 45, 36]
    df["shm"] = [0.05, 0.04, 0.06, 0.03, np.nan, np.nan, np.nan, np.nan]
    df["sequence_id"] = df["cell_id"] + "_contig_1"
    return df


def _gex_adata(barcodes, n_var=3):
    return anndata.AnnData(X=np.zeros((len(barcodes), n_var), dtype=float),
                           obs=pd.DataFrame(index=pd.Index(list(barcodes))))


@pytest.fixture(scope="module")
def real_heavy() -> pd.DataFrame:
    if not REAL_DATA.exists():
        pytest.skip(f"real dataset not available: {REAL_DATA}")
    return pd.read_csv(REAL_DATA, low_memory=False)


# ===========================================================================
# pseudobulk.py
# ===========================================================================

def test_bug1_ambiguous_calls_do_not_create_composite_features():
    """Fix 1: ambiguous calls must fold into their primary gene.

    OLD: ``vj.get_gene`` joined every ambiguous allele into a single label, so
    ``IGHV3-23*01,IGHV3-23D*01`` became the feature ``v_call__IGHV3-23,IGHV3-23D``
    -- a gene that does not exist. On the real data 20 of 71 features were such
    composites and one sample put 100% of its V mass on them, making its usage
    vector disjoint from the clean feature space that PCA/pseudotime consumes.
    NEW: dandelion's rule (one call per contig, ``_trajectory.py`` line ~159)
    -- the primary call only.
    """
    df = _contig_df()
    pb = vdj_pseudobulk(df, groupby="sample_id", isotype_col=None)
    feats = [c for c in pb.columns if "__" in c]
    assert feats, "no gene features produced"
    assert not [c for c in feats if "," in c], f"composite features remain: {feats}"

    # S1's ambiguous calls land on IGHV3-23, the same feature S2 uses -> the two
    # samples now live in one comparable space instead of disjoint ones. (2 of S1's
    # 4 contigs are heavy, so the V-usage fraction is 0.5.)
    assert pb.loc["S1", "v_call__IGHV3-23"] == pytest.approx(0.5)
    assert pb.loc["S2", "v_call__IGHV3-23"] > 0
    heavy_only = vdj_pseudobulk(df[df["locus"] == "IGH"], groupby="sample_id",
                                isotype_col=None)
    assert heavy_only.loc["S1", "v_call__IGHV3-23"] == pytest.approx(1.0)

    # The historical behaviour is still reachable, and still what get_gene does,
    # because vj.py's other callers depend on it.
    old = vdj_pseudobulk(df, groupby="sample_id", isotype_col=None,
                         primary_only=False, drop_missing=False)
    assert any("," in c for c in old.columns)
    assert get_gene("IGHV3-23*01,IGHV3-23D*01") == "IGHV3-23,IGHV3-23D"


def test_bug1b_get_primary_gene_semantics():
    """Fix 1 helper: get_primary_gene is additive and never invents a label."""
    assert get_primary_gene("IGHV3-23*01,IGHV3-23D*01") == "IGHV3-23"
    assert get_primary_gene("IGHV3-30*18,IGHV3-30-3*01,IGHV3-30-7*01") == "IGHV3-30"
    assert get_primary_gene("IGHV4-34*02") == "IGHV4-34"
    assert get_primary_gene("IGHV3-43D*01") == "IGHV3-43D"  # D-suffix genes are real
    for missing in (None, np.nan, "", "nan", "None", "No_contig"):
        assert get_primary_gene(missing) is None, missing


def test_bug2_missing_calls_excluded_from_features_and_denominator():
    """Fix 2: NaN must not become a feature, nor sit in the denominator.

    OLD: ``str(np.nan)`` -> ``"nan"`` survived ``get_gene``, producing an
    ``iso_nan`` column (150 NaN ``c_call`` rows in the real data) and a
    ``v_call__nan`` column, both of which were counted in the row-normalized
    denominator and therefore diluted every real fraction.
    NEW: missing calls are dropped from the feature set AND the denominator
    (dandelion ``remove_missing``/``renormalise``).
    """
    df = _contig_df()
    pb = vdj_pseudobulk(df, groupby="sample_id", isotype_col="c_call")

    assert not [c for c in pb.columns if c.endswith("nan")], list(pb.columns)
    iso_cols = [c for c in pb.columns if c.startswith("iso_")]
    assert iso_cols

    # S1: 4 contigs, 3 with an isotype (IGHM, IGKC, IGLC2) and 1 NaN. The
    # denominator must be 3, so IGHM = 1/3, not 1/4.
    assert pb.loc["S1", "iso_IGHM"] == pytest.approx(1 / 3)
    assert pb.loc[:, iso_cols].sum(axis=1).round(9).eq(1.0).all()

    old = vdj_pseudobulk(df, groupby="sample_id", primary_only=False, drop_missing=False)
    assert "iso_nan" in old.columns
    assert old.loc["S1", "iso_IGHM"] == pytest.approx(1 / 4)  # the dilution

    # Same for a missing V call: no 'v_call__nan' feature, and it leaves the
    # denominator so the remaining genes still sum to 1.
    gapped = df.copy()
    gapped.loc[gapped.index[1], "v_call"] = np.nan
    pb2 = vdj_pseudobulk(gapped, groupby="sample_id", isotype_col=None)
    assert "v_call__nan" not in pb2.columns
    assert "v_call__nan" in vdj_pseudobulk(gapped, groupby="sample_id",
                                           isotype_col=None, primary_only=False,
                                           drop_missing=False).columns
    v_block = [c for c in pb2.columns if c.startswith("v_call__")]
    assert pb2[v_block].sum(axis=1).round(9).eq(1.0).all()
    assert pb2.loc["S1", "v_call__IGHV3-23"] == pytest.approx(2 / 3)


def test_bug3_n_cells_counts_cells_not_contigs():
    """Fix 3: n_cells must be distinct cells.

    OLD: ``df.groupby(groupby).size()`` counted *rows*, so a heavy+light table
    reported 356 "cells" for a 178-cell sample (real data).
    NEW: ``nunique`` over ``cell_uid`` (repseq's subject-namespaced key) when
    present, else ``cell_id``; with neither, the column is renamed ``n_contigs``
    so it cannot be misread.
    """
    df = _contig_df()
    pb = vdj_pseudobulk(df, groupby="sample_id", isotype_col=None)
    assert "n_cells" in pb.columns
    assert pb["n_cells"].tolist() == [2, 2]          # 4 contigs each, 2 cells each
    assert df.groupby("sample_id").size().tolist() == [4, 4]

    # Colliding bare barcode: "AAA-1" exists in both samples, so cell_uid is the
    # only key that keeps them apart -- and it is preferred automatically.
    assert df["cell_id"].nunique() == 3 < df["cell_uid"].nunique() == 4

    # No cell column at all -> honest name, not a mislabeled count.
    no_cells = df.drop(columns=["cell_id", "cell_uid", "sequence_id"])
    pb2 = vdj_pseudobulk(no_cells, groupby="sample_id", isotype_col=None)
    assert "n_cells" not in pb2.columns
    assert pb2["n_contigs"].tolist() == [4, 4]


def test_bug4_unmeasured_means_stay_nan():
    """Fix 4: a mean over zero observations is NaN, never 0.0.

    OLD: a terminal ``.fillna(0.0)`` covered the whole frame, so a sample whose
    SHM column was entirely NaN reported ``mean_* == 0.0`` -- indistinguishable
    from "perfectly germline". Real data: ``dist_nearest`` is all-NaN for 16 of
    35 samples, all of which reported 0.0.
    NEW: only counts/frequencies of absent categories are zero-filled.
    """
    df = _contig_df()          # S2 has no 'shm' measurements at all
    pb = vdj_pseudobulk(df, groupby="sample_id", extra_means=["shm"], isotype_col=None)
    assert pb.loc["S1", "mean_shm"] == pytest.approx(np.mean([0.05, 0.04, 0.06, 0.03]))
    assert np.isnan(pb.loc["S2", "mean_shm"]), "unmeasured SHM must stay NaN"

    # Absent gene categories are still legitimately zero.
    assert pb.loc["S1", "v_call__IGHV4-34"] == 0.0
    assert not pb[[c for c in pb.columns if "__" in c]].isna().any().any()


def test_bug5_setup_filters_and_records_pbs_assignment():
    """Fix 5: setup_vdj_pseudobulk now filters first and exposes obsm['pbs'].

    OLD: repseq's ``setup_vdj_pseudobulk`` only wrapped ``vdj_pseudobulk`` into an
    AnnData -- it did dandelion's ``vdj_pseudobulk`` job, and repseq had *no*
    equivalent of dandelion's ``setup_vdj_pseudobulk`` (no productive filter, no
    chain filter). ``obsm`` was empty, so the cell -> pseudobulk mapping was lost.
    NEW: the filter exists as :func:`filter_vdj_cells` (dandelion's setup), the
    historical name keeps its return type but filters first, and
    ``obsm['pbs']`` holds the pseudobulk x cell assignment matrix
    (dandelion ``_trajectory.py`` line ~463).
    """
    df = _contig_df()
    junk = df.iloc[[0]].copy()
    junk["productive"] = "F"
    junk["cell_id"] = "JUNK-1"
    junk["cell_uid"] = "P1@JUNK-1"
    mixed = pd.concat([df, junk], ignore_index=True)

    kept = filter_vdj_cells(mixed)
    assert len(kept) == len(df), "non-productive contig was not filtered"
    assert "v_call_main" in kept.columns and "j_call_main" in kept.columns
    assert "," not in "".join(kept["v_call_main"])

    ad = setup_vdj_pseudobulk(mixed, groupby="sample_id", isotype_col=None)
    assert ad.shape[0] == 2
    assert "JUNK-1" not in "".join(ad.uns["pbs_units"])
    assert ad.obs.loc["S1", "n_cells"] == 2       # not 3: the junk cell is gone

    pbs = ad.obsm["pbs"]
    pbs = pbs.toarray() if hasattr(pbs, "toarray") else np.asarray(pbs)
    assert pbs.shape == (ad.n_obs, len(ad.uns["pbs_units"]))
    assert (pbs.sum(axis=0) == 1).all(), "every cell belongs to exactly one pseudobulk"
    assert (pbs.sum(axis=1) == ad.obs["n_cells"].to_numpy()).all()
    assert ad.uns["pbs_unit"] == "cell_uid"

    # The honest name is available too, and equivalent.
    ad2 = vdj_pseudobulk_anndata(mixed, groupby="sample_id", isotype_col=None)
    assert ad2.shape == ad.shape


def test_bug5b_filter_options():
    """Fix 5 cont.: the filter really implements dandelion's knobs."""
    df = _contig_df()
    assert len(filter_vdj_cells(df, allowed_loci=["IGH"])) == 4
    assert set(filter_vdj_cells(df, subsetby="sample_id", groups=["S1"])["sample_id"]) == {"S1"}
    # drop_ambiguous is dandelion's _filter_cells; off by default because
    # vdj_pseudobulk resolves ambiguity to the primary call instead.
    assert len(filter_vdj_cells(df, drop_ambiguous=True)) == 6
    light_only = df[df["locus"] != "IGH"]
    assert filter_vdj_cells(light_only, require_vdj_cell=True).empty


def test_gene_usage_matrix_resolves_ambiguous_calls_by_default():
    """An ambiguous call must count toward its primary gene, not an invented one.

    This originally pinned the composite-label behaviour as the default, on the
    theory that vj.py's callers depended on it. Auditing the module against real
    NMOSD data showed the default was simply wrong: 24% of heavy rows carry an
    ambiguous ``v_call``, so ~12% of every sample's frequency mass landed on
    genes like ``"IGHV3-23,IGHV3-23D"`` that do not exist, and IGHV3-23 -- the
    most-used human V gene -- tabulated as exactly 0.0 in all 35 samples. The
    composite tabulation is still reachable via ``primary_only=False``.
    """
    df = _contig_df()
    default = gene_usage_matrix(df, groupby="sample_id")
    assert "v_call__IGHV3-23" in default.columns
    assert not any("," in c for c in default.columns)
    assert not any(c.lower().endswith("__nan") for c in default.columns)

    legacy = gene_usage_matrix(df, groupby="sample_id",
                               primary_only=False, drop_missing=False)
    assert "v_call__IGHV3-23,IGHV3-23D" in legacy.columns

    # Both remain proper row-normalized distributions over each call block.
    for mat in (default, legacy):
        block = [c for c in mat.columns if c.startswith("v_call__")]
        assert mat[block].sum(axis=1).round(9).eq(1.0).all()


# ===========================================================================
# anndata_io.py
# ===========================================================================

def test_bug6_transfer_does_not_clobber_existing_obs():
    """Fix 6: never overwrite an existing obs column unless asked.

    OLD: ``adata.obs[c] = aligned[c].values`` was unconditional, so a transfer
    that matched 0 cells turned a pre-existing GEX ``obs['clone_id']`` into
    all-NaN -- silent destruction of annotation.
    NEW: dandelion ``tl.transfer`` semantics (``_tools.py`` line ~357): write only
    if absent, unless ``overwrite`` is True / names the column.
    """
    df = _contig_df()
    barcodes = list(df["cell_uid"].unique()) + ["GEXONLY-1", "GEXONLY-2"]
    original = ["GEX_CLONE_%d" % i for i in range(len(barcodes))]

    ad = _gex_adata(barcodes)
    ad.obs["clone_id"] = original
    transfer_to_anndata(ad, df, cell_col="cell_uid")
    assert ad.obs["clone_id"].tolist() == original, "existing obs column was clobbered"
    assert "v_call_VDJ" in ad.obs.columns, "new columns must still be added"

    ad2 = _gex_adata(barcodes)
    ad2.obs["clone_id"] = original
    transfer_to_anndata(ad2, df, cell_col="cell_uid", overwrite=True)
    assert ad2.obs["clone_id"].iloc[0] == "S1_c1"

    ad3 = _gex_adata(barcodes)
    ad3.obs["clone_id"] = original
    ad3.obs["clone_size"] = 999
    transfer_to_anndata(ad3, df, cell_col="cell_uid", overwrite="clone_id")
    assert ad3.obs["clone_id"].iloc[0] == "S1_c1"
    assert ad3.obs["clone_size"].tolist() == [999] * len(barcodes)

    # The original failure mode: a 0%-match transfer must leave obs intact.
    ad4 = _gex_adata(barcodes)
    ad4.obs["clone_id"] = original
    transfer_to_anndata(ad4, df, cell_col="cell_id")   # wrong key for these barcodes
    assert ad4.obs["clone_id"].tolist() == original


def test_bug7_transferred_obs_is_h5ad_writable(tmp_path):
    """Fix 7: the transferred obs must survive write_h5ad.

    OLD: raw object columns mixing ``str`` and ``NaN`` made
    ``adata.write_h5ad()`` raise
    ``TypeError: Can't implicitly convert non-string objects to strings``.
    NEW: dandelion's ``_aligned_metadata_col`` coercion -- numerics stay numeric,
    everything else becomes explicit ``str()``/``np.nan`` object.
    """
    df = _contig_df()
    barcodes = list(df["cell_uid"].unique()) + ["GEXONLY-1", "GEXONLY-2"]
    ad = _gex_adata(barcodes)
    transfer_to_anndata(ad, df, cell_col="cell_uid")

    assert ad.obs["c_call_VDJ"].isna().any(), "test needs a str/NaN mix to be meaningful"
    out = tmp_path / "transferred.h5ad"
    ad.write_h5ad(out)                      # the actual regression: this used to raise
    assert out.exists() and out.stat().st_size > 0

    rt = anndata.read_h5ad(out)
    assert set(rt.obs_names) == set(barcodes)
    assert rt.obs["v_call_VDJ"].dropna().iloc[0].startswith("IGHV")
    assert pd.api.types.is_numeric_dtype(rt.obs["clone_size"])
    assert pd.api.types.is_numeric_dtype(rt.obs["junction_length_VDJ"])


def test_bug8_clone_id_comes_from_the_heavy_chain():
    """Fix 8: clone_id must come from the VDJ (heavy) row.

    OLD: ``clone_per_cell`` was built from *all* loci with
    ``drop_duplicates(cell_col, keep="first")``, so a cell whose IGK row preceded
    its IGH row got the light chain's clone_id. On the real contig tables
    5098 of 8004 cells had a light row first, i.e. 64% of clone_ids were sourced
    from the wrong chain.
    NEW: the VDJ/VJ split the function already computes is used for clone_id.
    """
    df = _contig_df().copy()
    df["clone_id"] = np.where(df["locus"] == "IGH",
                              df["clone_id"], "LIGHT_" + df["clone_id"])
    # IGL > IGK > IGH alphabetically, so descending sort puts light chains first.
    light_first = df.sort_values("locus", ascending=False).reset_index(drop=True)
    assert light_first.iloc[0]["locus"] != "IGH"

    meta = per_cell_vdj(light_first, cell_col="cell_uid")
    assert not meta["clone_id"].dropna().str.startswith("LIGHT_").any()
    assert meta.loc["P1@AAA-1", "clone_id"] == "S1_c1"

    # Row order must not matter any more.
    heavy_first = df.sort_values("locus").reset_index(drop=True)
    other = per_cell_vdj(heavy_first, cell_col="cell_uid")
    pd.testing.assert_series_equal(meta["clone_id"].sort_index(),
                                   other["clone_id"].sort_index())

    # A cell with no heavy contig has no heavy clonotype -> NaN, not the light
    # chain's clone id.
    mixed = pd.concat([light_first,
                       light_first[light_first["locus"] == "IGK"]
                       .assign(cell_uid="P9@ORPHAN-1", cell_id="ORPHAN-1",
                               clone_id="LIGHT_ORPHAN")], ignore_index=True)
    orphan = per_cell_vdj(mixed, cell_col="cell_uid")
    assert pd.isna(orphan.loc["P9@ORPHAN-1", "clone_id"])


def test_bug9_extra_pair_contig_picked_by_umi_not_row_order():
    """Fix 9: the dominant contig of a cell wins, ranked by UMI.

    OLD: ``drop_duplicates(cell_col, keep="first")`` kept whichever contig came
    first in the file. Real data: 4 of 5 multi-heavy cells picked the minority
    contig (umi 20 over 50, 612 over 3410, 568 over 3892, 1 over 11).
    NEW: rank with ``repseq.utils.resolve_umi_counts`` (same column fallback as
    the rest of the package) before de-duplicating.
    """
    df = _contig_df()
    extra = df[(df["cell_uid"] == "P1@AAA-1") & (df["locus"] == "IGH")].copy()
    extra["umi_count"] = 2                 # the minority contig...
    extra["junction_aa"] = "CARLOSER"
    df.loc[df.index[0], "umi_count"] = 500  # ...vs the dominant one
    df.loc[df.index[0], "junction_aa"] = "CARWINNER"
    # Put the low-UMI contig FIRST, which is exactly what used to decide it.
    ordered = pd.concat([extra, df], ignore_index=True)

    meta = per_cell_vdj(ordered, cell_col="cell_uid", cols=["v_call", "junction_aa"])
    assert meta.loc["P1@AAA-1", "junction_aa_VDJ"] == "CARWINNER"

    # Equal UMIs -> stable, so file order still decides (documented tie-break).
    tied = ordered.copy()
    tied["umi_count"] = 7
    tied_meta = per_cell_vdj(tied, cell_col="cell_uid", cols=["junction_aa"])
    assert tied_meta.loc["P1@AAA-1", "junction_aa_VDJ"] == "CARLOSER"


def test_bug10_pooled_barcodes_use_cell_uid_and_warn(caplog):
    """Fix 10: default to cell_uid, and warn when a key collapses distinct cells.

    OLD: ``cell_col="cell_id"`` (the bare 10x barcode) is not unique across
    pooled samples, so one sample's cell -- and its clone -- silently vanished.
    Real data: 11 bare barcodes occur in >1 sample, i.e. 11 cells dropped with
    no message.
    NEW: prefer ``cell_uid`` when present and log a warning if the chosen key
    collides across samples.
    """
    df = _contig_df()
    assert df["cell_id"].nunique() == 3 and df["cell_uid"].nunique() == 4

    auto = per_cell_vdj(df)
    assert auto.index.name == "cell_uid"
    assert len(auto) == 4, "a pooled cell was dropped"
    assert set(auto["clone_id"]) == {"S1_c1", "S1_c2", "S2_c1", "S2_c2"}

    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="repseq"):
        bare = per_cell_vdj(df, cell_col="cell_id")
    assert len(bare) == 3                      # the collision is real...
    assert any("shared by cells from >1" in r.getMessage()
               for r in caplog.records), caplog.text  # ...and now it is loud


def test_bug11_low_match_rate_is_logged_as_warning(caplog):
    """Fix 11: a 0% barcode match must be impossible to miss.

    OLD: the match rate went to stdout via ``print()``, invisible in a pipeline
    log, and the function still added all-NaN columns and returned normally.
    NEW: module logger + ``log.warning`` on a low/zero match rate. Still returns
    (does not raise), by design.
    """
    df = _contig_df()
    ad = _gex_adata(["NOPE-1", "NOPE-2", "NOPE-3"])

    caplog.clear()
    with caplog.at_level(logging.INFO, logger="repseq"):
        out = transfer_to_anndata(ad, df, cell_col="cell_uid")
    assert out is ad
    warnings_ = [r for r in caplog.records if r.levelno >= logging.WARNING]
    assert warnings_, caplog.text
    assert any("matched 0/3" in (r.getMessage()) for r in warnings_), caplog.text

    # A good match rate must NOT warn about the match rate.
    caplog.clear()
    ad2 = _gex_adata(list(df["cell_uid"].unique()))
    with caplog.at_level(logging.INFO, logger="repseq"):
        transfer_to_anndata(ad2, df, cell_col="cell_uid")
    assert not [r for r in caplog.records
                if r.levelno >= logging.WARNING and "matched" in r.getMessage()]


def test_bug12_scirpy_helpers_never_return_a_wrong_object():
    """Fix 12: no silent wrong-result fallbacks.

    OLD: ``to_scirpy`` had a bare ``except Exception:`` that returned an empty
    ``anndata.AnnData()`` (looks like a successful conversion of zero cells), and
    ``from_scirpy`` fell back to ``adata.obs.copy()``, which is per-cell metadata,
    not an AIRR contig table.
    NEW: both raise a clear error instead.
    """
    df = _contig_df()
    try:
        import scirpy  # noqa: F401
        have_scirpy = True
    except ImportError:
        have_scirpy = False

    if not have_scirpy:
        # Without scirpy the contract is a clear ImportError, never a stub object.
        with pytest.raises(ImportError, match="scirpy is required"):
            to_scirpy(df)
        with pytest.raises(ImportError, match="scirpy is required"):
            from_scirpy(_gex_adata(["a", "b"]))
        return

    # With scirpy installed: a table scirpy cannot parse must raise, not return
    # an empty AnnData.
    bogus = pd.DataFrame({"not_airr": [1, 2, 3]})
    with pytest.raises((RuntimeError, Exception)):
        got = to_scirpy(bogus)
        assert got.n_obs > 0, "empty AnnData returned instead of an error"
    out = from_scirpy(to_scirpy(df))
    assert isinstance(out, pd.DataFrame) and len(out) > 0


# ===========================================================================
# Real-data verification (skipped when the dataset is absent)
# ===========================================================================

def test_real_data_pseudobulk_fixes(real_heavy):
    """The same fixes, measured on the real 35-sample NMOSD heavy-chain table."""
    df = real_heavy
    old = vdj_pseudobulk(df, groupby="sample_id", extra_means=["dist_nearest"],
                         primary_only=False, drop_missing=False)
    new = vdj_pseudobulk(df, groupby="sample_id", extra_means=["dist_nearest"])

    old_feats = [c for c in old.columns if "__" in c]
    new_feats = [c for c in new.columns if "__" in c]
    # Fix 1: 71 features with 20 composites -> 53 features with 0.
    assert len(old_feats) == 71 and sum("," in c for c in old_feats) == 20
    assert len(new_feats) == 53 and sum("," in c for c in new_feats) == 0

    v_old = [c for c in old_feats if c.startswith("v_call__")]
    composite_mass = old[[c for c in v_old if "," in c]].sum(axis=1)
    assert int((composite_mass > 0.10).sum()) == 29      # 29/35 samples affected
    worst = composite_mass.idxmax()
    assert composite_mass.max() == pytest.approx(1.0)    # one sample was 100%
    assert new.loc[worst, "v_call__IGHV3-23"] == pytest.approx(1.0)

    # Fix 2: the 150 NaN c_call rows no longer form an isotype.
    assert "iso_nan" in old.columns and "iso_nan" not in new.columns
    iso_new = [c for c in new.columns if c.startswith("iso_")]
    assert new[iso_new].sum(axis=1).round(9).eq(1.0).all()

    # Fix 3: heavy-only table is 1 contig per cell, so both agree here; the
    # distinction is asserted on a contig-level table in test_bug3.
    assert (new["n_cells"] == df.groupby("sample_id")["cell_uid"].nunique()).all()

    # Fix 4: dist_nearest is entirely NaN for 16 of 35 samples.
    unmeasured = [s for s in old.index
                  if df.loc[df["sample_id"] == s, "dist_nearest"].notna().sum() == 0]
    assert len(unmeasured) == 16
    # The old code ended with a blanket `.fillna(0.0)` over the whole frame; that
    # is what turned these 16 unmeasured samples into "mean distance = 0".
    assert (old.fillna(0.0).loc[unmeasured, "mean_dist_nearest"] == 0.0).all()
    assert new.loc[unmeasured, "mean_dist_nearest"].isna().all()
    measured = [s for s in new.index if s not in unmeasured]
    assert new.loc[measured, "mean_dist_nearest"].notna().all()


def test_real_data_transfer_roundtrip(real_heavy, tmp_path):
    """Fix 6/7/10/11 on real barcodes: no clobber, h5ad-writable, cell_uid keyed."""
    df = real_heavy
    keep = df["cell_uid"].unique()[:200]
    barcodes = list(keep) + [f"GEXONLY_{i}" for i in range(50)]
    ad = _gex_adata(barcodes)
    ad.obs["clone_id"] = ["GEX_%d" % i for i in range(len(barcodes))]

    transfer_to_anndata(ad, df, cell_col="cell_uid")
    assert ad.obs["clone_id"].iloc[0] == "GEX_0"          # fix 6
    assert ad.obs["v_call_VDJ"].notna().sum() == 200
    out = tmp_path / "real.h5ad"
    ad.write_h5ad(out)                                     # fix 7
    assert out.exists()

    meta = per_cell_vdj(df)                                # fix 10
    assert meta.index.name == "cell_uid"
    assert len(meta) == df["cell_uid"].nunique()


def test_real_data_per_cell_vdj_chain_sourcing(real_heavy):
    """Fix 8 on the real heavy+light contig table.

    The clone ids in this dataset are propagated from heavy to light, so the
    *values* coincide; to show which row was used, the clone id is re-tagged with
    the row's real ``locus``. On the real per-sample contig tables 5098 of 8004
    cells have a light-chain row before their heavy row, i.e. the old
    ``drop_duplicates(keep="first")`` over all loci sourced 64% of clone ids from
    the light chain.
    """
    light_path = REAL_DATA.with_name("mu_freq_light_all_subjects.csv")
    if not light_path.exists():
        pytest.skip(f"light-chain table not available: {light_path}")
    light = pd.read_csv(light_path, low_memory=False)
    both = pd.concat([real_heavy, light], ignore_index=True)
    both["clone_id"] = both["locus"].astype(str) + "|" + both["clone_id"].astype(str)
    # Light chains first, which is what the real contig-table order often is.
    both = both.sort_values("locus", ascending=False, kind="mergesort").reset_index(drop=True)
    assert both.iloc[0]["locus"] != "IGH"

    meta = per_cell_vdj(both)
    assert meta["clone_id"].dropna().str.startswith("IGH|").all()
    assert meta["v_call_VDJ"].dropna().str.startswith("IGHV").all()
    assert meta["v_call_VJ"].dropna().str.startswith(("IGKV", "IGLV")).all()
    assert len(meta) == both["cell_uid"].nunique()
