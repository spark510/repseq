"""Tests for repseq.stats_testing: permutation tests for gene-usage and
clone-size differences between repertoire groups.

Run with: python -m pytest tests/test_stats_testing.py -v
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from repseq.stats_testing import (
    permutation_test_gene_usage,
    permutation_test_clone_size,
    differential_usage_table,
    differential_clone_size_table,
)


# ---------------------------------------------------------------------------
# Fixtures / helpers
# ---------------------------------------------------------------------------

def _rows_of_genes(genes, group):
    return [{"v_call": g, "group": group} for g in genes]


def _identical_usage_df():
    """Two groups, exact same V gene proportions (25 each of 4 genes)."""
    genes = ["IGHV1-2", "IGHV3-23", "IGHV4-34", "IGHV5-51"]
    rows = []
    for g in genes:
        rows += _rows_of_genes([g] * 25, "A")
        rows += _rows_of_genes([g] * 25, "B")
    return pd.DataFrame(rows)


def _disjoint_usage_df():
    """Group A is 100% IGHV1-2, group B is 100% IGHV3-23 -- no overlap."""
    rows = _rows_of_genes(["IGHV1-2"] * 50, "A") + _rows_of_genes(["IGHV3-23"] * 50, "B")
    return pd.DataFrame(rows)


def _pseudoreplication_df():
    """Group A: one huge clone (950 seqs, all IGHV1-2) + 4 singleton clones
    (one each of IGHV3-23/4-34/5-51/2-5). Group B: 50 singleton clones split
    evenly (10 each) across the same 5 genes.

    Sequence-level: group A's pooled sequences are ~99.6% IGHV1-2 (dominated
    by the one big clone) vs group B's uniform 20% each -> huge TVD, and with
    954 vs 50 *sequences* feeding the permutation, that separation looks very
    significant even though it really reflects a single clonal expansion
    event, not 950 independent draws.

    Clone-level (col_clone="clone_id"): group A collapses to 5 clones (one
    representative row per clone) with exactly the same 20%-each gene
    distribution as group B's 50 clones -> statistic is exactly 0, correctly
    non-significant.
    """
    rows = []
    for i in range(950):
        rows.append({"clone_id": "A_big", "v_call": "IGHV1-2", "group": "A"})
    small_genes = ["IGHV3-23", "IGHV4-34", "IGHV5-51", "IGHV2-5"]
    for i, g in enumerate(small_genes):
        rows.append({"clone_id": f"A_small_{i}", "v_call": g, "group": "A"})

    all_genes_b = ["IGHV1-2", "IGHV3-23", "IGHV4-34", "IGHV5-51", "IGHV2-5"]
    idx = 0
    for g in all_genes_b:
        for _ in range(10):
            rows.append({"clone_id": f"B_{idx}", "v_call": g, "group": "B"})
            idx += 1
    return pd.DataFrame(rows)


def _clone_sizes_df(sizes_a, sizes_b):
    rows = []
    for ci, sz in enumerate(sizes_a):
        for _ in range(sz):
            rows.append({"clone_id": f"A_{ci}", "group": "A"})
    for ci, sz in enumerate(sizes_b):
        for _ in range(sz):
            rows.append({"clone_id": f"B_{ci}", "group": "B"})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Gene usage: identical vs completely different distributions
# ---------------------------------------------------------------------------

class TestPermutationTestGeneUsage:
    def test_identical_distributions_not_significant(self):
        df = _identical_usage_df()
        res = permutation_test_gene_usage(
            df, col_gene="v_call", col_group="group",
            group_a="A", group_b="B", n_perm=2000, seed=42,
        )
        assert res["statistic"] == pytest.approx(0.0)
        assert res["p_value"] > 0.3
        assert res["group_a_n"] == 100
        assert res["group_b_n"] == 100

    def test_completely_different_distributions_significant(self):
        df = _disjoint_usage_df()
        res = permutation_test_gene_usage(
            df, col_gene="v_call", col_group="group",
            group_a="A", group_b="B", n_perm=2000, seed=42,
        )
        assert res["statistic"] == pytest.approx(1.0)
        assert res["p_value"] < 0.05
        assert res["group_a_n"] == 50
        assert res["group_b_n"] == 50

    def test_reproducibility_same_seed_identical(self):
        df = _identical_usage_df()
        res_a = permutation_test_gene_usage(
            df, col_gene="v_call", col_group="group",
            group_a="A", group_b="B", n_perm=1000, seed=7,
        )
        res_b = permutation_test_gene_usage(
            df, col_gene="v_call", col_group="group",
            group_a="A", group_b="B", n_perm=1000, seed=7,
        )
        assert res_a == res_b
        assert res_a["p_value"] == res_b["p_value"]  # byte-identical

    def test_reproducibility_different_seed_can_differ(self):
        # A mild, non-extreme effect size (60/40 vs 40/60 split) so the
        # permutation null actually has mass near the observed statistic --
        # with the fully-disjoint case above, no permutation of a modest
        # n_perm can ever match the maximal observed separation, so the
        # p-value pins to 1/(n_perm+1) for every seed and can't demonstrate
        # seed-dependence at all.
        rows = (
            _rows_of_genes(["IGHV1-2"] * 12 + ["IGHV3-23"] * 8, "A")
            + _rows_of_genes(["IGHV1-2"] * 8 + ["IGHV3-23"] * 12, "B")
        )
        df = pd.DataFrame(rows)
        p_values = {
            seed: permutation_test_gene_usage(
                df, col_gene="v_call", col_group="group",
                group_a="A", group_b="B", n_perm=500, seed=seed,
            )["p_value"]
            for seed in (1, 2, 3, 4, 5)
        }
        # Not every seed needs to differ, but they should not all collapse
        # to the exact same p-value -- that would indicate the seed isn't
        # actually driving the random permutations.
        assert len(set(p_values.values())) > 1

    def test_missing_column_raises(self):
        df = _identical_usage_df()
        with pytest.raises(ValueError):
            permutation_test_gene_usage(
                df, col_gene="not_a_column", col_group="group",
                group_a="A", group_b="B", n_perm=100,
            )


# ---------------------------------------------------------------------------
# Clone independence: the reason col_clone exists
# ---------------------------------------------------------------------------

class TestCloneLevelIndependence:
    def test_sequence_level_is_spuriously_significant(self):
        """Without col_clone, one massively expanded clone masquerades as
        hundreds of independent sequences all 'voting' for IGHV1-2, which
        the permutation test (correctly, given the input) finds highly
        significant -- demonstrating the pseudoreplication problem exists
        when clone structure is ignored."""
        df = _pseudoreplication_df()
        res_seq = permutation_test_gene_usage(
            df, col_gene="v_call", col_group="group",
            group_a="A", group_b="B", n_perm=2000, seed=0,
        )
        assert res_seq["p_value"] < 0.01
        assert res_seq["group_a_n"] == 954  # 950 + 4 singleton sequences

    def test_clone_level_corrects_pseudoreplication(self):
        """With col_clone, group A collapses to 5 clones (one huge + 4
        singletons) whose gene-usage proportions exactly match group B's --
        the same data that was spuriously significant at the sequence level
        must become non-significant once each clone counts once."""
        df = _pseudoreplication_df()
        res_clone = permutation_test_gene_usage(
            df, col_gene="v_call", col_group="group",
            group_a="A", group_b="B", n_perm=2000, seed=0, col_clone="clone_id",
        )
        assert res_clone["statistic"] == pytest.approx(0.0)
        assert res_clone["p_value"] > 0.3
        assert res_clone["group_a_n"] == 5  # 5 unique clones, not 954 sequences
        assert res_clone["group_b_n"] == 50

    def test_clone_level_flips_the_conclusion(self):
        """The headline result: the same dataset is 'significant' at the
        sequence level and 'not significant' at the clone level, because the
        954 sequence-level observations were really only 5 independent
        clonal events in group A."""
        df = _pseudoreplication_df()
        res_seq = permutation_test_gene_usage(
            df, col_gene="v_call", col_group="group",
            group_a="A", group_b="B", n_perm=2000, seed=0,
        )
        res_clone = permutation_test_gene_usage(
            df, col_gene="v_call", col_group="group",
            group_a="A", group_b="B", n_perm=2000, seed=0, col_clone="clone_id",
        )
        assert res_seq["p_value"] < 0.05
        assert res_clone["p_value"] > 0.3
        assert res_clone["p_value"] > res_seq["p_value"]


# ---------------------------------------------------------------------------
# Clone size (clonal expansion) permutation test
# ---------------------------------------------------------------------------

class TestPermutationTestCloneSize:
    def test_identical_clone_size_distributions_not_significant(self):
        df = _clone_sizes_df(sizes_a=[10, 10, 10, 10, 10], sizes_b=[10, 10, 10, 10, 10])
        res = permutation_test_clone_size(
            df, col_clone="clone_id", col_group="group",
            group_a="A", group_b="B", n_perm=2000, seed=5,
        )
        assert res["statistic"] == pytest.approx(0.0)
        assert res["p_value"] > 0.3

    def test_different_clonal_expansion_significant(self):
        # Group A: one dominant clone (200 seqs) + 20 singleton clones (highly skewed).
        # Group B: 20 perfectly even clones of size 5 (no expansion).
        df = _clone_sizes_df(sizes_a=[200] + [1] * 20, sizes_b=[5] * 20)
        res = permutation_test_clone_size(
            df, col_clone="clone_id", col_group="group",
            group_a="A", group_b="B", n_perm=3000, seed=5,
        )
        assert res["statistic"] > 0.5
        assert res["p_value"] < 0.01
        assert res["group_a_n"] == 21
        assert res["group_b_n"] == 20

    def test_reproducibility_same_seed(self):
        df = _clone_sizes_df(sizes_a=[200] + [1] * 20, sizes_b=[5] * 20)
        r1 = permutation_test_clone_size(
            df, col_clone="clone_id", col_group="group",
            group_a="A", group_b="B", n_perm=500, seed=11,
        )
        r2 = permutation_test_clone_size(
            df, col_clone="clone_id", col_group="group",
            group_a="A", group_b="B", n_perm=500, seed=11,
        )
        assert r1 == r2


# ---------------------------------------------------------------------------
# Multi-group tidy tables + BH correction
# ---------------------------------------------------------------------------

class TestDifferentialUsageTable:
    def test_three_groups_gives_n_choose_2_rows_and_p_adj(self):
        genes_map = {
            "T1": ["IGHV1-2"] * 30 + ["IGHV3-23"] * 10,
            "T2": ["IGHV1-2"] * 10 + ["IGHV3-23"] * 30,
            "T3": ["IGHV1-2"] * 20 + ["IGHV3-23"] * 20,
        }
        rows = []
        for grp, genes in genes_map.items():
            rows += _rows_of_genes(genes, grp)
        df = pd.DataFrame(rows)

        tab = differential_usage_table(
            df, col_gene="v_call", col_group="group", n_perm=1000, seed=1,
        )
        # 3 groups -> C(3,2) = 3 pairwise rows.
        assert len(tab) == 3
        assert set(tab.columns) == {
            "group_a", "group_b", "gene_column", "statistic", "p_value",
            "n_perm", "n_valid_perm", "p_adj",
        }
        assert "p_adj" in tab.columns
        # BH correction never decreases a p-value.
        assert (tab["p_adj"] >= tab["p_value"] - 1e-12).all()
        assert (tab["gene_column"] == "v_call").all()

    def test_four_groups_gives_six_rows(self):
        genes_map = {
            "G1": ["IGHV1-2"] * 20,
            "G2": ["IGHV3-23"] * 20,
            "G3": ["IGHV4-34"] * 20,
            "G4": ["IGHV5-51"] * 20,
        }
        rows = []
        for grp, genes in genes_map.items():
            rows += _rows_of_genes(genes, grp)
        df = pd.DataFrame(rows)

        tab = differential_usage_table(
            df, col_gene="v_call", col_group="group", n_perm=300, seed=2,
        )
        assert len(tab) == 6  # C(4,2)
        assert (tab["p_adj"] >= tab["p_value"] - 1e-12).all()

    def test_requires_at_least_two_groups(self):
        df = pd.DataFrame(_rows_of_genes(["IGHV1-2"] * 10, "A"))
        with pytest.raises(ValueError):
            differential_usage_table(df, col_gene="v_call", col_group="group", n_perm=100)


class TestDifferentialCloneSizeTable:
    def test_three_groups_gives_n_choose_2_rows_and_p_adj(self):
        sizes_map = {
            "T1": [200] + [1] * 20,
            "T2": [5] * 20,
            "T3": [3] * 20,
        }
        rows = []
        for grp, sizes in sizes_map.items():
            for ci, sz in enumerate(sizes):
                for _ in range(sz):
                    rows.append({"clone_id": f"{grp}_{ci}", "group": grp})
        df = pd.DataFrame(rows)

        tab = differential_clone_size_table(
            df, col_clone="clone_id", col_group="group", n_perm=1500, seed=2,
        )
        assert len(tab) == 3
        assert set(tab.columns) == {
            "group_a", "group_b", "statistic", "p_value", "n_perm", "n_valid_perm", "p_adj",
        }
        assert (tab["p_adj"] >= tab["p_value"] - 1e-12).all()
        # T1 (highly expanded) should differ significantly from both T2/T3
        # (even), while T2 vs T3 (both even) should not.
        t1_rows = tab[(tab["group_a"] == "T1") | (tab["group_b"] == "T1")]
        assert (t1_rows["p_value"] < 0.01).all()
        t2_t3 = tab[(tab["group_a"] == "T2") & (tab["group_b"] == "T3")]
        assert (t2_t3["p_value"] > 0.3).all()


# ---------------------------------------------------------------------------
# col_block: the unit of replication for a GROUP contrast is the donor, not the
# clone. Without blocking, permuting clones across groups destroys the donor
# block, so ordinary between-donor V-usage variation is scored as a group
# difference. Measured on the real NMOSD cohort with randomly assigned labels,
# the unblocked test rejected at p<0.05 in ~93% of runs against a nominal 5%,
# and two clinical contrasts that read p=0.0005 / p=0.0001 became p=0.19 / 0.76.
# ---------------------------------------------------------------------------

def _blocked_cohort(seed):
    """12 donors, each with its own V-usage bias; groups carry NO real signal."""
    rng = np.random.default_rng(seed)
    genes = [f"IGHV{i}" for i in range(8)]
    rows = []
    for d in range(12):
        w = rng.dirichlet(np.ones(len(genes)) * 0.4)
        for c in range(60):
            rows.append({"subject_id": f"S{d}", "clone_id": f"S{d}_c{c}",
                         "v_gene": rng.choice(genes, p=w),
                         "grp": "A" if d < 6 else "B"})
    return pd.DataFrame(rows)


def test_blocked_calibrated_unblocked_is_not():
    unblocked, blocked = [], []
    for s in range(12):
        db = _blocked_cohort(s)
        unblocked.append(permutation_test_gene_usage(
            db, "v_gene", "grp", "A", "B", n_perm=500,
            col_clone="clone_id", seed=s)["p_value"])
        blocked.append(permutation_test_gene_usage(
            db, "v_gene", "grp", "A", "B", col_clone="clone_id",
            col_block="subject_id", seed=s)["p_value"])
    unblocked, blocked = np.array(unblocked), np.array(blocked)
    assert (unblocked < 0.05).mean() > 0.5      # the bug
    assert (blocked < 0.05).mean() <= 0.25      # the fix
    assert (blocked > unblocked).mean() > 0.8


def test_blocked_is_exact_for_small_cohorts():
    r = permutation_test_gene_usage(_blocked_cohort(0), "v_gene", "grp", "A", "B",
                                    col_clone="clone_id", col_block="subject_id")
    assert r["exact"] is True
    assert r["n_perm"] == 924                   # C(12, 6)
    assert (r["group_a_n"], r["group_b_n"]) == (6, 6)
    assert r["p_value"] >= 1 / 924


def test_block_spanning_both_groups_is_rejected():
    db = _blocked_cohort(0)
    db.loc[db.subject_id == "S0", "grp"] = ["A", "B"] * 30
    with pytest.raises(ValueError, match="BOTH groups"):
        permutation_test_gene_usage(db, "v_gene", "grp", "A", "B",
                                    col_clone="clone_id", col_block="subject_id")


def test_deep_donor_cannot_dominate():
    """Blocks are weighted equally, so one deep donor is still one observation."""
    db = _blocked_cohort(1)
    fat = pd.concat([db[db.subject_id == "S0"]] * 20, ignore_index=True)
    fat["clone_id"] = [f"x{i}" for i in range(len(fat))]
    base = permutation_test_gene_usage(db, "v_gene", "grp", "A", "B",
                                       col_clone="clone_id", col_block="subject_id")
    fatr = permutation_test_gene_usage(pd.concat([db, fat], ignore_index=True),
                                       "v_gene", "grp", "A", "B",
                                       col_clone="clone_id", col_block="subject_id")
    assert base["statistic"] == pytest.approx(fatr["statistic"], abs=1e-9)


def test_differential_usage_table_forwards_col_block():
    db = _blocked_cohort(2)
    db["grp3"] = db.subject_id.map(lambda s: "A" if s in ("S0","S1","S2","S3") else
                                             ("B" if s in ("S4","S5","S6","S7") else "C"))
    out = differential_usage_table(db, col_gene="v_gene", col_group="grp3",
                                   col_clone="clone_id", col_block="subject_id")
    assert len(out) == 3                                  # 3 pairs
    assert (out["p_value"] >= 1 / 70).all()               # C(8,4)=70 -> exact floor
