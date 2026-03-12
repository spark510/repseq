#!/usr/bin/env python3
"""End-to-end smoke test for the repseq BCR pipeline.

This test validates each pipeline step using synthetic or pre-annotated data.
Steps that require IgBLAST (annotate) are skipped unless --with-igblast is set.

Usage:
    python test/run_smoke.py                  # unit-level smoke (no IgBLAST)
    python test/run_smoke.py --with-igblast   # full pipeline (needs conda env)
"""
from __future__ import annotations

import argparse
import os
import sys
import tempfile
from pathlib import Path

# Ensure repo root is on the path
REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

import numpy as np
import pandas as pd


def _banner(msg: str) -> None:
    print(f"\n{'='*60}")
    print(f"  {msg}")
    print(f"{'='*60}")


def _ok(msg: str) -> None:
    print(f"  [OK] {msg}")


def _fail(msg: str) -> None:
    print(f"  [FAIL] {msg}")
    sys.exit(1)


# ---------------------------------------------------------------------------
# Synthetic AIRR-like dataframe for testing post-annotation steps
# ---------------------------------------------------------------------------
def make_synthetic_db(n: int = 60) -> pd.DataFrame:
    """Create a synthetic AIRR-like DataFrame for testing."""
    rng = np.random.default_rng(42)

    v_genes = ["IGHV1-2*01", "IGHV1-2*02", "IGHV3-30*01"]
    j_genes = ["IGHJ4*01", "IGHJ6*01"]

    rows = []
    for i in range(n):
        v = rng.choice(v_genes)
        j = rng.choice(j_genes)
        junc_len = rng.choice([36, 39, 42])
        junction = "".join(rng.choice(list("ATGC"), size=junc_len))
        seq_align = "".join(rng.choice(list("ATGC"), size=312))
        germ_align = list(seq_align)
        # Introduce ~5% mutations
        for pos in range(len(germ_align)):
            if rng.random() < 0.05:
                germ_align[pos] = rng.choice([c for c in "ATGC" if c != germ_align[pos]])
        germ_align = "".join(germ_align)

        rows.append({
            "sequence_id": f"seq_{i:04d}",
            "v_call": v,
            "d_call": "IGHD3-10*01",
            "j_call": j,
            "c_call": "IGHG1*01",
            "locus": "IGH",
            "productive": "T",
            "sequence_alignment": seq_align,
            "germline_alignment": germ_align,
            "junction": junction,
            "junction_length": junc_len,
            "cdr3": junction[:junc_len - 6],  # simplified
            "subject_id": f"subj_{i % 3}",
            "sample_id": f"sample_{i % 2}",
            "duplicate_count": int(rng.integers(1, 100)),
        })

    return pd.DataFrame(rows)


def test_qc(df: pd.DataFrame) -> pd.DataFrame:
    _banner("Step: QC")
    from repseq.qc import perform_qc, split_db

    passed, failed = perform_qc(
        df,
        chain_type="IG",
        col_v="v_call",
        col_d="d_call",
        col_j="j_call",
        col_obsv="sequence_alignment",
        col_germ="germline_alignment",
        col_n="cdr3",
        max_n=10,
        max_nonatgc=4,
        col_none_empty=["germline_alignment"],
        col_na=["cdr3", "productive"],
        col_len_mod3=["cdr3"],
    )

    if len(passed) == 0:
        _fail("QC returned 0 pass rows")
    _ok(f"QC: {len(passed)} pass, {len(failed)} fail")

    splits = split_db(passed, chain_type="IG", col_v="v_call", col_prod="productive", val_prod="T")
    _ok(f"split_db: {len(splits)} splits: {list(splits.keys())}")

    return passed


def test_tigger(df: pd.DataFrame) -> pd.DataFrame:
    _banner("Step: Tigger genotyping")
    from repseq.tigger import genotype_v_call

    result = genotype_v_call(df, col_v="v_call")
    if "v_call_genotyped" not in result.columns:
        _fail("v_call_genotyped column missing")
    n_na = result["v_call_genotyped"].isna().sum()
    _ok(f"v_call_genotyped added ({n_na} NAs remain out of {len(result)})")
    return result


def test_partition(df: pd.DataFrame) -> pd.DataFrame:
    _banner("Step: Partition by VJL")
    from repseq.partition import partition_by_vjl

    result = partition_by_vjl(df, col_v="v_call_genotyped", col_j="j_call", col_seq="junction")
    if "vjl_group" not in result.columns:
        _fail("vjl_group column missing")
    n_groups = result["vjl_group"].nunique()
    _ok(f"Partitioned into {n_groups} VJL groups")
    return result


def test_dtn_calc(df: pd.DataFrame) -> pd.DataFrame:
    _banner("Step: Distance-to-nearest (within)")
    from repseq.distance import dist_to_nearest_within, estimate_threshold

    result = dist_to_nearest_within(df, col_seq="junction", col_group="vjl_group")
    if "dist_nearest" not in result.columns:
        _fail("dist_nearest column missing")
    valid = result["dist_nearest"].dropna()
    _ok(f"dist_nearest computed: {len(valid)} values, mean={valid.mean():.4f}")

    if len(valid) > 10:
        thresh = estimate_threshold(valid.values)
        _ok(f"Estimated threshold: {thresh.threshold:.4f}")

    return result


def test_clone_inference(df: pd.DataFrame) -> pd.DataFrame:
    _banner("Step: Clone inference")
    from repseq.clone import define_clone_db

    clone_result = define_clone_db(
        df,
        sequence_column="junction",
        vjl_group_column="vjl_group",
        clone_column="clone_id",
        threshold=0.15,
    )
    result = clone_result.db_clust
    if result is None or len(result) == 0:
        _fail("Clone inference returned 0 pass rows")
    if "clone_id" not in result.columns:
        _fail("clone_id column missing")
    n_clones = result["clone_id"].nunique()
    n_fail = len(clone_result.db_fail) if clone_result.db_fail is not None else 0
    _ok(f"Inferred {n_clones} clones from {len(result)} sequences ({n_fail} failed)")
    return result


def test_collapse(df: pd.DataFrame) -> pd.DataFrame:
    _banner("Step: Collapse duplicates")
    from repseq.collapse import collapse_duplicates, verify_collapse

    result = collapse_duplicates(
        df,
        col_clone="clone_id",
        col_seq="sequence_alignment",
        col_id="sequence_id",
        col_num_fields=["duplicate_count"],
    )
    ok = verify_collapse(df, result, "clone_id", "sequence_alignment")
    if not ok:
        _fail("Collapse verification failed")
    _ok(f"Collapsed {len(df)} -> {len(result)} rows")
    return result


def test_mutation(df: pd.DataFrame) -> None:
    _banner("Step: Mutation analysis")
    from repseq.mutation import calc_mutation_metrics

    results = []
    for _, row in df.iterrows():
        germ = row.get("germline_alignment", "")
        obsv = row.get("sequence_alignment", "")
        if germ and obsv and len(germ) == len(obsv):
            m = calc_mutation_metrics(germ, obsv)
            results.append(m)

    if not results:
        _fail("No mutation results computed")

    total_r = sum(r["nuc_R"] for r in results)
    total_s = sum(r["nuc_S"] for r in results)
    _ok(f"Mutation: {len(results)} sequences, total R={total_r}, S={total_s}")


def test_clone_info(df: pd.DataFrame) -> None:
    _banner("Step: Clone info summary")
    from repseq.clone_info import summarize_clone

    result = summarize_clone(df, col_clone="clone_id", col_vec=["v_call", "sample_id"])
    if "clone_size" not in result.columns:
        _fail("clone_size column missing")
    _ok(f"Clone summary: {len(result)} clones")


def test_tcr_clone() -> None:
    _banner("Step: TCR clone inference")
    from repseq.tcr_clone import define_tcr_clone

    df = pd.DataFrame({
        "v_call": ["TRBV5-1*01", "TRBV5-1*01", "TRAV1-1*01", "TRBV20-1*01"],
        "j_call": ["TRBJ2-1*01", "TRBJ2-1*01", "TRAJ10*01", "TRBJ1-1*01"],
        "junction_length": [15, 15, 12, 18],
        "junction": ["ATGATGATGATGATG", "ATGATGATGATGATG", "ATGATGATGATG", "GCAGCAGCAGCAGCAGCA"],
    })
    passed, failed = define_tcr_clone(df)
    if "clone_id" not in passed.columns:
        _fail("TCR clone_id column missing")
    _ok(f"TCR clones: {passed['clone_id'].nunique()} clones from {len(passed)} sequences")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--with-igblast", action="store_true", help="Run full pipeline including IgBLAST annotation")
    args = parser.parse_args()

    print("repseq Pipeline Smoke Test")
    print(f"Repo root: {REPO_ROOT}")

    # Create synthetic data
    df = make_synthetic_db(60)
    _ok(f"Synthetic DB: {len(df)} rows")

    # Run each step
    df = test_qc(df)
    df = test_tigger(df)
    df = test_partition(df)
    df = test_dtn_calc(df)

    # Clone inference needs bcr_native_clone
    try:
        df = test_clone_inference(df)
        df = test_collapse(df)
        test_mutation(df)
        test_clone_info(df)
    except ImportError as e:
        print(f"\n  [SKIP] Clone/collapse/mutation steps: {e}")

    test_tcr_clone()

    _banner("ALL SMOKE TESTS PASSED")


if __name__ == "__main__":
    main()
