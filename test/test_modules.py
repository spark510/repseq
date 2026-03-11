#!/usr/bin/env python3
"""Unit tests for c2b2 Python modules.

Run with: python -m pytest test/test_modules.py -v
Or:       python test/test_modules.py
"""
from __future__ import annotations

import sys
import os
import unittest

# Ensure repo root is on the path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np
import pandas as pd

from bcr_utils import parse_bool, norm_hamming, pairwise_nearest
from bcr_qc import (
    check_valid_vj,
    check_chain_consistency,
    check_none_empty,
    check_na,
    check_n_count,
    check_nonatgc,
    check_len_mod3,
    check_locus,
    perform_qc,
    split_db,
)
from bcr_mutation import calc_mutation_metrics, translate_sequence, CODON_TABLE
from bcr_collapse import collapse_duplicates, verify_collapse
from bcr_tigger import genotype_v_call
from bcr_partition_ops import partition_by_vjl
from bcr_distance import dist_to_nearest_within, estimate_threshold
from bcr_clone_info import summarize_clone
from tcr_clone import define_tcr_clone
from bcr_germline import build_germline, build_clonal_germline, read_germline_fastas, create_germlines
from bcr_makedb import make_db, read_fasta_dict, _parse_igblast_fmt7_blocks, _detect_airr_format


# ---------------------------------------------------------------------------
# bcr_utils
# ---------------------------------------------------------------------------
class TestUtils(unittest.TestCase):
    def test_parse_bool_true(self):
        for val in ("true", "True", "TRUE", "T", "t", "1", "yes", "Yes"):
            self.assertTrue(parse_bool(val), msg=f"Expected True for {val!r}")

    def test_parse_bool_false(self):
        for val in ("false", "False", "FALSE", "F", "f", "0", "no", "No", "NA", ""):
            self.assertFalse(parse_bool(val), msg=f"Expected False for {val!r}")

    def test_norm_hamming_identical(self):
        self.assertAlmostEqual(norm_hamming("ATGC", "ATGC"), 0.0)

    def test_norm_hamming_all_different(self):
        self.assertAlmostEqual(norm_hamming("AAAA", "TTTT"), 1.0)

    def test_norm_hamming_half(self):
        self.assertAlmostEqual(norm_hamming("AATT", "AACC"), 0.5)

    def test_norm_hamming_empty(self):
        self.assertTrue(np.isnan(norm_hamming("", "")))

    def test_norm_hamming_unequal_length(self):
        # Should use min length
        dist = norm_hamming("ATGC", "ATGCAA")
        self.assertAlmostEqual(dist, 0.0)

    def test_pairwise_nearest(self):
        seqs = ["AAAA", "AAAT", "TTTT"]
        result = pairwise_nearest(seqs)
        self.assertEqual(len(result), 3)
        self.assertAlmostEqual(result[0], 0.25)  # AAAA->AAAT = 1/4
        self.assertAlmostEqual(result[1], 0.25)  # AAAT->AAAA = 1/4
        self.assertAlmostEqual(result[2], 0.75)  # TTTT->AAAT = 3/4

    def test_pairwise_nearest_single(self):
        result = pairwise_nearest(["AAAA"])
        self.assertTrue(np.isnan(result[0]))


# ---------------------------------------------------------------------------
# bcr_qc
# ---------------------------------------------------------------------------
class TestQCChecks(unittest.TestCase):
    def _make_df(self, **kwargs):
        return pd.DataFrame(kwargs)

    def test_check_valid_vj_ig(self):
        df = self._make_df(
            v_call=["IGHV1-2*01", "TRBV5-1*01", "IGLV1-40*01"],
            j_call=["IGHJ4*01", "TRBJ2-1*01", "IGLJ2*01"],
        )
        result = check_valid_vj(df, "v_call", "j_call", chain_type="IG")
        self.assertTrue(result.iloc[0])   # IGH - valid IG
        self.assertFalse(result.iloc[1])  # TRB - not IG
        self.assertTrue(result.iloc[2])   # IGL - valid IG

    def test_check_valid_vj_tr(self):
        df = self._make_df(
            v_call=["TRAV1-1*01", "TRBV5-1*01", "IGHV1-2*01"],
            j_call=["TRAJ10*01", "TRBJ2-1*01", "IGHJ4*01"],
        )
        result = check_valid_vj(df, "v_call", "j_call", chain_type="TR")
        self.assertTrue(result.iloc[0])
        self.assertTrue(result.iloc[1])
        self.assertFalse(result.iloc[2])  # IG - not TR

    def test_check_chain_consistency(self):
        df = self._make_df(
            v_call=["IGHV1-2*01", "IGHV1-2*01"],
            d_call=["IGHD3-10*01", "IGKD1*01"],  # second row has mixed chain
            j_call=["IGHJ4*01", "IGHJ4*01"],
        )
        result = check_chain_consistency(df, "v_call", "d_call", "j_call", chain_type="IG")
        self.assertTrue(result.iloc[0])
        self.assertFalse(result.iloc[1])

    def test_check_none_empty(self):
        df = self._make_df(a=["hello", "", "None", "data"], b=["x", "y", "z", ""])
        result = check_none_empty(df, ["a", "b"])
        self.assertTrue(result.iloc[0])
        self.assertFalse(result.iloc[1])  # a is empty
        self.assertFalse(result.iloc[2])  # a is "None"
        self.assertFalse(result.iloc[3])  # b is empty

    def test_check_na(self):
        df = self._make_df(a=["hello", None, "NA", "data"])
        result = check_na(df, ["a"])
        self.assertTrue(result.iloc[0])
        self.assertFalse(result.iloc[1])  # None -> pandas NA
        self.assertTrue(result.iloc[2])   # "NA" string is not pandas NA
        self.assertTrue(result.iloc[3])

    def test_check_n_count(self):
        df = self._make_df(seq=["ATGC", "ATNN", "NNNNNNNNNN"])
        result = check_n_count(df, ["seq"], max_n=2)
        self.assertTrue(result.iloc[0])   # 0 N's
        self.assertTrue(result.iloc[1])   # 2 N's = max
        self.assertFalse(result.iloc[2])  # 10 N's > max

    def test_check_nonatgc(self):
        df = self._make_df(obs=["ATGC", "ATGN", "NNNN"])
        result = check_nonatgc(df, "obs", max_val=1)
        self.assertTrue(result.iloc[0])   # 0 non-ATGC
        self.assertTrue(result.iloc[1])   # 1 non-ATGC = max
        self.assertFalse(result.iloc[2])  # 4 non-ATGC > max

    def test_check_len_mod3(self):
        df = self._make_df(cdr3=["ATGATG", "ATGA", "ATG"])
        result = check_len_mod3(df, ["cdr3"])
        self.assertTrue(result.iloc[0])   # len 6, mod 3 = 0
        self.assertFalse(result.iloc[1])  # len 4, mod 3 = 1
        self.assertTrue(result.iloc[2])   # len 3, mod 3 = 0

    def test_check_locus(self):
        df = self._make_df(
            v_call=["IGHV1-2*01", "IGLV1-40*01", "IGHV1-2*01"],
            locus=["IGH", "IGL", "IGK"],
        )
        result = check_locus(df, "v_call", "locus")
        self.assertTrue(result.iloc[0])
        self.assertTrue(result.iloc[1])
        self.assertFalse(result.iloc[2])  # IGHV but locus IGK


class TestPerformQC(unittest.TestCase):
    def test_basic_qc(self):
        df = pd.DataFrame({
            "v_call": ["IGHV1-2*01", "IGHV1-2*01", "TRBV5-1*01"],
            "d_call": ["IGHD3-10*01", "IGHD3-10*01", ""],
            "j_call": ["IGHJ4*01", "IGHJ4*01", "TRBJ2-1*01"],
            "sequence_alignment": ["ATGATGATGATG", "ATGATGATGATG", "ATGATGATGATG"],
            "germline_alignment": ["ATGATGATGATG", "ATGATGATGATG", "ATGATGATGATG"],
            "cdr3": ["ATGATG", "ATGATG", "ATGATG"],
            "productive": ["T", "T", "T"],
        })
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
        # The TRB row should fail valid_vj check for IG chain type
        self.assertEqual(len(passed), 2)
        self.assertEqual(len(failed), 1)


class TestSplitDB(unittest.TestCase):
    def test_split_ig(self):
        df = pd.DataFrame({
            "v_call": ["IGHV1-2*01", "IGLV1-40*01", "IGHV1-2*01"],
            "productive": ["T", "T", "F"],
        })
        result = split_db(df, chain_type="IG", col_v="v_call", col_prod="productive", val_prod="T")
        # Should have heavy productive, light productive, heavy non-productive
        self.assertIsInstance(result, dict)
        # At minimum, should have some keys
        self.assertTrue(len(result) > 0)


# ---------------------------------------------------------------------------
# bcr_mutation
# ---------------------------------------------------------------------------
class TestMutation(unittest.TestCase):
    def test_translate_sequence(self):
        self.assertEqual(translate_sequence("ATG"), "M")
        self.assertEqual(translate_sequence("ATGTTT"), "MF")
        self.assertEqual(translate_sequence("TAA"), "*")

    def test_codon_table_completeness(self):
        # 64 codons
        self.assertEqual(len(CODON_TABLE), 64)

    def test_calc_mutation_identical(self):
        germ = "ATGATGATG"
        obsv = "ATGATGATG"
        result = calc_mutation_metrics(germ, obsv)
        self.assertEqual(result["nuc_RS"], 0)
        self.assertEqual(result["nuc_R"], 0)
        self.assertEqual(result["nuc_S"], 0)
        self.assertAlmostEqual(result["nuc_RS_freq"], 0.0)

    def test_calc_mutation_replacement(self):
        # ATG -> ACG: T->C at pos 1, codon changes M(ATG)->T(ACG) = Replacement
        germ = "ATGATG"
        obsv = "ACGATG"
        result = calc_mutation_metrics(germ, obsv)
        self.assertEqual(result["nuc_RS"], 1)
        self.assertEqual(result["nuc_R"], 1)
        self.assertEqual(result["nuc_S"], 0)

    def test_calc_mutation_silent(self):
        # GCT -> GCC: both encode Alanine = Silent
        germ = "GCTATG"
        obsv = "GCCATG"
        result = calc_mutation_metrics(germ, obsv)
        self.assertEqual(result["nuc_RS"], 1)
        self.assertEqual(result["nuc_S"], 1)
        self.assertEqual(result["nuc_R"], 0)

    def test_calc_mutation_with_limits(self):
        germ = "ATGATGATGATGATG"  # 15 nt
        obsv = "ACGATGATGATGATG"  # mutation at pos 1 (0-based)
        # lo=0, hi=3 -> only first codon
        result = calc_mutation_metrics(germ, obsv, lo=0, hi=3)
        self.assertEqual(result["nuc_RS"], 1)
        # lo=3, hi=15 -> skip first codon
        result2 = calc_mutation_metrics(germ, obsv, lo=3, hi=15)
        self.assertEqual(result2["nuc_RS"], 0)

    def test_calc_mutation_aa_metrics(self):
        germ = "ATGATG"
        obsv = "ACGATG"
        result = calc_mutation_metrics(germ, obsv)
        self.assertEqual(result["aa_denom"], 2)
        self.assertEqual(result["aa_R"], 1)  # M->T


# ---------------------------------------------------------------------------
# bcr_collapse
# ---------------------------------------------------------------------------
class TestCollapse(unittest.TestCase):
    def test_collapse_basic(self):
        df = pd.DataFrame({
            "sequence_id": ["s1", "s2", "s3", "s4"],
            "clone_id": ["C1", "C1", "C1", "C2"],
            "sequence_alignment": ["ATGATG", "ATGATG", "ATGNTG", "GCAGCA"],
            "duplicate_count": [10, 5, 3, 8],
        })
        result = collapse_duplicates(
            df,
            col_clone="clone_id",
            col_seq="sequence_alignment",
            col_id="sequence_id",
            col_num_fields=["duplicate_count"],
        )
        # C1 has 2 unique sequences: ATGATG (x2) and ATGNTG (x1)
        # After collapse: 2 rows for C1 (one per unique seq) + 1 for C2
        self.assertIn("collapse_count", result.columns)
        self.assertTrue(len(result) <= len(df))

    def test_collapse_preserve(self):
        df = pd.DataFrame({
            "sequence_id": ["s1", "s2", "s3"],
            "clone_id": ["C1", "C1", "C1"],
            "sequence_alignment": ["ATGATG", "ATGATG", "ATGATG"],
            "seq_type": ["bulk", "mAb", "bulk"],
        })
        result = collapse_duplicates(
            df,
            col_clone="clone_id",
            col_seq="sequence_alignment",
            col_id="sequence_id",
            col_preserve="seq_type",
            val_preserve_vec=["mAb"],
        )
        # mAb row should be preserved (not collapsed)
        mab_rows = result[result["seq_type"] == "mAb"]
        self.assertEqual(len(mab_rows), 1)

    def test_verify_collapse(self):
        original = pd.DataFrame({
            "clone_id": ["C1", "C1", "C2"],
            "sequence_alignment": ["ATG", "ATG", "GCA"],
        })
        collapsed = pd.DataFrame({
            "clone_id": ["C1", "C2"],
            "sequence_alignment": ["ATG", "GCA"],
        })
        self.assertTrue(verify_collapse(original, collapsed, "clone_id", "sequence_alignment"))


# ---------------------------------------------------------------------------
# bcr_tigger
# ---------------------------------------------------------------------------
class TestTigger(unittest.TestCase):
    def test_genotype_v_call(self):
        df = pd.DataFrame({
            "v_call": ["IGHV1-2*01", "IGHV1-2*02", "IGHV1-2*01", None, "IGHV3-30*01"],
        })
        result = genotype_v_call(df, col_v="v_call")
        self.assertIn("v_call_genotyped", result.columns)
        # Row 3 (index 3) was None; should be filled with most common IGHV1-2 allele = *01
        self.assertFalse(result["v_call_genotyped"].isna().any())

    def test_genotype_no_missing(self):
        df = pd.DataFrame({
            "v_call": ["IGHV1-2*01", "IGHV3-30*01"],
        })
        result = genotype_v_call(df, col_v="v_call")
        self.assertEqual(list(result["v_call_genotyped"]), ["IGHV1-2*01", "IGHV3-30*01"])


# ---------------------------------------------------------------------------
# bcr_partition_ops
# ---------------------------------------------------------------------------
class TestPartition(unittest.TestCase):
    def test_partition_by_vjl(self):
        df = pd.DataFrame({
            "v_call": ["IGHV1-2*01", "IGHV1-2*01", "IGHV3-30*01"],
            "j_call": ["IGHJ4*01", "IGHJ4*01", "IGHJ4*01"],
            "junction": ["ATGATG", "ATGATG", "ATGATGATG"],
        })
        result = partition_by_vjl(df, col_v="v_call", col_j="j_call", col_seq="junction")
        self.assertIn("vjl_group", result.columns)
        # First two rows should be in same group (same V, J, junction length)
        self.assertEqual(result["vjl_group"].iloc[0], result["vjl_group"].iloc[1])
        # Third row has different V and junction length
        self.assertNotEqual(result["vjl_group"].iloc[0], result["vjl_group"].iloc[2])


# ---------------------------------------------------------------------------
# bcr_distance
# ---------------------------------------------------------------------------
class TestDistance(unittest.TestCase):
    def test_dist_to_nearest_within(self):
        df = pd.DataFrame({
            "junction": ["AAAAAA", "AAAAAT", "TTTTTT"],
            "vjl_group": ["G1", "G1", "G1"],
        })
        result = dist_to_nearest_within(df, col_seq="junction", col_group="vjl_group")
        self.assertIn("dist_nearest", result.columns)
        # AAAAAA -> AAAAAT = 1/6
        self.assertAlmostEqual(result["dist_nearest"].iloc[0], 1 / 6, places=4)

    def test_estimate_threshold(self):
        # Generate bimodal distribution
        np.random.seed(42)
        low = np.random.normal(0.05, 0.02, 200)
        high = np.random.normal(0.3, 0.05, 100)
        distances = np.concatenate([low, high])
        distances = distances[(distances > 0) & (distances < 1)]
        result = estimate_threshold(distances)
        # Threshold should be between the two modes
        self.assertGreater(result.threshold, 0.05)
        self.assertLess(result.threshold, 0.3)


# ---------------------------------------------------------------------------
# bcr_clone_info
# ---------------------------------------------------------------------------
class TestCloneInfo(unittest.TestCase):
    def test_summarize_clone(self):
        df = pd.DataFrame({
            "clone_id": ["C1", "C1", "C1", "C2", "C2"],
            "v_call": ["IGHV1-2", "IGHV1-2", "IGHV3-30", "IGHV3-30", "IGHV3-30"],
            "sample_id": ["S1", "S1", "S2", "S1", "S1"],
        })
        result = summarize_clone(df, col_clone="clone_id", col_vec=["v_call", "sample_id"])
        self.assertIn("clone_size", result.columns)
        # C1 has 3 members, C2 has 2
        c1 = result[result["clone_id"] == "C1"]
        c2 = result[result["clone_id"] == "C2"]
        self.assertEqual(c1["clone_size"].iloc[0], 3)
        self.assertEqual(c2["clone_size"].iloc[0], 2)

    def test_summarize_clone_ordering(self):
        df = pd.DataFrame({
            "clone_id": ["C1", "C2", "C2", "C2"],
            "v_call": ["A", "B", "B", "B"],
        })
        result = summarize_clone(df, col_clone="clone_id", col_vec=["v_call"], order_by_size="decreasing")
        # C2 (size 3) should come before C1 (size 1)
        self.assertEqual(result["clone_id"].iloc[0], "C2")


# ---------------------------------------------------------------------------
# tcr_clone
# ---------------------------------------------------------------------------
class TestTCRClone(unittest.TestCase):
    def test_define_tcr_clone_bulk(self):
        df = pd.DataFrame({
            "v_call": ["TRBV5-1*01", "TRBV5-1*01", "TRBV5-1*01", "TRAV1-1*01"],
            "j_call": ["TRBJ2-1*01", "TRBJ2-1*01", "TRBJ2-1*01", "TRAJ10*01"],
            "junction_length": [15, 15, 15, 12],
            "junction": ["ATGATGATGATGATG", "ATGATGATGATGATG", "GCAGCAGCAGCAGCA", "ATGATGATGATG"],
        })
        passed, failed = define_tcr_clone(df)
        self.assertIn("clone_id", passed.columns)
        self.assertIsNone(failed)
        # First two rows have same VJL+junction -> same clone
        self.assertEqual(passed["clone_id"].iloc[0], passed["clone_id"].iloc[1])
        # Third row has different junction -> different clone
        self.assertNotEqual(passed["clone_id"].iloc[0], passed["clone_id"].iloc[2])

    def test_define_tcr_clone_single_cell(self):
        df = pd.DataFrame({
            "v_call": ["TRBV5-1*01", "TRAV1-1*01", "TRBV5-1*01"],
            "j_call": ["TRBJ2-1*01", "TRAJ10*01", "TRBJ2-1*01"],
            "junction_length": [15, 12, 15],
            "junction": ["ATGATGATGATGATG", "ATGATGATGATG", "GCAGCAGCAGCAGCA"],
            "cell_id": ["cell1", "cell1", "cell2"],
            "locus": ["TRB", "TRA", "TRB"],
        })
        passed, failed = define_tcr_clone(
            df,
            col_cell="cell_id",
            col_locus="locus",
            single_cell_mode=True,
        )
        # cell2 has only TRB, no TRA -> should fail
        self.assertIsNotNone(failed)
        self.assertEqual(len(failed), 1)
        self.assertEqual(failed["cell_id"].iloc[0], "cell2")


# ---------------------------------------------------------------------------
# Samplesheet & Pipeline Runner
# ---------------------------------------------------------------------------

import tempfile
from pathlib import Path

from bcr_pipeline_runner import (
    parse_samplesheet,
    detect_input_type,
    WorkflowConfig,
    BCRWorkflow,
)


class TestSamplesheet(unittest.TestCase):
    """Test samplesheet parsing and input type detection."""

    def _write_csv(self, lines: list[str]) -> str:
        f = tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False, newline="")
        f.write("\n".join(lines))
        f.close()
        return f.name

    def test_parse_fastq_samplesheet(self):
        path = self._write_csv([
            "sample_id,filename_R1,filename_R2,filename,subject_id,species,tissue,pcr_target_locus,single_cell",
            "s1,s1_R1.fq,s1_R2.fq,,sub1,human,blood,IG,FALSE",
            "s2,s2_R1.fq,s2_R2.fq,,sub1,human,blood,IG,FALSE",
        ])
        rows = parse_samplesheet(Path(path))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["sample_id"], "s1")
        self.assertEqual(rows[1]["subject_id"], "sub1")
        os.unlink(path)

    def test_parse_fasta_samplesheet(self):
        path = self._write_csv([
            "sample_id,filename,subject_id,species,pcr_target_locus,single_cell",
            "s1,/data/s1.fasta,sub1,human,IG,FALSE",
        ])
        rows = parse_samplesheet(Path(path))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["filename"], "/data/s1.fasta")
        os.unlink(path)

    def test_missing_required_columns(self):
        path = self._write_csv([
            "sample_id,filename",
            "s1,s1.fasta",
        ])
        with self.assertRaises(ValueError):
            parse_samplesheet(Path(path))
        os.unlink(path)

    def test_detect_fastq(self):
        rows = [{"filename_R1": "a.fq", "filename_R2": "b.fq", "single_cell": "FALSE"}]
        self.assertEqual(detect_input_type(rows), "fastq")

    def test_detect_fasta(self):
        rows = [{"filename": "a.fasta", "single_cell": "FALSE"}]
        self.assertEqual(detect_input_type(rows), "fasta")

    def test_detect_10x(self):
        rows = [{"filename": "a.tsv", "single_cell": "TRUE"}]
        self.assertEqual(detect_input_type(rows), "10x")


class TestBridgeCSVs(unittest.TestCase):
    """Test that bridge methods generate correct intermediate CSVs."""

    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()
        self.cfg = WorkflowConfig(
            run_id="test_run",
            run_type="bulk",
            dataset_root=Path(self.tmpdir),
        )
        # Create directory structure
        self.cfg.aux_dir().mkdir(parents=True, exist_ok=True)
        self.cfg.data_dir().mkdir(parents=True, exist_ok=True)

    def test_bridge_annotate_to_tigger(self):
        """Bridge scans annotate output and generates tigger CSV."""
        c = self.cfg
        annotate_dir = c.data_dir() / f"annotate_{c.run_type}" / "sample1"
        annotate_dir.mkdir(parents=True)
        # Create fake annotate output
        pd.DataFrame({"v_call": ["IGHV1-2*01"]}).to_csv(
            annotate_dir / "sample1_qc-pass_heavy_pr.tsv", sep="\t", index=False
        )

        wf = BCRWorkflow(c)
        wf._samplesheet_rows = [{"sample_id": "sample1", "subject_id": "sub1"}]
        wf._bridge_annotate_to_tigger()

        tigger_csv = c.aux_dir() / f"bcr_input_tigger_{c.run_id}_{c.run_type}.csv"
        self.assertTrue(tigger_csv.exists())
        df = pd.read_csv(tigger_csv)
        self.assertEqual(len(df), 1)
        self.assertEqual(df["subj"].iloc[0], "sample1")
        self.assertIn("path_db_heavy", df.columns)

    def test_bridge_collapse_to_mutation(self):
        """Bridge scans collapse output and generates mutation CSV."""
        c = self.cfg
        collapse_dir = c.data_dir() / "collapse_dup"
        collapse_dir.mkdir(parents=True)
        pd.DataFrame({"seq": ["ATCG"]}).to_csv(
            collapse_dir / "collapse_dups_heavy_sample1.tsv", sep="\t", index=False
        )

        wf = BCRWorkflow(c)
        wf._samplesheet_rows = [{"sample_id": "sample1"}]
        wf._bridge_collapse_to_mutation()

        mutation_csv = c.aux_dir() / f"bcr_input_mutation_{c.run_id}_{c.run_type}.csv"
        self.assertTrue(mutation_csv.exists())
        df = pd.read_csv(mutation_csv)
        self.assertEqual(len(df), 1)
        self.assertEqual(df["subj"].iloc[0], "sample1")

    def test_bridge_empty_rows_raises(self):
        """Bridge raises RuntimeError if no output files found."""
        c = self.cfg
        wf = BCRWorkflow(c)
        wf._samplesheet_rows = [{"sample_id": "nonexistent"}]
        with self.assertRaises(RuntimeError):
            wf._bridge_annotate_to_tigger()


class TestStepNames(unittest.TestCase):
    """Test --start-from / --stop-after validation."""

    def test_step_names_constant(self):
        from bcr_pipeline_runner import STEP_NAMES
        self.assertIn("annotate", STEP_NAMES)
        self.assertIn("mutation", STEP_NAMES)
        self.assertIn("tigger", STEP_NAMES)


# ---------------------------------------------------------------------------
# Wrapper CLI integration tests
# ---------------------------------------------------------------------------
class TestCloneInfoWrapperCLI(unittest.TestCase):
    def test_basic_run(self):
        from bcr_clone_info_wrapper import main as clone_info_main

        with tempfile.TemporaryDirectory() as tmpdir:
            work = os.path.join(tmpdir, "work")
            # Create input TSV
            db_path = os.path.join(tmpdir, "db.tsv")
            pd.DataFrame({
                "clone_id": ["C1", "C1", "C2"],
                "v_call": ["IGHV1-2", "IGHV1-2", "IGHV3-30"],
            }).to_csv(db_path, sep="\t", index=False)
            # Create input CSV
            csv_path = os.path.join(tmpdir, "input.csv")
            pd.DataFrame({"subj": ["s1"], "path_db_heavy": [db_path]}).to_csv(csv_path, index=False)

            clone_info_main([
                "--pathCSV", csv_path,
                "--pathWork", work,
                "--colVec", "v_call",
            ])
            out = os.path.join(work, "clone_info_s1.tsv")
            self.assertTrue(os.path.exists(out))
            result = pd.read_csv(out, sep="\t")
            self.assertIn("clone_size", result.columns)


class TestCollapseWrapperCLI(unittest.TestCase):
    def test_basic_run(self):
        from bcr_collapse_duplicates_wrapper import main as collapse_main

        with tempfile.TemporaryDirectory() as tmpdir:
            work = os.path.join(tmpdir, "work")
            db_path = os.path.join(tmpdir, "db.tsv")
            pd.DataFrame({
                "sequence_id": ["s1", "s2", "s3"],
                "clone_id": ["C1", "C1", "C2"],
                "sequence_alignment": ["ATGATG", "ATGATG", "GCAGCA"],
            }).to_csv(db_path, sep="\t", index=False)
            csv_path = os.path.join(tmpdir, "input.csv")
            pd.DataFrame({"subj": ["s1"], "path_db_heavy": [db_path]}).to_csv(csv_path, index=False)

            collapse_main([
                "--pathCSV", csv_path,
                "--pathWork", work,
                "--colSeq", "sequence_alignment",
                "--colClone", "clone_id",
                "--colID", "sequence_id",
            ])
            out = os.path.join(work, "collapse_dups_heavy_s1.tsv")
            self.assertTrue(os.path.exists(out))


class TestMutationWrapperCLI(unittest.TestCase):
    def test_basic_run(self):
        from bcr_mutation_wrapper import main as mutation_main

        with tempfile.TemporaryDirectory() as tmpdir:
            work = os.path.join(tmpdir, "work")
            db_path = os.path.join(tmpdir, "db.tsv")
            pd.DataFrame({
                "sequence_alignment": ["ATGATGATG", "GCAGCAGCA"],
                "germline_alignment": ["ATGATGATG", "GCAGCAGCA"],
            }).to_csv(db_path, sep="\t", index=False)
            csv_path = os.path.join(tmpdir, "input.csv")
            pd.DataFrame({"subj": ["s1"], "path_db_heavy": [db_path]}).to_csv(csv_path, index=False)

            mutation_main([
                "--pathCSV", csv_path,
                "--pathWork", work,
                "--colObsv", "sequence_alignment",
                "--colGerm", "germline_alignment",
            ])
            out = os.path.join(work, "mu_freq_heavy_s1.tsv")
            self.assertTrue(os.path.exists(out))
            result = pd.read_csv(out, sep="\t")
            self.assertIn("nuc_RS_freq_full", result.columns)


class TestTiggerWrapperCLI(unittest.TestCase):
    def test_basic_run(self):
        from bcr_tigger_wrapper import main as tigger_main

        with tempfile.TemporaryDirectory() as tmpdir:
            work = os.path.join(tmpdir, "work")
            db_path = os.path.join(tmpdir, "db.tsv")
            pd.DataFrame({
                "v_call": ["IGHV1-2*01", "IGHV1-2*02", "IGHV1-2*01"],
                "sequence_alignment": ["ATGATG", "ATGATG", "ATGATG"],
                "productive": ["T", "T", "T"],
                "cdr3_length": [6, 6, 6],
            }).to_csv(db_path, sep="\t", index=False)
            csv_path = os.path.join(tmpdir, "input.csv")
            pd.DataFrame({"subj": ["s1"], "path_db_heavy": [db_path]}).to_csv(csv_path, index=False)

            tigger_main([
                "--pathCSV", csv_path,
                "--pathIMGT", tmpdir,
                "--pathWork", work,
            ])
            out = os.path.join(work, "tigger_heavy_s1.tsv")
            self.assertTrue(os.path.exists(out))
            result = pd.read_csv(out, sep="\t")
            self.assertIn("v_call_genotyped", result.columns)


class TestQCWrapperCLI(unittest.TestCase):
    def test_qc_run(self):
        from bcr_qc_wrapper import main as qc_main

        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "db.tsv")
            pd.DataFrame({
                "v_call": ["IGHV1-2*01", "IGHV1-2*01"],
                "d_call": ["IGHD3-10*01", "IGHD3-10*01"],
                "j_call": ["IGHJ4*01", "IGHJ4*01"],
                "sequence_alignment": ["ATGATGATGATG", "ATGATGATGATG"],
                "germline_alignment": ["ATGATGATGATG", "ATGATGATGATG"],
                "cdr3": ["ATGATG", "ATGATG"],
                "productive": ["T", "T"],
            }).to_csv(db_path, sep="\t", index=False)

            qc_main([
                "--qc", "TRUE",
                "--qcDb", db_path,
                "--qcOutname", "test",
                "--qcOutdir", tmpdir,
            ])
            self.assertTrue(os.path.exists(os.path.join(tmpdir, "test_qc-pass.tsv")))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, "test_qc-fail.tsv")))


# ---------------------------------------------------------------------------
# bcr_germline
# ---------------------------------------------------------------------------
class TestBuildGermline(unittest.TestCase):
    """Tests for native germline reconstruction."""

    def _make_refs(self):
        return {
            "IGHV1-2*01": "A" * 50 + "..." + "G" * 50,  # 103 chars with IMGT gap
            "IGHD3-10*01": "CCCCCCCCCC",  # 10 nt
            "IGHJ4*01": "T" * 30,  # 30 nt
        }

    def test_build_germline_basic(self):
        refs = self._make_refs()
        # V: pos 1-20 (20nt), D: pos 1-5 (5nt), J: pos 1-10 (10nt), np1=3, np2=2 → total=40
        row = {
            "sequence_alignment": "X" * 40,
            "v_call": "IGHV1-2*01",
            "d_call": "IGHD3-10*01",
            "j_call": "IGHJ4*01",
            "v_germline_start": 1,
            "v_germline_end": 20,
            "d_germline_start": 1,
            "d_germline_end": 5,
            "j_germline_start": 1,
            "j_germline_end": 10,
            "np1_length": 3,
            "np2_length": 2,
        }
        germlines, genes = build_germline(row, refs)
        self.assertIsNotNone(germlines)
        self.assertEqual(len(germlines["full"]), 40)
        self.assertEqual(genes["v"], "IGHV1-2*01")
        self.assertEqual(genes["d"], "IGHD3-10*01")
        self.assertEqual(genes["j"], "IGHJ4*01")
        # V region = 20 A's
        self.assertEqual(germlines["vonly"], "A" * 20)
        # Regions encoding
        self.assertEqual(germlines["regions"], "V" * 20 + "N" * 3 + "D" * 5 + "N" * 2 + "J" * 10)

    def test_build_germline_missing_allele(self):
        refs = {"IGHV1-2*01": "A" * 50}
        row = {
            "sequence_alignment": "X" * 30,
            "v_call": "IGHV1-2*01",
            "d_call": "IGHD_UNKNOWN*01",
            "j_call": "IGHJ4*01",
            "v_germline_start": 1, "v_germline_end": 20,
            "d_germline_start": 1, "d_germline_end": 5,
            "j_germline_start": 1, "j_germline_end": 10,
            "np1_length": 0, "np2_length": 0,
        }
        germlines, genes = build_germline(row, refs)
        self.assertIsNone(germlines)

    def test_build_germline_no_d(self):
        """Records without a D call should still succeed (D is empty)."""
        refs = {
            "IGHV1-2*01": "A" * 50,
            "IGHJ4*01": "T" * 30,
        }
        row = {
            "sequence_alignment": "X" * 35,
            "v_call": "IGHV1-2*01",
            "d_call": "",
            "j_call": "IGHJ4*01",
            "v_germline_start": 1, "v_germline_end": 20,
            "d_germline_start": 0, "d_germline_end": 0,
            "j_germline_start": 1, "j_germline_end": 10,
            "np1_length": 3, "np2_length": 2,
        }
        germlines, genes = build_germline(row, refs)
        self.assertIsNotNone(germlines)
        self.assertEqual(len(germlines["full"]), 35)

    def test_build_germline_dmask(self):
        refs = {
            "IGHV1-2*01": "A" * 50,
            "IGHD3-10*01": "C" * 10,
            "IGHJ4*01": "T" * 30,
        }
        row = {
            "sequence_alignment": "X" * 40,
            "v_call": "IGHV1-2*01",
            "d_call": "IGHD3-10*01",
            "j_call": "IGHJ4*01",
            "v_germline_start": 1, "v_germline_end": 20,
            "d_germline_start": 1, "d_germline_end": 5,
            "j_germline_start": 1, "j_germline_end": 10,
            "np1_length": 3, "np2_length": 2,
        }
        germlines, _ = build_germline(row, refs)
        # dmask: V(20) + N(10, masking np1+D+np2) + J(10)
        self.assertEqual(germlines["dmask"][:20], "A" * 20)
        self.assertEqual(germlines["dmask"][20:30], "N" * 10)
        self.assertEqual(germlines["dmask"][30:40], "T" * 10)


class TestBuildClonalGermline(unittest.TestCase):
    def test_consensus_picks_most_common_vj(self):
        refs = {
            "IGHV1-2*01": "A" * 100,
            "IGHV1-2*02": "G" * 100,
            "IGHD3-10*01": "C" * 10,
            "IGHJ4*01": "T" * 50,
        }
        base = {
            "d_call": "IGHD3-10*01",
            "j_call": "IGHJ4*01",
            "v_germline_start": 1, "v_germline_end": 20,
            "d_germline_start": 1, "d_germline_end": 5,
            "j_germline_start": 1, "j_germline_end": 10,
            "np1_length": 3, "np2_length": 2,
        }
        rows = [
            pd.Series({**base, "sequence_id": "s1", "sequence_alignment": "X" * 40, "v_call": "IGHV1-2*01"}),
            pd.Series({**base, "sequence_id": "s2", "sequence_alignment": "X" * 40, "v_call": "IGHV1-2*01"}),
            pd.Series({**base, "sequence_id": "s3", "sequence_alignment": "X" * 40, "v_call": "IGHV1-2*02"}),
        ]
        germlines, genes = build_clonal_germline(rows, refs)
        self.assertIsNotNone(germlines)
        # Consensus V should be *01 (2 vs 1)
        self.assertEqual(genes["v"], "IGHV1-2*01")
        self.assertEqual(germlines["vonly"], "A" * 20)


class TestReadGermlineFastas(unittest.TestCase):
    def test_read_fasta(self):
        import tempfile
        with tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as f:
            f.write(">IGHV1-2*01\nATGATGATG\nCCCCCC\n>IGHJ4*01\nTTTTTT\n")
            f.flush()
            refs = read_germline_fastas([f.name])
        self.assertEqual(refs["IGHV1-2*01"], "ATGATGATGCCCCCC")
        self.assertEqual(refs["IGHJ4*01"], "TTTTTT")
        os.unlink(f.name)


class TestCreateGermlinesCLI(unittest.TestCase):
    """Integration test for bcr_createGermlines.py CLI."""

    def test_create_germlines_end_to_end(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmpdir:
            # Create reference FASTA
            ref_v = os.path.join(tmpdir, "v.fasta")
            ref_d = os.path.join(tmpdir, "d.fasta")
            ref_j = os.path.join(tmpdir, "j.fasta")
            with open(ref_v, "w") as f:
                f.write(">IGHV1-2*01\n" + "A" * 100 + "\n")
            with open(ref_d, "w") as f:
                f.write(">IGHD3-10*01\n" + "C" * 20 + "\n")
            with open(ref_j, "w") as f:
                f.write(">IGHJ4*01\n" + "T" * 50 + "\n")

            # Create input TSV
            db_path = os.path.join(tmpdir, "input.tsv")
            pd.DataFrame({
                "sequence_id": ["seq1", "seq2"],
                "sequence_alignment": ["X" * 40, "X" * 40],
                "v_call": ["IGHV1-2*01", "IGHV1-2*01"],
                "d_call": ["IGHD3-10*01", "IGHD3-10*01"],
                "j_call": ["IGHJ4*01", "IGHJ4*01"],
                "v_germline_start": [1, 1],
                "v_germline_end": [20, 20],
                "d_germline_start": [1, 1],
                "d_germline_end": [5, 5],
                "j_germline_start": [1, 1],
                "j_germline_end": [10, 10],
                "np1_length": [3, 3],
                "np2_length": [2, 2],
                "clone_id": ["c1", "c1"],
            }).to_csv(db_path, sep="\t", index=False)

            # Create subject CSV
            csv_path = os.path.join(tmpdir, "subjects.csv")
            with open(csv_path, "w") as f:
                f.write(f"s1,{db_path}\n")

            # Run via bcr_createGermlines_cli
            from bcr_createGermlines_cli import main as cg_main
            outdir = os.path.join(tmpdir, "out")
            cg_main([
                "-A", csv_path,
                "-B", outdir,
                "-C", ref_v,
                "-D", ref_d,
                "-E", ref_j,
                "-G", "sequence_alignment",
                "-H", "v_call",
                "-I", "d_call",
                "-J", "j_call",
                "-K", "clone_id",
                "-L", "airr",
            ])

            # Check output
            pass_file = os.path.join(outdir, "s1_heavy_germ-pass.tsv")
            self.assertTrue(os.path.exists(pass_file), f"Expected {pass_file}")
            result = pd.read_csv(pass_file, sep="\t")
            self.assertIn("germline_alignment", result.columns)
            self.assertIn("germline_alignment_d_mask", result.columns)
            self.assertIn("germline_alignment_v_region", result.columns)
            self.assertIn("germline_regions", result.columns)
            self.assertEqual(len(result), 2)


# ---------------------------------------------------------------------------
# bcr_makedb
# ---------------------------------------------------------------------------
class TestReadFastaDict(unittest.TestCase):
    def test_read_fasta(self):
        import tempfile
        with tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as f:
            f.write(">seq1 some description\nATGATG\nCCCCCC\n>seq2\nTTTTTT\n")
            f.flush()
            d = read_fasta_dict(f.name)
        self.assertEqual(d["seq1 some description"], "ATGATGCCCCCC")
        self.assertEqual(d["seq1"], "ATGATGCCCCCC")  # short key alias
        self.assertEqual(d["seq2"], "TTTTTT")
        os.unlink(f.name)


class TestDetectAIRRFormat(unittest.TestCase):
    def test_detect_airr(self):
        import tempfile
        with tempfile.NamedTemporaryFile(mode="w", suffix=".tsv", delete=False) as f:
            f.write("sequence_id\tsequence\tv_call\n")
            f.write("s1\tATG\tIGHV1-2*01\n")
            f.flush()
            self.assertTrue(_detect_airr_format(Path(f.name)))
        os.unlink(f.name)

    def test_detect_fmt7(self):
        import tempfile
        with tempfile.NamedTemporaryFile(mode="w", suffix=".fmt7", delete=False) as f:
            f.write("# IGBLASTN 2.12.0+\n# Query: seq1\n")
            f.flush()
            self.assertFalse(_detect_airr_format(Path(f.name)))
        os.unlink(f.name)


class TestParseIgblastFmt7(unittest.TestCase):
    def test_parse_basic_block(self):
        fmt7_text = """\
# IGBLASTN 2.12.0+
# Query: seq001
# Database: /path/to/db
# Domain classification requested: imgt

# V-(D)-J rearrangement summary for query sequence (Top V gene match, Top D gene match, Top J gene match, Chain type, stop codon, V-J frame, Productive, Strand)
IGHV1-69*01\tIGHD3-10*01\tIGHJ6*01\tVH\tNo\tIn-frame\tYes\t+

# V-(D)-J junction details based on top germline gene matches (V end, V-D junction, D region, D-J junction, J start).
CATGT\tCCAGA\tGTATAGCAGTGG\tCTTT\tTGGGG

# Hit table (the first field indicates the V, D, J, or C hit)
# Fields: query acc., subject acc., % identity, alignment length, mismatches, gap openings, gaps, q. start, q. end, s. start, s. end, evalue, bit score, query seq, subject seq, BTOP
V\tIGHV1-69*01\t98.28\t290\t5\t0\t0\t1\t290\t1\t290\t2e-140\t500\tCAGGTTCAG\tCAGGTTCAG\t290
D\tIGHD3-10*01\t100.00\t12\t0\t0\t0\t295\t306\t7\t18\t4e-04\t30\tGTATAGCAGTGG\tGTATAGCAGTGG\t12
J\tIGHJ6*01\t100.00\t20\t0\t0\t0\t315\t334\t44\t63\t3e-05\t40\tTGGGGGGGGGGGGGGGGGGG\tTGGGGGGGGGGGGGGGGGGG\t20

Total queries = 1
"""
        records = _parse_igblast_fmt7_blocks(fmt7_text.splitlines())
        self.assertEqual(len(records), 1)
        rec = records[0]
        self.assertEqual(rec["sequence_id"], "seq001")
        self.assertEqual(rec["v_call"], "IGHV1-69*01")
        self.assertEqual(rec["d_call"], "IGHD3-10*01")
        self.assertEqual(rec["j_call"], "IGHJ6*01")
        self.assertEqual(rec["productive"], "T")
        self.assertEqual(rec["locus"], "IGH")
        self.assertEqual(len(rec["hits"]), 3)
        # V hit
        v_hit = rec["hits"][0]
        self.assertEqual(v_hit["segment"], "V")
        self.assertEqual(v_hit["q_start"], 1)
        self.assertEqual(v_hit["q_end"], 290)


class TestMakeDbAIRR(unittest.TestCase):
    """Integration test for make_db with AIRR format input."""

    def test_make_db_airr(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmpdir:
            # Reference FASTAs
            ref_v = os.path.join(tmpdir, "v.fasta")
            ref_d = os.path.join(tmpdir, "d.fasta")
            ref_j = os.path.join(tmpdir, "j.fasta")
            with open(ref_v, "w") as f:
                f.write(">IGHV1-2*01\n" + "A" * 100 + "\n")
            with open(ref_d, "w") as f:
                f.write(">IGHD3-10*01\n" + "C" * 20 + "\n")
            with open(ref_j, "w") as f:
                f.write(">IGHJ4*01\n" + "T" * 50 + "\n")

            # Input FASTA
            fasta_path = os.path.join(tmpdir, "input.fasta")
            with open(fasta_path, "w") as f:
                f.write(">seq1\n" + "X" * 40 + "\n")
                f.write(">seq2\n" + "Y" * 40 + "\n")

            # IgBLAST AIRR output (format 19)
            airr_path = os.path.join(tmpdir, "igblast.tsv")
            pd.DataFrame({
                "sequence_id": ["seq1", "seq2"],
                "sequence": ["X" * 40, "Y" * 40],
                "sequence_alignment": ["X" * 40, "Y" * 40],
                "v_call": ["IGHV1-2*01", "IGHV1-2*01"],
                "d_call": ["IGHD3-10*01", "IGHD3-10*01"],
                "j_call": ["IGHJ4*01", "IGHJ4*01"],
                "productive": ["T", "T"],
                "locus": ["IGH", "IGH"],
                "junction": ["ATGATG", "ATGATG"],
                "junction_aa": ["MM", "MM"],
                "v_germline_start": [1, 1],
                "v_germline_end": [20, 20],
                "d_germline_start": [1, 1],
                "d_germline_end": [5, 5],
                "j_germline_start": [1, 1],
                "j_germline_end": [10, 10],
                "np1_length": [3, 3],
                "np2_length": [2, 2],
            }).to_csv(airr_path, sep="\t", index=False)

            # Run make_db
            result = make_db(
                aligner_file=airr_path,
                seq_file=fasta_path,
                ref_paths=[ref_v, ref_d, ref_j],
                out_dir=tmpdir,
                out_name="test",
                validate="gentle",
            )

            self.assertIsNotNone(result["pass"])
            pass_df = pd.read_csv(result["pass"], sep="\t")
            self.assertEqual(len(pass_df), 2)
            self.assertIn("germline_alignment", pass_df.columns)
            self.assertIn("sequence_id", pass_df.columns)


class TestMakeDbFmt7(unittest.TestCase):
    """Integration test for make_db with format 7 input."""

    def test_make_db_fmt7(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmpdir:
            # Reference FASTAs
            ref_v = os.path.join(tmpdir, "v.fasta")
            ref_d = os.path.join(tmpdir, "d.fasta")
            ref_j = os.path.join(tmpdir, "j.fasta")
            v_seq = "A" * 100
            d_seq = "C" * 20
            j_seq = "T" * 50
            with open(ref_v, "w") as f:
                f.write(f">IGHV1-69*01\n{v_seq}\n")
            with open(ref_d, "w") as f:
                f.write(f">IGHD3-10*01\n{d_seq}\n")
            with open(ref_j, "w") as f:
                f.write(f">IGHJ6*01\n{j_seq}\n")

            # Input FASTA
            fasta_path = os.path.join(tmpdir, "input.fasta")
            with open(fasta_path, "w") as f:
                f.write(">seq001\n" + "G" * 50 + "\n")

            # IgBLAST format 7 output
            fmt7_path = os.path.join(tmpdir, "igblast.fmt7")
            with open(fmt7_path, "w") as f:
                f.write("# IGBLASTN 2.12.0+\n")
                f.write("# Query: seq001\n")
                f.write("# Database: test\n")
                f.write("# Domain classification requested: imgt\n")
                f.write("\n")
                f.write("# V-(D)-J rearrangement summary\n")
                f.write("IGHV1-69*01\tIGHD3-10*01\tIGHJ6*01\tVH\tNo\tIn-frame\tYes\t+\n")
                f.write("\n")
                f.write("# V-(D)-J junction details\n")
                f.write("CAT\tCC\tGTA\tCT\tTGG\n")
                f.write("\n")
                f.write("# Hit table\n")
                f.write("# Fields: ...\n")
                f.write("V\tIGHV1-69*01\t98.0\t30\t1\t0\t0\t1\t30\t1\t30\t1e-10\t100\n")
                f.write("D\tIGHD3-10*01\t100.0\t5\t0\t0\t0\t34\t38\t3\t7\t1e-5\t30\n")
                f.write("J\tIGHJ6*01\t100.0\t10\t0\t0\t0\t41\t50\t1\t10\t1e-5\t40\n")

            result = make_db(
                aligner_file=fmt7_path,
                seq_file=fasta_path,
                ref_paths=[ref_v, ref_d, ref_j],
                out_dir=tmpdir,
                out_name="test_fmt7",
                validate="gentle",
            )

            self.assertIsNotNone(result["pass"])
            pass_df = pd.read_csv(result["pass"], sep="\t")
            self.assertEqual(len(pass_df), 1)
            self.assertEqual(pass_df.iloc[0]["v_call"], "IGHV1-69*01")
            self.assertEqual(pass_df.iloc[0]["sequence_id"], "seq001")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    unittest.main()
