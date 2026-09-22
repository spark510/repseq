#!/usr/bin/env python3
"""Unit tests for repseq Python modules.

Run with: python -m pytest tests/test_modules.py -v
"""
from __future__ import annotations

import os
import unittest

import numpy as np
import pandas as pd

from repseq.utils import parse_bool, norm_hamming, pairwise_nearest
from repseq.qc import (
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
from repseq.mutation import calc_mutation_metrics, translate_sequence, CODON_TABLE
from repseq.collapse import collapse_duplicates, verify_collapse
from repseq.tigger import genotype_v_call
from repseq.partition import partition_by_vjl
from repseq.distance import dist_to_nearest_within, estimate_threshold
from repseq.clone_info import summarize_clone
from repseq.tcr_clone import define_tcr_clone
from repseq.germline import build_germline, build_clonal_germline, read_germline_fastas, create_germlines
from repseq.makedb import make_db, read_fasta_dict, _parse_igblast_fmt7_blocks, _detect_airr_format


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

    def test_norm_hamming_unequal_length_is_undefined(self):
        """Unequal lengths must give NaN, not a prefix-truncated distance.

        This test previously asserted ``norm_hamming("ATGC", "ATGCAA") == 0.0``
        -- i.e. it pinned the truncation as intended behaviour. That made a
        4-nt sequence "identical" to a 6-nt one sharing its prefix, and in
        hl/propagate mode (where a vjl_group holds heavy AND light chains of
        differing CDR3 length) it drove distance-to-nearest to a median of 0.74
        instead of 0.04 and the density threshold to 0.33 instead of 0.18.
        Hamming distance is undefined for unequal lengths; shazam's
        pairwiseDist and this package's own clone step both refuse them.
        """
        self.assertTrue(np.isnan(norm_hamming("ATGC", "ATGCAA")))
        self.assertTrue(np.isnan(norm_hamming("ATGCAA", "ATGC")))
        # Equal lengths still work exactly as before.
        self.assertAlmostEqual(norm_hamming("ATGC", "ATGC"), 0.0)
        self.assertAlmostEqual(norm_hamming("ATGC", "ATGA"), 0.25)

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


class TestCellLevelQCvsDandelion(unittest.TestCase):
    """Cell QC behaviours cross-checked against real dandelion runs.

    dandelion (tuonglab/dandelion) is a mature single-cell V(D)J package; each
    expectation below was produced by running its `check_contigs` on the same
    input, so these pin repseq to a validated reference rather than to its own
    prior output.
    """

    def test_nonproductive_contig_never_represents_a_cell(self):
        """A non-productive contig with more UMIs must not become the cell's
        chain, and must not inflate the per-cell chain count.

        Before: the 90-UMI non-productive IGH was selected as the heavy chain
        (corrupting that cell's clone/mutation results), and under
        strict_heavy the cell counted as 2-heavy and was discarded entirely.
        dandelion keeps the productive IGH + IGK ('Single pair').
        """
        from repseq.qc import cell_level_qc
        df = pd.DataFrame({
            "sequence_id": ["c1", "c2", "c3"],
            "cell_id": ["A", "A", "A"],
            "locus": ["IGH", "IGH", "IGK"],
            "productive": ["T", "F", "T"],
            "umi_count": [20, 90, 30],
        })
        for strict in (False, True):
            passed, _ = cell_level_qc(df, col_umi="umi_count", strict_heavy=strict)
            self.assertEqual(sorted(passed["sequence_id"]), ["c1", "c3"],
                             f"strict_heavy={strict}")
            self.assertTrue((passed["productive"] == "T").all())

    def test_umi_foldchange_matches_dandelion_direction(self):
        """The cutoff compares against the LOWEST count (capped at 3) plus an
        absolute floor of 3 -- dandelion's rule. Comparing against the TOP
        contig inverted the parameter (a bigger cutoff became more permissive)
        and dropped genuine second chains such as UMIs [100, 49] at cutoff=2.
        """
        from repseq.qc import _select_chain_contigs
        cases = {
            (100, 49): ["c1", "c2"],
            (100, 7): ["c1", "c2"],
            (100, 6): ["c1", "c2"],
            (10, 5): ["c1"],          # 5/3 < 2
            (2, 2): ["c1"],           # below the absolute floor of 3
            (1, 1): ["c1"],
        }
        for umis, expected in cases.items():
            d = pd.DataFrame({"sequence_id": ["c1", "c2"],
                              "_umi": [float(u) for u in umis],
                              "_productive": [True, True]})
            keep = _select_chain_contigs(d, 2, 2)
            self.assertEqual(list(d.loc[keep, "sequence_id"]), expected, f"UMIs={umis}")

    def test_tcr_trd_alongside_ab_pair_keeps_the_pair(self):
        """TRB and TRD rearrange together and TRD V genes show allelic
        inclusion, so a productive TRD next to a TRA/TRB pair is real biology,
        not a doublet. Failing the whole cell discarded the good ab pair;
        dandelion keeps all three as an '-exception' status.
        """
        from repseq.qc import cell_level_qc
        df = pd.DataFrame({
            "sequence_id": ["t1", "t2", "t3"], "cell_id": ["C"] * 3,
            "locus": ["TRA", "TRB", "TRD"], "productive": ["T"] * 3,
            "umi_count": [40, 55, 12],
        })
        passed, failed = cell_level_qc(df, col_umi="umi_count", chain_type="TR")
        self.assertEqual(sorted(passed["locus"]), ["TRA", "TRB"])
        self.assertEqual(list(failed["locus"]), ["TRD"])

    def test_tcr_two_complete_systems_still_rejected(self):
        """A cell with BOTH a complete ab pair and a complete gd pair is a
        genuine conflict and must still fail -- the exception above must not
        become a blanket allowance."""
        from repseq.qc import cell_level_qc
        df = pd.DataFrame({
            "sequence_id": ["t1", "t2", "t3", "t4"], "cell_id": ["D"] * 4,
            "locus": ["TRA", "TRB", "TRD", "TRG"], "productive": ["T"] * 4,
            "umi_count": [40, 55, 30, 25],
        })
        passed, failed = cell_level_qc(df, col_umi="umi_count", chain_type="TR")
        self.assertEqual(len(passed), 0)
        self.assertEqual(len(failed), 4)

    def test_missing_productive_column_preserves_old_behaviour(self):
        """Input predating the column must behave exactly as before."""
        from repseq.qc import cell_level_qc
        df = pd.DataFrame({
            "sequence_id": ["c1", "c2"], "cell_id": ["A", "A"],
            "locus": ["IGH", "IGK"], "umi_count": [20, 30],
        })
        passed, _ = cell_level_qc(df, col_umi="umi_count")
        self.assertEqual(sorted(passed["sequence_id"]), ["c1", "c2"])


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
        # Limits are 1-based, so a codon boundary is lo = 1, 4, 7, ...
        # (this test previously passed lo=3, i.e. a start offset of 2 -- the
        # middle of a codon. See test_out_of_frame_limits_rejected.)
        # lo=1, hi=3 -> only first codon
        result = calc_mutation_metrics(germ, obsv, lo=1, hi=3)
        self.assertEqual(result["nuc_RS"], 1)
        # lo=4, hi=15 -> skip first codon
        result2 = calc_mutation_metrics(germ, obsv, lo=4, hi=15)
        self.assertEqual(result2["nuc_RS"], 0)

    def test_out_of_frame_limits_rejected(self):
        """An out-of-frame segment start must raise, not silently shift frame.

        The codon boundary is computed from the position within the SLICED
        sequence, so a start that isn't a multiple of 3 reframes every codon.
        Measured on 600 real sequences: lo=19 (in frame) gave R/(R+S)=0.661,
        while lo=20 gave 0.792 with silent mutations down 44% -- plausible
        numbers, silently wrong. A one-character typo in a config's
        heavy_segment_limits was enough to trigger it.
        """
        germ = "ATGATGATGATGATG"
        obsv = "ACGATGATGATGATG"
        for bad_lo in (2, 3, 5, 6, 20, 21):
            with self.assertRaises(ValueError, msg=f"lo={bad_lo} should be rejected"):
                calc_mutation_metrics(germ, obsv, lo=bad_lo, hi=15)
        # In-frame starts still work.
        for good_lo in (1, 4, 7):
            calc_mutation_metrics(germ, obsv, lo=good_lo, hi=15)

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

    def test_partition_strip_d(self):
        # alakazam groupGenes(first=FALSE) default strip_d=TRUE: IMGT "D"
        # duplicate genes group together (verified vs alakazam on real data).
        df = pd.DataFrame({
            "v_call": ["IGKV1D-8*01", "IGKV1-8*01"],
            "j_call": ["IGKJ2*01", "IGKJ2*01"],
            "junction": ["ATGATGATG", "ATGATGCTG"],
        })
        result = partition_by_vjl(df, col_v="v_call", col_j="j_call", col_seq="junction")
        self.assertEqual(result["vjl_group"].iloc[0], result["vjl_group"].iloc[1])
        from repseq.partition import normalize_gene
        self.assertEqual(normalize_gene("IGKV1D-8*01"), "IGKV1-8")
        self.assertEqual(normalize_gene("IGHV1-69D*01"), "IGHV1-69")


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

from repseq.cli.pipeline import (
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
            col_subject="sample_id",  # group per sample (knob); default is subject_id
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

    def test_bridge_collapse_to_mutation_skipped_reads_germline(self):
        """With run_collapse=False, the bridge reads create_germline output
        directly instead of collapse_dup (which is never produced)."""
        c = self.cfg
        c.run_collapse = False
        germline_dir = c.data_dir() / "create_germline"
        germline_dir.mkdir(parents=True)
        pd.DataFrame({"seq": ["ATCG"]}).to_csv(
            germline_dir / "sample1_heavy_germ-pass.tsv", sep="\t", index=False
        )

        wf = BCRWorkflow(c)
        wf._samplesheet_rows = [{"sample_id": "sample1"}]
        wf._bridge_collapse_to_mutation()

        mutation_csv = c.aux_dir() / f"bcr_input_mutation_{c.run_id}_{c.run_type}.csv"
        df = pd.read_csv(mutation_csv)
        self.assertEqual(len(df), 1)
        self.assertIn("germ-pass", df["path_db_heavy"].iloc[0])
        self.assertNotIn("collapse_dup", df["path_db_heavy"].iloc[0])


class TestTCRRouting(unittest.TestCase):
    """locus=TR must take the exact-junction clone route, not the SHM one.

    T cells do not somatically hypermutate. Running the BCR chain on real TCR
    data made every subject fail distance-threshold estimation
    ("distance-to-nearest density has NO valley (unimodal)"), fall back to a
    value the code itself labels "NOT a clonal threshold", and then cluster
    with the configured BCR default anyway -- producing 13,257 clones that
    each mixed two or more different junction sequences, i.e. distinct T-cell
    clones merged together.
    """

    def _steps_for(self, locus):
        cfg = WorkflowConfig(run_id="t", run_type="10x", locus=locus,
                             input_type="10x", conda_env=None)
        wf = BCRWorkflow(cfg)
        called = []
        for name in ("preprocess", "annotate", "tcr_clone", "tigger", "partition",
                     "dtn_calc", "dtn_visualize", "infer_clone", "create_germlines",
                     "collapse_duplicates", "mutation", "combine_mutation"):
            setattr(wf, name,
                    (lambda n: (lambda *, dry_run=False: called.append(n)))(name))
        for name in [m for m in dir(wf) if m.startswith("_bridge_")]:
            setattr(wf, name, lambda *a, **k: None)
        wf.preflight = lambda: None
        wf._generate_annotate_csv = lambda **k: None
        wf._presto_cleanup = lambda: None
        wf.run(dry_run=True)
        return called

    def test_tr_routes_to_tcr_clone(self):
        steps = self._steps_for("TR")
        self.assertIn("tcr_clone", steps)
        for shm_only in ("tigger", "partition", "dtn_calc", "infer_clone",
                         "create_germlines", "collapse_duplicates", "mutation"):
            self.assertNotIn(shm_only, steps, f"{shm_only} must not run for TCR")

    def test_ig_keeps_the_shm_chain(self):
        steps = self._steps_for("IG")
        self.assertNotIn("tcr_clone", steps)
        for expected in ("tigger", "partition", "dtn_calc", "infer_clone",
                         "create_germlines", "mutation", "combine_mutation"):
            self.assertIn(expected, steps)

    def test_shm_steps_refuse_tr_when_called_directly(self):
        """--start-from/--stop-after can target a step directly, bypassing
        run()'s routing, so each SHM step guards itself too."""
        cfg = WorkflowConfig(run_id="t", run_type="10x", locus="TR",
                             input_type="10x", conda_env=None)
        wf = BCRWorkflow(cfg)
        for step in ("partition", "dtn_calc", "infer_clone",
                     "create_germlines", "mutation"):
            with self.assertRaises(SystemExit, msg=f"{step} should refuse TR"):
                getattr(wf, step)(dry_run=True)

    def test_tcr_clone_uses_raw_v_call(self):
        """tigger never runs for TR, so v_call_genotyped cannot exist --
        asking for it raised "Missing column: v_call_genotyped" on real data."""
        cfg = WorkflowConfig(run_id="t", run_type="10x", locus="TR",
                             input_type="10x", conda_env=None)
        cfg.run_tigger = True          # the default; must not leak into TCR
        wf = BCRWorkflow(cfg)
        captured = []
        wf._run_cmd = lambda cmd, dry_run=False: captured.append(list(cmd))
        wf._get_subject_sample_map = lambda: {}
        wf.tcr_clone(dry_run=True)
        cmd = captured[0]
        self.assertEqual(cmd[cmd.index("--colV") + 1], "v_call")


class TestRunCollapseGuard(unittest.TestCase):
    """10x + collapse_duplicates is refused outright: old's reference analysis
    never runs it for 10x (collapsing there would merge distinct cells, not
    PCR duplicates), so this combination must fail loudly, not diverge silently.
    """

    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()

    def _cfg(self, run_type="10x", **kw):
        # auto_fetch_reference off: preflight would otherwise download the IMGT
        # germline set and build a BLAST database, because dataset_root is an
        # empty temp dir. That turned this suite from 12 s into 29 minutes.
        kw.setdefault("auto_fetch_reference", False)
        cfg = WorkflowConfig(
            run_id="test_run", run_type=run_type,
            dataset_root=Path(self.tmpdir), conda_env=None, **kw,
        )
        cfg.aux_dir().mkdir(parents=True, exist_ok=True)
        cfg.data_dir().mkdir(parents=True, exist_ok=True)
        return cfg

    def test_10x_with_default_run_collapse_is_refused(self):
        cfg = self._cfg()
        self.assertTrue(cfg.run_collapse, "run_collapse should default to True")
        wf = BCRWorkflow(cfg)
        with self.assertRaises(SystemExit):
            wf.preflight()

    def test_10x_with_run_collapse_false_is_allowed(self):
        cfg = self._cfg(run_collapse=False)
        wf = BCRWorkflow(cfg)
        # Passes the run_collapse guard and moves on to the next preflight
        # check (igblast root, absent in this minimal fixture) rather than
        # SystemExit -- proves the guard itself did not fire.
        with self.assertRaises(FileNotFoundError):
            wf.preflight()

    def test_bulk_with_default_run_collapse_is_allowed(self):
        cfg = self._cfg(run_type="bulk")
        wf = BCRWorkflow(cfg)
        with self.assertRaises(FileNotFoundError):
            wf.preflight()

    def test_collapse_duplicates_skips_when_disabled(self):
        cfg = self._cfg(run_collapse=False)
        wf = BCRWorkflow(cfg)
        wf.collapse_duplicates()  # must return quietly, no subprocess launched

    def test_collapse_duplicates_refuses_10x_directly(self):
        """Defense-in-depth: even if preflight is bypassed (e.g. a config
        mutated after construction, or --start-from collapse_duplicates),
        the step itself refuses to run on 10x data."""
        cfg = self._cfg()
        wf = BCRWorkflow(cfg)
        with self.assertRaises(SystemExit):
            wf.collapse_duplicates()


class TestPreprocessDispatch(unittest.TestCase):
    """preprocess.protocol selects which pRESTO CLI module to invoke.
    Verify the right module + flags are built for each protocol, and that
    each protocol's own required-key validation actually fires.
    """

    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()
        self.captured = []

    def _cfg(self, preprocess, run_type="bulk", samplesheet=None):
        cfg = WorkflowConfig(
            run_id="test_run", run_type=run_type,
            dataset_root=Path(self.tmpdir),
            input_type="fastq", preprocess=preprocess,
            samplesheet=samplesheet,
        )
        return cfg

    def _wf_capturing(self, cfg):
        wf = BCRWorkflow(cfg)
        wf._run_cmd = lambda cmd, dry_run=False: self.captured.append(list(cmd))
        return wf

    def test_no_umi_missing_keys_raises(self):
        cfg = self._cfg({"protocol": "no_umi"})
        wf = BCRWorkflow(cfg)
        with self.assertRaises(ValueError):
            wf.preprocess(dry_run=True)

    @staticmethod
    def _flag_value(cmd, flag):
        """Value immediately following `flag`, so a test can assert the
        flag->value PAIRING rather than mere membership -- asserting the flag
        and the value as independent list elements cannot detect two primer
        paths being swapped between two flags."""
        return cmd[cmd.index(flag) + 1]

    def test_no_umi_dispatches_bulk_no_umi(self):
        cfg = self._cfg({
            "protocol": "no_umi",
            "primer_v": "/tmp/v_primer.fasta",
            "primer_c": "/tmp/c_primer.fasta",
        })
        wf = self._wf_capturing(cfg)
        wf.preprocess(dry_run=True)
        self.assertEqual(len(self.captured), 1)
        cmd = self.captured[0]
        self.assertIn("repseq.cli.bulk_no_umi", cmd)
        # -H is --primer-v and -I is --primer-c in bulk_no_umi.py; assert the
        # pairing so a swap is caught.
        self.assertEqual(self._flag_value(cmd, "-H"), "/tmp/v_primer.fasta")
        self.assertEqual(self._flag_value(cmd, "-I"), "/tmp/c_primer.fasta")
        # defaults from bulk_no_umi.py's own parse_args (Greiff2014 doc values)
        self.assertEqual(self._flag_value(cmd, "-M"), "sra")
        self.assertEqual(self._flag_value(cmd, "-N"), "20")

    def test_no_umi_read_indexed_primer_keys_rejected(self):
        """primer_r1/primer_r2 are the abseq/dual_primer spelling; no_umi uses
        role-named keys because it carries V on Read 2 and C on Read 1 (the
        reverse of the other protocols), so read-indexed names silently
        produced swapped primers."""
        cfg = self._cfg({
            "protocol": "no_umi",
            "primer_r1": "/tmp/c_primer.fasta",
            "primer_r2": "/tmp/v_primer.fasta",
        })
        wf = BCRWorkflow(cfg)
        with self.assertRaises(ValueError):
            wf.preprocess(dry_run=True)

    def test_unknown_protocol_rejected(self):
        """A typo must not silently fall through to the abseq branch."""
        for bad in ("no_umi_typo", "No_UMI", "greiff2014", "singleend"):
            cfg = self._cfg({"protocol": bad})
            wf = BCRWorkflow(cfg)
            with self.assertRaises(ValueError) as ctx:
                wf.preprocess(dry_run=True)
            self.assertIn("unknown preprocess.protocol", str(ctx.exception))

    def test_single_end_missing_keys_raises(self):
        cfg = self._cfg({"protocol": "single_end"})
        wf = BCRWorkflow(cfg)
        with self.assertRaises(ValueError):
            wf.preprocess(dry_run=True)

    def test_single_end_dispatches_bulk_single_end(self):
        sheet = Path(self.tmpdir) / "se_samplesheet.csv"
        sheet.write_text("sample_id,filename\nS1,S1.fastq.gz\n")
        cfg = self._cfg({
            "protocol": "single_end",
            "primer_mid": "/tmp/mid.fasta",
            "primer_v": "/tmp/v.fasta",
            "primer_c": "/tmp/c.fasta",
            "samplesheet": str(sheet),
        })
        wf = self._wf_capturing(cfg)
        wf.preprocess(dry_run=True)
        self.assertEqual(len(self.captured), 1)
        cmd = self.captured[0]
        self.assertIn("repseq.cli.bulk_single_end", cmd)
        self.assertIn("-H", cmd)
        self.assertIn("/tmp/mid.fasta", cmd)
        self.assertIn("-V", cmd)
        self.assertIn("/tmp/v.fasta", cmd)
        self.assertIn("-C", cmd)
        self.assertIn("/tmp/c.fasta", cmd)
        self.assertIn(str(sheet), cmd)

    def test_dual_primer_still_dispatches_correctly(self):
        """Regression guard: adding no_umi/single_end branches must not
        disturb the existing dual_primer dispatch."""
        cfg = self._cfg({
            "protocol": "dual_primer",
            "primer_r1": "/tmp/v.fasta",
            "primer_r2": "/tmp/c.fasta",
            "ref_v": "/tmp/ref_v.fasta",
            "mp_uidlen": 8,
        })
        wf = self._wf_capturing(cfg)
        wf.preprocess(dry_run=True)
        self.assertEqual(len(self.captured), 1)
        self.assertIn("repseq.cli.bulk_dual_primer", self.captured[0])

    def test_abseq_forwards_configured_mp_uidlen(self):
        """Regression: the default (abseq) protocol never forwarded
        preprocess.mp_uidlen to bulk_abseq.py, so a config value other than
        the CLI's own default (17) was silently ignored and Read 2's UMI got
        cut at the wrong position.
        """
        cfg = self._cfg({
            "protocol": "abseq",
            "primer_r1": "/tmp/r1.fasta",
            "primer_r2": "/tmp/r2.fasta",
            "path_ic": "/tmp/ic.fasta",
            "ref_v": "/tmp/ref_v.fasta",
            "mp_uidlen": 8,
        })
        wf = self._wf_capturing(cfg)
        wf.preprocess(dry_run=True)
        self.assertEqual(len(self.captured), 1)
        cmd = self.captured[0]
        self.assertIn("repseq.cli.bulk_abseq", cmd)
        self.assertIn("--mp-uidlen", cmd)
        self.assertEqual(cmd[cmd.index("--mp-uidlen") + 1], "8")

    def test_abseq_mp_uidlen_defaults_to_17_when_unset(self):
        cfg = self._cfg({
            "protocol": "abseq",
            "primer_r1": "/tmp/r1.fasta",
            "primer_r2": "/tmp/r2.fasta",
            "path_ic": "/tmp/ic.fasta",
            "ref_v": "/tmp/ref_v.fasta",
        })
        wf = self._wf_capturing(cfg)
        wf.preprocess(dry_run=True)
        cmd = self.captured[0]
        self.assertEqual(cmd[cmd.index("--mp-uidlen") + 1], "17")


class TestStepNames(unittest.TestCase):
    """Test --start-from / --stop-after validation."""

    def test_step_names_constant(self):
        from repseq.cli.pipeline import STEP_NAMES
        self.assertIn("annotate", STEP_NAMES)
        self.assertIn("mutation", STEP_NAMES)
        self.assertIn("tigger", STEP_NAMES)


# ---------------------------------------------------------------------------
# Wrapper CLI integration tests
# ---------------------------------------------------------------------------
class TestCloneInfoWrapperCLI(unittest.TestCase):
    def test_basic_run(self):
        from repseq.cli.clone_info import main as clone_info_main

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
        from repseq.cli.collapse import main as collapse_main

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
        from repseq.cli.mutation import main as mutation_main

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
        from repseq.cli.tigger import main as tigger_main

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
        from repseq.cli.qc import main as qc_main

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


class TestImgtGapV(unittest.TestCase):
    """gapV / gap-aware germline slicing (Change-O MakeDb IMGT gap insertion)."""

    # ungapped = ABCDEFGH (8 nt); gap columns at indices 3,4 (after ungapped pos 3)
    VREF = "ABC..DEFGH"

    def test_gap_v_full_coverage(self):
        from repseq.germline import gap_v_segment, slice_v_germline
        gq = gap_v_segment("abcdefgh", 1, 8, self.VREF)
        gg = slice_v_germline(self.VREF, 10)
        self.assertEqual(gq, "abc..defgh")
        self.assertEqual(gg, "ABC..DEFGH")
        self.assertEqual(len(gq), len(gg))  # column-aligned

    def test_gap_v_partial_leading_pad(self):
        from repseq.germline import gap_v_segment, slice_v_germline
        # coverage starts at ungapped pos 4 -> leading IMGT positions 1-3 and the
        # gap columns are '.' (absolute IMGT numbering, Change-O convention)
        gq = gap_v_segment("defgh", 4, 5, self.VREF)
        gg = slice_v_germline(self.VREF, 10)
        self.assertEqual(gq, ".....defgh")
        self.assertEqual(gg, "ABC..DEFGH")
        self.assertEqual(len(gq), len(gg))

    def test_gap_v_ends_before_gaps(self):
        from repseq.germline import gap_v_segment, slice_v_germline
        # coverage from pos 1, ends before the gap columns -> no trailing gaps
        self.assertEqual(gap_v_segment("abc", 1, 3, self.VREF), "abc")
        self.assertEqual(slice_v_germline(self.VREF, 3), "ABC")

    def test_gap_v_ungapped_ref_passthrough(self):
        from repseq.germline import gap_v_segment, slice_v_germline
        self.assertEqual(gap_v_segment("abcd", 1, 4, "WXYZWXYZ"), "abcd")
        self.assertEqual(slice_v_germline("WXYZWXYZ", 4), "WXYZ")

    def test_gap_v_deletion(self):
        # Deletion in query (qseq '-') is kept as '-' at the germline position.
        from repseq.germline import gap_v_alignment, slice_v_germline
        gq = gap_v_alignment("abcd-fgh", "ABCDEFGH", 1, self.VREF)
        gg = slice_v_germline(self.VREF, 10)
        self.assertEqual(gq, "abc..d-fgh")
        self.assertEqual(len(gq), len(gg))  # column-aligned despite deletion

    def test_gap_v_insertion(self):
        # Insertion in query (sseq '-') has no IMGT position -> dropped.
        from repseq.germline import gap_v_alignment, slice_v_germline
        gq = gap_v_alignment("abXcdefgh", "AB-CDEFGH", 1, self.VREF)
        gg = slice_v_germline(self.VREF, 10)
        self.assertEqual(gq, "abc..defgh")
        self.assertEqual(len(gq), len(gg))

    def test_gap_v_indels_ungapped_ref(self):
        from repseq.germline import gap_v_alignment
        self.assertEqual(gap_v_alignment("ab-defgh", "ABCDEFGH", 1, "WXYZWXYZ"), "ab-defgh")
        self.assertEqual(gap_v_alignment("abXcdefgh", "AB-CDEFGH", 1, "WXYZWXYZ"), "abcdefgh")

    def test_build_germline_with_gapped_ref(self):
        # Regression: gapped V reference must NOT cause a silent length-mismatch
        # drop. The gapped sequence_alignment and germline must be equal length.
        from repseq.germline import gap_v_segment
        refs = {"IGHV1*01": self.VREF, "IGHJ1*01": "TTTTT"}
        gapped_v = gap_v_segment("abcdefgh", 1, 8, self.VREF)
        seq_align = gapped_v + "NN" + "jjjjj"  # V + np1(2) + J(5)
        row = {
            "sequence_alignment": seq_align,
            "v_call": "IGHV1*01", "d_call": "", "j_call": "IGHJ1*01",
            "v_germline_start": 1, "v_germline_end": 10,
            "d_germline_start": 0, "d_germline_end": 0,
            "j_germline_start": 1, "j_germline_end": 5,
            "np1_length": 2, "np2_length": 0,
        }
        germlines, _ = build_germline(row, refs)
        self.assertIsNotNone(germlines)  # was silently dropped before the fix
        self.assertEqual(len(germlines["full"]), len(seq_align))
        self.assertEqual(germlines["full"], "ABC..DEFGHNNTTTTT")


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

    def test_length_outlier_uses_max_not_mode(self):
        # Regression: a clone where most members share one alignment length
        # and a single member is 2nt longer used to zero out the WHOLE clone's
        # germline (the "consensus length" was the mode, 40, while the outlier
        # became the representative — V+J then exceeded that mode length and
        # build_clonal_germline bailed via the "middle < 0" guard). Change-O's
        # real buildClonalGermline uses the clone's MAX length instead, so a
        # length outlier only ever gets padded, never breaks the clone.
        refs = {
            "IGHV1-2*01": "A" * 100,
            "IGHD3-10*01": "C" * 10,
            "IGHJ4*01": "T" * 50,
        }
        base = {
            "v_call": "IGHV1-2*01", "d_call": "IGHD3-10*01", "j_call": "IGHJ4*01",
            "v_germline_start": 1, "v_germline_end": 20,
            "d_germline_start": 1, "d_germline_end": 5,
            "j_germline_start": 1, "j_germline_end": 10,
            "np1_length": 3, "np2_length": 2,
        }
        rows = [
            pd.Series({**base, "sequence_id": f"s{i}", "sequence_alignment": "X" * 40})
            for i in range(5)
        ] + [pd.Series({**base, "sequence_id": "s_outlier", "sequence_alignment": "X" * 42})]
        germlines, genes = build_clonal_germline(rows, refs)
        self.assertIsNotNone(germlines)  # was silently None before the fix
        self.assertEqual(len(germlines["full"]), 42)  # sized to max, not mode (40)

    def test_length_outlier_pads_shorter_members_via_create_germlines(self):
        # End-to-end: create_germlines() must N-pad the shorter members'
        # sequence_alignment to match the clone-shared germline it just wrote,
        # or mutation calc would compare mismatched lengths.
        import tempfile
        refs_dir = tempfile.mkdtemp()
        v_path = Path(refs_dir) / "v.fasta"
        d_path = Path(refs_dir) / "d.fasta"
        j_path = Path(refs_dir) / "j.fasta"
        v_path.write_text(">IGHV1-2*01\n" + "A" * 100 + "\n")
        d_path.write_text(">IGHD3-10*01\n" + "C" * 10 + "\n")
        j_path.write_text(">IGHJ4*01\n" + "T" * 50 + "\n")

        base = {
            "v_call": "IGHV1-2*01", "d_call": "IGHD3-10*01", "j_call": "IGHJ4*01",
            "v_germline_start": 1, "v_germline_end": 20,
            "d_germline_start": 1, "d_germline_end": 5,
            "j_germline_start": 1, "j_germline_end": 10,
            "np1_length": 3, "np2_length": 2,
            "clone_id": "clone1",
        }
        rows = [
            {**base, "sequence_id": "s1", "sequence_alignment": "X" * 40},
            {**base, "sequence_id": "s2", "sequence_alignment": "X" * 42},
        ]
        db_path = Path(refs_dir) / "db.tsv"
        pd.DataFrame(rows).to_csv(db_path, sep="\t", index=False)

        result = create_germlines(db_path, [v_path, d_path, j_path],
                                  out_dir=refs_dir, cloned=True)
        self.assertIsNotNone(result["pass"])
        out = pd.read_csv(result["pass"], sep="\t")
        self.assertEqual(len(out), 2)
        lens = out.set_index("sequence_id")["sequence_alignment"].str.len()
        self.assertEqual(lens["s1"], 42)  # padded up from 40
        self.assertEqual(lens["s2"], 42)  # already 42
        self.assertTrue(out.set_index("sequence_id").loc["s1", "sequence_alignment"].endswith("N"))
        germ_lens = out["germline_alignment"].str.len()
        self.assertTrue((germ_lens == 42).all())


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
                # IMGT-GAPPED (dots), like the real concat_gapped_V.fasta.
                # This fixture used to be a gapless homopolymer, which is
                # exactly why the suite could not detect the pipeline handing
                # create_germlines the UNGAPPED reference -- that frameshifted
                # every reconstructed germline and produced ~70% mutation
                # frequencies in production output.
                f.write(">IGHV1-2*01\n" + "A" * 30 + "..." + "A" * 67 + "\n")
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
            from repseq.cli.create_germlines import main as cg_main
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

    def test_ungapped_v_reference_is_rejected(self):
        """An UNGAPPED V reference must fail loudly.

        sequence_alignment is IMGT-gapped and v_germline_end indexes gapped
        alignment columns, so an ungapped V reference silently frameshifts
        every reconstructed germline from the first IMGT gap onward. In
        production this yielded germlines disagreeing with their own sequence
        at 199/382 positions, a median mutation frequency of 0.71 (real BCR
        SHM is a few percent), and 0/1086 agreement with real Change-O -- with
        nothing in the output marking it as wrong. With the gapped reference
        the same records are 1086/1086 identical to Change-O.
        """
        import tempfile
        with tempfile.TemporaryDirectory() as tmpdir:
            ref_v = os.path.join(tmpdir, "v_ungapped.fasta")
            ref_d = os.path.join(tmpdir, "d.fasta")
            ref_j = os.path.join(tmpdir, "j.fasta")
            with open(ref_v, "w") as f:
                f.write(">IGHV1-2*01\n" + "A" * 100 + "\n")   # no IMGT gaps
            with open(ref_d, "w") as f:
                f.write(">IGHD3-10*01\n" + "C" * 20 + "\n")
            with open(ref_j, "w") as f:
                f.write(">IGHJ4*01\n" + "T" * 50 + "\n")

            db_path = os.path.join(tmpdir, "input.tsv")
            pd.DataFrame({
                "sequence_id": ["seq1"],
                "sequence_alignment": ["X" * 40],
                "v_call": ["IGHV1-2*01"], "d_call": ["IGHD3-10*01"],
                "j_call": ["IGHJ4*01"],
                "v_germline_start": [1], "v_germline_end": [20],
                "d_germline_start": [1], "d_germline_end": [5],
                "j_germline_start": [1], "j_germline_end": [10],
                "np1_length": [3], "np2_length": [2], "clone_id": ["c1"],
            }).to_csv(db_path, sep="\t", index=False)
            csv_path = os.path.join(tmpdir, "subjects.csv")
            with open(csv_path, "w") as f:
                f.write(f"s1,{db_path}\n")

            from repseq.cli.create_germlines import main as cg_main
            with self.assertRaises(SystemExit) as ctx:
                cg_main([
                    "-A", csv_path, "-B", os.path.join(tmpdir, "out"),
                    "-C", ref_v, "-D", ref_d, "-E", ref_j,
                    "-G", "sequence_alignment", "-H", "v_call", "-I", "d_call",
                    "-J", "j_call", "-K", "clone_id", "-L", "airr",
                ])
            self.assertIn("IMGT-GAPPED", str(ctx.exception))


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
V\tseq001\tIGHV1-69*01\t98.28\t290\t5\t0\t0\t1\t290\t1\t290\t2e-140\t500\tCAGGTTCAG\tCAGGTTCAG\t290
D\tseq001\tIGHD3-10*01\t100.00\t12\t0\t0\t0\t295\t306\t7\t18\t4e-04\t30\tGTATAGCAGTGG\tGTATAGCAGTGG\t12
J\tseq001\tIGHJ6*01\t100.00\t20\t0\t0\t0\t315\t334\t44\t63\t3e-05\t40\tTGGGGGGGGGGGGGGGGGGG\tTGGGGGGGGGGGGGGGGGGG\t20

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
                # IMGT-GAPPED (dots), like the real concat_gapped_V.fasta.
                # This fixture used to be a gapless homopolymer, which is
                # exactly why the suite could not detect the pipeline handing
                # create_germlines the UNGAPPED reference -- that frameshifted
                # every reconstructed germline and produced ~70% mutation
                # frequencies in production output.
                f.write(">IGHV1-2*01\n" + "A" * 30 + "..." + "A" * 67 + "\n")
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
# bcr_sequence_processing
# ---------------------------------------------------------------------------
class TestSequenceProcessing(unittest.TestCase):
    def test_translate_one_seq_gold(self):
        # Gold cases transcribed from the R translate_one_seq doctests.
        from repseq.sequence_processing import translate_one_seq
        cases = {
            None: None, "A": None, "AA": None,
            "AAA": "K", "AAAA": "K", "AAAAA": "K", "AAAAAA": "KK",
            "AAA...": "K.", "AAA..A": "KX", "AAA..-": "KX", "AAA.A-": "KX",
            "AAA---": "K-", "AAAA--": "KX",
            "GGNGGN": "GG", "GGNGAN": "GX",
        }
        for seq, expected in cases.items():
            self.assertEqual(translate_one_seq(seq), expected, msg=f"seq={seq}")

    def test_translate_dna_vector(self):
        from repseq.sequence_processing import translate_dna
        self.assertEqual(translate_dna(["AAA", "GGNGGN", "AA"]), ["K", "GG", None])

    def test_get_frames(self):
        from repseq.sequence_processing import get_frames
        df = get_frames("ATGC", frames=(1, 2, 3))
        self.assertEqual(df.set_index("frame").loc[1, "seq"], "ATGC")
        self.assertEqual(df.set_index("frame").loc[2, "seq"], "TGC")
        self.assertEqual(df.set_index("frame").loc[3, "seq"], "GC")
        # frame beyond length -> None
        self.assertIsNone(get_frames("AT", frames=(3,)).iloc[0]["seq"])

    def test_remove_imgt_gaps(self):
        from repseq.sequence_processing import remove_imgt_gaps
        # in-frame '...' gap removed from both germ and obsv at same columns
        r = remove_imgt_gaps(germ="ABC...DEF", obsv="abcXYZdef")
        self.assertEqual(r["germ_no_gaps"], "ABCDEF")
        self.assertEqual(r["obsv_no_gaps"], "abcdef")
        # no gaps -> unchanged
        r2 = remove_imgt_gaps(germ="ABCDEF", obsv="abcdef")
        self.assertEqual(r2["obsv_no_gaps"], "abcdef")

    def test_clean_obsv_patch_and_trim(self):
        from repseq.sequence_processing import clean_obsv
        # obsv has an 'N' at position 4 (germline 'G') -> patched; length 10 -> trim to 9
        germ = "ATG" + "..." + "GTGACGA"   # 13 incl gap
        obsv = "ATG" + "..." + "GNGACGA"
        full = "CCCCCCCCC" + "ATGGNGACGA"  # leading 9 for spacer + obsv-ish
        res = clean_obsv(obsv, germ, full, vdj_obsv_start=10, vdj_obsv_end=19)
        # IMGT gap removed -> obsv 'ATGGNGACGA' (10), patch N->G, trim to 9
        self.assertNotIn("N", res["obsv_clean"])
        self.assertEqual(len(res["obsv_clean"]) % 3, 0)
        self.assertIn("|", res["correction"])  # a patch was recorded
        self.assertEqual(len(res["spacer_5"]), 9)

    def test_extract_3_prime_spacer(self):
        from repseq.sequence_processing import extract_3_prime_spacer
        cdr3 = "TGTGCG"
        # vdj_obsv: ...cdr3 + anchor(3) + some; downstream short -> pull from full_seq
        vdj_obsv = "AAA" + cdr3 + "TGG" + "CC"   # spacer_start = after cdr3+4
        full = vdj_obsv + "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"  # plenty downstream
        r = extract_3_prime_spacer(vdj_obsv, len(vdj_obsv), full, "IGK", cdr3)
        # spacer_start = cdr3_end(+1-based) + 4
        self.assertEqual(r["spacer_start"], len("AAA") + len(cdr3) + 4)
        self.assertTrue(isinstance(r["pt_out"], str))


# ---------------------------------------------------------------------------
# Demultiplexing (10x)
# ---------------------------------------------------------------------------

from repseq.demux import (
    parse_demux_file,
    split_contigs_by_subject,
    find_demux_file,
    gex_partner_names,
)
from repseq.cli.annotate import resolve_10x_annotations


SOUPORCELL_BEST_CLUSTER = "\n".join([
    "barcode\tstatus\tassignment\tlog_prob_singleton\tlog_prob_doublet\tdonorA\tdonorB",
    "AAAC-1\tsinglet\tdonorA\t-1\t-2\t-3\t-1",
    "AAAG-1\tsinglet\tdonorB\t-1\t-2\t-3\t-1",
    "AAAT-1\tdoublet\tdonorA/donorB\t-1\t-2\t-3\t-1",
])


class TestDemux(unittest.TestCase):
    """Demux table discovery, parsing and contig splitting."""

    def _run_dir(self, tmp: Path, layout: str) -> Path:
        """Build a sequencing-core run tree and return the VDJ sample's outs/."""
        outs = tmp / layout / "S1_VDJ" / "outs"
        outs.mkdir(parents=True)
        (outs / "filtered_contig.fasta").write_text(
            ">AAAC-1_contig_1\nACGT\n>AAAG-1_contig_1\nACGA\n>AAAT-1_contig_1\nACGC\n"
        )
        (outs / "filtered_contig_annotations.csv").write_text(
            "barcode,contig_id,chain\n"
            "AAAC-1,AAAC-1_contig_1,IGH\n"
            "AAAG-1,AAAG-1_contig_1,IGH\n"
            "AAAT-1,AAAT-1_contig_1,IGH\n"
        )
        return outs

    def test_souporcell_assignment_column_and_doublets(self):
        # Real souporcell names the donor column "assignment", not "cluster";
        # doublets must be dropped rather than becoming a "donorA/donorB" subject.
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "S1_GEX.best_cluster.tsv"
            p.write_text(SOUPORCELL_BEST_CLUSTER)
            df = parse_demux_file(p)
            self.assertEqual(sorted(df["subject_id"].unique()), ["donorA", "donorB"])
            self.assertEqual(len(df), 2)

    def test_find_demux_file_only_when_present(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            outs = self._run_dir(tmp, "02_cellranger")
            fasta = outs / "filtered_contig.fasta"
            # No 05_demultiplexing yet -> no split.
            self.assertIsNone(find_demux_file(fasta, "S1_VDJ"))
            demux_dir = tmp / "05_demultiplexing"
            demux_dir.mkdir()
            # counts_table.tsv is not a barcode->donor table and must be ignored.
            (demux_dir / "S1_GEX.counts_table.tsv").write_text("x\n")
            self.assertIsNone(find_demux_file(fasta, "S1_VDJ"))
            (demux_dir / "S1_GEX.best_cluster.tsv").write_text(SOUPORCELL_BEST_CLUSTER)
            self.assertEqual(
                find_demux_file(fasta, "S1_VDJ"),
                str(demux_dir / "S1_GEX.best_cluster.tsv"),
            )

    def test_gex_partner_names(self):
        self.assertIn("AQP4_Fz_GEX6_GEX", gex_partner_names("AQP4_Fz_VDJ6_BCR"))
        self.assertIn("NMO_GEM1-1_GEX", gex_partner_names("NMO_GEM1-1_VDJ"))

    def test_split_writes_matching_fasta_and_annotations(self):
        # The split annotations must stay row-aligned with the split FASTA, or
        # MakeDb --10x silently merges nothing.
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            outs = self._run_dir(tmp, "02_cellranger")
            p = tmp / "clusters.tsv"
            p.write_text(SOUPORCELL_BEST_CLUSTER)
            results = split_contigs_by_subject(
                contig_fasta=outs / "filtered_contig.fasta",
                contig_annot=outs / "filtered_contig_annotations.csv",
                demux_df=parse_demux_file(p),
                output_dir=tmp / "split",
                sample_id="S1_VDJ",
            )
            by_subj = {r["subject_id"]: r for r in results}
            # The doublet contig lands in "unassigned", which _demux_split drops.
            self.assertEqual(sorted(by_subj), ["donorA", "donorB", "unassigned"])
            self.assertEqual(by_subj["unassigned"]["n_contigs"], 1)
            for subj in ("donorA", "donorB"):
                r = by_subj[subj]
                ids = {
                    ln[1:].split()[0]
                    for ln in Path(r["fasta_path"]).read_text().splitlines()
                    if ln.startswith(">")
                }
                annot = pd.read_csv(resolve_10x_annotations(r["annot_path"]))
                self.assertEqual(ids, set(annot["contig_id"]))

    def test_resolve_10x_annotations_accepts_dir_or_file(self):
        with tempfile.TemporaryDirectory() as td:
            outs = self._run_dir(Path(td), "02_cellranger")
            expected = outs / "filtered_contig_annotations.csv"
            self.assertEqual(resolve_10x_annotations(str(outs)), expected)
            self.assertEqual(resolve_10x_annotations(str(expected)), expected)
            with self.assertRaises(SystemExit):
                resolve_10x_annotations(str(outs / "missing"))

    def test_split_translates_label_to_real_subject_id(self):
        # A demux tool's cluster label is arbitrary per run (souporcell reassigns
        # cluster numbers each time it's called), so the same physical donor
        # demultiplexed in two different wells gets two unrelated labels. Without
        # translation, subject-level pooling downstream would never recognize
        # them as one person.
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            outs = self._run_dir(tmp, "02_cellranger")
            p = tmp / "clusters.tsv"
            p.write_text(SOUPORCELL_BEST_CLUSTER)
            results = split_contigs_by_subject(
                contig_fasta=outs / "filtered_contig.fasta",
                contig_annot=outs / "filtered_contig_annotations.csv",
                demux_df=parse_demux_file(p),
                output_dir=tmp / "split",
                sample_id="S1_VDJ",
                label_to_subject={"donorA": "10000001", "donorB": "10000002"},
            )
            by_subj = {r["subject_id"]: r for r in results}
            self.assertEqual(sorted(s for s in by_subj if s != "unassigned"),
                             ["10000001", "10000002"])
            self.assertIn("S1_VDJ__10000001", by_subj["10000001"]["sample_id"])

    def test_parse_demux_subject_map(self):
        from repseq.cli.pipeline import _parse_demux_subject_map
        self.assertEqual(
            _parse_demux_subject_map("donorA:10000001;donorB:10000002"),
            {"donorA": "10000001", "donorB": "10000002"},
        )
        self.assertEqual(_parse_demux_subject_map(""), {})
        self.assertEqual(_parse_demux_subject_map("  "), {})

    def test_demux_split_applies_subject_map_from_samplesheet_row(self):
        # End-to-end through BCRWorkflow._demux_split: a samplesheet row's
        # demux_subject_map column must reach split_contigs_by_subject and
        # translate labels, not just be parsed and discarded.
        from repseq.cli.pipeline import BCRWorkflow, WorkflowConfig

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            outs = self._run_dir(tmp, "02_cellranger")
            demux_dir = tmp / "05_demultiplexing"
            demux_dir.mkdir()
            demux_file = demux_dir / "S1_GEX.best_cluster.tsv"
            demux_file.write_text(SOUPORCELL_BEST_CLUSTER)

            cfg = WorkflowConfig(run_id="t", dataset_root=tmp)
            wf = BCRWorkflow(cfg)
            row = {
                "sample_id": "S1_VDJ",
                "filename": str(outs / "filtered_contig.fasta"),
                "demux_file": str(demux_file),
                "demux_subject_map": "donorA:10000001;donorB:10000002",
            }
            expanded = wf._demux_split(row)
            subjects = sorted(r["subject_id"] for r in expanded)
            self.assertEqual(subjects, ["10000001", "10000002"])


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    unittest.main()


class TestReadAirrTable(unittest.TestCase):
    """Delimiter is chosen from the file extension.

    The pipeline emits per-stage output as TSV but the combined mutation
    table as CSV. Nine CLIs hardcoded sep="\t", so handing any of them the
    combined CSV parsed the whole file as one unnamed column and failed later
    with a confusing "clone column 'clone_id' not in data" rather than a
    format error.
    """

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.frame = pd.DataFrame({"clone_id": ["c1", "c2"],
                                   "v_call": ["IGHV1-2*01", "IGHV3-23*01"],
                                   "n": [1, 2]})

    def _roundtrip(self, name, sep):
        from repseq.utils import read_airr_table
        p = os.path.join(self.tmp, name)
        self.frame.to_csv(p, sep=sep, index=False)
        got = read_airr_table(p)
        pd.testing.assert_frame_equal(got, self.frame)

    def test_csv_extension(self):
        self._roundtrip("x.csv", ",")

    def test_tsv_extensions(self):
        for name in ("x.tsv", "x.tab", "x.txt"):
            self._roundtrip(name, "\t")

    def test_unknown_extension_is_sniffed(self):
        from repseq.utils import read_airr_table
        for sep in (",", "\t"):
            p = os.path.join(self.tmp, "x.dat")
            self.frame.to_csv(p, sep=sep, index=False)
            got = read_airr_table(p)
            self.assertEqual(list(got.columns), list(self.frame.columns))

    def test_hardcoded_tsv_would_have_failed(self):
        """Guard the exact failure mode: a CSV read with sep='\t'."""
        p = os.path.join(self.tmp, "x.csv")
        self.frame.to_csv(p, index=False)
        wrong = pd.read_csv(p, sep="\t")
        self.assertEqual(len(wrong.columns), 1)       # the bug
        from repseq.utils import read_airr_table
        self.assertEqual(len(read_airr_table(p).columns), 3)   # the fix


# ---------------------------------------------------------------------------
# Regressions from the module audit of overlap / vj / graphs / alluvial /
# isotype / indel / sequence_processing / misc / io / cross_distance_plot.
# Each test names the defect it pins so a future refactor cannot quietly
# reintroduce it.
# ---------------------------------------------------------------------------

class TestRemoveImgtGapsMultipleRuns(unittest.TestCase):
    """remove_imgt_gaps cut the wrong columns from the 2nd gap run onward."""

    def test_two_gap_runs(self):
        from repseq.sequence_processing import remove_imgt_gaps
        got = remove_imgt_gaps("AAA...BBB...CCC", "111xxx222yyy333")
        self.assertEqual(got["germ_no_gaps"], "AAABBBCCC")
        self.assertEqual(got["obsv_no_gaps"], "111222333")

    def test_three_gap_runs(self):
        from repseq.sequence_processing import remove_imgt_gaps
        got = remove_imgt_gaps("AAA...BBB...CCC...DDD", "111xxx222yyy333zzz444")
        self.assertEqual(got["obsv_no_gaps"], "111222333444")

    def test_no_dots_survive(self):
        """The old code left literal '...' in the 'gap-free' observed sequence."""
        from repseq.sequence_processing import remove_imgt_gaps
        germ = "CAG...GTG...CAG...CTG"
        obsv = "CAG...GTGAAACAGTTTCTG"
        got = remove_imgt_gaps(germ, obsv)
        self.assertNotIn(".", got["germ_no_gaps"])
        self.assertEqual(len(got["obsv_no_gaps"]), len(got["germ_no_gaps"]))

    def test_single_run_unchanged(self):
        from repseq.sequence_processing import remove_imgt_gaps
        got = remove_imgt_gaps("AAA...BBB", "111xxx222")
        self.assertEqual(got["obsv_no_gaps"], "111222")


class TestIoDelimiterAndLocus(unittest.TestCase):
    """io._read_table used Path.suffix, which is '.gz' for 'x.tsv.gz'."""

    def setUp(self):
        import tempfile
        self.tmp = tempfile.mkdtemp()
        self.frame = pd.DataFrame({"sequence_id": ["a", "b"],
                                   "v_call": ["V1", "V2"],
                                   "junction": ["AA", "CC"]})

    def test_compressed_and_tab_extensions(self):
        from repseq.io import read_airr
        for name in ("x.tsv.gz", "x.tab", "x.tsv", "x.tab.gz"):
            p = os.path.join(self.tmp, name)
            self.frame.to_csv(p, sep="\t", index=False)
            self.assertEqual(read_airr(p).shape, (2, 3), name)

    def test_locus_rejects_non_loci(self):
        """str(NaN)/'Multi' became the literal loci 'NAN'/'MULTI'."""
        from repseq.io import read_10x_vdj
        p = os.path.join(self.tmp, "contigs.csv")
        pd.DataFrame({"barcode": ["b1", "b2", "b3", "b4"],
                      "chain": ["IGH", "Multi", np.nan, "igk"]}).to_csv(p, index=False)
        locus = read_10x_vdj(p)["locus"]
        self.assertEqual(locus[0], "IGH")
        self.assertEqual(locus[3], "IGK")       # case-normalised
        self.assertTrue(pd.isna(locus[1]))      # Multi is not a locus
        self.assertTrue(pd.isna(locus[2]))      # NaN stays NaN


class TestOverlapMissingValues(unittest.TestCase):
    """NaN is a pandas singleton, so set intersection counted it as shared."""

    def test_nan_is_not_a_shared_feature(self):
        from repseq.overlap import compute_overlap
        db = pd.DataFrame({"g": ["a", "a", "b", "b"],
                           "clone_id": ["c1", np.nan, "c9", np.nan]})
        out = compute_overlap(db, group="g", features="clone_id")
        self.assertEqual(out["count_matrix"].loc["a", "b"], 0)
        self.assertEqual(out["perc_matrix"].loc["a", "b"], 0.0)
        self.assertEqual(out["total_per_group"], {"a": 1, "b": 1})

    def test_real_overlap_still_counted(self):
        from repseq.overlap import compute_overlap
        db = pd.DataFrame({"g": ["a", "a", "b", "b"],
                           "clone_id": ["c1", "c2", "c1", "c3"]})
        out = compute_overlap(db, group="g", features="clone_id")
        self.assertEqual(out["count_matrix"].loc["a", "b"], 1)
        self.assertEqual(out["perc_matrix"].loc["a", "b"], 50.0)

    def test_missing_group_is_dropped_not_named_nan(self):
        from repseq.overlap import compute_overlap
        db = pd.DataFrame({"g": ["a", np.nan, "b"], "clone_id": ["c1", "c2", "c1"]})
        with self.assertWarns(UserWarning):
            out = compute_overlap(db, group="g", features="clone_id")
        self.assertEqual(out["group_names"], ["a", "b"])

    def test_inexact_count_is_symmetric(self):
        """IUPAC matching is many-to-one; anchoring on the first set was asymmetric."""
        from repseq.overlap import compute_overlap
        db = pd.DataFrame({"g": ["x", "x", "y", "y", "y"],
                           "s": ["ACGT", "ACGN", "ACGT", "ACGA", "ACGC"]})
        out = compute_overlap(db, group="g", features="s",
                              similarity="jaccard", exact=False)
        self.assertEqual(out["count_matrix"].loc["x", "y"],
                         out["count_matrix"].loc["y", "x"])
        self.assertEqual(out["perc_matrix"].loc["x", "y"],
                         out["perc_matrix"].loc["y", "x"])


class TestVjAmbiguousCalls(unittest.TestCase):
    """Composite 'IGHV3-23,IGHV3-23D' genes stole counts from real genes."""

    def setUp(self):
        self.df = pd.DataFrame({
            "subject_id": ["s"] * 4, "sample_id": ["s"] * 4,
            "v_call": ["IGHV3-23*01,IGHV3-23D*01", "IGHV3-23*01",
                       "IGHV3-23*03", np.nan],
            "j_call": ["IGHJ4*02"] * 4,
        })

    def test_tabulate_vj_uses_primary_call(self):
        from repseq.vj import tabulate_vj
        tab = tabulate_vj(self.df)["common"]["s"]
        self.assertEqual(sorted(set(tab["v"])), ["IGHV3-23"])
        self.assertEqual(int(tab["count"].sum()), 3)   # the NaN row is excluded

    def test_tabulate_vj_has_no_nan_gene(self):
        from repseq.vj import tabulate_vj
        tab = tabulate_vj(self.df)["common"]["s"]
        self.assertNotIn("nan", [str(v).lower() for v in tab["v"]])

    def test_gene_usage_matrix_default_is_primary_only(self):
        from repseq.vj import gene_usage_matrix
        mat = gene_usage_matrix(self.df)
        self.assertEqual(list(mat.columns), ["v_call__IGHV3-23", "j_call__IGHJ4"])
        self.assertAlmostEqual(mat.loc["s", "v_call__IGHV3-23"], 1.0)

    def test_legacy_composite_behaviour_still_reachable(self):
        from repseq.vj import gene_usage_matrix
        mat = gene_usage_matrix(self.df, primary_only=False, drop_missing=False)
        self.assertIn("v_call__IGHV3-23,IGHV3-23D", mat.columns)

    def test_pca_forwards_primary_only(self):
        """vj_usage_pca did not forward the flag, so the fix was unreachable."""
        from repseq.vj import vj_usage_pca
        df = pd.concat([self.df.assign(sample_id="A"),
                        self.df.assign(sample_id="B")], ignore_index=True)
        out = vj_usage_pca(df, groupby="sample_id")
        self.assertFalse(any("," in c for c in out["matrix"].columns))

    def test_spectratype_split_by_call_uses_primary(self):
        from repseq.vis import spectratype
        df = self.df.assign(junction=["ACGTACGT"] * 4)
        spec = spectratype(df, seq_col="junction", split_by="v_call")
        self.assertEqual(list(spec.columns), ["IGHV3-23"])
        self.assertNotIn("nan", [str(c).lower() for c in spec.columns])


class TestGraphsDistances(unittest.TestCase):

    def test_raw_distance_uses_each_pair_own_length(self):
        """seq_len came from seqs[0], inflating shorter pairs above threshold."""
        from repseq.graphs import get_bcr_network
        db = pd.DataFrame({"clone_id": ["C"] * 4,
                           "cdr3": ["A" * 30, "A" * 29 + "T",
                                    "C" * 27, "C" * 24 + "GGG"]})
        G = get_bcr_network(db, "clone_id", "cdr3", threshold=3.0,
                            normalize=False, use_mst=False)
        edges = {tuple(sorted((u, v))): d["weight"] for u, v, d in G.edges(data=True)}
        self.assertEqual(edges, {(0, 1): 1.0, (2, 3): 3.0})

    def test_missing_sequences_make_no_edges(self):
        """str(NaN) == 'nan' made every unassembled contig mutually identical."""
        from repseq.graphs import get_bcr_network
        db = pd.DataFrame({"clone_id": ["C1"] * 3, "cdr3": [np.nan] * 3})
        G = get_bcr_network(db, "clone_id", "cdr3", threshold=0.15)
        self.assertEqual(G.number_of_edges(), 0)
        self.assertEqual(G.number_of_nodes(), 3)

    def test_ragged_pair_never_gets_an_edge(self):
        from repseq.graphs import _pairwise_hamming_matrix
        mtx = _pairwise_hamming_matrix(["ACGT", "ACGTAA"])
        self.assertTrue(np.isnan(mtx[0, 1]))

    def test_nt_or_aa_is_validated(self):
        from repseq.graphs import _pairwise_hamming_matrix
        with self.assertRaises(ValueError):
            _pairwise_hamming_matrix(["ACGT", "ACGA"], "XXX")

    def test_duplicate_index_does_not_crash(self):
        """db.index.get_loc returns a mask, not an int, on a duplicated index."""
        from repseq.graphs import get_bcr_network
        db = pd.DataFrame({"clone_id": ["C"] * 2, "cdr3": ["ACGT", "ACGA"]})
        dup = pd.concat([db, db])       # index 0,1,0,1
        G = get_bcr_network(dup, "clone_id", "cdr3", threshold=0.5, use_mst=False)
        self.assertEqual(G.number_of_nodes(), 4)

    def test_case_insensitive(self):
        from repseq.graphs import _pairwise_hamming_matrix
        self.assertEqual(_pairwise_hamming_matrix(["ACGT", "acgt"])[0, 1], 0.0)

    def test_metrics_warn_on_mst(self):
        """dandelion computes degree on the full graph, not the MST skeleton."""
        from repseq.graphs import get_bcr_network, clone_degree
        db = pd.DataFrame({"clone_id": ["C"] * 3,
                           "cdr3": ["ACGT", "ACGA", "ACGC"]})
        G = get_bcr_network(db, "clone_id", "cdr3", threshold=0.5, use_mst=True)
        with self.assertWarns(UserWarning):
            clone_degree(G)


class TestIndelDeletion(unittest.TestCase):
    """A validated mid-sequence deletion could not be parsed at all."""

    def _mk(self, start, end, length, seq="AT"):
        from repseq.indel import SeqObj, IndelEvent
        return SeqObj("ATGCATGCATGC", [IndelEvent("deletion", start, end, length, seq)])

    def test_mid_deletion_round_trips(self):
        from repseq.indel import check_seq_obj, parse_seq_obj
        obj = self._mk(5, 6, 2)
        self.assertTrue(check_seq_obj(obj))
        self.assertEqual(parse_seq_obj(obj)["str_annotated"], "ATGCA__TGCATGC")

    def test_non_adjacent_flanks_rejected(self):
        from repseq.indel import check_seq_obj
        with self.assertRaises(ValueError):
            check_seq_obj(self._mk(5, 7, 2))

    def test_deletion_before_last_base_keeps_it(self):
        """`ee >= seq_end` dropped the trailing base of an end-adjacent deletion."""
        from repseq.indel import check_seq_obj, parse_seq_obj
        obj = self._mk(11, 12, 1, "A")
        self.assertTrue(check_seq_obj(obj))
        self.assertEqual(parse_seq_obj(obj)["str_annotated"], "ATGCATGCATG_C")

    def test_leading_and_trailing_deletions(self):
        from repseq.indel import check_seq_obj, parse_seq_obj
        for start, end in ((0, 1), (12, 13)):
            obj = self._mk(start, end, 2)
            self.assertTrue(check_seq_obj(obj))
            parse_seq_obj(obj)      # must not raise

    def test_whole_sequence_insertion_returns_false(self):
        """A bare `assert` inside the validator raised instead of returning."""
        from repseq.indel import check_event_start_end
        self.assertFalse(check_event_start_end("insertion", 1, 4, 4))
        self.assertFalse(check_event_start_end("insertion", 1, 99, 4))


class TestMiscFixes(unittest.TestCase):

    def test_get_full_range_table_does_not_mutate_caller(self):
        from repseq.misc import get_full_range_table
        s = pd.Series({"1": 5, "2": 7})
        get_full_range_table(s)
        self.assertEqual(list(s.index), ["1", "2"])

    def test_scale_values_clips_to_explicit_range(self):
        from repseq.misc import scale_values
        got = scale_values([0, 5, 10, 20], 1, 0, max_orig=10, min_orig=0)
        self.assertEqual(list(got), [0.0, 0.5, 1.0, 1.0])

    def test_scale_values_constant_input_is_quiet(self):
        import warnings
        from repseq.misc import scale_values
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            got = scale_values([3, 3, 3], 1, 0)
        self.assertEqual(list(got), [0.0, 0.0, 0.0])

    def test_load_all_files_auto_delimiter(self):
        import tempfile
        from repseq.misc import load_all_files
        tmp = tempfile.mkdtemp()
        frame = pd.DataFrame({"a": [1, 2], "b": [3, 4], "c": [5, 6]})
        csv, tsv = os.path.join(tmp, "x.csv"), os.path.join(tmp, "y.tsv")
        frame.to_csv(csv, index=False)
        frame.to_csv(tsv, sep="\t", index=False)
        got = load_all_files([csv, tsv])
        self.assertEqual(got.shape, (4, 3))


class TestAlluvialFixes(unittest.TestCase):

    def test_reserved_alluv_col_names_rejected(self):
        from repseq.alluvial import prep_for_alluv
        df = pd.DataFrame({"clone_id": ["c1"], "count": [1], "other": [0]})
        with self.assertRaises(ValueError):
            prep_for_alluv(["count", "other"], df, "clone_id")

    def test_incomplete_pairs_do_not_nan_out_the_facet(self):
        """One missing member made wilcoxon return NaN for the whole facet."""
        from repseq.alluvial import get_stat_paired_mf
        wide = pd.DataFrame({
            "facet": ["A + B"] * 8,
            "a_val": [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, np.nan],
            "b_val": [0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12],
        })
        out = get_stat_paired_mf(["A + B"], wide)
        self.assertFalse(np.isnan(out["vec_p_unadj"]["A + B"]))

    def test_pooled_clone_ids_warn(self):
        from repseq.alluvial import prep_for_alluv, prep_for_paired_mf
        info = pd.DataFrame({"clone_id": ["c1"], "A": [1], "B": [1]})
        prepped = prep_for_alluv(["A", "B"], info, "clone_id")
        data = pd.DataFrame({"clone_id": ["c1", "c1"], "mu_freq": [0.01, 0.02],
                             "label": ["A", "B"], "locus": ["IGH", "IGK"]})
        with self.assertWarns(UserWarning):
            prep_for_paired_mf([("A", "B")], ["A", "B"], prepped["alluv_df"],
                               prepped["alluv_lst_cl_id"], data,
                               "clone_id", "mu_freq", "label")


class TestIsotypeCliWrites(unittest.TestCase):
    """The CLI wrote TSV over its .csv input and wiped c_call on zero hits."""

    def setUp(self):
        import tempfile
        self.tmp = tempfile.mkdtemp()
        self.path = os.path.join(self.tmp, "mini.csv")
        pd.DataFrame({"sequence_id": ["s0", "s1"],
                      "sequence": ["ACGT", "ACGA"],
                      "c_call": ["IGHM", "IGHG1"]}).to_csv(self.path, index=False)

    def _run_with_no_hits(self, *extra):
        import unittest.mock as mock
        from repseq.utils import read_airr_table
        empty = pd.DataFrame(columns=["sequence_id", "c_call", "c_identity"])
        with mock.patch("repseq.cli.isotype.assign_isotype_blastn", return_value=empty):
            from repseq.cli import isotype
            isotype.main(["-i", self.path, "--blastdb", "db", *extra])
        return read_airr_table(self.path)

    def test_csv_input_stays_readable(self):
        got = self._run_with_no_hits()
        self.assertGreater(len(got.columns), 1)

    def test_zero_hits_do_not_erase_existing_c_call(self):
        got = self._run_with_no_hits("--overwrite-c-call")
        self.assertEqual(list(got["c_call"]), ["IGHM", "IGHG1"])


class TestCrossDistancePlotTicks(unittest.TestCase):

    def test_density_ytick_labels_are_not_all_zero(self):
        import matplotlib
        matplotlib.use("Agg")
        from repseq.cross_distance_plot import plot_cross_ham
        rng = np.random.default_rng(0)
        ax = plot_cross_ham(rng.uniform(0, 1, 200), rng.uniform(0, 1, 200),
                            plot_freq=False, bin_size=0.05)
        labels = [t.get_text() for t in ax.get_yticklabels()]
        self.assertGreater(len({l for l in labels if l}), 1)


class TestAutoFetchReference(unittest.TestCase):
    """preflight builds the IMGT/IgBLAST reference when it is missing.

    scripts/fetch_imgt.py and scripts/setup_igblast.py existed but nothing
    invoked them, so a fresh checkout died at "IMGT root not found" with no
    hint. These pin the wiring AND the escape hatch -- an unguarded version
    turned this suite from 12 s into 29 minutes by downloading from IMGT.
    """

    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def _wf(self, **kw):
        from repseq.cli.pipeline import WorkflowConfig, BCRWorkflow
        wf = BCRWorkflow.__new__(BCRWorkflow)
        wf.config = WorkflowConfig(run_id="t", dataset_root=Path(self.tmp),
                                   conda_env=None, **kw)
        return wf

    def test_disabled_does_nothing(self):
        import unittest.mock as mock
        wf = self._wf(auto_fetch_reference=False)
        with mock.patch.object(type(wf), "_run_step_cmd") as m:
            wf._ensure_reference()
        m.assert_not_called()

    def test_enabled_and_missing_invokes_both_scripts(self):
        import unittest.mock as mock
        wf = self._wf(auto_fetch_reference=True)
        with mock.patch.object(type(wf), "_run_step_cmd") as m:
            wf._ensure_reference()
        labels = [c.args[1] for c in m.call_args_list]
        self.assertEqual(labels, ["fetch_imgt", "setup_igblast"])

    def test_existing_reference_is_a_noop(self):
        import unittest.mock as mock
        wf = self._wf(auto_fetch_reference=True)
        wf.config.imgt_root().mkdir(parents=True, exist_ok=True)
        wf.config.igblast_binary().parent.mkdir(parents=True, exist_ok=True)
        wf.config.igblast_binary().touch()
        with mock.patch.object(type(wf), "_run_step_cmd") as m:
            wf._ensure_reference()
        m.assert_not_called()

    def test_pinned_release_is_forwarded_but_latest_is_not(self):
        """fetch_imgt.py auto-detects the current release when not told one."""
        import unittest.mock as mock
        for rel, expect in [("IMGT_vquest_release202518-3", True), ("latest", False)]:
            wf = self._wf(auto_fetch_reference=True, imgt_release=rel)
            with mock.patch.object(type(wf), "_run_step_cmd") as m:
                wf._ensure_reference()
            cmd = m.call_args_list[0].args[0]
            self.assertEqual("--imgt-release" in cmd, expect, rel)

    def test_failure_names_the_manual_commands(self):
        import unittest.mock as mock
        wf = self._wf(auto_fetch_reference=True)
        with mock.patch("subprocess.run", return_value=mock.Mock(returncode=1)):
            with self.assertRaises(SystemExit) as cm:
                wf._ensure_reference()
        msg = str(cm.exception)
        self.assertIn("fetch_imgt.py", msg)
        self.assertIn("auto_fetch_reference", msg)


class TestCCallFromPresto(unittest.TestCase):
    """Bulk template-switch runs carry isotype in pRESTO's CREGION, not c_call.

    AbSeq's Read 2 is a generic template-switch oligo, so isotype is recovered
    by MaskPrimers against the internal C region and lands in the `cregion`
    column. Nothing copied it into `c_call` -- the AIRR field every downstream
    consumer reads -- so a real 48,456-sequence tonsil run had complete isotype
    information and a 100% empty c_call.
    """

    def test_parses_presto_primer_names(self):
        from repseq.makedb import _c_gene_from_presto as f
        self.assertEqual(f("Human-IGHG-InternalC"), "IGHG")
        self.assertEqual(f("Human-IGHA-InternalC"), "IGHA")
        self.assertEqual(f("Human-IGHM-InternalC"), "IGHM")
        self.assertEqual(f("Human-IGHD-InternalC"), "IGHD")
        self.assertEqual(f("Human-IGHE-InternalC"), "IGHE")
        self.assertEqual(f("Human-IGHG"), "IGHG")

    def test_light_chain_constants_keep_their_C(self):
        """A class missing 'C' truncates IGKC/IGLC1 to a bare IGK/IGL."""
        from repseq.makedb import _c_gene_from_presto as f
        self.assertEqual(f("Human-IGKC-IGKJ-InternalC"), "IGKC")
        for n in (1, 2, 3, 4, 7):
            self.assertEqual(f(f"Human-IGLC{n}-InternalC"), f"IGLC{n}")
        self.assertEqual(f("Human-IGLC"), "IGLC")

    def test_a_J_segment_in_the_probe_name_is_never_taken(self):
        """The kappa probe is literally 'Human-IGKC-IGKJ-InternalC'.

        A looser pattern matches IGKJ too (as a bare 'IGK') and only returned
        IGKC because re.search takes the leftmost match and IGKC happens to be
        written first. Order must not be what makes this correct.
        """
        from repseq.makedb import _c_gene_from_presto as f
        self.assertEqual(f("Human-IGKJ-IGKC-InternalC"), "IGKC")
        self.assertEqual(f("Human-IGHJ4-IGHG-InternalC"), "IGHG")
        # A name with no constant gene at all must yield nothing, not a V/D/J.
        self.assertEqual(f("Human-IGKJ-InternalC"), "")
        self.assertEqual(f("Human-IGHV3-23"), "")
        self.assertEqual(f("Human-IGHD3-10"), "")

    def test_subclass_digits_survive(self):
        """A blastn C alignment can resolve IGHG1 etc.; do not truncate it."""
        from repseq.makedb import _c_gene_from_presto as f
        for g in ("IGHG1", "IGHG4", "IGHA2", "IGLC7", "TRBC2", "TRAC"):
            self.assertEqual(f(g), g)

    def test_missing_values_give_empty(self):
        from repseq.makedb import _c_gene_from_presto as f
        for v in ("", None, "nan", "None", "NA", "no-gene-here"):
            self.assertEqual(f(v), "")

    def test_prefers_cregion_over_prcons(self):
        """cregion is matched internal to C after assembly; prcons is only
        which multiplexed Read 1 primer bound."""
        from repseq.makedb import _fill_c_call_from_presto
        recs = [{"c_call": "", "cregion": "Human-IGHA-InternalC", "prcons": "Human-IGHG"}]
        self.assertEqual(_fill_c_call_from_presto(recs), 1)
        self.assertEqual(recs[0]["c_call"], "IGHA")

    def test_falls_back_to_prcons(self):
        from repseq.makedb import _fill_c_call_from_presto
        recs = [{"c_call": "", "cregion": "", "prcons": "Human-IGHM"}]
        _fill_c_call_from_presto(recs)
        self.assertEqual(recs[0]["c_call"], "IGHM")

    def test_never_overwrites_an_existing_call(self):
        """10x merge and the blastn C alignment are more specific (IGHG1)."""
        from repseq.makedb import _fill_c_call_from_presto
        recs = [{"c_call": "IGHG1", "cregion": "Human-IGHA-InternalC"}]
        self.assertEqual(_fill_c_call_from_presto(recs), 0)
        self.assertEqual(recs[0]["c_call"], "IGHG1")

    def test_nan_string_counts_as_empty(self):
        from repseq.makedb import _fill_c_call_from_presto
        recs = [{"c_call": "nan", "cregion": "Human-IGHM-InternalC"}]
        _fill_c_call_from_presto(recs)
        self.assertEqual(recs[0]["c_call"], "IGHM")

    def test_no_annotation_leaves_it_alone(self):
        from repseq.makedb import _fill_c_call_from_presto
        recs = [{"c_call": "", "cregion": "", "prcons": ""}]
        self.assertEqual(_fill_c_call_from_presto(recs), 0)
        self.assertEqual(recs[0]["c_call"], "")
