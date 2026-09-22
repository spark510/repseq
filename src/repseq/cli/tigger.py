#!/usr/bin/env python3
"""
Python wrapper for running TIgGER genotype refinement.

Calls the pure-Python ``repseq.tigger`` module:
  1. findNovelAlleles  — detect novel alleles from consistent SNP patterns
  2. inferGenotype     — infer subject-specific V gene genotype
  3. reassignAlleles   — correct v_call based on inferred genotype
"""

from __future__ import annotations

import argparse
import logging
import json
from pathlib import Path

from repseq.tigger import MIN_SEQS_FOR_NOVEL, NOVEL_GERMLINE_MIN
from repseq.utils import parse_bool, write_or_remove_output

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run TIgGER genotype refinement on BCR repertoire data."
    )
    parser.add_argument("--pathCSV", dest="path_csv", required=True)
    parser.add_argument("--pathIMGT", dest="path_imgt", required=True,
                        help="Path to IMGT V-gene FASTA (IMGT-gapped or concat_no_dup_V).")
    parser.add_argument("--pathWork", dest="path_work", required=True)
    parser.add_argument("--heavyLight", dest="heavy_light", default="FALSE",
                        help="Boolean (TRUE/FALSE). Process light chains too.")
    parser.add_argument("--colSeq", dest="col_seq", default="sequence_alignment")
    parser.add_argument("--colV", dest="col_v", default="v_call")
    parser.add_argument("--colGerm", dest="col_germ", default="germline_alignment")
    parser.add_argument("--findNovel", dest="find_novel", default="FALSE",
                        help="Boolean (TRUE/FALSE). Run novel allele detection. "
                             "Default FALSE matches the R pipeline (bcr_tigger.R "
                             "infers genotype without novel alleles, novelDf=NA).")
    parser.add_argument("--germlineMin", dest="germline_min", type=int,
                        default=NOVEL_GERMLINE_MIN,
                        help="Sequences that must be assigned to a germline before "
                             "it is examined for a novel allele. tigger's default is "
                             "200, which never examines a low-usage IGHV -- the genes "
                             "IMGT covers worst.")
    parser.add_argument("--minSeqsNovel", dest="min_seqs_novel", type=int,
                        default=MIN_SEQS_FOR_NOVEL,
                        help="Min unmutated sequences to support a novel allele (default: 5).")
    # These three describe an approach findNovelAlleles no longer takes: it
    # regresses each position's mutation rate against total mutation count and
    # tests the intercept, so there is no SNP-frequency window, and genotyping
    # accumulates alleles to fraction_to_explain rather than applying a fixed
    # frequency floor. They are accepted and ignored so existing call sites do
    # not break, and say so rather than appearing adjustable.
    parser.add_argument("--snpFreqMin", dest="snp_freq_min", type=float, default=0.25,
                        help="(ignored) Min SNP frequency to call a novel allele (default: 0.25).")
    parser.add_argument("--snpFreqMax", dest="snp_freq_max", type=float, default=0.75,
                        help="(ignored) Max SNP frequency to call a novel allele (default: 0.75).")
    parser.add_argument("--minFreqGenotype", dest="min_freq_genotype", type=float, default=0.125,
                        help="(ignored) Min allele frequency in unmutated seqs to include in genotype (default: 0.125).")
    parser.add_argument("--unmutatedMax", dest="unmutated_max", type=int, default=0,
                        help="Max V-region mismatches to consider a sequence unmutated (default: 0).")
    # Legacy compat args (ignored but accepted)
    parser.add_argument("--pathRunTigger", dest="path_run_tigger", default=None)
    parser.add_argument("--pathHelper", dest="path_helper", default=None)
    parser.add_argument("--noSplitVersion", dest="no_split_version", default="FALSE")
    parser.add_argument("--colProd", dest="col_prod", default="productive")
    parser.add_argument("--colCDR3Len", dest="col_cdr3_len", default="cdr3_length")
    parser.add_argument("--findUnmutated", dest="find_unmutated", default="TRUE")
    parser.add_argument("--genotypeMethod", dest="genotype_method", default="frequency",
                        choices=["frequency", "bayesian"],
                        help="frequency = tigger::inferGenotype (alleles explaining "
                             "87.5%% of sequences). bayesian = inferGenotypeBayesian, "
                             "which scores 1-4 allele models and reports k_diff, the "
                             "confidence gap behind the call.")
    parser.add_argument("--textSize", dest="text_size", type=int, default=12)
    parser.add_argument("--keepGene", dest="keep_gene", default="gene")
    return parser.parse_args(argv)


def run_python_engine(args: argparse.Namespace) -> None:
    import pandas as pd
    from repseq.tigger import (
        _load_imgt_references,
        genotype_fasta,
        run_tigger,
        write_genotype_fasta,
    )

    path_work = Path(args.path_work)
    path_work.mkdir(parents=True, exist_ok=True)

    subj_info = pd.read_csv(args.path_csv)
    run_mode = ["heavy", "light"] if parse_bool(args.heavy_light) else ["heavy"]

    for mode in run_mode:
        col = f"path_db_{mode}"
        if col not in subj_info.columns:
            raise ValueError(f"Required column '{col}' not found in {args.path_csv}")

    for _, row in subj_info.iterrows():
        subj = str(row["subj"])
        for mode in run_mode:
            col = f"path_db_{mode}"
            if pd.isna(row.get(col)):
                log.warning("Skipping %s / %s: path is NA", subj, mode)
                continue

            p = Path(str(row[col]))
            log.info("%s ; %s", subj, mode)
            log.info(" - loading %s", p)
            db = pd.read_csv(p, sep="\t", low_memory=False)

            # Light chains: TIgGER only genotypes V genes, so run_tigger works for both.
            # Novel allele detection is typically heavy-chain only.
            find_novel = parse_bool(args.find_novel) and mode == "heavy"

            for flag, value, default in (
                ("--snpFreqMin", args.snp_freq_min, 0.25),
                ("--snpFreqMax", args.snp_freq_max, 0.75),
                ("--minFreqGenotype", args.min_freq_genotype, 0.125),
            ):
                if value != default:
                    log.warning(
                        "%s=%s ignored: it belongs to an approach findNovelAlleles "
                        "no longer takes (see its docstring)", flag, value,
                    )

            db_out, genotype, novel_alleles, genotype_table = run_tigger(
                df=db,
                path_imgt=args.path_imgt,
                col_v=args.col_v,
                col_seq=args.col_seq,
                col_germ=args.col_germ,
                find_novel=find_novel,
                min_seqs_novel=args.min_seqs_novel,
                snp_freq_min=args.snp_freq_min,
                snp_freq_max=args.snp_freq_max,
                germline_min=args.germline_min,
                min_freq_genotype=args.min_freq_genotype,
                unmutated_max=args.unmutated_max,
                find_unmutated=parse_bool(args.find_unmutated),
                genotype_method=args.genotype_method,
            )

            # Save annotated TSV
            out_tsv = path_work / f"tigger_{mode}_{subj}.tsv"
            db_out.to_csv(out_tsv, sep="\t", index=False)
            log.info(" - saved %d rows -> %s", len(db_out), out_tsv)

            # Save genotype summary JSON
            out_geno = path_work / f"genotype_{mode}_{subj}.json"
            with out_geno.open("w") as fh:
                json.dump(genotype, fh, indent=2)
            log.info(" - genotype -> %s (%d genes)", out_geno.name, len(genotype))

            # Bayesian evidence per gene: k_diff says how far the winning
            # zygosity model beat the runner-up, which a frequency rule cannot
            # express. Written out so a marginal call can be found later.
            # write_or_remove_output: an empty table on a rerun must not leave
            # an earlier run's evidence file at this same path.
            out_tab = path_work / f"genotype_evidence_{mode}_{subj}.csv"
            if write_or_remove_output(genotype_table, out_tab):
                marginal = int((genotype_table["k_diff"] < 1.0).sum())
                log.info(" - genotype evidence -> %s (%d genes with k_diff<1)",
                         out_tab.name, marginal)

            # Save novel alleles FASTA (if any)
            if novel_alleles:
                out_novel = path_work / f"novel_alleles_{mode}_{subj}.fasta"
                with out_novel.open("w") as fh:
                    for name, seq in novel_alleles.items():
                        fh.write(f">{name}\n{seq}\n")
                log.info(" - novel alleles -> %s (%d)", out_novel.name, len(novel_alleles))

            # Germline set for downstream reconstruction. Anything this step can
            # write into v_call_genotyped -- a novel allele, or an allele of a
            # gene left on its original call -- has to be resolvable by name
            # later, or the sequence fails with no germline and no reason given.
            refs = _load_imgt_references(args.path_imgt)
            write_genotype_fasta(
                path_work / f"genotype_v_{mode}_{subj}.fasta",
                genotype_fasta(refs, novel_alleles),
                n_reference=len(refs),
            )


def main(argv: list[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)
    run_python_engine(args)


if __name__ == "__main__":
    main()
