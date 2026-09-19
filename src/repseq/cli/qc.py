#!/usr/bin/env python3
"""
Python wrapper for BCR QC and split_db routines.

Calls the pure-Python ``bcr_qc`` module directly (no R dependency).
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

from repseq.utils import parse_bool

log = logging.getLogger("repseq")


def _csv_to_list(v: str | None) -> list[str]:
    if not v:
        return []
    return [x.strip() for x in str(v).split(",") if x.strip()]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run QC and split_db on BCR repertoire data."
    )
    parser.add_argument("--helper", default=None)
    parser.add_argument("--qc", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--qcSeq", dest="qc_seq", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--qcCell", dest="qc_cell", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--qcSequential", dest="qc_sequential", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--qcDb", dest="qc_db")
    parser.add_argument("--qcOutname", dest="qc_outname")
    parser.add_argument("--qcOutdir", dest="qc_outdir")
    parser.add_argument("--qcChainType", dest="qc_chain_type", default="IG")
    parser.add_argument("--qcColV", dest="qc_col_v", default="v_call")
    parser.add_argument("--qcColD", dest="qc_col_d", default="d_call")
    parser.add_argument("--qcColJ", dest="qc_col_j", default="j_call")
    parser.add_argument("--qcColC", dest="qc_col_c", default=None)
    parser.add_argument("--qcColObsv", dest="qc_col_obsv", default="sequence_alignment")
    parser.add_argument("--qcColGerm", dest="qc_col_germ", default="germline_alignment")
    parser.add_argument("--qcMaxN", dest="qc_max_n", type=int, default=10)
    parser.add_argument("--qcColN", dest="qc_col_n", default="cdr3")
    parser.add_argument("--qcLastPosN", dest="qc_last_pos_n", default=None)
    parser.add_argument("--qcAsPercN", dest="qc_as_perc_n", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--qcMaxNonATGC", dest="qc_max_non_atgc", type=int, default=4)
    parser.add_argument(
        "--qcLastPosNonATGC", dest="qc_last_pos_non_atgc", type=int, default=312,
        help="Truncate obsv/germline to this position before counting non-ATGC "
             "(R pipeline hardcodes 312 = end of IMGT V region).",
    )
    parser.add_argument(
        "--qcAsPercNonATGC", dest="qc_as_perc_non_atgc", default="FALSE", help="Boolean (TRUE/FALSE)."
    )
    parser.add_argument("--qcColNoneEmpty", dest="qc_col_none_empty", default="germline_alignment")
    parser.add_argument(
        "--qcColNA",
        dest="qc_col_na",
        default="PRCONS, CREGION, germline_alignment, cdr3, productive",
    )
    parser.add_argument("--qcColLenMod3", dest="qc_col_len_mod3", default="cdr3")
    parser.add_argument("--qcColLocus", dest="qc_col_locus", default=None)
    parser.add_argument("--qcColCell", dest="qc_col_cell", default=None)
    parser.add_argument("--qcColUMI", dest="qc_col_umi", default=None)
    parser.add_argument("--qcLogicNumHL", dest="qc_logic_num_hl", default=None)
    parser.add_argument("--sp", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--spDb", dest="sp_db")
    parser.add_argument("--spUseLocus", dest="sp_use_locus", default="FALSE", help="Boolean (TRUE/FALSE).")
    parser.add_argument("--spOutname", dest="sp_outname")
    parser.add_argument("--spOutdir", dest="sp_outdir")
    parser.add_argument("--spColV", dest="sp_col_v", default="v_call")
    parser.add_argument("--spColLocus", dest="sp_col_locus", default="locus")
    parser.add_argument("--spColProd", dest="sp_col_prod", default="productive")
    parser.add_argument(
        "--spValProd", dest="sp_val_prod", default="TRUE", help="Boolean (TRUE/FALSE). Defaults to TRUE."
    )
    return parser.parse_args(argv)


def _parse_last_pos_n(val: str | None) -> list[int] | None:
    """Parse comma-separated integer list for --qcLastPosN."""
    if val is None:
        return None
    return [int(x.strip()) for x in val.split(",") if x.strip()]


def run_python_engine(args: argparse.Namespace) -> None:
    import pandas as pd

    from repseq.qc import perform_qc, split_db, cell_level_qc

    do_qc = parse_bool(args.qc)
    do_sp = parse_bool(args.sp)

    if do_qc:
        db = pd.read_csv(args.qc_db, sep="\t")
        db_pass, db_fail = perform_qc(
            df=db,
            chain_type=args.qc_chain_type,
            col_v=args.qc_col_v,
            col_d=args.qc_col_d,
            col_j=args.qc_col_j,
            col_c=args.qc_col_c,
            col_obsv=args.qc_col_obsv,
            col_germ=args.qc_col_germ,
            max_n=int(args.qc_max_n),
            col_n=_csv_to_list(args.qc_col_n) or None,
            last_pos_n=_parse_last_pos_n(args.qc_last_pos_n),
            as_perc_n=parse_bool(args.qc_as_perc_n),
            max_nonatgc=int(args.qc_max_non_atgc),
            last_pos_nonatgc=args.qc_last_pos_non_atgc,
            as_perc_nonatgc=parse_bool(args.qc_as_perc_non_atgc),
            col_none_empty=_csv_to_list(args.qc_col_none_empty) or None,
            col_na=_csv_to_list(args.qc_col_na) or None,
            col_len_mod3=_csv_to_list(args.qc_col_len_mod3) or None,
            col_locus=args.qc_col_locus,
        )
        # Cell-level QC (single-cell): runs after sequence QC on the passing
        # records when a cell column is configured. Enforces the heavy/light
        # count logic and removes αβ/γδ-mixed cells (TCR).
        if args.qc_col_cell and args.qc_col_cell in db_pass.columns:
            db_pass, db_cell_fail = cell_level_qc(
                db_pass,
                col_cell=args.qc_col_cell,
                col_locus=(args.qc_col_locus or "locus"),
                # umi_count, NOT consensus_count: consensus_count is PCR read
                # depth, umi_count is the true molecule count, and they can
                # rank a cell's competing contigs differently. annotate.py's
                # cell QC uses umi_count; this standalone CLI defaulting to
                # consensus_count would silently pick a different winning
                # contig for the same input.
                col_umi=(args.qc_col_umi or "umi_count"),
                chain_type=args.qc_chain_type,
                logic_num_hl=(args.qc_logic_num_hl or "1H_min1L"),
            )
            if len(db_cell_fail) > 0:
                db_fail = pd.concat([db_fail, db_cell_fail], ignore_index=True)
            log.info("Cell QC: %d pass, %d fail", len(db_pass), len(db_cell_fail))

        outdir = Path(args.qc_outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        pass_path = outdir / f"{args.qc_outname}_qc-pass.tsv"
        fail_path = outdir / f"{args.qc_outname}_qc-fail.tsv"
        db_pass.to_csv(pass_path, sep="\t", index=False)
        db_fail.to_csv(fail_path, sep="\t", index=False)
        log.info("QC pass: %d rows -> %s", len(db_pass), pass_path)
        log.info("QC fail: %d rows -> %s", len(db_fail), fail_path)

    if do_sp:
        sp_db_path = args.sp_db
        if sp_db_path:
            db_sp = pd.read_csv(sp_db_path, sep="\t")
        else:
            # If --sp TRUE but no --spDb, use the QC pass file
            outdir = Path(args.qc_outdir)
            pass_path = outdir / f"{args.qc_outname}_qc-pass.tsv"
            db_sp = pd.read_csv(pass_path, sep="\t")

        splits = split_db(
            df=db_sp,
            chain_type=args.qc_chain_type,
            use_locus=parse_bool(args.sp_use_locus),
            col_v=args.sp_col_v,
            col_locus=args.sp_col_locus,
            col_prod=args.sp_col_prod,
            val_prod=str(parse_bool(args.sp_val_prod)).lower(),
        )
        sp_outdir = Path(args.sp_outdir)
        sp_outdir.mkdir(parents=True, exist_ok=True)
        for key, sub in splits.items():
            key2 = "".join(ch if ch.isalnum() or ch in ("_", "-") else "_" for ch in str(key))
            out_path = sp_outdir / f"{args.sp_outname}_{key2}.tsv"
            sub.to_csv(out_path, sep="\t", index=False)
            log.info("Split '%s': %d rows -> %s", key, len(sub), out_path)


def main(argv: list[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)
    run_python_engine(args)


if __name__ == "__main__":
    main()
