#!/usr/bin/env python3
"""
Python wrapper for BCR clone inference.

Uses the native Python engine (bcr_native_clone) for clone definition.
No R dependencies.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import List

import pandas as pd

from repseq.clone import define_clone_db, propagate_clones_to_light, CLONE_METHODS
from repseq.utils import parse_bool, write_or_remove_output

log = logging.getLogger("repseq")


def _parse_threshold_map(threshold: str, subjects: List[str]) -> dict[str, float]:
    parts = [p.strip() for p in str(threshold).split(",") if p.strip()]
    if len(parts) == 1:
        if len(subjects) > 1:
            # R source of truth (bcr_infer_clone_wrapper.R:93) requires exactly
            # one threshold per subject. We allow broadcasting a single value
            # for convenience, but warn since this diverges from the R contract.
            log.warning(
                "Single threshold value %s broadcast to all %d subjects; "
                "the R pipeline requires one threshold per subject.",
                parts[0], len(subjects),
            )
        # Broadcast single value to all subjects
        vals = [float(parts[0])] * len(subjects)
    elif len(parts) != len(subjects):
        raise ValueError(
            f"threshold count mismatch: got {len(parts)} value(s) for {len(subjects)} subject(s)"
        )
    else:
        vals = [float(p) for p in parts]
    if any((v < 0 or v > 1) for v in vals):
        raise ValueError("all threshold values must be in [0, 1]")
    return dict(zip(subjects, vals))


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Infer BCR clones using the native Python engine."
    )
    parser.add_argument("--pathCSV", dest="path_csv", required=True)
    parser.add_argument("--pathWork", dest="path_work", required=True)
    parser.add_argument("--pathHelper", dest="path_helper", required=False, default="")
    parser.add_argument("--pathAux", dest="path_aux", required=True)
    parser.add_argument("--threshold", default="0.15",
                        help="Clustering threshold (comma separated). Ignored for *_auto methods.")
    parser.add_argument("--colSeq", dest="col_seq", default="cdr3")
    parser.add_argument("--colVJLgroup", dest="col_vjl_group", default="vjl_group")
    parser.add_argument("--colClone", dest="col_clone", default="clone_id")
    parser.add_argument("--maxmiss", type=float, default=0)
    parser.add_argument("--linkage", default="single")
    parser.add_argument("--heavyLight", dest="heavy_light", default=False, help="Boolean (TRUE/FALSE).")
    parser.add_argument("--propagateToLight", dest="propagate_to_light", default=False, help="Boolean (TRUE/FALSE).")
    parser.add_argument("--colLocus", dest="col_locus", default="locus")
    parser.add_argument("--colCell", dest="col_cell", default="cell_id")
    parser.add_argument("--parallel", default=False, help="Boolean (TRUE/FALSE).")
    parser.add_argument("--nproc", type=int, default=1)
    parser.add_argument(
        "--createGermlinesCSV",
        dest="create_germlines_csv",
        default="TRUE",
        help="Boolean (TRUE/FALSE). Defaults to TRUE.",
    )
    parser.add_argument(
        "--engine",
        default="scipy",
        choices=["scipy", "mmseqs2"],
        help="Clustering engine: scipy (default) or mmseqs2.",
    )
    parser.add_argument(
        "--method",
        default="nt_cdr3",
        choices=CLONE_METHODS,
        help=(
            "Distance method for clone definition. Choices:\n"
            "  nt_cdr3 (default): Nucleotide Hamming on CDR3\n"
            "  aa_cdr3: Amino acid Hamming on CDR3 (ignores silent mutations)\n"
            "  nt_cdr3_auto: nt_cdr3 with auto threshold from DTN density\n"
            "  aa_cdr3_auto: aa_cdr3 with auto threshold\n"
            "  region_weighted: FWR/CDR weighted distance on full V alignment\n"
            "  hotspot_weighted: AID hotspot-aware weighted Hamming on CDR3"
        ),
    )
    parser.add_argument(
        "--colFullSeq",
        dest="col_full_seq",
        default="sequence_alignment",
        help="Column for full V-region alignment (used by region_weighted method).",
    )
    parser.add_argument(
        "--wFwr", dest="w_fwr", type=float, default=2.0,
        help="FWR mismatch weight for region_weighted (default: 2.0).",
    )
    parser.add_argument(
        "--wCdr", dest="w_cdr", type=float, default=0.5,
        help="CDR mismatch weight for region_weighted (default: 0.5).",
    )
    parser.add_argument(
        "--wHot", dest="w_hot", type=float, default=0.5,
        help="AID hotspot mismatch weight for hotspot_weighted (default: 0.5).",
    )
    parser.add_argument(
        "--wCold", dest="w_cold", type=float, default=1.5,
        help="AID coldspot mismatch weight for hotspot_weighted (default: 1.5).",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)

    heavy_light = parse_bool(args.heavy_light)
    propagate_to_light = parse_bool(args.propagate_to_light)
    create_germlines_csv = parse_bool(args.create_germlines_csv)
    parallel = parse_bool(args.parallel)

    if propagate_to_light:
        if "path_db_light" not in pd.read_csv(args.path_csv).columns:
            raise ValueError("propagateToLight requires 'path_db_light' column in input CSV")
    if args.linkage not in ("single", "complete", "average"):
        raise ValueError(f"linkage must be single, complete, or average, got '{args.linkage}'")

    path_work = Path(args.path_work)
    path_work.mkdir(parents=True, exist_ok=True)
    path_aux = Path(args.path_aux)
    path_aux.mkdir(parents=True, exist_ok=True)

    subj_info = pd.read_csv(args.path_csv)
    if "subj" not in subj_info.columns or "path_dtn" not in subj_info.columns:
        raise ValueError("Input CSV must contain columns: subj,path_dtn")

    out_suffix = "_groupByHL" if heavy_light else "_groupByHonly"
    out_suffix_2 = "HL" if heavy_light else "Honly"

    subjects = subj_info["subj"].astype(str).tolist()
    threshold_map = _parse_threshold_map(args.threshold, subjects)
    germline_rows: List[List[str]] = []

    for _, row in subj_info.iterrows():
        subj = str(row["subj"])
        threshold = threshold_map[subj]
        fn_base = str(Path(str(row["path_dtn"])) / f"dtn{out_suffix}_{subj}")
        fn_tsv = Path(fn_base + ".tsv")
        if fn_tsv.exists():
            db_heavy = pd.read_csv(fn_tsv, sep="\t")
        else:
            raise FileNotFoundError(
                f"TSV input not found for subject {subj}: {fn_tsv}"
            )

        if heavy_light:
            if args.col_locus not in db_heavy.columns:
                raise ValueError(f"Missing column for heavyLight mode: {args.col_locus}")
            db_heavy = db_heavy[db_heavy[args.col_locus] == "IGH"].copy()

        # Build method_kwargs based on the chosen method
        method_kwargs = {}
        if args.method == "region_weighted":
            method_kwargs = {"w_fwr": args.w_fwr, "w_cdr": args.w_cdr}
        elif args.method == "hotspot_weighted":
            method_kwargs = {"w_hot": args.w_hot, "w_cold": args.w_cold}

        infer = define_clone_db(
            db_heavy,
            sequence_column=args.col_seq,
            vjl_group_column=args.col_vjl_group,
            clone_column=args.col_clone,
            threshold=threshold,
            maxmiss=int(args.maxmiss),
            linkage=args.linkage,
            parallel=parallel,
            nproc=args.nproc,
            engine=args.engine,
            method=args.method,
            full_seq_col=args.col_full_seq if args.method == "region_weighted" else None,
            method_kwargs=method_kwargs,
        )

        # write_or_remove_output, not "if ... is not None: write" -- a rerun
        # that now produces no clusters/failures must not leave an earlier
        # run's file sitting at this same deterministic path.
        pass_path = path_work / f"cluster-pass_partition-{out_suffix_2}_chain-heavy_{subj}.tsv"
        if write_or_remove_output(infer.db_clust, pass_path):
            germline_rows.append([subj, str(pass_path)])
            print(f"[infer_clone] {subj}: {len(db_heavy)} seqs -> "
                  f"{infer.db_clust[args.col_clone].nunique()} clones", file=sys.stderr)
        else:
            print(f"[infer_clone] WARNING {subj}: no clones produced "
                  f"(input had {len(db_heavy)} rows). Upstream step likely emitted "
                  f"an empty table.", file=sys.stderr)

        fail_path = path_work / f"cluster-fail_partition-{out_suffix_2}_chain-heavy_{subj}.tsv"
        write_or_remove_output(infer.db_fail, fail_path)

        # Propagate clone assignment to light chain
        if propagate_to_light and infer.db_clust is not None:
            light_path_str = str(row.get("path_db_light", ""))
            if light_path_str and Path(light_path_str).exists():
                db_light = pd.read_csv(light_path_str, sep="\t")
                prop = propagate_clones_to_light(
                    infer.db_clust, db_light,
                    col_cell=args.col_cell,
                    col_clone=args.col_clone,
                    col_vjl_group=args.col_vjl_group,
                )

                # Export unpaired light chains (no heavy counterpart) instead
                # of silently dropping them (matches R wrapper's light fail).
                light_fail_out = path_work / (
                    f"cluster-fail_partition-{out_suffix_2}_chain-light_{subj}.tsv"
                )
                if write_or_remove_output(prop.db_light_fail, light_fail_out):
                    log.info("  %s: %d unpaired light chains -> %s",
                             subj, len(prop.db_light_fail), light_fail_out.name)

                light_out = path_work / f"cluster-pass_partition-{out_suffix_2}_chain-light_{subj}.tsv"
                prop.db_light.to_csv(light_out, sep="\t", index=False)

                # Add light chain path to germline CSV
                if germline_rows and len(germline_rows[-1]) == 2:
                    germline_rows[-1].append(str(light_out))

    if create_germlines_csv and germline_rows:
        out_csv = path_aux / "subj_info_createGermlines.csv"
        pd.DataFrame(germline_rows).to_csv(out_csv, header=False, index=False)


if __name__ == "__main__":
    main()
