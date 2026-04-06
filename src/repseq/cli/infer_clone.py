#!/usr/bin/env python3
"""
Python wrapper for BCR clone inference.

Uses the native Python engine (bcr_native_clone) for clone definition.
No R dependencies.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import List

import pandas as pd

from repseq.clone import define_clone_db
from repseq.utils import parse_bool

log = logging.getLogger("repseq")


def _parse_threshold_map(threshold: str, subjects: List[str]) -> dict[str, float]:
    parts = [p.strip() for p in str(threshold).split(",") if p.strip()]
    if len(parts) == 1:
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
    parser.add_argument("--threshold", required=True, help="Clustering threshold string (comma separated).")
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
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)

    heavy_light = parse_bool(args.heavy_light)
    propagate_to_light = parse_bool(args.propagate_to_light)
    create_germlines_csv = parse_bool(args.create_germlines_csv)
    parallel = parse_bool(args.parallel)

    if propagate_to_light:
        raise NotImplementedError(
            "Python engine currently supports propagateToLight=FALSE only."
        )
    if args.linkage != "single":
        raise NotImplementedError(
            "Python engine currently supports linkage='single' only."
        )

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
        )

        if infer.db_clust is not None:
            pass_path = path_work / f"cluster-pass_partition-{out_suffix_2}_chain-heavy_{subj}.tsv"
            infer.db_clust.to_csv(pass_path, sep="\t", index=False)
            germline_rows.append([subj, str(pass_path)])

        if infer.db_fail is not None:
            fail_path = path_work / f"cluster-fail_partition-{out_suffix_2}_chain-heavy_{subj}.tsv"
            infer.db_fail.to_csv(fail_path, sep="\t", index=False)

    if create_germlines_csv and germline_rows:
        out_csv = path_aux / "subj_info_createGermlines.csv"
        pd.DataFrame(germline_rows).to_csv(out_csv, header=False, index=False)


if __name__ == "__main__":
    main()
