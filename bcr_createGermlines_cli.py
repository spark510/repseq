#!/usr/bin/env python3
"""
Python replacement for bcr_createGermlines.sh.

Reads a CSV (no header) of subjects and per-chain input paths, then calls
CreateGermlines.py for each subject/chain combination. Mirrors the original
bash script's CLI and logging behavior while keeping all Change-O parameters
identical.
"""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Iterable, List, Optional

from bcr_utils import parse_bool


@dataclass
class CreateGermlinesConfig:
    path_csv: Path
    path_work: Path
    path_ref_v: Path
    path_ref_d: Path
    path_ref_j: Path
    path_ref_n: Optional[Path]
    col_seq: str
    col_v: str
    col_d: str
    col_j: str
    col_clone: str
    cg_format: str
    heavy_light: bool


def load_subjects(path_csv: Path) -> List[List[str]]:
    with path_csv.open(newline="") as fh:
        reader = csv.reader(fh)
        return [row for row in reader if row]


def build_command(
    cfg: CreateGermlinesConfig, subj_id: str, chain: str, input_path: str
) -> List[str]:
    cmd: List[str] = [
        "CreateGermlines.py",
        "-d",
        input_path,
        "-r",
        str(cfg.path_ref_v),
        str(cfg.path_ref_d),
        str(cfg.path_ref_j),
    ]
    if cfg.path_ref_n:
        cmd.append(str(cfg.path_ref_n))

    cmd.extend(
        [
            "-g",
            "full",
            "dmask",
            "vonly",
            "regions",
            "--sf",
            cfg.col_seq,
            "--vf",
            cfg.col_v,
            "--df",
            cfg.col_d,
            "--jf",
            cfg.col_j,
            "--cf",
            cfg.col_clone,
            "--cloned",
            "--format",
            cfg.cg_format,
            "--failed",
            "--outname",
            f"{subj_id}_{chain}",
            "--outdir",
            str(cfg.path_work),
            "--log",
            str(cfg.path_work / f"log_bcr_createGermlines_{subj_id}_{chain}.log"),
        ]
    )
    return cmd


def run_create_germlines(cfg: CreateGermlinesConfig) -> None:
    cfg.path_work.mkdir(parents=True, exist_ok=True)
    log_path = cfg.path_work / f"log_bcr_createGermlines_{datetime.now():%m%d%Y_%H%M%S}.log"

    def log(msg: str) -> None:
        with log_path.open("a") as fh:
            fh.write(msg + "\n")

    subprocess.run(["CreateGermlines.py", "--version"], check=True, stdout=open(log_path, "a"), stderr=subprocess.STDOUT)

    log(f"HEAVY_LIGHT: {cfg.heavy_light}")
    log(f"Input csv: {cfg.path_csv}")
    log(f"Reference, V: {cfg.path_ref_v}")
    log(f"Reference, D: {cfg.path_ref_d}")
    log(f"Reference, J: {cfg.path_ref_j}")
    if cfg.path_ref_n:
        log(f"Reference, N: {cfg.path_ref_n}")
    else:
        log("Reference, N: not supplied")
    log(f"--vf: {cfg.col_v}")

    subjects = load_subjects(cfg.path_csv)
    log(f"N_LINES: {len(subjects)}")

    for idx, row in enumerate(subjects, start=1):
        if len(row) < 2:
            raise ValueError(f"Row {idx} has fewer than 2 columns: {row}")
        subj_id = row[0]
        log(f"IDX: {idx}; CUR_ID: {subj_id}")

        for chain in (["heavy", "light"] if cfg.heavy_light else ["heavy"]):
            if chain == "heavy":
                try:
                    path_input = row[1]
                except IndexError:
                    raise ValueError(f"Row {idx} missing heavy path: {row}")
            else:
                try:
                    path_input = row[2]
                except IndexError:
                    raise ValueError(f"Row {idx} missing light path but heavy_light is True: {row}")

            log(f" - {chain}: {path_input}")

            cmd = build_command(cfg, subj_id, chain, path_input)
            # Append outputs to overall log while letting subprocess manage its own per-chain log.
            with log_path.open("a") as fh:
                fh.write("CMD: " + " ".join(cmd) + "\n")
            subprocess.run(cmd, check=True, stdout=open(log_path, "a"), stderr=subprocess.STDOUT)

    log("Finished")


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Create clonal consensus germlines (Python replacement for bcr_createGermlines.sh).")
    parser.add_argument("-A", dest="path_csv", required=True, help="Path to CSV (no header).")
    parser.add_argument("-B", dest="path_work", required=True, help="Output directory.")
    parser.add_argument("-C", dest="path_ref_v", required=True, help="IMGT reference fasta for V.")
    parser.add_argument("-D", dest="path_ref_d", required=True, help="IMGT reference fasta for D.")
    parser.add_argument("-E", dest="path_ref_j", required=True, help="IMGT reference fasta for J.")
    parser.add_argument("-F", dest="path_ref_n", default=None, help="IMGT reference fasta for novel alleles (optional).")
    parser.add_argument("-G", dest="col_seq", required=True, help="Column name of sequence.")
    parser.add_argument("-H", dest="col_v", required=True, help="Column name of V call.")
    parser.add_argument("-I", dest="col_d", required=True, help="Column name of D call.")
    parser.add_argument("-J", dest="col_j", required=True, help="Column name of J call.")
    parser.add_argument("-K", dest="col_clone", required=True, help="Column name of clone ID.")
    parser.add_argument("-L", dest="cg_format", required=True, choices=["airr", "changeo"], help="Output format.")
    parser.add_argument("-M", dest="heavy_light", default="false", help="Whether to run heavy+light. true/false.")
    return parser.parse_args(argv)


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)
    cfg = CreateGermlinesConfig(
        path_csv=Path(args.path_csv).expanduser(),
        path_work=Path(args.path_work).expanduser(),
        path_ref_v=Path(args.path_ref_v).expanduser(),
        path_ref_d=Path(args.path_ref_d).expanduser(),
        path_ref_j=Path(args.path_ref_j).expanduser(),
        path_ref_n=Path(args.path_ref_n).expanduser() if args.path_ref_n else None,
        col_seq=args.col_seq,
        col_v=args.col_v,
        col_d=args.col_d,
        col_j=args.col_j,
        col_clone=args.col_clone,
        cg_format=args.cg_format,
        heavy_light=parse_bool(args.heavy_light),
    )
    run_create_germlines(cfg)


if __name__ == "__main__":
    main(sys.argv[1:])
