#!/usr/bin/env python3
"""Create clonal consensus germlines — native Python (no Change-O subprocess)."""

from __future__ import annotations

import argparse
import csv
import logging
from pathlib import Path

from bcr_germline import create_germlines
from bcr_utils import parse_bool

log = logging.getLogger("c2b2")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create clonal consensus germlines (native Python).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-A", "--csv", required=True, help="Path to CSV containing subject info")
    parser.add_argument("-B", "--outdir", required=True, help="Path to save outputs")
    parser.add_argument("-C", "--ref-v", required=True, help="IMGT reference fasta for V")
    parser.add_argument("-D", "--ref-d", required=True, help="IMGT reference fasta for D")
    parser.add_argument("-E", "--ref-j", required=True, help="IMGT reference fasta for J")
    parser.add_argument("-F", "--ref-n", help="IMGT reference fasta for novel alleles (optional)")
    parser.add_argument("-G", "--col-seq", default="sequence_alignment", help="Column name of sequence")
    parser.add_argument("-H", "--col-v", default="v_call", help="Column name of V call")
    parser.add_argument("-I", "--col-d", default="d_call", help="Column name of D call")
    parser.add_argument("-J", "--col-j", default="j_call", help="Column name of J call")
    parser.add_argument("-K", "--col-clone", default="clone_id", help="Column name of clone ID")
    parser.add_argument(
        "-L", "--format", choices=["airr", "changeo"], default="airr", help="Output format"
    )
    parser.add_argument(
        "-M", "--heavy-light", default="false",
        help="Whether to run for both heavy and light chains (true/false)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    csv_path = Path(args.csv).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    heavy_light = parse_bool(args.heavy_light)
    chains = ["heavy", "light"] if heavy_light else ["heavy"]

    # Build reference paths list
    ref_paths = [args.ref_v, args.ref_d, args.ref_j]
    if args.ref_n:
        ref_paths.append(args.ref_n)

    log.info("HEAVY_LIGHT: %s", heavy_light)
    log.info("Input csv: %s", csv_path)
    log.info("References: %s", ref_paths)

    with csv_path.open() as handle:
        reader = csv.reader(handle)
        for idx, row in enumerate(reader, start=1):
            if not row:
                continue
            cur_id = row[0]
            log.info("IDX: %s; CUR_ID: %s", idx, cur_id)

            for chain in chains:
                input_path = row[1] if chain == "heavy" else row[2]
                log.info(" - %s: %s", chain, input_path)

                if not Path(input_path).exists():
                    log.warning("Input file does not exist: %s", input_path)
                    continue

                result = create_germlines(
                    db_path=input_path,
                    ref_paths=ref_paths,
                    seq_field=args.col_seq,
                    v_field=args.col_v,
                    d_field=args.col_d,
                    j_field=args.col_j,
                    clone_field=args.col_clone,
                    cloned=True,
                    germ_types=("full", "dmask", "vonly", "regions"),
                    out_dir=str(outdir),
                    out_name=f"{cur_id}_{chain}",
                )

                log.info("  pass: %s", result.get("pass"))
                log.info("  fail: %s", result.get("fail"))

    log.info("Finished")


if __name__ == "__main__":
    main()
