#!/usr/bin/env python3
"""Create clonal consensus germlines after inferring B cell clones."""

import argparse
import csv
import logging
import subprocess
from datetime import datetime
from pathlib import Path


def parse_args() -> argparse.Namespace:
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description="Create clonal consensus germlines after inferring B cell clones",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-A", "--csv", required=True, help="Path to CSV containing subject info")
    parser.add_argument("-B", "--outdir", required=True, help="Path to save outputs")
    parser.add_argument("-C", "--ref-v", required=True, help="Path to IMGT reference fasta for V")
    parser.add_argument("-D", "--ref-d", required=True, help="Path to IMGT reference fasta for D")
    parser.add_argument("-E", "--ref-j", required=True, help="Path to IMGT reference fasta for J")
    parser.add_argument(
        "-F", "--ref-n", help="Path to IMGT reference fasta for novel alleles (if any)")
    parser.add_argument("-G", "--col-seq", required=True, help="Column name of sequence")
    parser.add_argument("-H", "--col-v", required=True, help="Column name of V call")
    parser.add_argument("-I", "--col-d", required=True, help="Column name of D call")
    parser.add_argument("-J", "--col-j", required=True, help="Column name of J call")
    parser.add_argument("-K", "--col-clone", required=True, help="Column name of clone ID")
    parser.add_argument(
        "-L", "--format", choices=["airr", "changeo"], default="airr", help="Output format"
    )
    parser.add_argument(
        "-M",
        "--heavy-light",
        action="store_true",
        help="Whether to run for both heavy and light chains",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    csv_path = Path(args.csv).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    timestamp = datetime.now().strftime("%m%d%Y_%H%M%S")
    log_path = outdir / f"log_bcr_createGermlines_{timestamp}.log"
    logging.basicConfig(
        filename=log_path,
        level=logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s",
    )

    logging.info("CreateGermlines.py --version")
    version = subprocess.run(
        ["CreateGermlines.py", "--version"], capture_output=True, text=True
    )
    logging.info(version.stdout.strip())
    if version.stderr:
        logging.error(version.stderr.strip())

    logging.info("HEAVY_LIGHT: %s", args.heavy_light)
    logging.info("Input csv: %s", csv_path)
    logging.info("Reference, V: %s", Path(args.ref_v).resolve())
    logging.info("Reference, D: %s", Path(args.ref_d).resolve())
    logging.info("Reference, J: %s", Path(args.ref_j).resolve())
    if args.ref_n:
        logging.info("Reference, N: %s", Path(args.ref_n).resolve())
    else:
        logging.info("Reference, N: not supplied")
    logging.info("--vf: %s", args.col_v)

    chains = ["heavy", "light"] if args.heavy_light else ["heavy"]

    with csv_path.open() as handle:
        reader = csv.reader(handle)
        for idx, row in enumerate(reader, start=1):
            if not row:
                continue
            cur_id = row[0]
            logging.info("IDX: %s; CUR_ID: %s", idx, cur_id)

            for chain in chains:
                input_path = row[1] if chain == "heavy" else row[2]
                logging.info(" - %s: %s", chain, input_path)

                cmd = [
                    "CreateGermlines.py",
                    "-d",
                    input_path,
                    "-r",
                    args.ref_v,
                    args.ref_d,
                    args.ref_j,
                ]
                if args.ref_n:
                    cmd.append(args.ref_n)
                cmd.extend(
                    [
                        "-g",
                        "full",
                        "dmask",
                        "vonly",
                        "regions",
                        "--sf",
                        args.col_seq,
                        "--vf",
                        args.col_v,
                        "--df",
                        args.col_d,
                        "--jf",
                        args.col_j,
                        "--cf",
                        args.col_clone,
                        "--cloned",
                        "--format",
                        args.format,
                        "--failed",
                        "--outname",
                        f"{cur_id}_{chain}",
                        "--outdir",
                        str(outdir),
                        "--log",
                        str(outdir / f"log_bcr_createGermlines_{cur_id}_{chain}.log"),
                    ]
                )

                logging.info("Running: %s", " ".join(cmd))
                result = subprocess.run(cmd, capture_output=True, text=True)
                if result.stdout:
                    logging.info(result.stdout.strip())
                if result.stderr:
                    logging.error(result.stderr.strip())
                logging.info(
                    "Finished %s %s; outputs in %s", cur_id, chain, outdir
                )

    logging.info("Finished")


if __name__ == "__main__":
    main()
