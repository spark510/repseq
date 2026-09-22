#!/usr/bin/env python3
"""Run cellranger vdj for a list of BCR or TCR samples.

This script mirrors the behaviour of the original Bash implementation
(`cellranger_vdj_main.sh`) but is implemented in Python.  It expects a
semicolon separated sample list file of the form
```
[sample];[comma-separated fastq id(s)]
```
or, when individual FASTQ directories are used,
```
[sample];[comma-separated fastq id(s)];[(a single) fastq dir]
```
"""

from __future__ import annotations

import argparse
import logging
import shutil
import subprocess
from datetime import datetime
from pathlib import Path
from typing import List

from repseq.utils import parse_bool


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run cellranger vdj for a list of samples",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-J", "--project-id", required=True, help="Project ID")
    parser.add_argument(
        "-K",
        "--receptor",
        required=True,
        choices=["bcr", "tcr"],
        help="Receptor type",
    )
    parser.add_argument(
        "-T",
        "--root-path",
        required=True,
        type=Path,
        help="Top-level working directory containing the project folder",
    )
    parser.add_argument(
        "-L",
        "--single-fastq-dir",
        type=parse_bool,
        default=True,
        help="Whether to use a centralized FASTQ directory",
    )
    parser.add_argument(
        "-F",
        "--fastq-path",
        type=Path,
        help="Centralized FASTQ directory if --single-fastq-dir is true",
    )
    parser.add_argument(
        "-R", "--reference-path", required=True, type=Path, help="Reference dir"
    )
    parser.add_argument("-Y", "--cores", type=int, default=8, help="Number of cores")
    parser.add_argument("-Z", "--mem", type=int, default=64, help="Memory (GB)")
    parser.add_argument(
        "-W",
        "--delete-bam",
        type=parse_bool,
        default=True,
        help="Delete BAM files after cellranger completes",
    )
    parser.add_argument(
        "-Q",
        "--specify-chain",
        action="store_true",
        help="Manually specify --chain based on receptor type",
    )
    return parser.parse_args()


def build_chain(args: argparse.Namespace) -> List[str]:
    if not args.specify_chain:
        return []
    chain = "IG" if args.receptor == "bcr" else "TR"
    return ["--chain", chain]


def main() -> None:
    args = get_args()

    if args.single_fastq_dir and not args.fastq_path:
        raise SystemExit("--fastq-path is required when using a centralized FASTQ dir")

    timestamp = datetime.now().strftime("%m%d%Y_%H%M%S")

    # Setup directories
    path_proj = args.root_path.resolve() / args.project_id
    path_aux = path_proj / "aux"
    path_output = path_proj / f"cr_{args.receptor}"
    for p in (path_proj, path_aux, path_output):
        p.mkdir(parents=True, exist_ok=True)

    list_name = f"cr_list_{args.receptor}_{args.project_id}.txt"
    path_list = path_aux / list_name

    log_path = path_aux / f"log_cr_{args.receptor}_{timestamp}.log"
    logging.basicConfig(filename=log_path, level=logging.INFO, format="%(message)s")

    # Initial logging
    if shutil.which("cellranger") is None:
        raise SystemExit("cellranger executable not found in PATH")
    version = subprocess.run(["cellranger", "--version"], capture_output=True, text=True)
    logging.info(version.stdout.strip())
    logging.info(f"--localcores={args.cores}; --localmem={args.mem}")
    if args.specify_chain:
        logging.info("--chain specified")
    logging.info(f"Whether to use a single centralized FASTQ folder: {args.single_fastq_dir}")
    logging.info(f"Sample list: {list_name}")

    lines = [l.strip() for l in path_list.read_text().splitlines() if l.strip()]
    logging.info(f"N_LINES: {len(lines)}")

    failed: List[str] = []
    for idx, line in enumerate(lines, start=1):
        parts = line.split(";")
        cur_id = parts[0]
        cur_fastq_ids = parts[1]
        if args.single_fastq_dir:
            cur_fastq_dir = args.fastq_path
        else:
            cur_fastq_dir = Path(parts[2])

        logging.info(f"IDX: {idx}; CUR_ID: {cur_id}")
        logging.info(f"   FASTQ dir: {cur_fastq_dir}")

        sample_log = path_aux / f"log_cr_{args.receptor}_{idx}_{cur_id}_{timestamp}.log"

        cmd = [
            "cellranger",
            "vdj",
            "--id",
            cur_id,
            "--fastqs",
            str(cur_fastq_dir),
            "--sample",
            cur_fastq_ids,
            "--reference",
            str(args.reference_path),
            "--localcores",
            str(args.cores),
            "--localmem",
            str(args.mem),
        ] + build_chain(args)

        with open(sample_log, "w") as log_fh:
            result = subprocess.run(cmd, stdout=log_fh, stderr=subprocess.STDOUT, check=False)

        if result.returncode != 0:
            logging.error(
                f"cellranger failed for sample {cur_id} (exit {result.returncode}); "
                f"see {sample_log}. Leaving its output directory untouched.")
            failed.append(cur_id)
            continue

        sample_out = path_output / cur_id
        if args.delete_bam:
            for bam in (sample_out / "outs").glob("*.bam*"):
                bam.unlink(missing_ok=True)
        for extra in sample_out.glob("_*"):
            if extra.is_dir():
                shutil.rmtree(extra)
            else:
                extra.unlink(missing_ok=True)
        assembler_dir = sample_out / "SC_VDJ_ASSEMBLER_CS"
        if assembler_dir.exists():
            shutil.rmtree(assembler_dir)
        mri = sample_out / f"{cur_id}.mri.tgz"
        if mri.exists():
            mri.unlink()

    if failed:
        logging.error(f"{len(failed)}/{len(lines)} sample(s) failed: {', '.join(failed)}")
        raise SystemExit(
            f"cellranger vdj failed for {len(failed)}/{len(lines)} sample(s): "
            f"{', '.join(failed)} (see {path_aux})")

    logging.info("ALL DONE")


if __name__ == "__main__":
    main()
