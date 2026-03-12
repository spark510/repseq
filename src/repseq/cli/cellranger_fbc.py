#!/usr/bin/env python3
"""Run ``cellranger count`` with Feature Barcode support (Python port of cellranger_count_fbc_main.sh)."""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run cellranger count for Feature Barcode samples.")
    parser.add_argument("-J", "--project-id", required=True, help="Project ID.")
    parser.add_argument("-T", "--top-dir", required=True, help="Top-level working directory.")
    parser.add_argument("-R", "--reference", required=True, help="Path to cellranger reference directory.")
    parser.add_argument("-Y", "--localcores", type=int, default=16, help="Number of cores for cellranger.")
    parser.add_argument("-Z", "--localmem", type=int, default=128, help="Memory (GB) for cellranger.")
    parser.add_argument(
        "-W",
        "--delete-bam",
        action="store_true",
        help="Remove BAMs after run (sets --create-bam false). Default keeps BAMs.",
    )
    return parser.parse_args()


def run_sample(sample_id: str, csv_lib: Path, csv_fr: Path, args: argparse.Namespace, output_dir: Path, aux_dir: Path) -> None:
    log_path = aux_dir / f"log_cr_count_{sample_id}.log"

    cmd = [
        "cellranger",
        "count",
        "--id",
        sample_id,
        "--libraries",
        str(csv_lib),
        "--feature-ref",
        str(csv_fr),
        "--transcriptome",
        str(Path(args.reference).expanduser().resolve()),
        "--nosecondary",
        "--create-bam",
        str(not args.delete_bam).lower(),
        "--localcores",
        str(args.localcores),
        "--localmem",
        str(args.localmem),
    ]

    with log_path.open("w") as log_handle:
        subprocess.run(cmd, check=True, stdout=log_handle, stderr=subprocess.STDOUT)

    sample_dir = output_dir / sample_id
    for path in sample_dir.glob("_*"):
        if path.is_dir():
            shutil.rmtree(path, ignore_errors=True)
        else:
            path.unlink(missing_ok=True)
    shutil.rmtree(sample_dir / "SC_RNA_COUNTER_CS", ignore_errors=True)
    (sample_dir / f"{sample_id}.mri.tgz").unlink(missing_ok=True)


def main() -> None:
    args = parse_args()
    project_dir = Path(args.top_dir).expanduser().resolve() / args.project_id
    aux_dir = project_dir / "aux"
    output_dir = project_dir / "cr_count"
    aux_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    list_path = aux_dir / f"cr_list_count_{args.project_id}.txt"
    with list_path.open() as handle:
        reader = csv.reader(handle, delimiter=";")
        for row in reader:
            if not row or row[0].startswith("#"):
                continue
            sample_id = row[0].strip()
            csv_lib = aux_dir / row[1].strip()
            csv_fr = aux_dir / row[2].strip()
            run_sample(sample_id, csv_lib, csv_fr, args, output_dir, aux_dir)


if __name__ == "__main__":
    main()
