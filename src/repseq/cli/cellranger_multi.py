#!/usr/bin/env python3
"""Run ``cellranger multi`` for a list of samples (Python port of cellranger_multi_main.sh)."""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run cellranger multi for a list of samples.")
    parser.add_argument("-J", "--project-id", required=True, help="Project ID.")
    parser.add_argument("-T", "--top-dir", required=True, help="Top-level working directory.")
    parser.add_argument("-Y", "--localcores", type=int, default=16, help="Number of cores for cellranger.")
    parser.add_argument("-Z", "--localmem", type=int, default=128, help="Memory (GB) for cellranger.")
    return parser.parse_args()


def run_sample(sample_id: str, aux_dir: Path, output_dir: Path, cores: int, mem: int) -> None:
    log_path = aux_dir / f"log_cr_multi_{sample_id}.log"
    csv_path = aux_dir / f"cr_multi_{sample_id}.csv"

    cmd = [
        "cellranger",
        "multi",
        "--id",
        sample_id,
        "--csv",
        str(csv_path),
        "--localcores",
        str(cores),
        "--localmem",
        str(mem),
    ]

    with log_path.open("w") as log_handle:
        subprocess.run(cmd, check=True, stdout=log_handle, stderr=subprocess.STDOUT)

    sample_dir = output_dir / sample_id
    # Cleanup to match shell script behavior
    for path in sample_dir.glob("_*"):
        if path.is_dir():
            shutil.rmtree(path, ignore_errors=True)
        else:
            path.unlink(missing_ok=True)

    for pattern in [
        sample_dir / "outs" / "multi" / "vdj_b" / "*.bed",
        sample_dir / "outs" / "multi" / "vdj_b" / "*.[bf]a[im]",
        sample_dir / "outs" / "multi" / "vdj_t" / "*.bed",
        sample_dir / "outs" / "multi" / "vdj_t" / "*.[bf]a[im]",
        sample_dir / "outs" / "per_sample_outs" / sample_id / "vdj_b" / "*.[bf]a[im]",
        sample_dir / "outs" / "per_sample_outs" / sample_id / "vdj_t" / "*.[bf]a[im]",
    ]:
        for match in sample_dir.parent.glob(str(pattern.relative_to(sample_dir.parent))):
            if match.exists():
                match.unlink(missing_ok=True)

    shutil.rmtree(sample_dir / "SC_MULTI_CS", ignore_errors=True)


def main() -> None:
    args = parse_args()
    project_dir = Path(args.top_dir).expanduser().resolve() / args.project_id
    aux_dir = project_dir / "aux"
    output_dir = project_dir / "cr_multi"
    aux_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    list_path = aux_dir / f"cr_list_multi_{args.project_id}.txt"
    samples: list[str] = []
    with list_path.open() as handle:
        reader = csv.reader(handle, delimiter=";")
        for row in reader:
            if not row or row[0].startswith("#"):
                continue
            samples.append(row[0].strip())

    for sample_id in samples:
        run_sample(sample_id, aux_dir=aux_dir, output_dir=output_dir, cores=args.localcores, mem=args.localmem)


if __name__ == "__main__":
    main()
