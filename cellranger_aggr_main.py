#!/usr/bin/env python3
"""Run ``cellranger aggr`` (Python port of cellranger_aggr_main.sh)."""

from __future__ import annotations

import argparse
import shutil
import subprocess
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run cellranger aggr for a project config CSV.")
    parser.add_argument("-J", "--project-id", required=True, help="Project ID.")
    parser.add_argument("-T", "--top-dir", required=True, help="Top-level working directory.")
    parser.add_argument("-M", "--mode", choices=["count", "multi"], required=True, help="Input type: count or multi.")
    parser.add_argument("-Y", "--localcores", type=int, default=16, help="Number of cores for cellranger.")
    parser.add_argument("-Z", "--localmem", type=int, default=128, help="Memory (GB) for cellranger.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    project_dir = Path(args.top_dir).expanduser().resolve() / args.project_id
    aux_dir = project_dir / "aux"
    output_dir = project_dir / "cr_aggr"
    aux_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    cfg_name = f"cr_{args.mode}_aggr_{args.project_id}.csv"
    cfg_path = aux_dir / cfg_name
    aggr_id = f"{args.project_id}_{args.mode}_aggr"
    log_path = aux_dir / f"log_cr_{args.mode}_aggr.log"

    cmd = [
        "cellranger",
        "aggr",
        "--id",
        aggr_id,
        "--csv",
        str(cfg_path),
        "--normalize",
        "mapped",
        "--nosecondary",
        "--disable-ui",
        "--localcores",
        str(args.localcores),
        "--localmem",
        str(args.localmem),
    ]

    with log_path.open("w") as log_handle:
        subprocess.run(cmd, check=True, stdout=log_handle, stderr=subprocess.STDOUT)

    aggr_dir = output_dir / aggr_id
    for path in aggr_dir.glob("_*"):
        if path.is_dir():
            shutil.rmtree(path, ignore_errors=True)
        else:
            path.unlink(missing_ok=True)
    shutil.rmtree(aggr_dir / "SC_RNA_AGGREGATOR_CS", ignore_errors=True)
    (aggr_dir / f"{aggr_id}.mri.tgz").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
