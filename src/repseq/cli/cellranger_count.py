#!/usr/bin/env python3
"""Run ``cellranger count`` for a list of samples.

This script mirrors the behaviour of ``cellranger_count_main.sh`` but is
implemented in Python.  It expects a project specific file named
``cr_list_count_<PROJ_ID>.txt`` inside the ``aux`` directory of the project
folder.  Each line in the file must be semi‑colon separated with the following
fields:

1. Sample identifier used for ``--id``.
2. Comma separated ``--sample`` names (``cellranger`` terminology).
3. Optional path to a FASTQ directory when different samples use different
   FASTQ locations.  When a central FASTQ directory is used this column is
   omitted.

The script creates per‑sample log files under ``aux`` and removes temporary
files/directories created by ``cellranger`` after each run.
"""

from __future__ import annotations

import argparse
import datetime as dt
import csv
import subprocess
from pathlib import Path
import shutil


def parse_args() -> argparse.Namespace:
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description="Run cellranger count for a list of samples"
    )

    parser.add_argument(
        "-J",
        "--project-id",
        required=True,
        help="Project identifier used to locate input lists and outputs",
    )
    parser.add_argument(
        "-T",
        "--top-dir",
        required=True,
        help="Top level working directory containing the project folder",
    )

    fastq_group = parser.add_mutually_exclusive_group()
    fastq_group.add_argument(
        "-L",
        "--one-fastq-dir",
        dest="one_fastq_dir",
        action="store_true",
        help="Use a single centralised FASTQ directory (default)",
    )
    fastq_group.add_argument(
        "--multi-fastq-dirs",
        dest="one_fastq_dir",
        action="store_false",
        help="Each sample has its own FASTQ directory specified in the list file",
    )
    parser.set_defaults(one_fastq_dir=True)

    parser.add_argument(
        "-F",
        "--fastq-dir",
        help="Path to the central FASTQ directory when --one-fastq-dir is used",
    )
    parser.add_argument(
        "-R",
        "--reference",
        required=True,
        help="Path to the cellranger reference directory",
    )
    parser.add_argument(
        "-Y",
        "--localcores",
        type=int,
        default=16,
        help="Number of cores used by cellranger",
    )
    parser.add_argument(
        "-Z",
        "--localmem",
        type=int,
        default=128,
        help="Amount of memory (GB) used by cellranger",
    )
    parser.add_argument(
        "-W",
        "--delete-bam",
        action="store_true",
        help="Do not keep BAM files (sets --create-bam false and removes any BAMs)",
    )
    parser.add_argument(
        "-I",
        "--no-include-introns",
        action="store_true",
        help="Disable --include-introns (default is to include introns)",
    )
    parser.add_argument(
        "-U", "--expect-cells", type=int, help="Value passed to --expect-cells"
    )

    return parser.parse_args()


def read_sample_list(list_path: Path, one_fastq_dir: bool) -> list[tuple[str, str, Path]]:
    """Read the sample list file.

    Parameters
    ----------
    list_path:
        Path to ``cr_list_count_<PROJ_ID>.txt``.
    one_fastq_dir:
        Whether a single FASTQ directory is used for all samples.

    Returns
    -------
    A list of tuples ``(sample_id, fastq_ids, fastq_dir)``.
    """
    samples: list[tuple[str, str, Path]] = []
    with list_path.open() as handle:
        reader = csv.reader(handle, delimiter=";")
        for row in reader:
            if not row or row[0].startswith("#"):
                continue
            sample_id = row[0].strip()
            fastq_ids = row[1].strip()
            if one_fastq_dir:
                # Directory will be supplied separately
                fastq_dir = Path(".")
            else:
                fastq_dir = Path(row[2].strip())
            samples.append((sample_id, fastq_ids, fastq_dir))
    return samples


def run_cellranger_for_sample(
    sample_id: str,
    fastq_ids: str,
    fastq_dir: Path,
    args: argparse.Namespace,
    output_dir: Path,
    aux_dir: Path,
) -> None:
    """Run ``cellranger count`` for a single sample."""
    log_name = (
        f"log_cr_count_{sample_id}_" + dt.datetime.now().strftime("%m%d%Y_%H%M%S") + ".log"
    )
    log_path = aux_dir / log_name

    cmd = [
        "cellranger",
        "count",
        "--id",
        sample_id,
        "--fastqs",
        str(fastq_dir if not args.one_fastq_dir else args.fastq_dir),
        "--sample",
        fastq_ids,
        "--transcriptome",
        str(args.reference),
        "--include-introns",
        str(not args.no_include_introns).lower(),
        "--nosecondary",
        "--localcores",
        str(args.localcores),
        "--localmem",
        str(args.localmem),
        "--create-bam",
        str(not args.delete_bam).lower(),
    ]
    if args.expect_cells is not None:
        cmd.extend(["--expect-cells", str(args.expect_cells)])

    with log_path.open("w") as log_handle:
        subprocess.run(cmd, check=True, stdout=log_handle, stderr=subprocess.STDOUT)

    # Cleanup: remove temporary directories and unnecessary files
    sample_dir = output_dir / sample_id
    for path in sample_dir.glob("_*"):
        if path.is_dir():
            shutil.rmtree(path, ignore_errors=True)
        else:
            path.unlink(missing_ok=True)
    shutil.rmtree(sample_dir / "SC_RNA_COUNTER_CS", ignore_errors=True)
    (sample_dir / f"{sample_id}.mri.tgz").unlink(missing_ok=True)
    if args.delete_bam:
        outs_dir = sample_dir / "outs"
        for bam_file in outs_dir.glob("*.bam*"):
            bam_file.unlink(missing_ok=True)


def main() -> None:
    args = parse_args()

    if args.one_fastq_dir and not args.fastq_dir:
        raise SystemExit("--fastq-dir must be provided when --one-fastq-dir is used")

    project_dir = Path(args.top_dir).expanduser().resolve() / args.project_id
    aux_dir = project_dir / "aux"
    output_dir = project_dir / "cr_count"
    aux_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    list_path = aux_dir / f"cr_list_count_{args.project_id}.txt"
    samples = read_sample_list(list_path, args.one_fastq_dir)

    for sample_id, fastq_ids, fastq_dir in samples:
        run_cellranger_for_sample(
            sample_id=sample_id,
            fastq_ids=fastq_ids,
            fastq_dir=fastq_dir,
            args=args,
            output_dir=output_dir,
            aux_dir=aux_dir,
        )


if __name__ == "__main__":
    main()
