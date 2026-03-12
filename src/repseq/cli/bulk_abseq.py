#!/usr/bin/env python3
"""
Python port of bcr_bulk_abseq.sh

Preprocess bulk NEB AbSeq data: optional phix removal followed by the
presto-abseq pipeline. CLI flags mirror the original shell script.
"""

from __future__ import annotations

import argparse
import csv
import subprocess
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from typing import Iterable, List, Tuple

from repseq.utils import parse_bool


def run_cmd(cmd: List[str], log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a") as log_fh:
        subprocess.run(cmd, check=True, stdout=log_fh, stderr=subprocess.STDOUT)


def read_sample_list(path: Path) -> List[Tuple[str, Path, str, str]]:
    samples: List[Tuple[str, Path, str, str]] = []
    with path.open() as handle:
        reader = csv.reader(handle)
        for row in reader:
            if not row:
                continue
            sample_id, directory, r1, r2 = row[:4]
            samples.append((sample_id, Path(directory), r1, r2))
    return samples


def ensure_single_dir(paths: List[Path], sample_id: str) -> Path:
    dirs = {p.parent for p in paths}
    if len(dirs) != 1:
        raise ValueError(f"Sample {sample_id} spans multiple directories: {dirs}")
    return next(iter(dirs))


def write_sample_list_from_samplesheet(samplesheet: Path, out_path: Path) -> None:
    """Generate sample_list_<proj>.csv from an AIRR-style TSV samplesheet."""
    with samplesheet.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = [row for row in reader if any(row.values())]
    required = {"sample_id", "filename_R1", "filename_R2"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"Missing required columns in samplesheet: {', '.join(sorted(missing))}")
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["sample_id"]].append(row)

    with out_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        for sample_id, sample_rows in grouped.items():
            r1_paths = [Path(r["filename_R1"]) for r in sample_rows]
            r2_paths = [Path(r["filename_R2"]) for r in sample_rows]
            dir_path = ensure_single_dir(r1_paths + r2_paths, sample_id)
            r1_joined = ",".join(p.name for p in r1_paths)
            r2_joined = ",".join(p.name for p in r2_paths)
            writer.writerow([sample_id, str(dir_path), r1_joined, r2_joined])


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Preprocess bulk AbSeq (phix removal + presto-abseq).")
    p.add_argument("-J", "--project-id", required=True, help="Project ID.")
    p.add_argument("-T", "--top-dir", required=True, help="Top-level working directory.")
    p.add_argument("-Y", "--nproc", type=int, required=True, help="Parallel cores.")
    p.add_argument("-A", "--run-phix-removal", required=True, help="Whether to run phix removal (true/false).")
    p.add_argument("-P", "--phix-exists", required=True, help="If skipping phix removal, phix outputs already exist (true/false).")
    p.add_argument("-B", "--run-presto", required=True, help="Whether to run presto-abseq pipeline (true/false).")
    p.add_argument("-C", "--script-phix-removal", required=True, help="Path to phix removal script.")
    p.add_argument("-D", "--script-presto", required=True, help="Path to presto-abseq pipeline script.")
    p.add_argument("-E", "--script-fastq2fasta", required=True, help="Path to fastq2fasta.py.")
    p.add_argument("-F", "--script-clean", required=True, help="Path to Python script removing inconsistent C primer/internal C alignments.")
    p.add_argument("-G", "--ref-phix", required=True, help="Directory containing phiX174 reference db.")
    p.add_argument("-H", "--primer-r1", required=True, help="Read 1 FASTA primer sequences.")
    p.add_argument("-I", "--primer-r2", required=True, help="Read 2 FASTA primer or template switch sequences.")
    p.add_argument("-K", "--path-ic", required=True, help="C-region FASTA for internal primer.")
    p.add_argument("-L", "--ref-v", required=True, help="V-segment reference file.")
    p.add_argument("-M", "--coord", required=True, help="Mate-pair coordinate format of raw data.")
    p.add_argument("-N", "--cs-keep", required=True, help="Boolean passed to presto-abseq pipeline.")
    p.add_argument("--samplesheet", help="AIRR-style TSV samplesheet; generates sample_list_<proj>.csv automatically.")
    p.add_argument("--project-yaml", default=None, help="Optional YAML config (if required by the presto script).")
    return p.parse_args(argv)


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)

    run_phix = parse_bool(args.run_phix_removal)
    phix_exists = parse_bool(args.phix_exists)
    run_presto = parse_bool(args.run_presto)

    path_root = Path(args.top_dir).expanduser().resolve()
    path_proj = path_root / args.project_id
    path_aux = path_proj / "aux"
    path_output_pr = path_proj / "data" / "phix"
    path_output_pa = path_proj / "data" / "presto"
    for p in (path_proj, path_aux, path_output_pr, path_output_pa):
        p.mkdir(parents=True, exist_ok=True)

    path_list = path_aux / f"sample_list_{args.project_id}.csv"
    if args.samplesheet:
        write_sample_list_from_samplesheet(Path(args.samplesheet).expanduser().resolve(), path_list)
    path_yaml = Path(args.project_yaml).expanduser().resolve() if args.project_yaml else None
    timestamp = datetime.now().strftime("%m%d%Y_%H%M%S")
    path_log = path_aux / f"log_bcr_bulk_abseq_{timestamp}.log"

    # Initial logging
    try:
        run_cmd(["MaskPrimers.py", "--version"], path_log)
    except FileNotFoundError:
        with path_log.open("a") as log_fh:
            log_fh.write("MaskPrimers.py not found; continuing.\n")
    with path_log.open("a") as log_fh:
        log_fh.write(f"NPROC={args.nproc}\n")
        log_fh.write(f"Sample list: {path_list.name}\n")
        log_fh.write(f"Project yaml: {path_yaml.name if path_yaml else 'None'}\n")
        log_fh.write(f"Primers to Read 1: {args.primer_r1}\n")
        log_fh.write(f"Primers to Read 2: {args.primer_r2}\n")
        log_fh.write(f"Internal-C fasta: {args.path_ic}\n")
        log_fh.write(f"V segment reference: {args.ref_v}\n")
        log_fh.write(f"CS_KEEP: {args.cs_keep}\n")

    samples = read_sample_list(path_list)
    with path_log.open("a") as log_fh:
        log_fh.write(f"N_LINES: {len(samples)}\n")

    for idx, (sample_id, path_raw, fn_r1, fn_r2) in enumerate(samples, start=1):
        raw_1 = path_raw / fn_r1
        raw_2 = path_raw / fn_r2
        with path_log.open("a") as log_fh:
            log_fh.write(f"IDX: {idx}; CUR_ID: {sample_id}\n")
            log_fh.write(f" - R1: {raw_1}\n")
            log_fh.write(f" - R2: {raw_2}\n")

        # phix removal
        if run_phix:
            with path_log.open("a") as log_fh:
                log_fh.write("- phix removal\n")
            log_pr = path_aux / f"log_PR_{idx}_{sample_id}_{datetime.now():%m%d%Y_%H%M%S}.log"

            cmd_base = [
                args.script_phix_removal,
                "-r",
                str(Path(args.ref_phix).expanduser().resolve()),
                "-o",
                str(path_output_pr),
                "-p",
                str(args.nproc),
                "-t",
                str(Path(args.script_fastq2fasta).expanduser().resolve()),
            ]
            # R1
            with path_log.open("a") as log_fh:
                log_fh.write("   - R1\n")
            run_cmd(
                [*cmd_base, "-s", str(raw_1), "-n", f"{sample_id}_R1"],
                log_pr,
            )
            # R2
            with path_log.open("a") as log_fh:
                log_fh.write("   - R2\n")
            run_cmd(
                [*cmd_base, "-s", str(raw_2), "-n", f"{sample_id}_R2"],
                log_pr,
            )

            input_abseq_1 = path_output_pr / f"{sample_id}_R1_nophix_selected.fastq"
            input_abseq_2 = path_output_pr / f"{sample_id}_R2_nophix_selected.fastq"
        else:
            if phix_exists:
                input_abseq_1 = path_output_pr / f"{sample_id}_R1_nophix_selected.fastq"
                input_abseq_2 = path_output_pr / f"{sample_id}_R2_nophix_selected.fastq"
            else:
                input_abseq_1 = raw_1
                input_abseq_2 = raw_2

        # presto-abseq pipeline
        if run_presto:
            with path_log.open("a") as log_fh:
                log_fh.write("- presto-abseq pipeline\n")

            log_pa = path_aux / f"log_PA_{idx}_{sample_id}_{datetime.now():%m%d%Y_%H%M%S}.log"
            path_output_pa_id = path_output_pa / sample_id
            if path_output_pa_id.exists():
                with path_log.open("a") as log_fh:
                    log_fh.write(f"    Removed pre-exisitng folder for {sample_id}\n")
                import shutil

                shutil.rmtree(path_output_pa_id, ignore_errors=True)
            path_output_pa_id.mkdir(parents=True, exist_ok=True)

            cmd_presto = [
                args.script_presto,
                "-1",
                str(input_abseq_1),
                "-2",
                str(input_abseq_2),
                "-j",
                str(Path(args.primer_r1).expanduser().resolve()),
                "-v",
                str(Path(args.primer_r2).expanduser().resolve()),
                "-c",
                str(Path(args.path_ic).expanduser().resolve()),
                "-r",
                str(Path(args.ref_v).expanduser().resolve()),
                "-n",
                sample_id,
                "-o",
                str(path_output_pa_id),
                "-x",
                args.coord,
                "-p",
                str(args.nproc),
                "-t",
                str(Path(args.script_clean).expanduser().resolve()),
                "-s",
                str(args.cs_keep),
            ]
            if path_yaml:
                cmd_presto.extend(["-y", str(path_yaml)])
            run_cmd(cmd_presto, log_pa)

            # rename prestor report
            report_dir = path_output_pa_id / "report"
            html_files = sorted(report_dir.glob("*.html"))
            if html_files:
                html_files[0].rename(report_dir / f"{sample_id}_prestor.html")

            # convert fastq to fasta
            with path_log.open("a") as log_fh:
                log_fh.write("    Converting output fastq to fasta\n")
            for fastq_name in (
                f"{sample_id}-final_collapse-unique_atleast-2.fastq",
                f"{sample_id}-final_collapse-unique.fastq",
            ):
                run_cmd(
                    [
                        args.script_fastq2fasta,
                        str(path_output_pa_id / fastq_name),
                    ],
                    log_pa,
                )

    with path_log.open("a") as log_fh:
        log_fh.write("Finished\n")


if __name__ == "__main__":
    main()
