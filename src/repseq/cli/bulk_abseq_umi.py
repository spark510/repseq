#!/usr/bin/env python3
"""
Python port of bcr_bulk_abseq_umi_correction.sh

Preprocess bulk NEB AbSeq data with optional phix removal and the
presto-abseq pipeline that includes UMI correction.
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
    p = argparse.ArgumentParser(description="Preprocess bulk AbSeq with UMI correction.")
    p.add_argument("-A", "--project-id", required=True, help="Project ID.")
    p.add_argument("-B", "--top-dir", required=True, help="Top-level working directory.")
    p.add_argument("-C", "--nproc", type=int, required=True, help="Parallel cores.")
    p.add_argument("-D", "--run-phix-removal", required=True, help="Whether to run phix removal (true/false).")
    p.add_argument("-E", "--ran-phix-already", required=True, help="Whether PR already ran (true/false).")
    p.add_argument("-F", "--run-presto", required=True, help="Whether to run presto-abseq with UMI correction (true/false).")
    p.add_argument("-G", "--script-phix-removal", required=True, help="Path to phix removal script.")
    p.add_argument("-H", "--script-presto", required=True, help="Path to presto-abseq UMI pipeline script.")
    p.add_argument("-I", "--script-fastq2fasta", required=True, help="Path to fastq2fasta.py.")
    p.add_argument("-J", "--script-clean", required=True, help="Path to Python script removing inconsistent C primer/internal C alignments.")
    p.add_argument("-K", "--ref-phix", required=True, help="Directory containing phiX174 reference db.")
    p.add_argument("-L", "--primer-r1", required=True, help="Read 1 FASTA primer sequences.")
    p.add_argument("-M", "--primer-r2", required=True, help="Read 2 FASTA primer or template switch sequences.")
    p.add_argument("-N", "--path-ic", required=True, help="C-region FASTA for internal primer.")
    p.add_argument("-O", "--ref-v", required=True, help="V-segment reference file.")
    p.add_argument("-P", "--coord", required=True, help="Mate-pair coordinate format of raw data.")
    p.add_argument("-Q", "--cs-keep", required=True, help="Boolean passed to pipeline.")
    p.add_argument("-R", "--bool-pre", required=True, help="Pipeline PRE step toggle (true/false).")
    p.add_argument("-S", "--bool-mid", required=True, help="Pipeline MID step toggle (true/false).")
    p.add_argument("-T", "--bool-post", required=True, help="Pipeline POST step toggle (true/false).")
    p.add_argument("-U", "--n-subsample", required=True, help="Pipeline subsample parameter.")
    p.add_argument("--samplesheet", help="AIRR-style TSV samplesheet; generates sample_list_<proj>.csv automatically.")
    p.add_argument("--project-yaml", default=None, help="Optional YAML config (if required by the presto script).")
    return p.parse_args(argv)


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)

    run_phix = parse_bool(args.run_phix_removal)
    ran_pr_already = parse_bool(args.ran_phix_already)
    run_presto = parse_bool(args.run_presto)

    path_root = Path(args.top_dir).expanduser().resolve()
    path_proj = path_root / args.project_id
    path_aux = path_proj / "aux"
    path_output_pr = path_proj / "data" / "phix"
    path_output_pa = path_proj / "data" / "presto_umi"
    for p in (path_proj, path_aux, path_output_pr, path_output_pa):
        p.mkdir(parents=True, exist_ok=True)

    path_list = path_aux / f"sample_list_{args.project_id}.csv"
    if args.samplesheet:
        write_sample_list_from_samplesheet(Path(args.samplesheet).expanduser().resolve(), path_list)
    path_yaml = Path(args.project_yaml).expanduser().resolve() if args.project_yaml else None
    timestamp = datetime.now().strftime("%m%d%Y_%H%M%S")
    path_log = path_aux / f"log_bcr_bulk_abseq_umi_{timestamp}.log"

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
        log_fh.write(f"BOOL_PR: {args.run_phix_removal}\n")
        log_fh.write(f"BOOL_PRE: {args.bool_pre}\n")
        log_fh.write(f"BOOL_MID: {args.bool_mid}\n")
        log_fh.write(f"BOOL_POST: {args.bool_post}\n")
        log_fh.write(f"N_SUBSAMPLE: {args.n_subsample}\n")
        log_fh.write(f"CS_KEEP: {args.cs_keep}\n")

    samples = read_sample_list(path_list)

    # phix removal
    if run_phix:
        with path_log.open("a") as log_fh:
            log_fh.write("***** phix removal *****\n")
            log_fh.write(f"N_LINES: {len(samples)}\n")

        for idx, (sample_id, path_raw, fn_r1, fn_r2) in enumerate(samples, start=1):
            raw_1 = path_raw / fn_r1
            raw_2 = path_raw / fn_r2
            with path_log.open("a") as log_fh:
                log_fh.write(f"IDX: {idx}; CUR_ID: {sample_id}\n")
                log_fh.write(f" - R1: {raw_1}\n")
                log_fh.write(f" - R2: {raw_2}\n")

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
            run_cmd([*cmd_base, "-s", str(raw_1), "-n", f"{sample_id}_R1"], log_pr)
            run_cmd([*cmd_base, "-s", str(raw_2), "-n", f"{sample_id}_R2"], log_pr)

        path_input = path_output_pr
        suffix_1 = "_R1_nophix_selected.fastq"
        suffix_2 = "_R2_nophix_selected.fastq"

    else:
        if ran_pr_already:
            path_input = path_output_pr
            suffix_1 = "_R1_nophix_selected.fastq"
            suffix_2 = "_R2_nophix_selected.fastq"
        else:
            path_input = Path("SKIP_PR")
            suffix_1 = "SKIP_PR"
            suffix_2 = "SKIP_PR"

    # presto-abseq with UMI correction
    if run_presto:
        with path_log.open("a") as log_fh:
            log_fh.write("***** presto-abseq with umi correction *****\n")
            log_fh.write(f"PATH_INPUT: {path_input}\n")
            log_fh.write(f"SUFFIX_1: {suffix_1}\n")
            log_fh.write(f"SUFFIX_2: {suffix_2}\n")

        cmd_presto = [
            args.script_presto,
            "-a",
            str(path_list),
            "-b",
            str(path_input),
            "-c",
            suffix_1,
            "-d",
            suffix_2,
            "-e",
            str(args.n_subsample),
            "-f",
            str(Path(args.primer_r1).expanduser().resolve()),
            "-g",
            str(Path(args.primer_r2).expanduser().resolve()),
            "-i",
            str(Path(args.path_ic).expanduser().resolve()),
            "-j",
            str(Path(args.ref_v).expanduser().resolve()),
            "-l",
            str(path_output_pa),
            "-m",
            args.coord,
            "-n",
            str(args.nproc),
            "-o",
            str(Path(args.script_clean).expanduser().resolve()),
            "-p",
            str(Path(args.script_fastq2fasta).expanduser().resolve()),
            "-q",
            str(args.cs_keep),
            "-r",
            str(args.bool_pre),
            "-s",
            str(args.bool_mid),
            "-t",
            str(args.bool_post),
        ]
        if path_yaml:
            cmd_presto.extend(["-k", str(path_yaml)])
        run_cmd(cmd_presto, path_log)

    with path_log.open("a") as log_fh:
        log_fh.write("Finished\n")


if __name__ == "__main__":
    main()
