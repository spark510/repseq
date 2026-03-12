#!/usr/bin/env python3
"""Convert AIRR-style TSV samplesheets into pipeline list files.

This tool ingests a TSV with columns such as:
sample_id	filename_R1	filename_R2	[filename_I1]	subject_id	species	pcr_target_locus	tissue	sex	age	biomaterial_provider	single_cell	...

It produces the legacy list files expected by existing pipeline entrypoints:
- bcr_bulk_abseq/bcr_bulk_abseq_umi_correction: sample_list_<proj>.csv
- cellranger_count_main.py: cr_list_count_<proj>.txt
- cellranger_vdj_main.py: cr_list_<receptor>_<proj>.txt (IG -> bcr, TR -> tcr)

Assumptions (due to limited metadata in the TSV):
- FASTQ directory is derived from filename paths (Path.parent). If no parent, uses ".".
- For cellranger count/vdj, uses sample_id as the `--sample` value and assumes FASTQ names already follow cellranger naming conventions.
- If multiple rows share the same sample_id, they are merged (R1/R2 lists joined by comma) per tool. Rows with differing FASTQ directories will raise an error to avoid ambiguous layout.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Tuple


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Convert AIRR TSV samplesheet to pipeline list files.")
    p.add_argument("--samplesheet", required=True, help="Path to TSV samplesheet.")
    p.add_argument("--project-id", required=True, help="Project identifier (used in output filenames).")
    p.add_argument(
        "--output-dir",
        required=True,
        help="Directory to write generated list files (e.g., <top>/aux).",
    )
    return p.parse_args()


def read_samplesheet(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = [row for row in reader if any(row.values())]
    required = {"sample_id", "filename_R1", "filename_R2", "pcr_target_locus", "single_cell"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"Missing required columns in samplesheet: {', '.join(sorted(missing))}")
    return rows


def group_by_sample(rows: Iterable[dict[str, str]]) -> Dict[str, List[dict[str, str]]]:
    grouped: Dict[str, List[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[row["sample_id"]].append(row)
    return grouped


def ensure_single_dir(paths: list[Path], sample_id: str) -> Path:
    dirs = {p.parent for p in paths}
    if len(dirs) != 1:
        raise ValueError(f"Sample {sample_id} spans multiple directories: {dirs}")
    return next(iter(dirs))


def write_sample_list_csv(out_path: Path, grouped: Dict[str, List[dict[str, str]]]) -> None:
    """For bcr_bulk_abseq: CSV with columns sample_id, dir, R1, R2."""
    with out_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        for sample_id, rows in grouped.items():
            r1_paths = [Path(r["filename_R1"]) for r in rows]
            r2_paths = [Path(r["filename_R2"]) for r in rows]
            dir_path = ensure_single_dir(r1_paths + r2_paths, sample_id)
            # Join multiple R1/R2 with commas if present
            r1_joined = ",".join(p.name for p in r1_paths)
            r2_joined = ",".join(p.name for p in r2_paths)
            writer.writerow([sample_id, str(dir_path), r1_joined, r2_joined])


def write_cr_list_count(out_path: Path, grouped: Dict[str, List[dict[str, str]]]) -> None:
    """For cellranger_count_main.py: semi-colon separated; sample_id;sample_names;fastq_dir."""
    with out_path.open("w") as handle:
        for sample_id, rows in grouped.items():
            r1_paths = [Path(r["filename_R1"]) for r in rows]
            r2_paths = [Path(r["filename_R2"]) for r in rows]
            dir_path = ensure_single_dir(r1_paths + r2_paths, sample_id)
            # cellranger will pick fastqs in dir matching sample_id*.fastq.gz by default when --sample = sample_id
            handle.write(f"{sample_id};{sample_id};{dir_path}\n")


def write_cr_list_vdj(out_path: Path, grouped: Dict[str, List[dict[str, str]]]) -> None:
    """For cellranger_vdj_main.py: semi-colon separated; sample_id;sample_names;fastq_dir."""
    with out_path.open("w") as handle:
        for sample_id, rows in grouped.items():
            r1_paths = [Path(r["filename_R1"]) for r in rows]
            r2_paths = [Path(r["filename_R2"]) for r in rows]
            dir_path = ensure_single_dir(r1_paths + r2_paths, sample_id)
            handle.write(f"{sample_id};{sample_id};{dir_path}\n")


def main() -> None:
    args = parse_args()
    samplesheet_path = Path(args.samplesheet).expanduser().resolve()
    out_dir = Path(args.output_dir).expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    rows = read_samplesheet(samplesheet_path)
    grouped = group_by_sample(rows)

    # Bulk (single_cell == FALSE) sample list for bcr_bulk_abseq pipelines
    bulk_samples = {k: v for k, v in grouped.items() if v[0].get("single_cell", "").upper() == "FALSE"}
    sample_list_path = out_dir / f"sample_list_{args.project_id}.csv"
    if bulk_samples:
        write_sample_list_csv(sample_list_path, bulk_samples)

    # cellranger count (any locus; assumes targeted 5'/GEX fastqs)
    cr_list_count_path = out_dir / f"cr_list_count_{args.project_id}.txt"
    write_cr_list_count(cr_list_count_path, grouped)

    # cellranger vdj lists split by locus (IG -> bcr, TR -> tcr)
    vdj_groups: Dict[str, Dict[str, List[dict[str, str]]]] = {"bcr": {}, "tcr": {}}
    for sample_id, rows in grouped.items():
        locus = rows[0].get("pcr_target_locus", "").upper()
        if locus == "IG":
            vdj_groups["bcr"][sample_id] = rows
        elif locus == "TR":
            vdj_groups["tcr"][sample_id] = rows
    for receptor, grp in vdj_groups.items():
        if not grp:
            continue
        out_path = out_dir / f"cr_list_{receptor}_{args.project_id}.txt"
        write_cr_list_vdj(out_path, grp)


if __name__ == "__main__":
    main()
