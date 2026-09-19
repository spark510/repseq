#!/usr/bin/env python3
"""Summarize pRESTO intermediate files and optionally clean up.

Generates a per-sample TSV log with sequence counts and file sizes
for every intermediate file, then removes intermediate files (keeping
only final outputs).

Usage:
    python -m repseq.cli.presto_cleanup /path/to/presto_dir
    python -m repseq.cli.presto_cleanup /path/to/presto_dir --clean
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys
from pathlib import Path


def count_seqs(path: Path) -> tuple[int, str | None]:
    """Count sequences in FASTQ(.gz) or FASTA file.

    Returns ``(count, error)``. ``error`` is None on success; on failure
    (corrupt gzip, permission error, ...) ``count`` is 0 and ``error``
    describes the cause, rather than a sentinel int a caller could mistake
    for a real (if surprising) count.
    """
    name = path.name
    if not path.exists():
        return 0, None
    try:
        if name.endswith(".fastq.gz"):
            with gzip.open(path, "rt") as f:
                return sum(1 for _ in f) // 4, None
        elif name.endswith(".fastq"):
            with open(path) as f:
                return sum(1 for _ in f) // 4, None
        elif name.endswith(".fasta"):
            with open(path) as f:
                return sum(1 for line in f if line.startswith(">")), None
    except (OSError, EOFError, UnicodeDecodeError) as e:
        return 0, str(e)
    return 0, None


# Files to KEEP after cleanup (final outputs)
KEEP_PATTERNS = {
    "-final_collapse-unique_atleast-2.fasta",
    "-final_collapse-unique.fasta",
    "-final_collapse-unique_atleast-2.fastq.gz",
    "-final_collapse-unique.fastq.gz",
    "-final_total.fastq.gz",
}

# Log files to KEEP (summary tables); raw .log files are removed
LOG_KEEP_SUFFIXES = {"_table.tab", "_headers.tab"}

# Ordered step labels for the summary
STEP_ORDER = [
    ("R1_quality-pass", "① FilterSeq R1"),
    ("R2_quality-pass", "① FilterSeq R2"),
    ("R1_primers-pass.fastq", "② MaskPrimers R1"),
    ("R2_primers-pass.fastq", "② MaskPrimers R2"),
    ("R1_primers-pass_pair-pass", "③ PairSeq (1st) R1"),
    ("R2_primers-pass_pair-pass", "③ PairSeq (1st) R2"),
    ("R1_consensus-pass.fastq", "④ BuildConsensus R1"),
    ("R2_consensus-pass.fastq", "④ BuildConsensus R2"),
    ("R1_consensus-pass_pair-pass", "⑤ PairSeq (2nd) R1"),
    ("R2_consensus-pass_pair-pass", "⑤ PairSeq (2nd) R2"),
    ("_assemble-pass", "⑥ AssemblePairs"),
    ("-CR_primers-pass", "⑦ MaskPrimers CREGION"),
    ("-final_total", "⑧ CollapseSeq total"),
    ("-final_collapse-unique.f", "⑧ CollapseSeq unique"),
    ("-final_collapse-unique_atleast-2.f", "⑨ SplitSeq atleast-2"),
    ("-final_collapse-unique_under-2", "⑨ SplitSeq under-2"),
]


def classify_step(filename: str) -> str:
    """Map a filename to its pipeline step label."""
    for pattern, label in STEP_ORDER:
        if pattern in filename:
            return label
    return filename


def summarize_sample(sample_dir: Path) -> list[dict]:
    """Summarize all sequence files in a sample directory."""
    rows = []
    seq_files = sorted(
        [f for f in sample_dir.iterdir()
         if f.is_file() and (f.suffix in (".gz", ".fastq", ".fasta"))],
        key=lambda p: p.stat().st_mtime,
    )
    for f in seq_files:
        n, error = count_seqs(f)
        size_mb = f.stat().st_size / (1024 * 1024)
        step = classify_step(f.name)
        is_final = any(pat in f.name for pat in KEEP_PATTERNS)
        rows.append({
            "file": f.name,
            "step": step,
            "sequences": n,
            "size_MB": round(size_mb, 1),
            "keep": is_final,
            "scan_error": error or "",
        })
    return rows


def main():
    parser = argparse.ArgumentParser(description="Summarize and clean pRESTO intermediate files.")
    parser.add_argument("presto_dir", help="Path to the presto output directory (contains sample subdirs)")
    parser.add_argument("--clean", action="store_true", help="Remove intermediate files after logging")
    parser.add_argument("--output", "-o", default=None, help="Output TSV path (default: presto_dir/presto_summary.tsv)")
    parser.add_argument("--force-clean-with-scan-errors", action="store_true",
                        help="Proceed with --clean even though some files could not "
                             "be read (corrupt gzip, permission error, ...) and delete "
                             "them anyway. Off by default: --clean aborts instead, since "
                             "an unreadable file's content -- and whether it's safe to "
                             "discard -- was never actually verified.")
    args = parser.parse_args()

    presto_dir = Path(args.presto_dir)
    if not presto_dir.is_dir():
        print(f"ERROR: {presto_dir} is not a directory", file=sys.stderr)
        sys.exit(1)

    out_path = Path(args.output) if args.output else presto_dir / "presto_summary.tsv"

    sample_dirs = sorted([d for d in presto_dir.iterdir() if d.is_dir() and d.name not in ("logs", "report")])

    all_rows = []
    for sd in sample_dirs:
        sample_id = sd.name
        print(f"  Scanning {sample_id} ...", file=sys.stderr)
        rows = summarize_sample(sd)
        for r in rows:
            r["sample"] = sample_id
        all_rows.extend(rows)

    # Write summary TSV
    fields = ["sample", "step", "file", "sequences", "size_MB", "keep", "scan_error"]
    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(all_rows)
    print(f"Summary written to {out_path}", file=sys.stderr)

    # Print compact summary to stdout
    print(f"\n{'sample':<20} {'step':<28} {'sequences':>10} {'size_MB':>8} {'keep'}")
    print("-" * 75)
    for r in all_rows:
        mark = "✓" if r["keep"] else ""
        seqs = f"ERROR: {r['scan_error']}" if r["scan_error"] else f"{r['sequences']:,}"
        print(f"{r['sample']:<20} {r['step']:<28} {seqs:>10} {r['size_MB']:>8.1f} {mark}")

    scan_errors = [r for r in all_rows if r["scan_error"]]
    if scan_errors:
        print(f"\n{len(scan_errors)} file(s) could not be read:", file=sys.stderr)
        for r in scan_errors:
            print(f"  {r['sample']}/{r['file']}: {r['scan_error']}", file=sys.stderr)

    # Cleanup
    if args.clean:
        if scan_errors and not args.force_clean_with_scan_errors:
            print(
                f"\nERROR: --clean aborted: {len(scan_errors)} file(s) could not be "
                f"verified (see above) -- content, and whether they're safe to "
                f"delete, is unknown. Pass --force-clean-with-scan-errors to delete "
                f"them anyway.", file=sys.stderr)
            sys.exit(1)

        removed_mb = 0
        removed_n = 0
        # Remove intermediate sequence files
        for r in all_rows:
            if not r["keep"]:
                fpath = presto_dir / r["sample"] / r["file"]
                if fpath.exists():
                    removed_mb += fpath.stat().st_size / (1024 * 1024)
                    fpath.unlink()
                    removed_n += 1
        # Remove raw .log files in logs/ (keep _table.tab, _headers.tab)
        for sd in sample_dirs:
            logs_dir = sd / "logs"
            if not logs_dir.is_dir():
                continue
            for f in logs_dir.iterdir():
                if f.is_file() and not any(f.name.endswith(s) for s in LOG_KEEP_SUFFIXES):
                    removed_mb += f.stat().st_size / (1024 * 1024)
                    f.unlink()
                    removed_n += 1
        print(f"\nCleaned: {removed_n} files, {removed_mb:.0f} MB freed", file=sys.stderr)
    else:
        keep_size = sum(r["size_MB"] for r in all_rows if r["keep"])
        rm_size = sum(r["size_MB"] for r in all_rows if not r["keep"])
        # Estimate log sizes
        log_rm = 0
        for sd in sample_dirs:
            logs_dir = sd / "logs"
            if not logs_dir.is_dir():
                continue
            for f in logs_dir.iterdir():
                if f.is_file() and not any(f.name.endswith(s) for s in LOG_KEEP_SUFFIXES):
                    log_rm += f.stat().st_size / (1024 * 1024)
        print(f"\nKeep: {keep_size:.0f} MB  |  Removable: {rm_size:.0f} MB seq + {log_rm:.0f} MB logs")
        print("Run with --clean to remove intermediate files.")


if __name__ == "__main__":
    main()
