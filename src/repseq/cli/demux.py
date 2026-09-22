#!/usr/bin/env python3
"""CLI for demux validation and contig splitting.

Usage:
    # Validate demux assignment
    python -m repseq.cli.demux validate \
        --contigs /data/VDJ5/outs/filtered_contig_annotations.csv \
        --demux /data/VDJ5/souporcell/clusters.tsv \
        --format souporcell

    # Split contigs by subject
    python -m repseq.cli.demux split \
        --fasta /data/VDJ5/outs/filtered_contig.fasta \
        --contigs /data/VDJ5/outs/filtered_contig_annotations.csv \
        --demux /data/VDJ5/souporcell/clusters.tsv \
        --format souporcell \
        --sample-id VDJ5 \
        -o /output/demux_split/

    # Auto-generate samplesheet from demux-split results
    python -m repseq.cli.demux samplesheet \
        --input-dir /output/demux_split/ \
        -o scrna_samplesheet.csv
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
from pathlib import Path

log = logging.getLogger("repseq")


def cmd_validate(args: argparse.Namespace) -> None:
    from repseq.demux import validate_demux
    validate_demux(
        contig_annot=args.contigs,
        demux_file=args.demux,
        demux_format=args.format,
        output=args.output,
    )


def cmd_split(args: argparse.Namespace) -> None:
    from repseq.demux import parse_demux_file, split_contigs_by_subject

    demux_df = parse_demux_file(args.demux, fmt=args.format)
    results = split_contigs_by_subject(
        contig_fasta=args.fasta,
        contig_annot=args.contigs,
        demux_df=demux_df,
        output_dir=args.output,
        sample_id=args.sample_id,
        subject_prefix=args.subject_prefix,
    )

    print(f"\nSplit into {len(results)} subjects:")
    for r in results:
        print(f"  {r['sample_id']}: {r['n_contigs']} contigs -> {r['fasta_path']}")


def cmd_samplesheet(args: argparse.Namespace) -> None:
    """Generate samplesheet CSV from demux-split output directory."""
    input_dir = Path(args.input_dir)
    fastas = sorted(input_dir.glob("*_contigs.fasta"))

    if not fastas:
        print(f"No *_contigs.fasta files found in {input_dir}", file=sys.stderr)
        sys.exit(1)

    rows = []
    for fasta in fastas:
        sample_id = fasta.stem.replace("_contigs", "")
        # Extract subject from sample_id (format: orig_sample__subject)
        parts = sample_id.split("__")
        subject_id = parts[1] if len(parts) > 1 else sample_id

        annot = fasta.with_name(fasta.name.replace("_contigs.fasta", "_annotations.csv"))

        rows.append({
            "sample_id": sample_id,
            "filename": str(fasta.resolve()),
            "subject_id": subject_id,
            "species": args.species,
            "tissue": "NA",
            "pcr_target_locus": args.locus,
            "single_cell": "TRUE",
        })

    out_path = Path(args.output)
    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print(f"Samplesheet: {out_path} ({len(rows)} samples)")


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")

    parser = argparse.ArgumentParser(description="Demux utilities for multiplexed scBCR/TCR")
    sub = parser.add_subparsers(dest="command", required=True)

    # validate
    p_val = sub.add_parser("validate", help="Validate demux against contig annotations")
    p_val.add_argument("--contigs", required=True, help="filtered_contig_annotations.csv")
    p_val.add_argument("--demux", required=True, help="Demux file (clusters.tsv, donor_ids.tsv, etc.)")
    p_val.add_argument("--format", default="auto", choices=["auto", "souporcell", "vireo", "hashtag"])
    p_val.add_argument("-o", "--output", default=None, help="Save summary TSV")
    p_val.set_defaults(func=cmd_validate)

    # split
    p_split = sub.add_parser("split", help="Split contigs by demuxed subject")
    p_split.add_argument("--fasta", required=True, help="filtered_contig.fasta")
    p_split.add_argument("--contigs", default=None, help="filtered_contig_annotations.csv (optional)")
    p_split.add_argument("--demux", required=True, help="Demux file")
    p_split.add_argument("--format", default="auto", choices=["auto", "souporcell", "vireo", "hashtag"])
    p_split.add_argument("--sample-id", required=True, help="Original sample ID")
    p_split.add_argument("--subject-prefix", default="", help="Prefix for subject IDs (e.g., 'Donor_')")
    p_split.add_argument("-o", "--output", required=True, help="Output directory")
    p_split.set_defaults(func=cmd_split)

    # samplesheet
    p_ss = sub.add_parser("samplesheet", help="Generate samplesheet from split results")
    p_ss.add_argument("--input-dir", required=True, help="Directory with split FASTA files")
    p_ss.add_argument("-o", "--output", required=True, help="Output samplesheet CSV")
    p_ss.add_argument("--species", default="human")
    p_ss.add_argument("--locus", default="IG")
    p_ss.set_defaults(func=cmd_samplesheet)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
