#!/usr/bin/env python3
"""Clean and deduplicate IMGT germline FASTA files for IgBLAST.

Processes IMGT-formatted FASTA files:
- Extracts gene name from IMGT pipe-delimited header
- Removes gap characters (. and -)
- Converts sequence to uppercase
- Removes duplicate gene names (keeps first occurrence)

Usage:
    python scripts/clean_imgtdb.py input.fasta output.fasta
    python scripts/clean_imgtdb.py input.fasta  # prints to stdout

Based on airrflow clean_imgtdb.py (AGPL-3).
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path


def parse_imgt_header(header: str) -> str:
    """Extract gene name from IMGT FASTA header.

    IMGT headers look like:
      >IGHV1-2*01|Homo sapiens|F|...
    or:
      >IGHV1-2*01 Homo sapiens ...

    Returns the gene name (e.g. 'IGHV1-2*01').
    """
    # Remove leading '>'
    header = header.lstrip(">").strip()
    # IMGT standard: >accession|gene_name|species|...
    if "|" in header:
        parts = header.split("|")
        return parts[1].strip() if len(parts) > 1 else parts[0].strip()
    # Fallback: first whitespace-delimited token
    return header.split()[0].strip()


def clean_sequence(seq: str) -> str:
    """Remove gaps and convert to uppercase."""
    return re.sub(r"[.\-]", "", seq).upper()


def clean_fasta(input_path: str | None, output_path: str | None) -> None:
    """Read IMGT FASTA, deduplicate by gene name, write cleaned FASTA."""
    # Read input
    if input_path:
        lines = Path(input_path).read_text().splitlines()
    else:
        lines = sys.stdin.read().splitlines()

    records: list[tuple[str, str]] = []  # (gene_name, sequence)
    current_gene: str | None = None
    current_seq: list[str] = []
    seen: set[str] = set()

    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_gene is not None:
                seq = clean_sequence("".join(current_seq))
                if seq and current_gene not in seen:
                    records.append((current_gene, seq))
                    seen.add(current_gene)
            current_gene = parse_imgt_header(line)
            current_seq = []
        else:
            current_seq.append(line)

    # Last record
    if current_gene is not None:
        seq = clean_sequence("".join(current_seq))
        if seq and current_gene not in seen:
            records.append((current_gene, seq))

    # Write output
    output_lines: list[str] = []
    for gene, seq in records:
        output_lines.append(f">{gene}")
        # Wrap at 60 chars
        for i in range(0, len(seq), 60):
            output_lines.append(seq[i:i + 60])

    content = "\n".join(output_lines) + "\n" if output_lines else ""

    if output_path:
        Path(output_path).write_text(content)
        print(f"  Cleaned {len(records)} sequences → {output_path}")
    else:
        sys.stdout.write(content)


def main() -> None:
    p = argparse.ArgumentParser(
        description="Clean and deduplicate IMGT germline FASTA for IgBLAST."
    )
    p.add_argument("input", nargs="?", help="Input FASTA (default: stdin)")
    p.add_argument("output", nargs="?", help="Output FASTA (default: stdout)")
    args = p.parse_args()
    clean_fasta(args.input, args.output)


if __name__ == "__main__":
    main()
