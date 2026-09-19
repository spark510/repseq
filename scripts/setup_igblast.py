#!/usr/bin/env python3
"""Set up IgBLAST database and directory structure for the repseq pipeline.

1. Reads IMGT FASTA files from fetch_imgt.py output (imgtdb_base/)
2. Cleans and merges per-chain FASTA files (V, D, J)
3. Runs makeigblastdb to create BLAST databases
4. Sets up the output/ directory tree expected by pipeline_config_test.yml:
   output/
   ├── igblast_db/
   │   ├── bin/igblastn           (symlink → conda igblastn)
   │   ├── database/              (makeigblastdb outputs)
   │   ├── optional_file/         (symlink → conda igblast)
   │   └── internal_data/         (symlink → conda igblast)
   └── ref_germline/imgt_select/<imgt_release>/<species>/<locus>/
       ├── imgt_human_ig_v.fasta  (plain cleaned FASTA, for germline recon)
       ├── imgt_human_ig_d.fasta
       ├── imgt_human_ig_j.fasta
       ├── concat_no_dup_V.fasta  (same content, for tigger)
       ├── concat_no_dup_D.fasta
       └── concat_no_dup_J.fasta

Usage:
    python scripts/setup_igblast.py --imgtdb imgtdb_base --output output/
    python scripts/setup_igblast.py --imgtdb imgtdb_base --output output/ --dry-run
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

# Paths relative to conda environment root
CONDA_ENV = Path("/home/scpark/.conda/envs/repseq")
IGBLAST_SHARE = CONDA_ENV / "share" / "igblast"
IGBLASTN_BIN = CONDA_ENV / "bin" / "igblastn"
MAKEIGBLASTDB_BIN = CONDA_ENV / "bin" / "makeigblastdb"

SPECIES_DIR = "Homo_sapiens"
LOCUS_DIR = "IG"

# Per-locus chain composition (which chains have which V/D/J segments).
LOCUS_SEGMENTS = {
    "IG": {
        "V": ["IGH", "IGK", "IGL"],
        "D": ["IGH"],               # only heavy chain has D
        "J": ["IGH", "IGK", "IGL"],
    },
    "TR": {
        "V": ["TRA", "TRB", "TRG", "TRD"],
        "D": ["TRB", "TRD"],        # TRA/TRG have no D segment
        "J": ["TRA", "TRB", "TRG", "TRD"],
    },
}
LOCUS_DB_NAMES = {
    "IG": {"V": "imgt_human_ig_v", "D": "imgt_human_ig_d", "J": "imgt_human_ig_j"},
    "TR": {"V": "imgt_human_tr_v", "D": "imgt_human_tr_d", "J": "imgt_human_tr_j"},
}


def _resolve_imgt_release(imgtdb_dir: Path, imgt_release: str | None) -> str:
    """Resolve IMGT release label: CLI arg > latest version in imgtdb > error.

    Looks for versioned subdirectories (<imgtdb>/<release>/version.txt).
    If multiple exist, picks the most recently fetched one.
    """
    if imgt_release:
        return imgt_release

    # Find all versioned subdirs with version.txt
    candidates: list[tuple[str, str]] = []  # (fetch_date, release_label)
    if imgtdb_dir.exists():
        for d in imgtdb_dir.iterdir():
            vf = d / "version.txt"
            if d.is_dir() and vf.exists():
                fetch_date = ""
                release = d.name
                for line in vf.read_text().splitlines():
                    if line.startswith("release="):
                        release = line.split("=", 1)[1].strip()
                    if line.startswith("fetch_date="):
                        fetch_date = line.split("=", 1)[1].strip()
                candidates.append((fetch_date, release))

    if candidates:
        candidates.sort(reverse=True)  # latest fetch_date first
        label = candidates[0][1]
        log(f"  Using release: {label}")
        if len(candidates) > 1:
            log(f"  (other available: {', '.join(c[1] for c in candidates[1:])})")
        return label

    log(
        "WARNING: --imgt-release not specified and no versioned data found in imgtdb.\n"
        "  Run 'python scripts/fetch_imgt.py -o imgtdb_base' first.",
    )
    import datetime
    return f"IMGT_vquest_fetched_{datetime.date.today().isoformat()}"


def log(msg: str) -> None:
    print(msg, flush=True)


def run_cmd(cmd: list[str], dry_run: bool = False) -> None:
    log(f"  $ {' '.join(cmd)}")
    if not dry_run:
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            log(f"  STDOUT: {result.stdout}")
            log(f"  STDERR: {result.stderr}")
            raise RuntimeError(f"Command failed (rc={result.returncode}): {' '.join(cmd)}")
        if result.stdout.strip():
            log(f"  {result.stdout.strip()}")


def symlink(src: Path, dst: Path, dry_run: bool = False) -> None:
    log(f"  symlink: {dst} → {src}")
    if not dry_run:
        if dst.is_symlink() or dst.exists():
            dst.unlink()
        dst.symlink_to(src)


def merge_chain_fastas(
    imgtdb_dir: Path,
    segment: str,  # V, D, or J
    chains: list[str],  # e.g. ["IGH", "IGK", "IGL"]
    functional_only: bool = True,
    gapped: bool = False,
) -> str:
    """Merge FASTA files for all chains of a given segment.

    When functional_only=True (default), only sequences with IMGT functionality
    'F' or '(F)' are included. Pseudogenes ('P') and ORFs ('ORF') are excluded.

    When gapped=True, reads from the "_gapped" IMGT-numbered source (fetched
    via fetch_imgt.py's query=7.1) and keeps '.' spacers instead of stripping
    them — MakeDb.py/Change-O requires these to align D/J junctions; without
    them it fails every sequence ("Junction does not match... position 310").
    """
    import re

    FUNCTIONAL = {"F", "(F)"}

    def parse_imgt_header(header: str) -> tuple[str, str]:
        """Return (gene_name, functionality) from IMGT pipe-delimited header."""
        header = header.lstrip(">").strip()
        if "|" in header:
            parts = header.split("|")
            gene = parts[1].strip() if len(parts) > 1 else parts[0].strip()
            func = parts[3].strip() if len(parts) > 3 else "F"
            return gene, func
        return header.split()[0].strip(), "F"

    def clean_sequence(seq: str) -> str:
        pattern = r"[\-]" if gapped else r"[.\-]"
        return re.sub(pattern, "", seq).upper()

    records: list[tuple[str, str]] = []
    seen: set[str] = set()
    n_skipped = 0

    suffix = "_gapped" if gapped else ""
    for chain in chains:
        # Support both versioned (<imgtdb>/<release>/human/vdj/) and legacy (<imgtdb>/human/vdj/)
        fpath = imgtdb_dir / "human" / "vdj" / f"imgt_human_{chain}_{segment}{suffix}.fasta"
        if not fpath.exists():
            log(f"  WARNING: {fpath} not found, skipping")
            continue

        current_gene: str | None = None
        current_func: str = "F"
        current_seq: list[str] = []
        for line in fpath.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_gene is not None:
                    if not functional_only or current_func in FUNCTIONAL:
                        seq = clean_sequence("".join(current_seq))
                        if seq and current_gene not in seen:
                            records.append((current_gene, seq))
                            seen.add(current_gene)
                    else:
                        n_skipped += 1
                current_gene, current_func = parse_imgt_header(line)
                current_seq = []
            else:
                current_seq.append(line)
        if current_gene is not None:
            if not functional_only or current_func in FUNCTIONAL:
                seq = clean_sequence("".join(current_seq))
                if seq and current_gene not in seen:
                    records.append((current_gene, seq))
                    seen.add(current_gene)
            else:
                n_skipped += 1

    if functional_only and n_skipped:
        log(f"  (skipped {n_skipped} pseudogene/ORF sequences)")

    lines: list[str] = []
    for gene, seq in records:
        lines.append(f">{gene}")
        for i in range(0, len(seq), 60):
            lines.append(seq[i:i + 60])
    return "\n".join(lines) + "\n" if lines else ""


def setup(imgtdb: str, output: str, imgt_release: str | None = None, dry_run: bool = False,
          locus: str = "IG") -> None:
    imgtdb_dir = Path(imgtdb).resolve()
    out_dir = Path(output).resolve()

    # --- Validate inputs ---
    if not imgtdb_dir.exists():
        log(f"ERROR: imgtdb directory not found: {imgtdb_dir}")
        log("Run 'python scripts/fetch_imgt.py -o imgtdb_base' first.")
        sys.exit(1)
    if not IGBLASTN_BIN.exists():
        log(f"ERROR: igblastn not found at {IGBLASTN_BIN}")
        sys.exit(1)
    if not MAKEIGBLASTDB_BIN.exists():
        log(f"ERROR: makeigblastdb not found at {MAKEIGBLASTDB_BIN}")
        sys.exit(1)

    release_label = _resolve_imgt_release(imgtdb_dir, imgt_release)

    # Versioned raw FASTA dir: <imgtdb>/<release>/human/vdj/
    # Falls back to legacy <imgtdb>/human/vdj/ if versioned not found
    versioned_dir = imgtdb_dir / release_label
    effective_imgtdb = versioned_dir if (versioned_dir / "human" / "vdj").exists() else imgtdb_dir
    if effective_imgtdb == imgtdb_dir:
        log(f"  WARNING: versioned dir {versioned_dir} not found, using {imgtdb_dir} (legacy)")

    # --- Directory structure ---
    igblast_db = out_dir / "igblast_db"
    db_dir = igblast_db / "database"
    bin_dir = igblast_db / "bin"
    imgt_root = (
        out_dir / "ref_germline" / "imgt_select"
        / release_label / SPECIES_DIR / locus
    )

    log("[1/4] Creating directories...")
    for d in [db_dir, bin_dir, imgt_root]:
        log(f"  mkdir: {d}")
        if not dry_run:
            d.mkdir(parents=True, exist_ok=True)

    # --- igblastn symlink ---
    log("[2/4] Setting up igblastn symlinks...")
    symlink(IGBLASTN_BIN, bin_dir / "igblastn", dry_run=dry_run)
    symlink(IGBLAST_SHARE / "optional_file", igblast_db / "optional_file", dry_run=dry_run)
    symlink(IGBLAST_SHARE / "internal_data", igblast_db / "internal_data", dry_run=dry_run)

    # --- Merge, clean, and build IgBLAST databases ---
    log("[3/4] Building IgBLAST databases...")
    segments = LOCUS_SEGMENTS[locus]
    db_names = LOCUS_DB_NAMES[locus]
    fasta_paths: dict[str, Path] = {}

    for segment, chains in segments.items():
        db_name = db_names[segment]
        fasta_out = imgt_root / f"{db_name}.fasta"
        fasta_paths[segment] = fasta_out

        log(f"  Merging {segment} genes ({', '.join(chains)})...")
        if not dry_run:
            merged = merge_chain_fastas(effective_imgtdb, segment, chains)
            if not merged.strip():
                log(f"  WARNING: no sequences for segment {segment}")
            fasta_out.write_text(merged)
            n = merged.count(">")
            log(f"  → {n} sequences written to {fasta_out}")

        # Build BLAST DB
        db_out = db_dir / db_name
        run_cmd(
            [str(MAKEIGBLASTDB_BIN), "-parse_seqids", "-dbtype", "nucl",
             "-in", str(fasta_out), "-out", str(db_out)],
            dry_run=dry_run,
        )
        log(f"  → database: {db_out}.*")

    # --- concat_no_dup FASTA (tigger + germline reconstruction) ---
    log("[4/4] Creating concat_no_dup FASTA for tigger/germlines...")
    concat_map = {
        "V": imgt_root / "concat_no_dup_V.fasta",
        "D": imgt_root / "concat_no_dup_D.fasta",
        "J": imgt_root / "concat_no_dup_J.fasta",
    }
    for segment, dst in concat_map.items():
        src = fasta_paths[segment]
        log(f"  copy: {src.name} → {dst.name}")
        if not dry_run and src.exists():
            shutil.copy2(src, dst)

    # --- concat_gapped FASTA (required by MakeDb.py/Change-O) ---
    # MakeDb.py prefers concat_gapped_*.fasta over concat_no_dup_*.fasta
    # (see pipeline.py's annotate command builder). Without IMGT-numbered
    # spacers, MakeDb fails every sequence ("Junction does not match...").
    log("[4/4] Creating concat_gapped FASTA for MakeDb.py...")
    gapped_concat_map = {
        "V": imgt_root / "concat_gapped_V.fasta",
        "D": imgt_root / "concat_gapped_D.fasta",
        "J": imgt_root / "concat_gapped_J.fasta",
    }
    for segment, chains in segments.items():
        dst = gapped_concat_map[segment]
        log(f"  Merging {segment} gapped genes ({', '.join(chains)})...")
        if not dry_run:
            merged = merge_chain_fastas(effective_imgtdb, segment, chains, gapped=True)
            if not merged.strip():
                log(f"  WARNING: no gapped sequences for segment {segment} "
                    f"(run fetch_imgt.py again — older fetches predate gapped support)")
            else:
                dst.write_text(merged)
                n = merged.count(">")
                log(f"  → {n} sequences written to {dst}")

    # --- ncbi_human_c_genes ---
    # Check if C-region DB already exists in conda igblast database/
    c_src_dir = IGBLAST_SHARE / "database"
    c_pattern = "ncbi_human_c_genes"
    c_files = list(c_src_dir.glob(f"{c_pattern}*")) if c_src_dir.exists() else []
    if c_files:
        log(f"\n  Found ncbi_human_c_genes in conda igblast ({len(c_files)} files), copying...")
        for cf in c_files:
            dst = db_dir / cf.name
            log(f"  copy: {cf} → {dst}")
            if not dry_run:
                shutil.copy2(cf, dst)
        # Also copy to imgt_root for pipeline path compatibility
        for cf in c_files:
            dst = imgt_root / cf.name
            if not dry_run:
                shutil.copy2(cf, dst)
    else:
        log(f"\n  NOTE: ncbi_human_c_genes not found in conda igblast share.")
        log("  The C-region annotation step will be skipped in the pipeline.")
        log("  To add: download from https://ftp.ncbi.nlm.nih.gov/blast/executables/igblast/release/database/")

    log(f"\nSetup complete.")
    log(f"  igblast_db:  {igblast_db}")
    log(f"  ref_germline: {imgt_root}")
    log("\nNext steps:")
    log("  python -m repseq.cli.pipeline --config pipeline_config_test.yml --input samplesheet.csv --dry-run")


def main() -> None:
    p = argparse.ArgumentParser(
        description="Set up IgBLAST database and directory structure for repseq pipeline."
    )
    p.add_argument("--imgtdb", default="imgtdb_base",
                   help="Directory with fetch_imgt.py output (default: imgtdb_base)")
    p.add_argument("--output", default="output",
                   help="Output root directory (default: output/)")
    p.add_argument("--imgt-release",
                   help="IMGT release label for output path (e.g. IMGT_vquest_release202518-3). "
                        "If omitted, reads from imgtdb/version.txt.")
    p.add_argument("--dry-run", action="store_true",
                   help="Print actions without executing")
    p.add_argument("--locus", default="IG", choices=["IG", "TR"],
                   help="Locus to build a database for: IG or TR (default: IG)")
    args = p.parse_args()
    setup(args.imgtdb, args.output, imgt_release=args.imgt_release, dry_run=args.dry_run,
          locus=args.locus)


if __name__ == "__main__":
    main()
