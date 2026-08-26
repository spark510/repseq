#!/usr/bin/env python3
"""One-command setup for repseq BCR/TCR pipeline.

Downloads IMGT references, builds IgBLAST databases, downloads gapped
references for Change-O, and creates a 'latest' symlink.

Usage:
    python -m repseq.cli.setup
    python -m repseq.cli.setup --species human --locus IG
    python -m repseq.cli.setup --imgt-release IMGT_vquest_release202518-3
    python -m repseq.cli.setup --list-versions
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from urllib.request import urlopen, Request
from urllib.error import URLError


def log(msg: str) -> None:
    print(msg, flush=True)


# ---------------------------------------------------------------------------
# Path defaults
# ---------------------------------------------------------------------------

def _package_root() -> Path:
    """repseq package root (4 levels up from this file)."""
    return Path(__file__).resolve().parent.parent.parent.parent


def _conda_prefix() -> Path | None:
    """Active conda env prefix."""
    p = os.environ.get("CONDA_PREFIX")
    return Path(p) if p else None


def _find_bin(name: str) -> Path | None:
    """Find a binary in PATH or conda env."""
    p = shutil.which(name)
    return Path(p) if p else None


# ---------------------------------------------------------------------------
# IMGT release detection
# ---------------------------------------------------------------------------

IMGT_RELEASE_URL = "https://www.imgt.org/vquest/refseqh.html"


def fetch_current_release() -> str:
    """Scrape the current IMGT/V-QUEST release label from the IMGT website."""
    log("[*] Detecting current IMGT release...")
    try:
        req = Request(IMGT_RELEASE_URL, headers={"User-Agent": "repseq-setup/1.0"})
        html = urlopen(req, timeout=15).read().decode("utf-8", errors="replace")
        m = re.search(r"release\s+(\d{6}-\d+)", html)
        if m:
            label = f"IMGT_vquest_release{m.group(1)}"
            log(f"    Current release: {label}")
            return label
    except Exception as e:
        log(f"    WARNING: Could not detect release ({e}), using default")
    return "IMGT_vquest_release202518-3"


# ---------------------------------------------------------------------------
# Step 1: Download IMGT GeneDB (ungapped, for IgBLAST DB)
# ---------------------------------------------------------------------------

IMGT_GENEDB_BASE = "https://www.imgt.org/genedb/GENElect"

QUERIES: dict[tuple[str, str], str] = {
    ("IGH", "V"): "IGHV", ("IGH", "D"): "IGHD", ("IGH", "J"): "IGHJ",
    ("IGK", "V"): "IGKV", ("IGK", "J"): "IGKJ",
    ("IGL", "V"): "IGLV", ("IGL", "J"): "IGLJ",
}

SPECIES_MAP = {"human": "Homo+sapiens", "mouse": "Mus"}


def _extract_fasta(html: str) -> str:
    """Extract FASTA from IMGT GeneDB HTML response."""
    pre_blocks = re.findall(r"<pre>(.*?)</pre>", html, re.DOTALL)
    gene_in_header_re = re.compile(r"\|(IG[HKL]|TR[ABGD])[VDJ]")
    for block in pre_blocks:
        lines = block.strip().splitlines()
        fasta_lines = []
        for line in lines:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if gene_in_header_re.search(line):
                    fasta_lines.append(line)
            elif fasta_lines:
                cleaned = re.sub(r"[^A-Za-z.\-]", "", line)
                if cleaned:
                    fasta_lines.append(cleaned)
        if fasta_lines:
            return "\n".join(fasta_lines) + "\n"
    return ""


def download_imgt_genedb(
    outdir: Path,
    release: str,
    species: str = "human",
) -> Path:
    """Download IMGT GeneDB sequences. Returns versioned dir path."""
    import time

    species_query = SPECIES_MAP.get(species, species)
    version_dir = outdir / release / "human" / "vdj"
    version_dir.mkdir(parents=True, exist_ok=True)

    log(f"[1/4] Downloading IMGT GeneDB ({release})...")
    for (chain, segment), label in QUERIES.items():
        fname = f"imgt_human_{chain}_{segment}.fasta"
        fpath = version_dir / fname
        if fpath.exists() and fpath.stat().st_size > 100:
            log(f"    {fname} already exists, skipping")
            continue

        query = f"7.2+{label}&species={species_query}"
        url = f"{IMGT_GENEDB_BASE}?query={query}"
        log(f"    Downloading {chain} {segment}...")
        try:
            req = Request(url, headers={"User-Agent": "repseq-setup/1.0"})
            html = urlopen(req, timeout=30).read().decode("utf-8", errors="replace")
            fasta = _extract_fasta(html)
            n_seqs = fasta.count(">")
            if n_seqs == 0:
                log(f"    WARNING: 0 sequences for {chain} {segment}")
            else:
                fpath.write_text(fasta)
                log(f"    -> {n_seqs} sequences")
        except Exception as e:
            log(f"    ERROR: {e}")
        time.sleep(1)

    # Write version.txt
    from datetime import date
    vf = outdir / release / "version.txt"
    vf.write_text(f"release={release}\nfetch_date={date.today().isoformat()}\n")

    return outdir / release


# ---------------------------------------------------------------------------
# Step 2: Download gapped references (for Change-O MakeDb.py)
# ---------------------------------------------------------------------------

def download_gapped_refs(outdir: Path, species: str = "human") -> Path:
    """Download IMGT-gapped references via fetch_imgtdb.sh or manual download."""
    gapped_dir = outdir / "gapped"
    gapped_dir.mkdir(parents=True, exist_ok=True)

    # Candidates: bundled script first, then whatever is on PATH.
    # shutil.which() returns None when missing -- never turn that into Path(""),
    # which resolves to "." (a directory) and would be handed to bash.
    candidates = [_package_root() / "scripts" / "fetch_imgtdb.sh"]
    on_path = shutil.which("fetch_imgtdb.sh")
    if on_path:
        candidates.append(Path(on_path))

    for script in candidates:
        if not script.is_file():
            continue
        log(f"[2/4] Downloading gapped references (fetch_imgtdb.sh: {script})...")
        proc = subprocess.run(
            ["bash", str(script), "-o", str(gapped_dir)],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
        )
        if proc.returncode == 0:
            return gapped_dir
        log(f"[2/4] WARNING: {script} failed (exit {proc.returncode}).")
        if proc.stderr:
            log("       " + proc.stderr.strip().splitlines()[-1])

    # No usable script: pull the IMGT-gapped sets straight from GeneDB
    # (query 7.1 = gapped, vs 7.2 = ungapped used in step 1).
    log("[2/4] fetch_imgtdb.sh unavailable -- downloading gapped refs from IMGT GeneDB...")
    return _download_gapped_from_genedb(gapped_dir, species)


def _download_gapped_from_genedb(gapped_dir: Path, species: str = "human") -> Path:
    """Fetch IMGT-gapped V/D/J FASTAs from GeneDB into the fetch_imgtdb.sh layout."""
    import time

    species_query = SPECIES_MAP.get(species, species)
    vdj_dir = gapped_dir / "human" / "vdj"
    vdj_dir.mkdir(parents=True, exist_ok=True)

    for (chain, segment), label in QUERIES.items():
        # _concat_gapped() expects imgt_human_IGHV.fasta (no chain/segment separator)
        fpath = vdj_dir / f"imgt_human_{chain}{segment}.fasta"
        if fpath.exists() and fpath.stat().st_size > 100:
            log(f"    {fpath.name} already exists, skipping")
            continue

        url = f"{IMGT_GENEDB_BASE}?query=7.1+{label}&species={species_query}"
        log(f"    Downloading gapped {chain} {segment}...")
        try:
            req = Request(url, headers={"User-Agent": "repseq-setup/1.0"})
            html = urlopen(req, timeout=60).read().decode("utf-8", errors="replace")
            fasta = _extract_fasta(html)
            n_seqs = fasta.count(">")
            if n_seqs == 0:
                log(f"    WARNING: 0 gapped sequences for {chain} {segment}")
            else:
                fpath.write_text(fasta)
                log(f"    -> {n_seqs} sequences")
        except Exception as e:
            log(f"    ERROR: {e}")
        time.sleep(1)

    return gapped_dir


# ---------------------------------------------------------------------------
# Step 3: Build IgBLAST DB + ref_germline structure
# ---------------------------------------------------------------------------

FUNCTIONAL = {"F", "(F)"}


def _parse_imgt_header(header: str) -> tuple[str, str]:
    """Return (gene_name, functionality) from IMGT pipe-delimited header."""
    header = header.lstrip(">").strip()
    if "|" in header:
        parts = header.split("|")
        gene = parts[1].strip() if len(parts) > 1 else parts[0].strip()
        func = parts[3].strip() if len(parts) > 3 else "F"
        return gene, func
    return header.split()[0].strip(), "F"


def _clean_seq(seq: str) -> str:
    return re.sub(r"[.\-]", "", seq).upper()


def _merge_chain_fastas(
    imgtdb_vdj: Path,
    segment: str,
    chains: list[str],
    functional_only: bool = True,
) -> str:
    """Merge and deduplicate FASTA files for a segment across chains."""
    records: list[tuple[str, str]] = []
    seen: set[str] = set()
    n_skipped = 0

    for chain in chains:
        fpath = imgtdb_vdj / f"imgt_human_{chain}_{segment}.fasta"
        if not fpath.exists():
            continue
        gene, func, seqbuf = None, "F", []
        for line in fpath.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if gene is not None:
                    if not functional_only or func in FUNCTIONAL:
                        seq = _clean_seq("".join(seqbuf))
                        if seq and gene not in seen:
                            records.append((gene, seq))
                            seen.add(gene)
                    else:
                        n_skipped += 1
                gene, func = _parse_imgt_header(line)
                seqbuf = []
            else:
                seqbuf.append(line)
        if gene is not None:
            if not functional_only or func in FUNCTIONAL:
                seq = _clean_seq("".join(seqbuf))
                if seq and gene not in seen:
                    records.append((gene, seq))
                    seen.add(gene)
            else:
                n_skipped += 1

    if n_skipped:
        log(f"    (skipped {n_skipped} pseudogene/ORF sequences)")

    lines = []
    for gene, seq in records:
        lines.append(f">{gene}")
        for i in range(0, len(seq), 60):
            lines.append(seq[i : i + 60])
    return "\n".join(lines) + "\n" if lines else ""


def _concat_gapped(gapped_dir: Path, segment: str, chains: list[str]) -> str:
    """Concatenate gapped reference FASTA files."""
    lines = []
    for chain in chains:
        fpath = gapped_dir / "human" / "vdj" / f"imgt_human_{chain}{segment}.fasta"
        if fpath.exists():
            lines.append(fpath.read_text())
    return "\n".join(lines) if lines else ""


def build_databases(
    imgtdb_dir: Path,
    gapped_dir: Path,
    output_dir: Path,
    release: str,
    species_dir: str = "Homo_sapiens",
    locus_dir: str = "IG",
) -> None:
    """Build IgBLAST databases and ref_germline structure."""
    log(f"[3/4] Building IgBLAST databases and references...")

    # Locate binaries
    igblastn = _find_bin("igblastn")
    makeigblastdb = _find_bin("makeigblastdb")
    if not igblastn or not makeigblastdb:
        log("ERROR: igblastn/makeigblastdb not found. Install igblast.")
        sys.exit(1)

    conda = _conda_prefix()
    igblast_share = conda / "share" / "igblast" if conda else None

    # Directory structure
    igblast_db = output_dir / "igblast_db"
    db_dir = igblast_db / "database"
    bin_dir = igblast_db / "bin"
    imgt_root = output_dir / "ref_germline" / "imgt_select" / release / species_dir / locus_dir

    for d in [db_dir, bin_dir, imgt_root]:
        d.mkdir(parents=True, exist_ok=True)

    # Symlinks
    _symlink(igblastn, bin_dir / "igblastn")
    if igblast_share:
        for sub in ["optional_file", "internal_data"]:
            src = igblast_share / sub
            if src.exists():
                _symlink(src, igblast_db / sub)

    # Build per-segment
    segments = {"V": ["IGH", "IGK", "IGL"], "D": ["IGH"], "J": ["IGH", "IGK", "IGL"]}
    db_names = {"V": "imgt_human_ig_v", "D": "imgt_human_ig_d", "J": "imgt_human_ig_j"}

    imgtdb_vdj = imgtdb_dir / "human" / "vdj"
    for segment, chains in segments.items():
        db_name = db_names[segment]

        # Ungapped (for IgBLAST + tigger)
        merged = _merge_chain_fastas(imgtdb_vdj, segment, chains)
        fasta_out = imgt_root / f"{db_name}.fasta"
        fasta_out.write_text(merged)
        n = merged.count(">")
        log(f"    {segment}: {n} sequences -> {fasta_out.name}")

        # IgBLAST DB
        db_out = db_dir / db_name
        subprocess.run(
            [str(makeigblastdb), "-parse_seqids", "-dbtype", "nucl",
             "-in", str(fasta_out), "-out", str(db_out)],
            check=True, capture_output=True,
        )

        # concat_no_dup (same content, for tigger/germlines)
        shutil.copy2(fasta_out, imgt_root / f"concat_no_dup_{segment}.fasta")

        # Gapped concat (for Change-O MakeDb.py)
        gapped_vdj = gapped_dir / "human" / "vdj"
        if gapped_vdj.exists():
            gapped_text = _concat_gapped(gapped_dir, segment, chains)
            if gapped_text.strip():
                (imgt_root / f"concat_gapped_{segment}.fasta").write_text(gapped_text)
                log(f"    {segment}: gapped reference created")

    # C-region DB
    _setup_c_region(db_dir, igblast_share)

    log(f"    IgBLAST DB: {igblast_db}")
    log(f"    References: {imgt_root}")


def _setup_c_region(db_dir: Path, igblast_share: Path | None) -> None:
    """Copy or download ncbi_human_c_genes database."""
    # Try conda igblast share first
    if igblast_share:
        c_src = igblast_share / "database"
        c_files = list(c_src.glob("ncbi_human_c_genes*")) if c_src.exists() else []
        if c_files:
            for cf in c_files:
                shutil.copy2(cf, db_dir / cf.name)
            log(f"    C-region DB: copied from conda ({len(c_files)} files)")
            return

    # Try downloading
    c_url = "https://ftp.ncbi.nlm.nih.gov/blast/executables/igblast/release/database/ncbi_human_c_genes.tar"
    try:
        import tarfile, io
        log("    C-region DB: downloading from NCBI...")
        data = urlopen(c_url, timeout=30).read()
        with tarfile.open(fileobj=io.BytesIO(data)) as tf:
            tf.extractall(path=str(db_dir))
        log("    C-region DB: downloaded and extracted")
    except Exception as e:
        log(f"    WARNING: C-region DB download failed ({e})")


def _symlink(src: Path, dst: Path) -> None:
    if dst.is_symlink() or dst.exists():
        dst.unlink()
    dst.symlink_to(src)


# ---------------------------------------------------------------------------
# Step 4: Create 'latest' symlink
# ---------------------------------------------------------------------------

def create_latest_symlink(output_dir: Path, release: str) -> None:
    """Create latest -> release symlink in ref_germline/imgt_select/."""
    log(f"[4/4] Creating 'latest' symlink -> {release}")
    imgt_select = output_dir / "ref_germline" / "imgt_select"
    latest = imgt_select / "latest"
    target = imgt_select / release

    if not target.exists():
        log(f"    WARNING: {target} does not exist")
        return

    if latest.is_symlink():
        latest.unlink()
    latest.symlink_to(target.name)  # relative symlink
    log(f"    {latest} -> {target.name}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> None:
    root = _package_root()

    parser = argparse.ArgumentParser(
        description="One-command setup: IMGT download + IgBLAST DB + gapped references."
    )
    parser.add_argument("--species", default="human", choices=["human", "mouse"])
    parser.add_argument("--locus", default="IG", choices=["IG", "TR"])
    parser.add_argument("--imgt-release", default=None,
                        help="IMGT release label (auto-detected if omitted)")
    parser.add_argument("--imgtdb", default=str(root / "imgtdb_base"),
                        help="Raw IMGT download directory")
    parser.add_argument("--output", default=str(root / "output"),
                        help="Output directory for IgBLAST DB and references")
    parser.add_argument("--list-versions", action="store_true",
                        help="List downloaded IMGT versions and exit")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    imgtdb = Path(args.imgtdb)
    output = Path(args.output)

    # List versions
    if args.list_versions:
        imgt_select = output / "ref_germline" / "imgt_select"
        if imgt_select.exists():
            for d in sorted(imgt_select.iterdir()):
                if d.is_dir() and not d.is_symlink():
                    marker = " (latest)" if (imgt_select / "latest").is_symlink() and (imgt_select / "latest").resolve() == d.resolve() else ""
                    print(f"  {d.name}{marker}")
        else:
            print("  No versions found. Run setup first.")
        return

    # Detect release
    release = args.imgt_release or fetch_current_release()

    if args.dry_run:
        log(f"[DRY RUN] Would set up:")
        log(f"  Release:  {release}")
        log(f"  IMGT DB:  {imgtdb}")
        log(f"  Output:   {output}")
        return

    log(f"repseq setup — release: {release}")
    log(f"  imgtdb:  {imgtdb}")
    log(f"  output:  {output}")
    log("")

    # Step 1: Download IMGT GeneDB
    version_dir = download_imgt_genedb(imgtdb, release, args.species)

    # Step 2: Download gapped references
    gapped_dir = download_gapped_refs(imgtdb / release, args.species)

    # Step 3: Build IgBLAST DB + ref_germline
    species_dir = "Homo_sapiens" if args.species == "human" else "Mus_musculus"
    build_databases(
        imgtdb_dir=version_dir,
        gapped_dir=gapped_dir,
        output_dir=output,
        release=release,
        species_dir=species_dir,
        locus_dir=args.locus,
    )

    # Step 4: latest symlink
    create_latest_symlink(output, release)

    log(f"\nSetup complete!")
    log(f"  Use imgt_release: \"{release}\" or \"latest\" in pipeline_config.yml")


if __name__ == "__main__":
    main()
