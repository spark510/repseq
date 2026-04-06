#!/usr/bin/env python3
"""Download IMGT germline sequences for IgBLAST database construction.

Downloads nucleotide V/D/J sequences for Homo sapiens IG chains from IMGT GeneDB.
Each release is stored in its own versioned subdirectory:
  <outdir>/<release>/human/vdj/imgt_human_IGH_V.fasta
  <outdir>/<release>/human/vdj/imgt_human_IGK_V.fasta
  ...
  <outdir>/<release>/version.txt

The release label is auto-detected from the IMGT website unless --imgt-release
is specified. Default fallback: IMGT_vquest_release202518-3.

Usage:
    python scripts/fetch_imgt.py -o imgtdb_base
    python scripts/fetch_imgt.py -o imgtdb_base --imgt-release IMGT_vquest_release202518-3
    python scripts/fetch_imgt.py -o imgtdb_base --list-versions
"""
from __future__ import annotations

import argparse
import re
import sys
import time
from pathlib import Path
from urllib.request import urlopen, Request
from urllib.error import URLError

DEFAULT_RELEASE = "IMGT_vquest_release202518-3"
IMGT_RELEASE_URL = "https://www.imgt.org/vquest/refseqh.html"

# IMGT GeneDB query URL
# query=7.2+<label> fetches nucleotide sequences for all genes of that label
IMGT_BASE = "https://www.imgt.org/genedb/GENElect"

# Map: (chain, segment) → IMGT gene label
# Labels from IMGT GeneDB nomenclature
QUERIES: dict[tuple[str, str], str] = {
    ("IGH", "V"): "IGHV",
    ("IGH", "D"): "IGHD",
    ("IGH", "J"): "IGHJ",
    ("IGK", "V"): "IGKV",
    ("IGK", "J"): "IGKJ",
    ("IGL", "V"): "IGLV",
    ("IGL", "J"): "IGLJ",
}


def fetch_current_release() -> str:
    """Auto-detect current IMGT release label from the IMGT website.

    Scrapes https://www.imgt.org/vquest/refseqh.html for a pattern like
    'release 202612-4' and returns 'IMGT_vquest_release202612-4'.
    Falls back to DEFAULT_RELEASE on failure.
    """
    try:
        req = Request(IMGT_RELEASE_URL, headers={"User-Agent": "Mozilla/5.0 (compatible; repseq/1.0)"})
        with urlopen(req, timeout=15) as resp:
            html = resp.read().decode("utf-8", errors="replace")
        m = re.search(r"release[\s_]*(\d{6}-\d+)", html, re.IGNORECASE)
        if m:
            label = f"IMGT_vquest_release{m.group(1)}"
            print(f"  Auto-detected IMGT release: {label}")
            return label
    except Exception as e:
        print(f"  WARNING: could not detect IMGT release ({e}), using default: {DEFAULT_RELEASE}", file=sys.stderr)
    return DEFAULT_RELEASE


def list_versions(outdir: str) -> None:
    """List all downloaded IMGT versions in outdir."""
    out = Path(outdir)
    versions = sorted(
        d.name for d in out.iterdir()
        if d.is_dir() and (d / "version.txt").exists()
    ) if out.exists() else []
    if versions:
        print(f"Available versions in {outdir}:")
        for v in versions:
            vfile = out / v / "version.txt"
            fetch_date = ""
            for line in vfile.read_text().splitlines():
                if line.startswith("fetch_date="):
                    fetch_date = line.split("=", 1)[1]
            print(f"  {v}  (fetched: {fetch_date})")
    else:
        print(f"No versions found in {outdir}")


def _build_url(gene_label: str, species: str = "Homo sapiens") -> str:
    """Build the IMGT GeneDB URL for a given gene label and species."""
    from urllib.parse import urlencode
    params = urlencode({
        "query": f"7.2+{gene_label}",
        "species": species,
    })
    return f"{IMGT_BASE}?{params}"


def _fetch_html(url: str, retries: int = 3, delay: float = 2.0) -> str:
    """Fetch URL content as text with retries."""
    headers = {
        "User-Agent": (
            "Mozilla/5.0 (compatible; repseq/1.0; "
            "+https://github.com/repseq)"
        )
    }
    req = Request(url, headers=headers)
    for attempt in range(retries):
        try:
            with urlopen(req, timeout=60) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except URLError as e:
            if attempt < retries - 1:
                print(f"  Retry {attempt + 1}/{retries} for {url}: {e}", file=sys.stderr)
                time.sleep(delay)
            else:
                raise
    return ""


def _extract_fasta(html: str) -> str:
    """Extract FASTA content from IMGT GeneDB HTML response.

    IMGT returns FASTA sequences in the second <pre> block.
    Headers use pipe-delimited format: >accession|gene|species|...
    The gene name (field 2) matches IG[HKL][VDJ] or TR[ABGD][VDJ].
    """
    # IMGT gene name pattern — matches field 2 of the pipe-delimited header
    # e.g. >X97051|IGHD1-1*01|Homo sapiens|...
    gene_in_header_re = re.compile(r"\|(IG[HKL]|TR[ABGD])[VDJ]")

    def _parse_pre_block(content: str) -> list[str]:
        """Extract FASTA lines from a stripped <pre> block."""
        content = re.sub(r"<[^>]+>", "", content)
        content = content.replace("&gt;", ">").replace("&lt;", "<").replace("&amp;", "&")
        fasta_lines = []
        in_fasta = False
        for line in content.splitlines():
            line = line.strip()
            if not line:
                continue
            if line.startswith(">") and gene_in_header_re.search(line):
                in_fasta = True
                fasta_lines.append(line)
            elif in_fasta and re.match(r"^[ACGTNacgtn]+$", line):
                fasta_lines.append(line)
            elif in_fasta and line.startswith(">"):
                # Next header without gene pattern — stop
                in_fasta = False
        return fasta_lines

    # Try all <pre> blocks; IMGT puts sequences in the second one
    pre_blocks = re.findall(r"<pre[^>]*>(.*?)</pre>", html, re.DOTALL | re.IGNORECASE)
    for block in pre_blocks:
        fasta_lines = _parse_pre_block(block)
        if fasta_lines:
            return "\n".join(fasta_lines) + "\n"

    # Fallback: scan all lines (e.g. plain-text response)
    fasta_lines = []
    in_fasta = False
    for line in html.split("\n"):
        clean = re.sub(r"<[^>]+>", "", line).strip()
        if clean.startswith(">") and gene_in_header_re.search(clean):
            in_fasta = True
            fasta_lines.append(clean)
        elif in_fasta and re.match(r"^[ACGTNacgtn]+$", clean):
            fasta_lines.append(clean)
        elif in_fasta and clean.startswith(">"):
            in_fasta = False
    return "\n".join(fasta_lines) + "\n" if fasta_lines else ""


def fetch_gene_fasta(gene_label: str, species: str = "Homo sapiens") -> str:
    """Fetch FASTA sequences for a gene label from IMGT GeneDB."""
    url = _build_url(gene_label, species)
    print(f"  Fetching {gene_label} from IMGT GeneDB...")
    html = _fetch_html(url)
    fasta = _extract_fasta(html)
    n_seqs = fasta.count(">")
    print(f"  → {n_seqs} sequences")
    return fasta


def run(
    outdir: str,
    species_name: str = "Homo sapiens",
    locus: str = "IG",
    imgt_release: str | None = None,
) -> None:
    import datetime

    # Resolve release label: CLI arg > auto-detect from IMGT website > default
    if imgt_release:
        release_label = imgt_release
    else:
        print("Detecting current IMGT release...")
        release_label = fetch_current_release()

    out = Path(outdir)
    vdj_dir = out / release_label / "human" / "vdj"
    vdj_dir.mkdir(parents=True, exist_ok=True)

    print(f"Release: {release_label}")
    print(f"Output:  {vdj_dir}\n")

    errors = []
    for (chain, segment), gene_label in QUERIES.items():
        if not chain.startswith(locus):
            continue
        fname = vdj_dir / f"imgt_human_{chain}_{segment}.fasta"
        print(f"[{chain} {segment}] {gene_label}")
        try:
            fasta = fetch_gene_fasta(gene_label, species=species_name)
            if not fasta.strip():
                print(f"  WARNING: empty response for {gene_label}", file=sys.stderr)
                errors.append(gene_label)
            else:
                fname.write_text(fasta)
                print(f"  Saved → {fname}")
        except Exception as exc:
            print(f"  ERROR: {exc}", file=sys.stderr)
            errors.append(gene_label)
        time.sleep(1.0)  # be polite to IMGT server

    if errors:
        print(f"\nWARNING: Failed to fetch: {', '.join(errors)}", file=sys.stderr)
        sys.exit(1)

    # Save version metadata inside the versioned directory
    fetch_date = datetime.date.today().isoformat()
    version_file = out / release_label / "version.txt"
    version_file.write_text(
        f"release={release_label}\n"
        f"fetch_date={fetch_date}\n"
        f"species={species_name}\n"
        f"locus={locus}\n"
    )
    print(f"\nVersion info saved → {version_file}")
    print(f"Done.")


def main() -> None:
    p = argparse.ArgumentParser(description="Download IMGT germline sequences.")
    p.add_argument("-o", "--outdir", default="imgtdb_base",
                   help="Output base directory (default: imgtdb_base). "
                        "FASTAs are saved under <outdir>/<release>/human/vdj/")
    p.add_argument("--species", default="Homo sapiens",
                   help="Species name for IMGT query (default: 'Homo sapiens')")
    p.add_argument("--locus", default="IG",
                   help="Locus prefix: IG or TR (default: IG)")
    p.add_argument("--imgt-release",
                   help="IMGT release label (e.g. IMGT_vquest_release202518-3). "
                        "If omitted, auto-detected from IMGT website.")
    p.add_argument("--list-versions", action="store_true",
                   help="List downloaded versions in outdir and exit.")
    args = p.parse_args()

    if args.list_versions:
        list_versions(args.outdir)
        return

    run(args.outdir, species_name=args.species, locus=args.locus,
        imgt_release=args.imgt_release)


if __name__ == "__main__":
    main()
