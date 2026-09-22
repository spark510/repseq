#!/usr/bin/env python3
"""One-command setup for repseq BCR/TCR pipeline.

Downloads one IMGT/V-QUEST reference release, writes both the IMGT-gapped
FASTAs (required by Change-O) and their ungapped form (required by IgBLAST),
builds the IgBLAST databases, and creates a 'latest' symlink.

Any release IMGT still publishes can be installed, not just the newest one:
the current release comes from /download/V-QUEST/, older ones from
/download/V-QUEST/archives/.

Usage:
    python -m repseq.cli.setup
    python -m repseq.cli.setup --species human --locus IG
    python -m repseq.cli.setup --imgt-release 202518-3
    python -m repseq.cli.setup --list-releases      # downloadable from IMGT
    python -m repseq.cli.setup --list-versions      # already installed here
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

IMGT_VQUEST_BASE = "https://www.imgt.org/download/V-QUEST"
IMGT_RELEASE_TXT_URL = f"{IMGT_VQUEST_BASE}/IMGT_vquest_release.txt"
IMGT_CURRENT_ZIP_URL = f"{IMGT_VQUEST_BASE}/IMGT_V-QUEST_reference_directory.zip"
IMGT_ARCHIVE_INDEX_URL = f"{IMGT_VQUEST_BASE}/archives/"

RELEASE_PREFIX = "IMGT_vquest_release"

SPECIES_MAP = {"human": "Homo_sapiens", "mouse": "Mus_musculus"}

# Chains that make up each segment, per locus. V-QUEST reference directory
# files are named <chain><segment>.fasta (IGHV.fasta, TRBD.fasta, ...).
LOCUS_CHAINS: dict[str, dict[str, list[str]]] = {
    "IG": {"V": ["IGH", "IGK", "IGL"], "D": ["IGH"], "J": ["IGH", "IGK", "IGL"]},
    "TR": {"V": ["TRA", "TRB", "TRG", "TRD"], "D": ["TRB", "TRD"],
           "J": ["TRA", "TRB", "TRG", "TRD"]},
}


def _http_get(url: str, timeout: int = 180) -> bytes:
    req = Request(url, headers={"User-Agent": "repseq-setup/1.0"})
    return urlopen(req, timeout=timeout).read()


def release_code(release: str) -> str:
    """'IMGT_vquest_release202518-3' or '202518-3' -> '202518-3'."""
    r = release.strip()
    return r[len(RELEASE_PREFIX):] if r.startswith(RELEASE_PREFIX) else r


def release_label(code: str) -> str:
    """'202518-3' -> 'IMGT_vquest_release202518-3'."""
    return f"{RELEASE_PREFIX}{release_code(code)}"


def fetch_current_release() -> str:
    """Current IMGT/V-QUEST release label, read from IMGT_vquest_release.txt.

    That file is the release string IMGT itself publishes next to the
    reference directory (e.g. '202631-1 (27 July 2026)'), so it is the
    authoritative label for the non-archived zip.
    """
    log("[*] Detecting current IMGT release...")
    try:
        text = _http_get(IMGT_RELEASE_TXT_URL, timeout=30).decode("utf-8", "replace")
        m = re.search(r"(\d{6}-\d+)", text)
        if m:
            label = release_label(m.group(1))
            log(f"    Current release: {label}")
            return label
        log(f"    WARNING: unexpected release file content: {text.strip()[:80]!r}")
    except Exception as e:
        log(f"    WARNING: could not detect release ({e})")
    raise SystemExit(
        "ERROR: could not determine the current IMGT release.\n"
        "       Pass one explicitly, e.g. --imgt-release 202518-3, or check "
        f"{IMGT_RELEASE_TXT_URL}"
    )


def list_archived_releases() -> list[str]:
    """Release codes available under /download/V-QUEST/archives/, oldest first."""
    html = _http_get(IMGT_ARCHIVE_INDEX_URL, timeout=60).decode("utf-8", "replace")
    codes = set(re.findall(rf"{RELEASE_PREFIX}(\d{{6}}-\d+)\.zip", html))
    return sorted(codes)


# ---------------------------------------------------------------------------
# Step 1+2: Download the IMGT/V-QUEST reference directory (gapped + ungapped)
# ---------------------------------------------------------------------------

def _reference_directory_zip(release: str) -> tuple[bytes, str | None]:
    """Fetch the V-QUEST reference directory zip for `release`.

    Returns (inner_zip_bytes, label_from_archive). Archived releases ship as a
    zip-in-a-zip that also carries IMGT_vquest_release.txt, which is what lets
    the download be verified against the requested release; the current release
    is served flat and has no such file, so the label comes back None.
    """
    import io, zipfile

    code = release_code(release)
    current = release_code(fetch_current_release())

    if code == current:
        log(f"    Source: {IMGT_CURRENT_ZIP_URL}")
        return _http_get(IMGT_CURRENT_ZIP_URL), None

    url = f"{IMGT_ARCHIVE_INDEX_URL}{RELEASE_PREFIX}{code}.zip"
    log(f"    Source: {url}")
    try:
        outer_bytes = _http_get(url)
    except URLError as e:
        available = ", ".join(list_archived_releases()[-8:])
        raise SystemExit(
            f"ERROR: release {code} is not available in the IMGT archive ({e}).\n"
            f"       Current release: {current}\n"
            f"       Most recent archived: {available}\n"
            f"       Full list: python -m repseq.cli.setup --list-releases"
        ) from e

    outer = zipfile.ZipFile(io.BytesIO(outer_bytes))
    names = outer.namelist()
    inner_name = next(
        (n for n in names if n.endswith("IMGT_V-QUEST_reference_directory.zip")), None
    )
    if inner_name is None:
        raise SystemExit(
            f"ERROR: {url} does not contain IMGT_V-QUEST_reference_directory.zip "
            f"(entries: {names[:5]})"
        )

    label = None
    label_name = next((n for n in names if n.endswith("IMGT_vquest_release.txt")), None)
    if label_name:
        label = outer.read(label_name).decode("utf-8", "replace").strip()

    return outer.read(inner_name), label


def download_reference_directory(
    outdir: Path,
    release: str,
    species: str = "human",
    locus: str = "IG",
) -> Path:
    """Download one IMGT release and write both gapped and ungapped FASTAs.

    The V-QUEST reference directory is IMGT-gapped, so a single download yields
    both forms: the gapped file is kept verbatim for Change-O, and the ungapped
    one is derived by dropping the '.' spacers for the IgBLAST search DB.
    """
    import io, zipfile

    code = release_code(release)
    label = release_label(code)
    species_dir = SPECIES_MAP.get(species, species)
    chains_by_segment = LOCUS_CHAINS.get(locus)
    if chains_by_segment is None:
        raise SystemExit(f"ERROR: unsupported locus {locus!r}")

    version_dir = outdir / label / "human" / "vdj"
    version_dir.mkdir(parents=True, exist_ok=True)

    log(f"[1/3] Downloading IMGT/V-QUEST reference directory ({label})...")
    inner_bytes, archive_label = _reference_directory_zip(label)

    if archive_label:
        # Guard against the failure this replaces: the old GENE-DB fetch had no
        # release parameter, so any --imgt-release value simply became a
        # directory name over whatever was current that day.
        if release_code(archive_label.split()[0]) != code:
            raise SystemExit(
                f"ERROR: archive for {code} reports release {archive_label!r}. "
                "Refusing to write a mislabelled reference set."
            )
        log(f"    Verified release: {archive_label}")

    zf = zipfile.ZipFile(io.BytesIO(inner_bytes))
    n_total = 0
    for segment, chains in chains_by_segment.items():
        for chain in chains:
            member = (
                f"IMGT_V-QUEST_reference_directory/{species_dir}/{locus}/"
                f"{chain}{segment}.fasta"
            )
            try:
                text = zf.read(member).decode("utf-8", "replace")
            except KeyError:
                log(f"    WARNING: {member} absent from the archive, skipping")
                continue

            gapped_path = version_dir / f"imgt_human_{chain}_{segment}_gapped.fasta"
            gapped_path.write_text(text)
            ungapped_path = version_dir / f"imgt_human_{chain}_{segment}.fasta"
            ungapped_path.write_text(_degap(text))

            n = text.count(">")
            n_total += n
            log(f"    {chain} {segment}: {n} sequences (gapped + ungapped)")

    if n_total == 0:
        raise SystemExit(
            f"ERROR: no {locus} sequences extracted for {species_dir}. "
            "Check --species/--locus against the archive contents."
        )

    from datetime import date
    vf = outdir / label / "version.txt"
    # IG and TR are installed by separate runs into the same release dir, so
    # accumulate the locus list rather than letting the second run erase the
    # first one's record.
    loci = {locus}
    species_seen = {species_dir}
    if vf.is_file():
        for line in vf.read_text().splitlines():
            k, _, v = line.partition("=")
            if k.strip() == "locus":
                loci.update(x for x in v.replace(",", " ").split() if x)
            elif k.strip() == "species":
                species_seen.update(x for x in v.replace(",", " ").split() if x)
    vf.write_text(
        f"release={label}\n"
        f"fetch_date={date.today().isoformat()}\n"
        f"species={','.join(sorted(species_seen))}\n"
        f"locus={','.join(sorted(loci))}\n"
        f"source={'archive' if archive_label else 'current'}\n"
    )
    return outdir / label


def _degap(fasta_text: str) -> str:
    """Strip IMGT gap characters from sequence lines, leaving headers intact."""
    out: list[str] = []
    for line in fasta_text.splitlines():
        out.append(line if line.startswith(">") else re.sub(r"[.\-]", "", line))
    return "\n".join(out) + "\n"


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


def _clean_seq(seq: str, gapped: bool = False) -> str:
    """Normalise a sequence, keeping IMGT '.' spacers when gapped=True.

    Change-O needs those spacers to line up D/J junctions against the IMGT
    numbering; stripping them makes MakeDb.py reject every sequence with
    "Junction does not match V or J". IgBLAST, conversely, must get them
    removed.
    """
    pattern = r"[\-]" if gapped else r"[.\-]"
    return re.sub(pattern, "", seq).upper()


def _merge_chain_fastas(
    imgtdb_vdj: Path,
    segment: str,
    chains: list[str],
    functional_only: bool = True,
    gapped: bool = False,
) -> str:
    """Merge and deduplicate FASTA files for a segment across chains."""
    records: list[tuple[str, str]] = []
    seen: set[str] = set()
    n_skipped = 0

    suffix = "_gapped" if gapped else ""
    for chain in chains:
        fpath = imgtdb_vdj / f"imgt_human_{chain}_{segment}{suffix}.fasta"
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
                        seq = _clean_seq("".join(seqbuf), gapped=gapped)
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
                seq = _clean_seq("".join(seqbuf), gapped=gapped)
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


def build_databases(
    imgtdb_dir: Path,
    output_dir: Path,
    release: str,
    species_dir: str = "Homo_sapiens",
    locus_dir: str = "IG",
    skip_c_region: bool = False,
) -> None:
    """Build IgBLAST databases and ref_germline structure."""
    log(f"[2/3] Building IgBLAST databases and references...")

    # Locate binaries
    igblastn = _find_bin("igblastn")
    makeigblastdb = _find_bin("makeigblastdb")
    if not igblastn or not makeigblastdb:
        log("ERROR: igblastn/makeigblastdb not found. Install igblast.")
        sys.exit(1)

    conda = _conda_prefix()
    igblast_share = conda / "share" / "igblast" if conda else None

    # Directory structure. igblast_db is named per release -- it used to be a
    # single "igblast_db" folder shared by every release, so installing a new
    # one silently overwrote the V/D/J BLAST databases a config pinned to an
    # older release was still using, while its ref_germline (already
    # release-namespaced) stayed put. That desync is exactly what produces a
    # germline that no longer matches its own sequence_alignment. See
    # create_igblast_latest_symlink for the "latest" alias this still allows.
    igblast_db = output_dir / f"igblast_db_{release_code(release)}"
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

    # Build per-segment. The chain list follows the locus, so --locus TR no
    # longer silently builds an IG database.
    segments = LOCUS_CHAINS[locus_dir]
    prefix = f"imgt_human_{locus_dir.lower()}"
    db_names = {seg: f"{prefix}_{seg.lower()}" for seg in segments}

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

        # Gapped concat (for Change-O MakeDb.py), from the *_gapped.fasta files
        # written alongside the ungapped ones by download_reference_directory().
        gapped_text = _merge_chain_fastas(imgtdb_vdj, segment, chains, gapped=True)
        if gapped_text.strip():
            (imgt_root / f"concat_gapped_{segment}.fasta").write_text(gapped_text)
            log(f"    {segment}: {gapped_text.count('>')} gapped sequences "
                f"-> concat_gapped_{segment}.fasta")
        else:
            log(f"    WARNING: no gapped sequences for {segment}; "
                "Change-O MakeDb.py will fail")

    # C-region DB (used by isotype assignment). Required by default: a
    # failure here otherwise resurfaces much later as an opaque "BLAST DB
    # not found" in the isotype step. Pass skip_c_region=True (CLI:
    # --skip-c-region) if isotype calling isn't needed for this setup.
    if skip_c_region:
        log("    C-region DB: skipped (--skip-c-region); isotype assignment "
            "will not work until this is installed.")
    else:
        _setup_c_region(db_dir, igblast_share)

    log(f"    IgBLAST DB: {igblast_db}")
    log(f"    References: {imgt_root}")


class CRegionSetupError(RuntimeError):
    """The C-region (isotype) BLAST DB could not be installed."""


def _setup_c_region(db_dir: Path, igblast_share: Path | None) -> None:
    """Copy or download ncbi_human_c_genes database.

    Raises:
        CRegionSetupError: neither the conda copy nor the NCBI download
            produced a usable BLAST DB. Letting this be silent here means
            the isotype step fails much later with an opaque "BLAST DB not
            found", far from the actual cause.
    """
    # Try conda igblast share first
    if igblast_share:
        c_src = igblast_share / "database"
        c_files = list(c_src.glob("ncbi_human_c_genes*")) if c_src.exists() else []
        if c_files:
            for cf in c_files:
                shutil.copy2(cf, db_dir / cf.name)
            log(f"    C-region DB: copied from conda ({len(c_files)} files)")
            return

    # Fall back to downloading from NCBI
    import tarfile, io
    c_url = "https://ftp.ncbi.nlm.nih.gov/blast/executables/igblast/release/database/ncbi_human_c_genes.tar"
    log("    C-region DB: downloading from NCBI...")
    try:
        data = urlopen(c_url, timeout=30).read()
        with tarfile.open(fileobj=io.BytesIO(data)) as tf:
            tf.extractall(path=str(db_dir))
    except (URLError, OSError, tarfile.TarError) as e:
        raise CRegionSetupError(f"C-region DB download/extract failed: {e}") from e

    installed = list(db_dir.glob("ncbi_human_c_genes*"))
    if not installed:
        raise CRegionSetupError(
            "C-region DB download reported success but no "
            "ncbi_human_c_genes* files exist in the database directory "
            "afterwards -- the archive layout may have changed.")
    log(f"    C-region DB: downloaded and extracted ({len(installed)} files)")


def _symlink(src: Path, dst: Path) -> None:
    if dst.is_symlink() or dst.exists():
        dst.unlink()
    dst.symlink_to(src)


# ---------------------------------------------------------------------------
# Step 4: Create 'latest' symlink
# ---------------------------------------------------------------------------

def release_sort_key(release: str) -> tuple[int, int]:
    """Order releases by their IMGT code, e.g. 202518-3 -> (202518, 3).

    Unrecognised names sort below every real release so a stray directory
    cannot win the 'latest' symlink.
    """
    m = re.match(r"(\d{6})-(\d+)$", release_code(release))
    return (int(m.group(1)), int(m.group(2))) if m else (-1, -1)


def installed_releases(output_dir: Path) -> list[str]:
    """Release directories under ref_germline/imgt_select/, oldest first."""
    imgt_select = output_dir / "ref_germline" / "imgt_select"
    if not imgt_select.is_dir():
        return []
    names = [
        d.name for d in imgt_select.iterdir()
        if d.is_dir() and not d.is_symlink() and release_sort_key(d.name) != (-1, -1)
    ]
    return sorted(names, key=release_sort_key)


def create_latest_symlink(output_dir: Path, release: str) -> None:
    """Point 'latest' at the newest installed release.

    It tracks the highest release code present, not whichever run happened to
    finish last: installing an archived release after a current one used to
    drag 'latest' backwards onto the older set, which is the opposite of what
    the name promises.
    """
    imgt_select = output_dir / "ref_germline" / "imgt_select"
    installed = installed_releases(output_dir)
    if not installed:
        log("[3/3] WARNING: no installed releases found; 'latest' not created")
        return

    newest = installed[-1]
    log(f"[3/3] Pointing 'latest' at the newest installed release -> {newest}")
    if release_sort_key(release) < release_sort_key(newest):
        log(f"    (just installed {release}, which is older than {newest})")

    latest = imgt_select / "latest"
    if latest.is_symlink() or latest.exists():
        latest.unlink()
    latest.symlink_to(newest)  # relative symlink
    log(f"    {latest} -> {newest}")


def create_igblast_latest_symlink(output_dir: Path) -> None:
    """Point 'igblast_db_latest' at the newest installed igblast_db_<release>.

    Mirrors create_latest_symlink for the per-release igblast_db_* directories
    build_databases now writes. A pipeline_config can pin a specific release
    via igblast_dirname: "igblast_db_<release>" for reproducibility, or track
    whichever is newest via igblast_dirname: "igblast_db_latest" -- neither
    ever overwrites another release's BLAST database the way the old shared
    "igblast_db" folder did.
    """
    candidates = [
        d for d in output_dir.glob("igblast_db_*")
        if d.is_dir() and not d.is_symlink() and d.name != "igblast_db_latest"
        and release_sort_key(d.name[len("igblast_db_"):]) != (-1, -1)
    ]
    if not candidates:
        return
    newest = max(candidates, key=lambda d: release_sort_key(d.name[len("igblast_db_"):]))

    latest = output_dir / "igblast_db_latest"
    if latest.is_symlink() or latest.exists():
        latest.unlink()
    latest.symlink_to(newest.name)  # relative symlink
    log(f"    {latest} -> {newest.name}")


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
    parser.add_argument("--imgt-release", default=None, metavar="RELEASE",
                        help="IMGT release to install, e.g. 202518-3 (default: "
                             "the current release). Archived releases are "
                             "fetched from IMGT; see --list-releases")
    parser.add_argument("--imgtdb", default=str(root / "imgtdb_base"),
                        help="Raw IMGT download directory")
    parser.add_argument("--output", default=str(root / "output"),
                        help="Output directory for IgBLAST DB and references")
    parser.add_argument("--list-versions", action="store_true",
                        help="List locally installed IMGT releases and exit")
    parser.add_argument("--list-releases", action="store_true",
                        help="List IMGT releases available for download and exit")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--skip-c-region", action="store_true",
                        help="Skip the C-region (isotype) BLAST DB instead of "
                             "aborting setup if it can't be installed. Isotype "
                             "assignment will not work until it's installed later.")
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

    if args.list_releases:
        current = release_code(fetch_current_release())
        print(f"  {current}  (current)")
        for code in reversed(list_archived_releases()):
            if code != current:
                print(f"  {code}")
        return

    # Detect release
    release = release_label(args.imgt_release) if args.imgt_release \
        else fetch_current_release()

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

    # Step 1: Download the release (writes gapped + ungapped side by side)
    version_dir = download_reference_directory(imgtdb, release, args.species, args.locus)

    # Step 2: Build IgBLAST DB + ref_germline
    build_databases(
        imgtdb_dir=version_dir,
        output_dir=output,
        release=release,
        species_dir=SPECIES_MAP.get(args.species, args.species),
        locus_dir=args.locus,
        skip_c_region=args.skip_c_region,
    )

    # Step 3: latest symlinks (ref_germline release, and its igblast_db_*)
    create_latest_symlink(output, release)
    create_igblast_latest_symlink(output)

    log(f"\nSetup complete!")
    log(f"  Use imgt_release: \"{release}\" or \"latest\" in pipeline_config.yml")
    log(f"  Use igblast_dirname: \"igblast_db_{release_code(release)}\" or "
        f"\"igblast_db_latest\" in pipeline_config.yml")


if __name__ == "__main__":
    main()
