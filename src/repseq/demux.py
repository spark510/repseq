#!/usr/bin/env python3
"""Demultiplexing support for multiplexed single-cell BCR/TCR data.

Handles barcode-to-subject mapping from various demux tools:
- souporcell (clusters.tsv): barcode, status, cluster, ...
- vireo (donor_ids.tsv): cell, donor_id, prob_max, ...
- hashtag (custom): barcode, subject_id, ...

Usage in samplesheet:
    sample_id,filename,subject_id,demux_file,demux_format,...
    VDJ5,contigs.fasta,multi,/data/clusters.tsv,souporcell,...
"""

from __future__ import annotations

import csv
import logging
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd

log = logging.getLogger("repseq")


# ---------------------------------------------------------------------------
# Demux file parsers
# ---------------------------------------------------------------------------

def parse_souporcell(path: str | Path) -> pd.DataFrame:
    """Parse souporcell clusters.tsv / best_cluster.tsv.

    Expected columns: barcode, status, assignment (or cluster),
    log_prob_singleton, log_prob_doublet, ...
    Returns: DataFrame with columns [barcode, subject_id, status]

    souporcell's own output names the donor column ``assignment``; ``cluster``
    is accepted as an alias for hand-made files. Getting this wrong is not a
    loud failure — auto-detection falls through to the generic hashtag parser,
    which ignores ``status`` and so keeps doublets, whose assignment is the
    literal string ``"donorA/donorB"``.
    """
    df = pd.read_csv(path, sep="\t")
    col_subj = next((c for c in ("assignment", "cluster") if c in df.columns), None)
    if "barcode" not in df.columns or "status" not in df.columns or col_subj is None:
        missing = {"barcode", "status"} - set(df.columns)
        if col_subj is None:
            missing.add("assignment/cluster")
        raise ValueError(f"souporcell file missing columns: {sorted(missing)}")

    subj_raw = df[col_subj]
    subj_str = subj_raw.astype(str).str.strip()
    # A missing assignment must not become the literal subject "nan" -- exclude
    # it regardless of what the tool's own status column says, rather than
    # trusting an internally inconsistent "singlet" + no donor row.
    missing_subj = subj_raw.isna() | subj_str.eq("") | subj_str.str.lower().eq("nan")
    out = pd.DataFrame({
        "barcode": df["barcode"],
        "subject_id": subj_str,
        "status": df["status"].astype(str).str.lower().mask(missing_subj, "unassigned"),
    })
    # Only keep singlets (assigned to a single donor). Doublets carry a
    # composite "A/B" assignment and must never become a subject of their own.
    singlets = out[out["status"] == "singlet"].copy()
    log.info("  souporcell: %d total, %d singlets (%d dropped), %d donors",
             len(out), len(singlets), len(out) - len(singlets),
             singlets["subject_id"].nunique())
    return singlets


def parse_vireo(path: str | Path) -> pd.DataFrame:
    """Parse vireo donor_ids.tsv.

    Expected columns: cell, donor_id, prob_max, prob_doublet, n_vars, best_singlet, best_doublet
    Returns: DataFrame with columns [barcode, subject_id, status]
    """
    df = pd.read_csv(path, sep="\t")
    if "cell" not in df.columns and "barcode" not in df.columns:
        raise ValueError(
            f"vireo file {path} has neither a 'cell' nor a 'barcode' column; "
            f"has: {list(df.columns)}")
    if "donor_id" not in df.columns and "best_singlet" not in df.columns:
        raise ValueError(
            f"vireo file {path} has neither a 'donor_id' nor a 'best_singlet' "
            f"column; has: {list(df.columns)}")
    col_cell = "cell" if "cell" in df.columns else "barcode"
    col_donor = "donor_id" if "donor_id" in df.columns else "best_singlet"

    donor_raw = df[col_donor]
    donor_str = donor_raw.astype(str).str.strip()
    # A NaN donor_id (vireo leaves it blank for some unassigned cells) must not
    # become the literal subject "nan" -- exclude it like a real "unassigned",
    # rather than `x not in (...)` silently taking the NaN != "doublet"/
    # "unassigned" comparison as "singlet".
    missing = donor_raw.isna() | donor_str.eq("") | donor_str.str.lower().eq("nan")
    status = donor_str.where(donor_str.isin(["doublet", "unassigned"]), "singlet")
    status = status.mask(missing, "unassigned")

    out = pd.DataFrame({"barcode": df[col_cell], "subject_id": donor_str, "status": status})
    singlets = out[out["status"] == "singlet"].copy()
    log.info("  vireo: %d total, %d singlets, %d donors",
             len(out), len(singlets), singlets["subject_id"].nunique())
    return singlets


def parse_hashtag(path: str | Path) -> pd.DataFrame:
    """Parse hashtag/HTO classification file.

    Flexible: auto-detects columns. Looks for barcode + subject/classification column.
    Returns: DataFrame with columns [barcode, subject_id, status]
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"demux file not found: {path}")

    # Try TSV first, then CSV; keep each attempt's failure reason instead of
    # discarding it, so "wrong delimiter" and "permission denied" don't both
    # collapse into the same generic message.
    df = None
    errors: list[str] = []
    for sep in ["\t", ","]:
        try:
            candidate = pd.read_csv(path, sep=sep)
        except (OSError, UnicodeError, pd.errors.ParserError) as exc:
            errors.append(f"{sep!r}: {exc}")
            continue
        if len(candidate.columns) >= 2:
            df = candidate
            break
        errors.append(f"{sep!r}: only {len(candidate.columns)} column(s)")
    if df is None:
        raise ValueError(
            f"Could not parse {path} as TSV or CSV: {'; '.join(errors)}"
        )

    # Auto-detect columns
    barcode_col = None
    subject_col = None
    for c in df.columns:
        cl = c.lower()
        if cl in ("barcode", "cell", "cell_barcode"):
            barcode_col = c
        elif cl in ("subject_id", "donor_id", "classification", "hto_classification",
                     "hash_id", "donor", "cluster", "assignment"):
            subject_col = c

    if not barcode_col or not subject_col:
        raise ValueError(
            f"Cannot auto-detect columns in {path}. "
            f"Columns: {list(df.columns)}. "
            "Need a barcode column and a subject/classification column."
        )

    out = pd.DataFrame({
        "barcode": df[barcode_col],
        "subject_id": df[subject_col].astype(str),
        "status": "singlet",
    })
    # Filter out doublets/negatives
    exclude = {"doublet", "negative", "unassigned", "nan", ""}
    singlets = out[~out["subject_id"].str.lower().isin(exclude)].copy()
    log.info("  hashtag: %d total, %d assigned, %d subjects",
             len(out), len(singlets), singlets["subject_id"].nunique())
    return singlets


# Format registry
DEMUX_PARSERS = {
    "souporcell": parse_souporcell,
    "vireo": parse_vireo,
    "hashtag": parse_hashtag,
    "auto": None,  # auto-detect
}


def parse_demux_file(path: str | Path, fmt: str = "auto") -> pd.DataFrame:
    """Parse a demux file. Auto-detects format if fmt='auto'.

    Returns: DataFrame with columns [barcode, subject_id, status]
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Demux file not found: {path}")

    if fmt != "auto" and fmt in DEMUX_PARSERS:
        return DEMUX_PARSERS[fmt](path)

    # Auto-detect
    header = path.read_text().splitlines()[0] if path.stat().st_size > 0 else ""
    if "status" in header and ("assignment" in header or "cluster" in header):
        log.info("  Auto-detected format: souporcell")
        return parse_souporcell(path)
    elif "donor_id" in header or "best_singlet" in header:
        log.info("  Auto-detected format: vireo")
        return parse_vireo(path)
    else:
        log.info("  Auto-detected format: hashtag/generic")
        return parse_hashtag(path)


# ---------------------------------------------------------------------------
# Locating a demux file for a sample
# ---------------------------------------------------------------------------

# Sequencing-core layout: a run directory holds the per-sample Cell Ranger
# output next to one shared demultiplexing directory.
#   <run>/01_Singlecell/02_cellranger/AQP4_Fz_VDJ6_BCR/outs/filtered_contig.fasta
#   <run>/01_Singlecell/05_demultiplexing/AQP4_Fz_GEX6_GEX.best_cluster.tsv
#   <run>/02_count/NMO_AQP4_GEM1-1_VDJ/outs/filtered_contig.fasta
#   <run>/05_demultiplexing/NMO_AQP4_GEM1-1_GEX.best_cluster.tsv
# The nesting depth differs between runs, so search upward rather than assuming.
DEMUX_DIR_NAME = "05_demultiplexing"

# Explicit suffixes, not a glob: the same directory also holds
# "<sample>.counts_table.tsv", which is not a barcode->donor table.
DEMUX_FILE_SUFFIXES = (".best_cluster.tsv", ".clusters.tsv", ".donor_ids.tsv")

_DEMUX_SEARCH_DEPTH = 4


def gex_partner_names(sample_id: str) -> List[str]:
    """Candidate GEX sample names for a VDJ/BCR sample, best guess first.

    Demultiplexing is called on the gene-expression library, so a VDJ sample's
    barcode->donor table is filed under its GEX partner's name. The two observed
    conventions are ``AQP4_Fz_VDJ6_BCR`` -> ``AQP4_Fz_GEX6_GEX`` and
    ``NMO_AQP4_GEM1-1_VDJ`` -> ``NMO_AQP4_GEM1-1_GEX``. There is no pairing
    metadata to consult, so candidates are tried in order against the filesystem.
    """
    names = [sample_id]
    vdj_to_gex = re.sub(r"VDJ", "GEX", sample_id)
    for base in (vdj_to_gex, sample_id):
        # Trailing library-type token: _BCR / _TCR / _VDJ -> _GEX
        names.append(re.sub(r"_(BCR|TCR|VDJ)$", "_GEX", base))
        names.append(base)
    seen: set[str] = set()
    return [n for n in names if not (n in seen or seen.add(n))]


def find_demux_file(fasta_path: str | Path, sample_id: str) -> Optional[str]:
    """Find this sample's demux table, or None if the run has no demux for it.

    Returning None is a normal outcome, not an error: a run directory may hold a
    mix of multiplexed and single-donor samples, and only those with a file in
    ``05_demultiplexing/`` should be split.
    """
    if not fasta_path:
        return None
    start = Path(fasta_path).parent
    demux_dir = None
    for ancestor in [start, *list(start.parents)[:_DEMUX_SEARCH_DEPTH]]:
        candidate = ancestor / DEMUX_DIR_NAME
        if candidate.is_dir():
            demux_dir = candidate
            break
    if demux_dir is None:
        return None

    for name in gex_partner_names(sample_id):
        for suffix in DEMUX_FILE_SUFFIXES:
            hit = demux_dir / f"{name}{suffix}"
            if hit.is_file():
                return str(hit)
    log.debug("  no demux file for %s in %s", sample_id, demux_dir)
    return None


# ---------------------------------------------------------------------------
# Split contigs by demux assignment
# ---------------------------------------------------------------------------

_UNSAFE_SUBJECT_CHARS = re.compile(r"[^A-Za-z0-9._-]+")


def _safe_subject_id(subj: str) -> str:
    """Make a demux subject label safe to use as a filename and ID component."""
    return _UNSAFE_SUBJECT_CHARS.sub("-", str(subj).strip()).strip("-") or "unknown"


def split_contigs_by_subject(
    contig_fasta: str | Path,
    contig_annot: str | Path | None,
    demux_df: pd.DataFrame,
    output_dir: str | Path,
    sample_id: str,
    subject_prefix: str = "",
    label_to_subject: Dict[str, str] | None = None,
) -> List[Dict[str, str]]:
    """Split 10x contigs into per-subject FASTA files based on demux assignment.

    Args:
        contig_fasta: filtered_contig.fasta
        contig_annot: filtered_contig_annotations.csv (optional, for barcode mapping)
        demux_df: DataFrame with [barcode, subject_id] from parse_demux_file()
        output_dir: Directory to write split files
        sample_id: Original sample ID
        subject_prefix: Prefix for subject IDs (e.g., "Donor_")
        label_to_subject: Optional map from the demux tool's own cluster/donor label
            (e.g. souporcell's "24664715BUF01101", arbitrary and re-assigned per run)
            to the real cross-run subject identifier (e.g. a hospital number). Without
            this, two wells demultiplexed independently have no way to know they share
            a donor, and per-subject pooling downstream silently keeps them apart.

    Returns:
        List of dicts: [{sample_id, subject_id, fasta_path, annot_path, n_contigs}, ...]
    """
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    label_to_subject = label_to_subject or {}

    # Build barcode → subject mapping. Resolve the demux tool's own label to the
    # real subject identifier first (if a mapping was supplied), then normalize:
    # subject IDs become path components below and sample_id prefixes downstream,
    # so anything not filename-safe is escaped here, once, rather than blowing up
    # at write time (souporcell doublets are literally "donorA/donorB").
    #
    # Built with an explicit loop, not a dict comprehension: the same barcode
    # assigned to two different subjects (demux_df built from more than one
    # source, or an upstream join gone wrong) would otherwise have the second
    # occurrence silently overwrite the first with no indication either
    # barcode's original assignment was discarded.
    bc_to_subj: Dict[str, str] = {}
    conflicts: Dict[str, set] = {}
    for bc, subj in zip(demux_df["barcode"], demux_df["subject_id"]):
        resolved = _safe_subject_id(label_to_subject.get(str(subj), subj))
        if bc in bc_to_subj and bc_to_subj[bc] != resolved:
            conflicts.setdefault(bc, {bc_to_subj[bc]}).add(resolved)
        bc_to_subj[bc] = resolved
    if conflicts:
        shown = {k: sorted(v) for k, v in list(conflicts.items())[:5]}
        raise ValueError(
            f"split_contigs_by_subject: {len(conflicts)} barcode(s) assigned "
            f"to conflicting subjects in demux_df: {shown}"
            f"{' (+more)' if len(conflicts) > 5 else ''}."
        )

    # Read FASTA and split by barcode
    subject_seqs: Dict[str, List[Tuple[str, str]]] = {}
    current_header = None
    current_seq = []

    with open(contig_fasta) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if current_header is not None:
                    _assign_seq(current_header, "".join(current_seq), bc_to_subj, subject_seqs, subject_prefix)
                current_header = line[1:]
                current_seq = []
            else:
                current_seq.append(line)
        if current_header is not None:
            _assign_seq(current_header, "".join(current_seq), bc_to_subj, subject_seqs, subject_prefix)

    # Split annotations if available
    annot_by_subject: Dict[str, pd.DataFrame] = {}
    if contig_annot and Path(contig_annot).exists():
        annot = pd.read_csv(contig_annot)
        if "barcode" not in annot.columns:
            raise ValueError(
                f"split_contigs_by_subject: {contig_annot} has no 'barcode' "
                f"column (has: {list(annot.columns)}); cannot map contigs to subjects."
            )
        annot["_subject"] = annot["barcode"].map(bc_to_subj)
        for subj, grp in annot.groupby("_subject"):
            if pd.notna(subj):
                subj_id = f"{subject_prefix}{subj}"
                annot_by_subject[subj_id] = grp.drop(columns=["_subject"])

    # Write per-subject files
    results = []
    for subj_id, seqs in sorted(subject_seqs.items()):
        new_sample_id = f"{sample_id}__{subj_id}"
        fasta_out = out_dir / f"{new_sample_id}_contigs.fasta"
        with open(fasta_out, "w") as fh:
            for header, seq in seqs:
                fh.write(f">{header}\n{seq}\n")

        row = {
            "sample_id": new_sample_id,
            "subject_id": subj_id,
            "fasta_path": str(fasta_out),
            "n_contigs": len(seqs),
        }

        if subj_id in annot_by_subject:
            annot_out = out_dir / f"{new_sample_id}_annotations.csv"
            annot_by_subject[subj_id].to_csv(annot_out, index=False)
            row["annot_path"] = str(annot_out)

        results.append(row)
        log.info("  %s: %d contigs", new_sample_id, len(seqs))

    # Report unassigned
    n_unassigned = sum(len(v) for k, v in subject_seqs.items() if k.startswith("unassigned"))
    if n_unassigned:
        log.info("  unassigned: %d contigs (excluded)", n_unassigned)

    return results


def _assign_seq(header: str, seq: str, bc_to_subj: dict, subject_seqs: dict, prefix: str) -> None:
    """Assign a contig to a subject based on barcode in header."""
    # Extract barcode from contig header (format: BARCODE-1_contig_N)
    barcode = header.split("_contig")[0] if "_contig" in header else header.split()[0]
    subj = bc_to_subj.get(barcode)
    if subj is None:
        subj_id = "unassigned"
    else:
        subj_id = f"{prefix}{subj}"
    subject_seqs.setdefault(subj_id, []).append((header, seq))


# ---------------------------------------------------------------------------
# Validate demux results
# ---------------------------------------------------------------------------

def validate_demux(
    contig_annot: str | Path,
    demux_file: str | Path,
    demux_format: str = "auto",
    output: str | Path | None = None,
) -> pd.DataFrame:
    """Validate demux assignment against 10x contig annotations.

    Reports:
    - Barcodes in contigs matched/unmatched to demux
    - Subject distribution
    - Doublet/singlet stats
    - Chain distribution per subject

    Returns: Summary DataFrame
    """
    annot = pd.read_csv(contig_annot)
    if annot.empty:
        raise ValueError(f"validate_demux: {contig_annot} has no rows to validate against")
    demux = parse_demux_file(demux_file, fmt=demux_format)

    # All barcodes in contigs
    contig_bcs = set(annot["barcode"].unique())
    demux_bcs = set(demux["barcode"].unique())

    matched = contig_bcs & demux_bcs
    unmatched = contig_bcs - demux_bcs

    # Merge
    merged = annot.merge(demux[["barcode", "subject_id"]], on="barcode", how="left")

    # Summary per subject
    rows = []
    for subj, grp in merged.groupby("subject_id"):
        if pd.isna(subj):
            continue
        n_cells = grp["barcode"].nunique()
        n_contigs = len(grp)
        chains = grp["chain"].value_counts().to_dict() if "chain" in grp.columns else {}
        rows.append({
            "subject_id": subj,
            "n_cells": n_cells,
            "n_contigs": n_contigs,
            "IGH": chains.get("IGH", 0),
            "IGK": chains.get("IGK", 0),
            "IGL": chains.get("IGL", 0),
        })

    summary = pd.DataFrame(rows)

    # Print report
    print(f"Demux Validation Report")
    print(f"  Contig barcodes:   {len(contig_bcs)}")
    print(f"  Demux barcodes:    {len(demux_bcs)}")
    print(f"  Matched:           {len(matched)} ({len(matched)/len(contig_bcs)*100:.1f}%)")
    print(f"  Unmatched:         {len(unmatched)}")
    print(f"  Subjects found:    {len(summary)}")
    print()
    print(summary.to_string(index=False))

    if output:
        summary.to_csv(output, sep="\t", index=False)
        print(f"\nSaved to {output}")

    return summary
