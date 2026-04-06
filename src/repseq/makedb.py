#!/usr/bin/env python3
"""Native MakeDb — replaces Change-O MakeDb.py dependency.

Parses IgBLAST output (format 7 or AIRR format 19) and produces
AIRR-format TSV database files (db-pass.tsv / db-fail.tsv).
"""

from __future__ import annotations

import csv
import logging
import re
from collections import OrderedDict
from pathlib import Path

import pandas as pd

from repseq.germline import build_germline, read_germline_fastas

log = logging.getLogger("repseq")

# ---------------------------------------------------------------------------
# FASTA reader
# ---------------------------------------------------------------------------

def read_fasta_dict(path: str | Path) -> dict[str, str]:
    """Read FASTA file into ``{description: sequence}`` dict."""
    seqs: dict[str, str] = {}
    name: str | None = None
    parts: list[str] = []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(parts)
            name = line[1:].strip()
            # Also index by first word (IgBLAST typically uses first word)
            parts = []
        elif name is not None:
            parts.append(line)
    if name is not None:
        seqs[name] = "".join(parts)
    # Add short-key aliases (first word of description)
    aliases = {}
    for desc, seq in seqs.items():
        short = desc.split()[0]
        if short not in seqs:
            aliases[short] = seq
    seqs.update(aliases)
    return seqs


def _lookup_seq(seq_dict: dict[str, str], seq_id: str) -> str | None:
    """Look up sequence by ID, trying full description and first-word key."""
    if seq_id in seq_dict:
        return seq_dict[seq_id]
    short = seq_id.split()[0]
    return seq_dict.get(short)


# ---------------------------------------------------------------------------
# Cell Ranger 10X annotation reader
# ---------------------------------------------------------------------------

_CR_MAP = {
    "cell": "barcode",
    "c_call": "c_gene",
    "conscount": "reads",
    "umicount": "umis",
    "v_call_10x": "v_gene",
    "d_call_10x": "d_gene",
    "j_call_10x": "j_gene",
    "junction_10x": "cdr3_nt",
    "junction_10x_aa": "cdr3",
}


def read_cellranger(path: str | Path, extended: bool = False) -> dict[str, dict]:
    """Load Cell Ranger filtered_contig_annotations.csv."""
    fields = list(_CR_MAP.keys()) if extended else ["cell", "c_call", "conscount", "umicount"]
    ann: dict[str, dict] = {}
    with open(path) as fh:
        dialect = csv.Sniffer().sniff(fh.readline())
        fh.seek(0)
        reader = csv.DictReader(fh, dialect=dialect)
        for row in reader:
            cid = row["contig_id"]
            ann[cid] = {}
            for f in fields:
                cr_key = _CR_MAP.get(f, f)
                val = row.get(cr_key, "")
                ann[cid][f] = "" if val == "None" else val
    return ann


# ---------------------------------------------------------------------------
# IgBLAST Format 7 parser
# ---------------------------------------------------------------------------

_REARRANGE_FIELDS = [
    "v_call", "d_call", "j_call", "chain_type",
    "stop_codon", "vj_frame", "productive", "strand",
]

_JUNCTION_FIELDS = [
    "v_end", "vd_junction", "d_region", "dj_junction", "j_start",
]


def _parse_igblast_fmt7_blocks(handle) -> list[dict]:
    """Parse IgBLAST format 7 output into a list of record dicts."""
    records = []
    lines = handle.read().splitlines() if hasattr(handle, "read") else list(handle)

    current: dict | None = None
    section = None  # track which section we're in

    for line in lines:
        line = line.rstrip()

        # New query block
        if line.startswith("# IGBLASTN") or line.startswith("# IGBLASTP"):
            if current is not None:
                records.append(current)
            current = {
                "sequence_id": "",
                "v_call": "", "d_call": "", "j_call": "",
                "productive": "",
                "locus": "",
                "stop_codon": "",
                "vj_frame": "",
                "strand": "+",
                "junction": "", "junction_aa": "",
                "hits": [],
                "subregions": {},
            }
            section = None
            continue

        if current is None:
            continue

        # Query ID
        if line.startswith("# Query:"):
            current["sequence_id"] = line.split(":", 1)[1].strip().split()[0]
            continue

        # Section headers
        if line.startswith("# V-(D)-J rearrangement summary"):
            section = "rearrangement"
            continue
        if line.startswith("# V-(D)-J junction details"):
            section = "junction"
            continue
        if line.startswith("# Sub-region sequence details"):
            section = "subregion"
            continue
        if line.startswith("# Alignment summary"):
            section = "alignment_summary"
            continue
        if line.startswith("# Hit table"):
            section = "hit_table"
            continue
        if line.startswith("#"):
            # Other comment/header lines
            if "Fields:" in line:
                continue
            if line.strip() == "#":
                continue
            continue

        # Empty line or no-result indicator
        if not line.strip() or line.startswith("Total queries"):
            if current is not None and current["sequence_id"]:
                section = None
            continue

        # Parse rearrangement summary
        if section == "rearrangement":
            parts = line.split("\t")
            for i, field in enumerate(_REARRANGE_FIELDS):
                if i < len(parts):
                    current[field] = parts[i].strip()
            # Normalize productive
            prod = current.get("productive", "").strip()
            if prod.lower() in ("yes", "true", "t"):
                current["productive"] = "T"
            elif prod.lower() in ("no", "false", "f"):
                current["productive"] = "F"
            # Locus from chain_type
            ct = current.get("chain_type", "")
            if ct.startswith("V"):
                current["locus"] = "IGH" if ct == "VH" else ("IGK" if ct == "VK" else "IGL")
            elif ct.startswith("V") and "TR" in current.get("v_call", ""):
                m = re.match(r"(TR[ABGD])", current.get("v_call", ""))
                if m:
                    current["locus"] = m.group(1)
            section = None
            continue

        # Parse junction details
        if section == "junction":
            parts = line.split("\t")
            if len(parts) >= 5:
                # IGH: V end, VD junction, D region, DJ junction, J start
                vend_seq = parts[0]
                vd_junc = parts[1]
                d_region = parts[2]
                dj_junc = parts[3]
                jstart_seq = parts[4]
                current["junction_detail"] = {
                    "v_end": vend_seq, "vd_junction": vd_junc,
                    "d_region": d_region, "dj_junction": dj_junc,
                    "j_start": jstart_seq,
                }
                junc_parts = [p for p in [vend_seq, vd_junc, d_region, dj_junc, jstart_seq] if p.strip() and p.strip() != "N/A"]
                current["junction"] = "".join(junc_parts)
            elif len(parts) >= 3:
                # IGK/IGL: V end, VJ junction, J start
                vend_seq = parts[0]
                vj_junc = parts[1]
                jstart_seq = parts[2]
                current["junction_detail"] = {
                    "v_end": vend_seq, "vd_junction": vj_junc,
                    "d_region": "", "dj_junction": "",
                    "j_start": jstart_seq,
                }
                junc_parts = [p for p in [vend_seq, vj_junc, jstart_seq] if p.strip() and p.strip() != "N/A"]
                current["junction"] = "".join(junc_parts)
            section = None
            continue

        # Parse sub-region details
        if section == "subregion":
            parts = line.split("\t")
            if len(parts) >= 4:
                region_name = parts[0].strip()
                nt_seq = parts[1].strip() if len(parts) > 1 else ""
                current["subregions"][region_name] = nt_seq
            continue

        # Parse hit table
        # IgBLAST format 7 with "std qseq sseq btop":
        #   0:chain_type  1:query_id  2:subject  3:pident  4:length  5:mismatch
        #   6:gapopen  7:gaps  8:qstart  9:qend  10:sstart  11:send
        #   12:evalue  13:bitscore  14:qseq  15:sseq  16:btop
        if section == "hit_table":
            parts = line.split("\t")
            if len(parts) >= 13:
                hit = {
                    "segment": parts[0].strip(),
                    "subject": parts[2].strip(),
                    "identity": _safe_float(parts[3]),
                    "align_len": _safe_int(parts[4]),
                    "mismatches": _safe_int(parts[5]),
                    "q_start": _safe_int(parts[8]),
                    "q_end": _safe_int(parts[9]),
                    "s_start": _safe_int(parts[10]),
                    "s_end": _safe_int(parts[11]),
                    "evalue": parts[12].strip(),
                }
                if len(parts) > 13:
                    hit["bit_score"] = parts[13].strip()
                if len(parts) > 14:
                    hit["qseq"] = parts[14].strip()
                if len(parts) > 15:
                    hit["sseq"] = parts[15].strip()
                if len(parts) > 16:
                    hit["btop"] = parts[16].strip()
                current["hits"].append(hit)
            continue

    # Don't forget last record
    if current is not None and current["sequence_id"]:
        records.append(current)

    return records


def _safe_int(val, default=0) -> int:
    try:
        return int(val)
    except (TypeError, ValueError):
        return default


def _safe_float(val, default=0.0) -> float:
    try:
        return float(val)
    except (TypeError, ValueError):
        return default


def _best_hit(hits: list[dict], segment: str) -> dict | None:
    """Get the top hit for a given segment (V/D/J/C)."""
    for h in hits:
        if h["segment"].upper() == segment.upper():
            return h
    return None


def _fmt7_record_to_airr(
    rec: dict,
    seq_dict: dict[str, str],
    references: dict[str, str],
) -> dict | None:
    """Convert a parsed format-7 record to an AIRR-like dict."""
    seq_id = rec["sequence_id"]
    orig_seq = _lookup_seq(seq_dict, seq_id)
    if orig_seq is None:
        log.debug("Sequence %s not found in FASTA", seq_id)
        return None

    v_hit = _best_hit(rec["hits"], "V")
    d_hit = _best_hit(rec["hits"], "D")
    j_hit = _best_hit(rec["hits"], "J")
    c_hit = _best_hit(rec["hits"], "C")

    row: dict = {
        "sequence_id": seq_id,
        "sequence": orig_seq,
        "sequence_alignment": "",
        "v_call": rec.get("v_call", ""),
        "d_call": rec.get("d_call", ""),
        "j_call": rec.get("j_call", ""),
        "c_call": c_hit["subject"] if c_hit else "",
        "productive": rec.get("productive", ""),
        "locus": rec.get("locus", ""),
        "stop_codon": rec.get("stop_codon", ""),
        "vj_frame": rec.get("vj_frame", ""),
        "strand": rec.get("strand", "+"),
        "junction": rec.get("junction", ""),
        "junction_aa": rec.get("junction_aa", ""),
    }

    # V alignment positions
    if v_hit:
        row["v_sequence_start"] = v_hit["q_start"]
        row["v_sequence_end"] = v_hit["q_end"]
        row["v_germline_start"] = v_hit["s_start"]
        row["v_germline_end"] = v_hit["s_end"]
        row["v_identity"] = v_hit["identity"]
        row["v_score"] = v_hit.get("bit_score", "")
        row["v_support"] = v_hit.get("evalue", "")
        # Build sequence_alignment from query alignment in hit
        if "qseq" in v_hit:
            row["sequence_alignment"] = v_hit["qseq"]
    else:
        row["v_sequence_start"] = ""
        row["v_sequence_end"] = ""
        row["v_germline_start"] = ""
        row["v_germline_end"] = ""

    # D alignment positions
    if d_hit:
        row["d_sequence_start"] = d_hit["q_start"]
        row["d_sequence_end"] = d_hit["q_end"]
        row["d_germline_start"] = d_hit["s_start"]
        row["d_germline_end"] = d_hit["s_end"]
    else:
        row["d_sequence_start"] = ""
        row["d_sequence_end"] = ""
        row["d_germline_start"] = ""
        row["d_germline_end"] = ""

    # J alignment positions
    if j_hit:
        row["j_sequence_start"] = j_hit["q_start"]
        row["j_sequence_end"] = j_hit["q_end"]
        row["j_germline_start"] = j_hit["s_start"]
        row["j_germline_end"] = j_hit["s_end"]
    else:
        row["j_sequence_start"] = ""
        row["j_sequence_end"] = ""
        row["j_germline_start"] = ""
        row["j_germline_end"] = ""

    # NP lengths (derived from alignment positions)
    if v_hit and d_hit:
        row["np1_length"] = max(d_hit["q_start"] - v_hit["q_end"] - 1, 0)
    elif v_hit and j_hit:
        row["np1_length"] = max(j_hit["q_start"] - v_hit["q_end"] - 1, 0)
    else:
        row["np1_length"] = 0

    if d_hit and j_hit:
        row["np2_length"] = max(j_hit["q_start"] - d_hit["q_end"] - 1, 0)
    else:
        row["np2_length"] = 0

    # Junction length
    junc = row.get("junction", "")
    row["junction_length"] = len(junc) if junc else ""

    # Sequence alignment: if we don't have it from qseq, use original sequence
    if not row["sequence_alignment"] and orig_seq:
        row["sequence_alignment"] = orig_seq

    # FWR/CDR sub-regions
    for region in ("fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4"):
        key = region.upper()
        if key in rec.get("subregions", {}):
            row[region] = rec["subregions"][key]

    return row


# ---------------------------------------------------------------------------
# IgBLAST AIRR (format 19) parser
# ---------------------------------------------------------------------------

def _parse_igblast_airr(airr_path: str | Path, seq_dict: dict[str, str]) -> list[dict]:
    """Read IgBLAST AIRR format 19 output and enrich with FASTA sequences."""
    df = pd.read_csv(airr_path, sep="\t", dtype=str, keep_default_na=False)
    # Fill missing sequences from FASTA dict in bulk
    needs_seq = df["sequence"].isin({"", "nan"}) | df["sequence"].isna()
    if needs_seq.any():
        df.loc[needs_seq, "sequence"] = df.loc[needs_seq, "sequence_id"].map(
            lambda sid: _lookup_seq(seq_dict, sid) or ""
        )
    return df.to_dict("records")


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------

def _validate_strict(rec: dict) -> bool:
    """Strict validation: V+J calls, productive status, alignment, junction."""
    v = rec.get("v_call", "")
    j = rec.get("j_call", "")
    prod = rec.get("productive", "")
    seq_align = rec.get("sequence_alignment", "")
    junction = rec.get("junction", "")
    return bool(
        v and v not in ("None", "", "nan")
        and j and j not in ("None", "", "nan")
        and prod in ("T", "F", "TRUE", "FALSE", "True", "False")
        and seq_align
        and junction
    )


def _validate_gentle(rec: dict) -> bool:
    """Gentle validation: V+J calls and productive status."""
    v = rec.get("v_call", "")
    j = rec.get("j_call", "")
    return bool(
        v and v not in ("None", "", "nan")
        and j and j not in ("None", "", "nan")
    )


def _validate_partial(rec: dict) -> bool:
    """Partial validation: at least one gene call."""
    for f in ("v_call", "d_call", "j_call"):
        val = rec.get(f, "")
        if val and val not in ("None", "", "nan"):
            return True
    return False


_VALIDATORS = {
    "strict": _validate_strict,
    "gentle": _validate_gentle,
    "partial": _validate_partial,
}


# ---------------------------------------------------------------------------
# Main: make_db
# ---------------------------------------------------------------------------

# Standard AIRR required fields (subset we always output)
_AIRR_REQUIRED = [
    "sequence_id", "sequence", "sequence_alignment",
    "v_call", "d_call", "j_call", "c_call",
    "productive", "locus", "stop_codon", "vj_frame",
    "v_sequence_start", "v_sequence_end", "v_germline_start", "v_germline_end",
    "d_sequence_start", "d_sequence_end", "d_germline_start", "d_germline_end",
    "j_sequence_start", "j_sequence_end", "j_germline_start", "j_germline_end",
    "np1_length", "np2_length",
    "junction", "junction_aa", "junction_length",
    "v_identity",
    "germline_alignment",
]

_AIRR_EXTENDED = [
    "v_score", "v_support",
    "fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4",
    "v_alignment_start", "v_alignment_end",
    "d_alignment_start", "d_alignment_end",
    "j_alignment_start", "j_alignment_end",
]


def make_db(
    aligner_file: str | Path,
    seq_file: str | Path,
    ref_paths: list[str | Path],
    *,
    annotator: str = "igblast",
    out_format: str = "airr",
    out_dir: str | Path | None = None,
    out_name: str | None = None,
    extended: bool = True,
    validate: str = "strict",
    cellranger_file: str | Path | None = None,
) -> dict[str, str | None]:
    """Native replacement for MakeDb.py.

    Parameters
    ----------
    aligner_file : IgBLAST output file (format 7 or AIRR format 19)
    seq_file : Input FASTA file
    ref_paths : Germline reference FASTA files/directories
    annotator : "igblast" or "imgt" (currently only igblast supported)
    out_format : "airr" (output format)
    out_dir : Output directory
    out_name : Output file name stem
    extended : Add extended fields (FWR/CDR, scores)
    validate : Validation mode ("strict", "gentle", "partial")
    cellranger_file : Optional Cell Ranger annotation CSV

    Returns
    -------
    dict with "pass" and "fail" output file paths
    """
    aligner_path = Path(aligner_file)
    seq_path = Path(seq_file)

    if annotator not in ("igblast",):
        raise ValueError(f"Unsupported annotator: {annotator}. Only 'igblast' is supported.")

    # Load inputs
    log.info("MakeDb: loading sequences from %s", seq_path.name)
    seq_dict = read_fasta_dict(seq_path)
    log.info("MakeDb: loaded %d sequences", len(seq_dict))

    references = read_germline_fastas(ref_paths)
    log.info("MakeDb: loaded %d germline references", len(references))

    # Load Cell Ranger annotations if provided
    annotations: dict[str, dict] | None = None
    if cellranger_file:
        annotations = read_cellranger(cellranger_file, extended=extended)
        log.info("MakeDb: loaded %d Cell Ranger annotations", len(annotations))

    # Detect format and parse
    is_airr_format = _detect_airr_format(aligner_path)

    if is_airr_format:
        log.info("MakeDb: parsing AIRR format from %s", aligner_path.name)
        records = _parse_igblast_airr(aligner_path, seq_dict)
    else:
        log.info("MakeDb: parsing IgBLAST format 7 from %s", aligner_path.name)
        with open(aligner_path) as fh:
            parsed = _parse_igblast_fmt7_blocks(fh)
        records = []
        for p in parsed:
            rec = _fmt7_record_to_airr(p, seq_dict, references)
            if rec is not None:
                records.append(rec)

    log.info("MakeDb: %d records parsed", len(records))

    # Add germline alignment
    for rec in records:
        germlines, _ = build_germline(rec, references)
        if germlines:
            rec["germline_alignment"] = germlines["full"]
        else:
            rec["germline_alignment"] = ""

    # Add Cell Ranger annotations
    if annotations:
        for rec in records:
            sid = rec.get("sequence_id", "")
            if sid in annotations:
                rec.update(annotations[sid])

    # Validate and split pass/fail
    validator = _VALIDATORS.get(validate, _validate_strict)
    pass_recs = [r for r in records if validator(r)]
    fail_recs = [r for r in records if not validator(r)]

    log.info("MakeDb: %d pass, %d fail", len(pass_recs), len(fail_recs))

    # Determine output columns
    out_fields = list(_AIRR_REQUIRED)
    if extended:
        out_fields.extend(_AIRR_EXTENDED)
    # Add any extra columns present in records
    if records:
        extra = [k for k in records[0].keys() if k not in out_fields]
        out_fields.extend(extra)

    # Write output
    out_dir_p = Path(out_dir) if out_dir else aligner_path.parent
    out_dir_p.mkdir(parents=True, exist_ok=True)
    stem = out_name or aligner_path.stem

    result: dict[str, str | None] = {"pass": None, "fail": None}

    if pass_recs:
        pass_df = pd.DataFrame(pass_recs)
        # Reorder columns
        cols = [c for c in out_fields if c in pass_df.columns]
        extra_cols = [c for c in pass_df.columns if c not in cols]
        pass_df = pass_df[cols + extra_cols]
        p = out_dir_p / f"{stem}_db-pass.tsv"
        pass_df.to_csv(p, sep="\t", index=False)
        result["pass"] = str(p)

    if fail_recs:
        fail_df = pd.DataFrame(fail_recs)
        cols = [c for c in out_fields if c in fail_df.columns]
        extra_cols = [c for c in fail_df.columns if c not in cols]
        fail_df = fail_df[cols + extra_cols]
        p = out_dir_p / f"{stem}_db-fail.tsv"
        fail_df.to_csv(p, sep="\t", index=False)
        result["fail"] = str(p)

    return result


def _detect_airr_format(path: Path) -> bool:
    """Detect if a file is AIRR TSV (format 19) vs IgBLAST format 7."""
    with open(path) as fh:
        first_line = fh.readline().strip()
    # AIRR format starts with a header row containing 'sequence_id'
    if "sequence_id" in first_line and "\t" in first_line:
        return True
    # Format 7 starts with "# IGBLASTN" or similar comment
    if first_line.startswith("#"):
        return False
    # Default: assume AIRR if it looks like TSV
    return "\t" in first_line
