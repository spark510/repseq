#!/usr/bin/env python3
"""Native germline reconstruction — replaces Change-O CreateGermlines.py dependency.

Reads AIRR-format TSV + IMGT-gapped reference FASTAs and reconstructs
germline_alignment, germline_alignment_d_mask, germline_alignment_v_region,
and germline_regions columns.
"""

from __future__ import annotations

import logging
import re
from collections import Counter
from itertools import groupby
from pathlib import Path

import pandas as pd

from repseq.utils import safe_int, write_or_remove_output

# V alleles requested by the input but absent from the reference, counted so
# the caller can say why rows failed instead of dropping them quietly.
_MISSING_V_ALLELES: "Counter[str]" = Counter()

log = logging.getLogger("repseq")

# ---------------------------------------------------------------------------
# Gene-call parsing (ported from changeo.Gene)
# ---------------------------------------------------------------------------
_allele_re = re.compile(r"(IG[HLK]|TR[ABGD])[VDJ][A-Z0-9]+[-/\w]*\*[\.\w]+")


def _first_allele(call: str | None) -> str | None:
    """Return the first allele from a (possibly comma-separated) gene call."""
    if call is None or str(call).strip() in ("", "nan", "None", "NA"):
        return None
    m = _allele_re.search(str(call))
    return m.group(0) if m else None


# ---------------------------------------------------------------------------
# Reference FASTA reader
# ---------------------------------------------------------------------------

def read_germline_fastas(paths: list[str | Path]) -> dict[str, str]:
    """Read one or more FASTA files/directories into ``{allele: sequence}``.

    Raises:
        ValueError: the same allele name maps to two different sequences
            across the inputs. Silently keeping "whichever file was read
            last" is a reference-integrity error, not a warning-worthy one --
            it would use the wrong germline for every record calling that
            allele, with nothing in the output to show it happened.
    """
    refs: dict[str, str] = {}
    conflicts: dict[str, tuple[str, str]] = {}

    def _add(name: str, seq: str) -> None:
        if name in refs and refs[name] != seq:
            conflicts[name] = (refs[name], seq)
        refs[name] = seq

    for p in paths:
        p = Path(p)
        files = sorted(p.glob("*.fasta")) if p.is_dir() else [p]
        if p.is_dir():
            files.extend(sorted(p.glob("*.fa")))
            files.extend(sorted(p.glob("*.fna")))
        for fp in files:
            name: str | None = None
            seq_parts: list[str] = []
            for line in fp.read_text().splitlines():
                line = line.strip()
                if line.startswith(">"):
                    if name is not None:
                        _add(name, "".join(seq_parts))
                    name = _parse_ref_header(line[1:])
                    seq_parts = []
                elif name is not None:
                    seq_parts.append(line)
            if name is not None:
                _add(name, "".join(seq_parts))

    if conflicts:
        names = sorted(conflicts)
        raise ValueError(
            f"read_germline_fastas: {len(conflicts)} allele name(s) map to "
            f"different sequences across {paths}: {names[:5]}"
            f"{' (+more)' if len(names) > 5 else ''}. The same allele name "
            f"must mean the same sequence everywhere it appears."
        )
    return refs


def _parse_ref_header(header: str) -> str:
    """Extract the allele name from a germline FASTA header.

    Handles both plain headers (``IGHV1-18*01 ...`` -> ``IGHV1-18*01``) and the
    IMGT/GENE-DB pipe-delimited format used by IMGT-gapped references
    (``M99641|IGHV1-18*01|Homo_sapiens|F|V-REGION|...`` -> ``IGHV1-18*01``),
    matching Change-O's readGermlines behaviour.
    """
    header = header.strip()
    if "|" in header:
        fields = header.split("|")
        if len(fields) > 1 and fields[1].strip():
            return fields[1].strip()
    return header.split()[0]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Re-exported under the historical private name so existing call sites (here
# and in makedb.py) keep working while the implementation lives in one place.
_safe_int = safe_int


# ---------------------------------------------------------------------------
# IMGT gap insertion (Change-O gapV) — shared by MakeDb (query) and germline.
#
# Coordinate convention: IgBLAST reports v_germline_start/end as 1-based
# positions in the UNGAPPED germline (its DB is ungapped). The reference passed
# here (``vref_gapped``) is the IMGT-gapped germline (contains '.'). Both helpers
# walk the same gapped reference and emit a gap in exactly the same columns, so
# the gapped query (gap_v_segment) and the gapped germline slice
# (slice_v_germline) are column-aligned and equal length.
# ---------------------------------------------------------------------------

_GAP_CHARS = (".", "-")


def has_imgt_gaps(ref: str) -> bool:
    return ("." in ref) or ("-" in ref)


def slice_v_germline(vref: str, v_germ_end: int) -> str:
    """Return the IMGT-gapped germline V from IMGT position 1 to GAPPED column
    ``v_germ_end`` (1-based, inclusive) — the AIRR / Change-O convention where
    ``v_germline_end`` counts alignment columns (IMGT gaps included).

    This is the first ``v_germ_end`` columns of the gapped reference, padded with
    N if the reference is shorter. For an ungapped reference it is simply
    ``vref[:v_germ_end]`` (gapped == ungapped), preserving prior behaviour.
    """
    germ = vref[:v_germ_end]
    if len(germ) < v_germ_end:
        germ += "N" * (v_germ_end - len(germ))
    return germ


def gap_v_alignment(qseq: str, sseq: str, v_germ_start: int,
                    vref_gapped: str) -> str:
    """Insert IMGT gaps into a V-region query alignment, handling indels.

    Mirrors Change-O MakeDb gapV semantics for the three column types:
      * IMGT gap column (``.`` in the gapped reference) -> ``.`` in the query.
      * Insertion (extra query base; ``-`` in the aligned germline ``sseq``)
        -> dropped, because it has no IMGT position (kept only in ``sequence``).
      * Deletion (missing query base; ``-`` in the aligned query ``qseq``)
        -> kept as ``-`` at the germline position, preserving column alignment.

    Parameters
    ----------
    qseq, sseq : the aligned query / germline strings over the V segment
                 (equal length; may contain ``-``).
    v_germ_start : 1-based start position in the UNGAPPED germline.
    vref_gapped : IMGT-gapped germline reference for the V allele.

    Returns the query V segment column-aligned with
    ``slice_v_germline(vref_gapped, v_germ_start, v_germ_end)`` where
    ``v_germ_end`` is derived from the germline-consuming columns of ``sseq``.
    """
    qseq = str(qseq)
    sseq = str(sseq)

    # Map each ungapped germline position -> the query char aligned to it.
    # Insertions (sseq == '-') consume no germline position and are dropped.
    # Deletions (qseq == '-') record '-' at the germline position.
    query_at: dict[int, str] = {}
    germ_pos = v_germ_start - 1
    for cq, cs in zip(qseq, sseq):
        if cs in _GAP_CHARS:
            continue  # insertion in query: no IMGT position
        germ_pos += 1
        query_at[germ_pos] = cq
    v_germ_end = germ_pos

    # Emit from absolute IMGT position 1 (Change-O convention). Positions before
    # the query coverage (1 .. v_germ_start-1) and IMGT gap columns become '.'.
    if not has_imgt_gaps(vref_gapped):
        return "".join(query_at.get(p, ".") if p < v_germ_start
                       else query_at.get(p, "N")
                       for p in range(1, v_germ_end + 1))

    out: list[str] = []
    ungapped_pos = 0
    for ch in vref_gapped:
        if ch in _GAP_CHARS:
            if ungapped_pos < v_germ_end:
                out.append(".")
            continue
        if ungapped_pos >= v_germ_end:
            break
        ungapped_pos += 1
        if ungapped_pos < v_germ_start:
            out.append(".")                       # leading uncovered position
        else:
            out.append(query_at.get(ungapped_pos, "N"))
    return "".join(out)


def gap_v_segment(query_v: str, v_germ_start: int, v_germ_length: int,
                  vref_gapped: str) -> str:
    """Insert IMGT gaps into an *ungapped, indel-free* V query alignment.

    Thin wrapper over :func:`gap_v_alignment` for the common no-indel case
    where only the ungapped query bases are available (``len(query_v)`` should
    equal ``v_germ_length``). For indel-aware gapping pass the raw aligned
    ``qseq``/``sseq`` to :func:`gap_v_alignment` directly.
    """
    qv = query_v[:v_germ_length]
    sseq = "X" * len(qv)  # synthetic germline: every column consumes a position
    return gap_v_alignment(qv, sseq, v_germ_start, vref_gapped)


# ---------------------------------------------------------------------------
# Single-record germline builder
# ---------------------------------------------------------------------------

def build_germline(
    row: pd.Series | dict,
    references: dict[str, str],
    seq_field: str = "sequence_alignment",
    v_field: str = "v_call",
    d_field: str = "d_call",
    j_field: str = "j_call",
) -> tuple[dict | None, dict | None]:
    """Build germline sequences for a single AIRR record.

    Parameters
    ----------
    row : Series or dict with AIRR fields
    references : ``{allele: IMGT-gapped sequence}``

    Returns
    -------
    (germlines, genes) where *germlines* is
    ``{full, dmask, vonly, regions}`` or ``None`` on failure.
    *genes* is ``{v, d, j}`` allele calls or ``None``.
    """
    seq = str(row.get(seq_field, ""))
    if not seq or seq in ("nan", "None", "NA"):
        return None, None

    # --- V germline ---
    vgene = _first_allele(row.get(v_field))
    vstart = _safe_int(row.get("v_germline_start"), 1) - 1  # 0-based
    vend = _safe_int(row.get("v_germline_end"), 0)
    vlen = max(vend - vstart, 0)

    if vgene is None:
        germ_v = "N" * vlen
    elif vgene in references:
        vref = references[vgene]
        # v_germline_end is a GAPPED column position (AIRR/Change-O convention):
        # germ_v is the first v_germline_end columns of the IMGT-gapped reference,
        # column-aligned with the gapped sequence_alignment. slice_v_germline
        # pads with N if the reference is shorter.
        germ_v = slice_v_germline(vref, vend)
    else:
        # Reported by the caller as an aggregate: a germline cannot be built for
        # an allele name that is not in the reference, and silently failing the
        # row hides the cause. This is how 70 sequences vanished when genotyping
        # emitted "IGHV3-64*09", a name the reference does not carry.
        _MISSING_V_ALLELES[vgene] += 1
        return None, None

    # --- D germline ---
    dgene = _first_allele(row.get(d_field))
    dstart = _safe_int(row.get("d_germline_start"), 1) - 1
    dend = _safe_int(row.get("d_germline_end"), 0)
    dlen = max(dend - dstart, 0)

    if dgene is None:
        germ_d = ""
    elif dgene in references:
        dref = references[dgene]
        germ_d = dref[dstart: dstart + dlen]
    else:
        log.debug("D allele %s not in references", dgene)
        return None, None

    # --- J germline ---
    jgene = _first_allele(row.get(j_field))
    jstart = _safe_int(row.get("j_germline_start"), 1) - 1
    jend = _safe_int(row.get("j_germline_end"), 0)
    jlen = max(jend - jstart, 0)

    if jgene is None:
        germ_j = "N" * jlen
    elif jgene in references:
        jref = references[jgene]
        germ_j = jref[jstart: jstart + jlen]
        pad = jlen - len(germ_j)
        if pad > 0:
            germ_j += "N" * pad
    else:
        log.debug("J allele %s not in references", jgene)
        return None, None

    # --- N/P regions ---
    np1 = _safe_int(row.get("np1_length"), 0)
    np2 = _safe_int(row.get("np2_length"), 0)

    # --- Stitch full germline ---
    full = germ_v + ("N" * np1) + germ_d + ("N" * np2) + germ_j

    # Length check
    if abs(len(full) - len(seq)) > 0:
        log.debug("Germline length %d != sequence length %d", len(full), len(seq))
        return None, None

    # D-masked version: V + N-pad(middle) + J
    dmask = germ_v + ("N" * (len(full) - len(germ_v) - len(germ_j))) + germ_j

    # V-only
    vonly = germ_v

    # Region string
    regions = ("V" * len(germ_v)
               + "N" * np1
               + "D" * len(germ_d)
               + "N" * np2
               + "J" * len(germ_j))

    germlines = {
        "full": full.upper(),
        "dmask": dmask.upper(),
        "vonly": vonly.upper(),
        "regions": regions,
    }
    genes = {"v": vgene, "d": dgene, "j": jgene}
    return germlines, genes


# ---------------------------------------------------------------------------
# Clonal germline builder
# ---------------------------------------------------------------------------

def build_clonal_germline(
    rows: list[pd.Series],
    references: dict[str, str],
    seq_field: str = "sequence_alignment",
    v_field: str = "v_call",
    d_field: str = "d_call",
    j_field: str = "j_call",
) -> tuple[dict | None, dict | None]:
    """Build a consensus germline for a clone group.

    Picks the consensus V/J calls (most frequent), uses the longest
    sequence among those with consensus calls, then delegates to
    :func:`build_germline`.

    Mirrors Change-O CreateGermlines --cloned (changeo.Gene.buildClonalGermline):
    builds ONE germline for the whole clone using the consensus V/J alleles,
    the clone's MAX alignment length (not the most-common/mode length — see
    below), and a fully N-masked junction (NP1 + D + NP2). The D/NP region
    varies cell-to-cell within a clone, so it cannot have a real germline and
    is masked — only the V and J germline segments are concrete.

    Why max, not mode: an early version of this function used the most-common
    sequence_alignment length among clone members ("cons_len"), reasoning that
    consensus-by-majority made sense the same way it does for V/J allele
    voting. It doesn't transfer to length: Change-O's actual algorithm has no
    "most common length" concept at all. It takes max_length across every
    member, and PADS every shorter member's sequence_alignment (and the
    consensus record itself) up to max_length with 'N' before building the
    germline — so a length outlier can only ever get padded, never cause a
    mismatch. The mode-length version instead built germline coordinates from
    the longest member (chosen as the representative, per Change-O's own
    tie-break rule) but sized the shared germline to the *mode* length, which
    silently diverges whenever a clone contains any length variation — real
    data hits this: one 10x-derived clone had 17 members at one length and a
    single 2nt-longer outlier, which zeroed out the whole clone's germline
    (see build_germline's "V+J exceeds consensus length" guard below) even
    though real Change-O reconstructs it fine by construction.
    """
    if not rows:
        return None, None

    from collections import Counter

    v_counts: Counter[str | None] = Counter()
    j_counts: Counter[str | None] = Counter()

    for r in rows:
        v_counts[_first_allele(r.get(v_field))] += 1
        j_counts[_first_allele(r.get(j_field))] += 1

    # Consensus V/J/D — Change-O buildClonalGermline rule: among sequences whose
    # first-V is a max-count V allele AND first-J is a max-count J allele, take the
    # longest in the clone; resolve ties by alphabetical sequence_id and use THAT
    # receptor's calls. (Not an allele-name tiebreak — matches Change-O exactly.)
    def _max_keys(counter):
        if not counter or not any(k for k in counter):
            return set()
        m = max(counter.values())
        return {k for k, c in counter.items() if c == m and k}

    v_cons, j_cons = _max_keys(v_counts), _max_keys(j_counts)
    cand = [r for r in rows
            if _first_allele(r.get(v_field)) in v_cons
            and _first_allele(r.get(j_field)) in j_cons]
    if not cand:
        return None, None
    whole_max = max(len(str(r.get(seq_field, ""))) for r in rows)
    cand_longest = [r for r in cand if len(str(r.get(seq_field, ""))) == whole_max]
    if not cand_longest:
        cand_longest = cand
    cons_rec = sorted(cand_longest, key=lambda r: str(r.get("sequence_id", "")))[0]
    vgene = _first_allele(cons_rec.get(v_field))
    jgene = _first_allele(cons_rec.get(j_field))
    dgene = _first_allele(cons_rec.get(d_field))
    if vgene is None or jgene is None:
        return None, None
    if vgene not in references or jgene not in references:
        log.debug("clonal germline: consensus V/J allele not in references")
        return None, None

    # Clone-shared germline is sized to the clone's MAX member length (see
    # docstring) — never the mode.
    max_length = whole_max

    # V/J germline coordinates come from the SELECTED CONSENSUS RECORD ONLY,
    # never aggregated (min/max) across clone members. Change-O's real
    # buildClonalGermline picks one `cons` receptor and calls buildGermline on
    # it alone (changeo.Gene.buildGermline reads v/j coordinates off that one
    # Receptor). An earlier version of this function took max(v_germline_end)
    # and min(j_germline_start) across the WHOLE clone instead, reasoning it
    # would cover every member's span -- but that combines the widest V-end
    # from one member with the widest J-start from a possibly different
    # member. On real data this produced a combined V+J span 1nt longer than
    # any member's actual alignment (one member's V ran 6nt further than the
    # consensus record's; a different member's J started 1nt earlier), a
    # coordinate combination no single real alignment ever produced, so
    # ``middle`` went negative and the whole clone's germline was dropped.
    v_end = _safe_int(cons_rec.get("v_germline_end"), 0)
    j_start = _safe_int(cons_rec.get("j_germline_start"), 0)
    j_end = _safe_int(cons_rec.get("j_germline_end"), 0)

    # V germline from IMGT position 1 to the consensus record's V extent (gap-aware).
    germ_v = slice_v_germline(references[vgene], v_end)

    # J germline over the consensus record's covered J span.
    jstart0 = (j_start - 1) if j_start else 0
    germ_j = references[jgene][jstart0: j_end]
    jlen = max(j_end - jstart0, 0)
    if len(germ_j) < jlen:
        germ_j += "N" * (jlen - len(germ_j))

    # Junction (NP1 + D + NP2) is masked: the middle fills the remaining length.
    middle = max_length - len(germ_v) - len(germ_j)
    if middle < 0:
        # V+J longer than the consensus record's own alignment (a corrupt
        # v/j_germline_end on that one record): fall back rather than emit garbage.
        log.debug("clonal germline: V+J (%d) exceeds clone max length (%d)",
                  len(germ_v) + len(germ_j), max_length)
        return None, None

    full = (germ_v + "N" * middle + germ_j).upper()
    germlines = {
        "full": full,
        "dmask": full,          # the D/NP region is already masked
        "vonly": germ_v.upper(),
        "regions": "V" * len(germ_v) + "N" * middle + "J" * len(germ_j),
        # Callers must N-pad any member whose own seq_field is shorter than
        # this up to max_length (matching Change-O's per-receptor padding) —
        # otherwise a length-outlier clone leaves its shorter siblings with a
        # germline_alignment longer than their own sequence_alignment.
        "_max_length": max_length,
    }
    genes = {"v": vgene, "d": dgene, "j": jgene}
    return germlines, genes


# ---------------------------------------------------------------------------
# High-level: process a whole DB file
# ---------------------------------------------------------------------------

def _reset_missing_alleles() -> None:
    _MISSING_V_ALLELES.clear()


def create_germlines(
    db_path: str | Path,
    ref_paths: list[str | Path],
    *,
    seq_field: str = "sequence_alignment",
    v_field: str = "v_call",
    d_field: str = "d_call",
    j_field: str = "j_call",
    clone_field: str = "clone_id",
    cloned: bool = True,
    germ_types: tuple[str, ...] = ("full", "dmask", "vonly", "regions"),
    out_dir: str | Path | None = None,
    out_name: str | None = None,
) -> dict[str, str | None]:
    """Read an AIRR TSV, reconstruct germlines, write pass/fail output.

    Returns ``{pass: path, fail: path}`` of output files.

    Raises:
        ValueError: ``cloned=True`` but ``clone_field`` is not in the input.
            This used to fall through to per-record reconstruction with no
            warning -- the output still looked like a normal pass file, so a
            caller who asked for clonal germlines had no way to tell they
            got individual-sequence ones instead.
    """
    _reset_missing_alleles()
    db_path = Path(db_path)
    references = read_germline_fastas(ref_paths)
    if not references:
        raise ValueError(f"No germline references loaded from {ref_paths}")

    df = pd.read_csv(db_path, sep="\t")
    total = len(df)
    log.info("CreateGermlines: %d records from %s", total, db_path.name)

    if cloned and clone_field not in df.columns:
        raise ValueError(
            f"create_germlines: cloned=True but clone_field={clone_field!r} "
            f"is not in {db_path.name} (have: {list(df.columns[:12])}). "
            f"Pass cloned=False to explicitly request per-record "
            f"reconstruction instead of relying on this to fall back to it."
        )

    # Prepare output columns
    germ_col_map = {}
    if "full" in germ_types:
        germ_col_map["full"] = "germline_alignment"
    if "dmask" in germ_types:
        germ_col_map["dmask"] = "germline_alignment_d_mask"
    if "vonly" in germ_types:
        germ_col_map["vonly"] = "germline_alignment_v_region"
    if "regions" in germ_types:
        germ_col_map["regions"] = "germline_regions"

    for col in germ_col_map.values():
        df[col] = ""
    if cloned:
        df["germline_v_call"] = ""
        df["germline_d_call"] = ""
        df["germline_j_call"] = ""

    pass_mask = pd.Series(False, index=df.index)

    if cloned and clone_field in df.columns:
        # Group by clone
        for clone_id, group_df in df.groupby(clone_field, sort=False):
            idxs = group_df.index.tolist()
            rows_list = [df.loc[i] for i in idxs]

            if len(rows_list) == 1:
                germlines, genes = build_germline(
                    rows_list[0], references, seq_field, v_field, d_field, j_field
                )
            else:
                germlines, genes = build_clonal_germline(
                    rows_list, references, seq_field, v_field, d_field, j_field
                )

            if germlines is not None:
                for gtype, col in germ_col_map.items():
                    df.loc[idxs, col] = germlines[gtype]
                if genes:
                    df.loc[idxs, "germline_v_call"] = genes.get("v", "")
                    df.loc[idxs, "germline_d_call"] = genes.get("d", "")
                    df.loc[idxs, "germline_j_call"] = genes.get("j", "")
                # Change-O pads every clone member's own seq_field up to the
                # clone's max length too (changeo.Gene.buildClonalGermline),
                # not just the shared germline. Without this, a length-outlier
                # clone leaves its shorter members with germline_alignment
                # longer than sequence_alignment — mutation.py compares them
                # position-by-position and would misread the padding as a
                # trailing deletion.
                max_len = germlines.get("_max_length")
                if max_len:
                    for i in idxs:
                        cur = str(df.at[i, seq_field])
                        if len(cur) < max_len:
                            df.at[i, seq_field] = cur + "N" * (max_len - len(cur))
                pass_mask.loc[idxs] = True
    else:
        # Per-record — collect results in bulk, then assign
        germ_results = {col: {} for col in germ_col_map.values()}
        gene_results = {"germline_v_call": {}, "germline_d_call": {}, "germline_j_call": {}}
        pass_idxs = []
        for idx, row in df.iterrows():
            germlines, genes = build_germline(
                row, references, seq_field, v_field, d_field, j_field
            )
            if germlines is not None:
                for gtype, col in germ_col_map.items():
                    germ_results[col][idx] = germlines[gtype]
                if cloned and genes:
                    gene_results["germline_v_call"][idx] = genes.get("v", "")
                    gene_results["germline_d_call"][idx] = genes.get("d", "")
                    gene_results["germline_j_call"][idx] = genes.get("j", "")
                pass_idxs.append(idx)
        # Bulk assign
        for col, vals in germ_results.items():
            if vals:
                df[col] = df[col].copy()
                df.loc[list(vals.keys()), col] = pd.Series(vals)
        for col, vals in gene_results.items():
            if vals:
                if col not in df.columns:
                    df[col] = ""
                df.loc[list(vals.keys()), col] = pd.Series(vals)
        pass_mask.loc[pass_idxs] = True

    pass_df = df[pass_mask]
    fail_df = df[~pass_mask]

    # Write output
    out_dir = Path(out_dir) if out_dir else db_path.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = out_name or db_path.stem

    # write_or_remove_output for both: a rerun with zero pass (or fail) rows
    # must not leave the PREVIOUS run's file in place at this same
    # deterministic path, which a downstream fixed-path/glob read would
    # otherwise mistake for this run's result.
    pass_path = write_or_remove_output(pass_df, out_dir / f"{stem}_germ-pass.tsv")

    fail_path = out_dir / f"{stem}_germ-fail.tsv"
    if len(fail_df) > 0:
        fail_df = fail_df.copy()
        if _MISSING_V_ALLELES and v_field in fail_df.columns:
            missing = set(_MISSING_V_ALLELES)
            fail_df["germ_fail_reason"] = [
                "v_allele_not_in_reference"
                if _first_allele(v) in missing else "germline_reconstruction_failed"
                for v in fail_df[v_field]
            ]
    fail_path_out = write_or_remove_output(fail_df if len(fail_df) > 0 else None, fail_path)

    result: dict[str, str | None] = {"pass": pass_path, "fail": fail_path_out}

    log.info("CreateGermlines done: %d pass, %d fail", len(pass_df), len(fail_df))
    if _MISSING_V_ALLELES:
        top = ", ".join(
            f"{a} ({n})" for a, n in _MISSING_V_ALLELES.most_common(5)
        )
        log.warning(
            "CreateGermlines: %d sequences had no germline because their V "
            "allele is not in the reference: %s. A genotyping step that renames "
            "alleles must emit names the reference actually carries.",
            sum(_MISSING_V_ALLELES.values()), top,
        )
    return result
