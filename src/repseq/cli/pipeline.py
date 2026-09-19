"""Orchestrate the BCR analysis workflow using the repository scripts.

The workflow mirrors the manual shell/R invocations used in production. It
assembles the commands programmatically so they can be executed in sequence
with consistent arguments.

Supports nf-core/airrflow-style samplesheet as single input:
  sample_id,filename_R1,filename_R2,filename,subject_id,species,tissue,
  pcr_target_locus,single_cell,sex,age,biomaterial_provider
"""
from __future__ import annotations

import argparse
import csv
import logging
import re
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence
import sys
import shutil
import time

try:
    import yaml
except ImportError:
    yaml = None  # type: ignore[assignment]

from repseq import __version__

log = logging.getLogger("repseq")


# ---------------------------------------------------------------------------
# Samplesheet
# ---------------------------------------------------------------------------

SAMPLESHEET_REQUIRED = {"sample_id", "subject_id", "species", "pcr_target_locus", "single_cell"}
SAMPLESHEET_OPTIONAL = {
    "filename_R1", "filename_R2", "filename_I1", "filename",
    "tissue", "sex", "age", "biomaterial_provider",
    "intervention", "disease_diagnosis",
    "collection_time_point_relative", "cell_subset", "celltype",
    # Data modality ("bulk"/"10x"/"mAb"), when the row's own input format
    # doesn't imply it -- an mAb spike-in panel arrives as FASTA exactly like
    # any other assembled bulk repertoire, and collapse_duplicates' preserve
    # rule (col_preserve/val_preserve) matches this value exactly.
    "seq_type",
    # Multiplexed 10x: demux_file is the barcode->donor table for this row's GEM
    # well. It is normally produced from the paired GEX run, so a VDJ row points
    # at its GEX partner's file (AQP4_Fz_VDJ6_BCR -> AQP4_Fz_GEX6_GEX.best_cluster.tsv);
    # there is no automatic VDJ<->GEX pairing. demux_format defaults to "auto".
    # demux_subject_map (optional) translates the demux tool's own per-run label
    # to the real cross-run subject_id, e.g. "label1:10000001;label2:10000002" —
    # see _parse_demux_subject_map / test/src/make_repseq_samplesheet.py.
    "demux_file", "demux_format", "demux_subject_map",
}

# Samplesheet columns that describe biological/provenance distinctions worth
# carrying into the working table -- e.g. a future dataset draws the same
# sample_id (same compartment label) at two different timepoints, or under
# two different interventions. File-path and demux-plumbing columns are
# deliberately excluded (not biological, meaningless once concatenated).
# Carried through by _concat_tsvs_for_subject() so any of these can later be
# named in Config.col_distinct without a code change -- collapse_duplicates()
# already validates every col_distinct_vec entry exists in the dataframe, so
# a column not actually present in the samplesheet fails loudly there rather
# than silently over-collapsing across it.
SAMPLESHEET_METADATA_PASSTHROUGH = {
    "tissue", "sex", "age", "biomaterial_provider",
    "intervention", "disease_diagnosis", "collection_time_point_relative", "cell_subset",
    "celltype",
}

# A few passthrough columns are named one way in the samplesheet and another
# in the working table. "celltype" -> "cell_type" matches the AIRR-adjacent
# name the reference R pipeline emits (alongside tissue), so downstream
# analysis reads the same column name from either pipeline's output.
SAMPLESHEET_METADATA_RENAME = {"celltype": "cell_type"}

# Text that means "missing" once a value has been through a CSV round-trip.
# Mirrors the set qc.py's contamination checks use, for the same reason: these
# are values, not absences, and nothing downstream can tell them apart.
_NA_TEXT = {"", "nan", "none", "na", "<na>", "null"}


def _resolve_seq_type(meta: dict, dir_type: str) -> str:
    """The data modality of a sample -- "10x", "bulk" or "mAb".

    This is deliberately not the file format: collapse_duplicates protects mAb
    rows by matching col_preserve/val_preserve ("seq_type"/"mAb") exactly, so a
    panel labelled by its container ("fasta") loses that protection and its
    sequences get eaten as duplicates of the repertoire reads they cluster with.

    The samplesheet's own seq_type wins, because an mAb panel is a fact about
    the material, not about the format it arrived in; the cell_subset check is
    a fallback so a sheet written before that column existed still marks its
    panel. Both bulk formats (reads via annotate_fastq, assembled FASTA) are
    "bulk".
    """
    declared = (meta.get("seq_type") or "").strip()
    if declared:
        return declared
    if "monoclonal antibody" in (meta.get("cell_subset") or "").lower():
        return "mAb"
    return {"fastq": "bulk", "fasta": "bulk"}.get(dir_type, dir_type)


def parse_samplesheet(path: Path) -> list[dict[str, str]]:
    """Parse an nf-core/airrflow-style samplesheet CSV.

    Returns list of row dicts. Validates required columns exist.
    """
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            raise ValueError(f"Empty samplesheet: {path}")
        cols = {c.strip() for c in reader.fieldnames}
        missing = SAMPLESHEET_REQUIRED - cols
        if missing:
            raise ValueError(
                f"Samplesheet missing required columns: {', '.join(sorted(missing))}\n"
                f"Required: {', '.join(sorted(SAMPLESHEET_REQUIRED))}"
            )
        rows = []
        for i, row in enumerate(reader, start=2):
            row = {k.strip(): (v.strip() if v else "") for k, v in row.items()}
            if not row.get("sample_id"):
                raise ValueError(f"Samplesheet row {i}: sample_id is empty")
            rows.append(row)
    if not rows:
        raise ValueError(f"Samplesheet has no data rows: {path}")
    return rows


def detect_input_type(rows: list[dict[str, str]]) -> str:
    """Auto-detect the samplesheet-wide input type (used only as a label/default
    when ``config.input_type`` is left at "fasta"; the per-row type actually
    used for preprocessing/annotation always comes from ``row_input_type``).

    - If any row has filename_R1 → fastq
    - Else if any row has filename → "10x" if the batch contains at least one
      single_cell=TRUE row, otherwise "fasta"
    """
    has_r1 = any(r.get("filename_R1") for r in rows)
    has_fn = any(r.get("filename") for r in rows)
    if has_r1:
        return "fastq"
    if has_fn:
        if any(r.get("single_cell", "").upper() in ("TRUE", "T", "1") for r in rows):
            return "10x"
        return "fasta"
    raise ValueError(
        "Cannot detect input type: samplesheet must have 'filename_R1' (FASTQ) "
        "or 'filename' (assembled FASTA/10x) populated."
    )


def row_input_type(row: dict[str, str], batch_input_type: str) -> str:
    """Determine the *effective* input type for a single samplesheet row.

    Decided from the row's own data, not the batch default, so a single
    samplesheet may mix fastq, bulk (fasta), and 10x rows under the same
    subject_id — e.g. one donor profiled by fastq-based bulk AbSeq in one
    batch and already-assembled 10x scBCR contigs in another. Each row is
    routed to its own preprocessing/annotation path (see preprocess() and
    _generate_annotate_csv()) and merged back together at the subject_id
    level once everything reaches a common AIRR TSV schema.

    ``batch_input_type`` is only consulted as a fallback for rows that have
    neither filename_R1 nor filename populated (malformed row) or when the
    row-level fields are ambiguous — normal rows are classified from their
    own filename_R1/filename/single_cell values.
    """
    if row.get("filename_R1"):
        return "fastq"
    if row.get("filename"):
        single_cell = row.get("single_cell", "FALSE").strip().upper() in ("TRUE", "T", "1")
        return "10x" if single_cell else "fasta"
    return batch_input_type


@dataclass(frozen=True)
class InputTypeSpec:
    """Everything the workflow needs to know about one samplesheet input type.

    Adding a new input type means adding one entry to :data:`INPUT_TYPES` and,
    if its annotate input isn't just ``filename``, one branch in
    ``BCRWorkflow._annotate_csv_row`` — rather than hunting down every
    ``== "fastq"`` / ``== "10x"`` comparison scattered across the workflow.
    """
    name: str
    needs_preprocess: bool      # rows of this type must go through pRESTO first
    uses_10x_annotations: bool  # MakeDb merges Cell Ranger contig annotations


INPUT_TYPES: dict[str, InputTypeSpec] = {
    "fastq": InputTypeSpec("fastq", needs_preprocess=True, uses_10x_annotations=False),
    "fasta": InputTypeSpec("fasta", needs_preprocess=False, uses_10x_annotations=False),
    "10x": InputTypeSpec("10x", needs_preprocess=False, uses_10x_annotations=True),
}


def input_type_spec(name: str) -> InputTypeSpec:
    """Look up an input type, falling back to fasta-like handling if unknown.

    Unknown names can reach here from a hand-written ``run_type`` in a config or
    a pre-existing annotate CSV, where treating the input as an assembled FASTA
    (no preprocessing, no 10x merge) is the safe default.
    """
    return INPUT_TYPES.get(name, InputTypeSpec(name, False, False))


def _parse_demux_subject_map(value: str) -> dict[str, str]:
    """Parse a samplesheet ``demux_subject_map`` cell into {raw_label: subject_id}.

    Format: ``label1:subject1;label2:subject2`` (see
    ``test/src/make_repseq_samplesheet.py``). Translates a demux tool's own
    per-run cluster label to the cross-run subject identifier it actually
    belongs to; absent this, the same donor demultiplexed in two different
    wells gets two different, unrelated subject_ids downstream.
    """
    mapping: dict[str, str] = {}
    for pair in value.split(";"):
        pair = pair.strip()
        if not pair:
            continue
        label, _, subject = pair.partition(":")
        if label and subject:
            mapping[label.strip()] = subject.strip()
    return mapping


def group_rows_by_input_type(
    rows: Iterable[dict[str, str]], batch_input_type: str
) -> dict[str, list[dict[str, str]]]:
    """Partition samplesheet rows by their effective input type.

    Single place that turns ``row_input_type`` into groups, so preflight,
    preprocess, annotate-CSV generation and the step list all agree on which
    types are present in a run.
    """
    grouped: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        grouped.setdefault(row_input_type(row, batch_input_type), []).append(row)
    return grouped


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

def _load_yaml_with_extends(path: Path, _seen: tuple = ()) -> tuple[dict, set]:
    """Load a config, resolving an optional ``extends:`` chain.

    Returns (merged values, keys this file or its parents set explicitly).

    These runs differ from each other in two keys out of twenty-nine -- the
    subject's run_id and its samplesheet -- and everything that actually
    decides the science (IMGT release, clone threshold, segment limits,
    preprocess protocol) is copied identically into every file. That is not a
    tidiness problem: a setting added to five of six files and forgotten in
    the sixth runs that subject on a different basis, silently, and the only
    evidence is a number that looks plausible.

    A child's own keys win over the parent's. ``preprocess`` is merged one
    level deep, since overriding e.g. sample_workers should not drop the
    primers with it.
    """
    path = path.resolve()
    if path in _seen:
        chain = " -> ".join(p.name for p in (*_seen, path))
        raise ValueError(f"circular extends in config: {chain}")
    with open(path) as fh:
        data = yaml.safe_load(fh) or {}

    parent_path = data.pop("extends", None)
    if parent_path is None:
        return data, set(data)

    parent_file = Path(parent_path).expanduser()
    if not parent_file.is_absolute():
        parent_file = (path.parent / parent_file).resolve()
    if not parent_file.is_file():
        raise ValueError(
            f"{path.name}: extends {parent_path!r}, which does not exist "
            f"(looked at {parent_file})")

    base, base_explicit = _load_yaml_with_extends(parent_file, (*_seen, path))
    merged = {**base, **data}
    if isinstance(base.get("preprocess"), dict) and isinstance(data.get("preprocess"), dict):
        merged["preprocess"] = {**base["preprocess"], **data["preprocess"]}
    # A key the parent set is still "set by this config" as far as anything
    # asking "did the user ask for this?" is concerned.
    return merged, base_explicit | set(data)


@dataclass
class WorkflowConfig:
    """Configuration for building the workflow commands."""

    run_id: str = "run_251202_snu"
    run_type: str = "bulk"
    dataset_root: Path = Path("~/bcr_2024/wu_practice").expanduser()
    conda_env: str | None = "repseq"
    imgt_release: str = "IMGT_vquest_release202518-3"
    igblast_dirname: str = "igblast-1.22.0"
    # Download the IMGT germline set and build the IgBLAST database in
    # preflight when they are absent. Set false on an offline machine, or when
    # the reference is pinned and must not be re-fetched.
    auto_fetch_reference: bool = True
    imgt_v: str = "imgt_no_dup_hs_IG_V_202518-3"
    imgt_d: str = "imgt_no_dup_hs_IG_D_202518-3"
    imgt_j: str = "imgt_no_dup_hs_IG_J_202518-3"
    heavy_segment_limits: str = "19,312"
    clone_threshold: str = "0.15"
    clone_engine: str = "scipy"        # scipy or mmseqs2
    clone_mode: str = "heavy"          # heavy, hl (paired), or propagate
    # Cell-level QC (10x): H/L count logic + heavy strictness + dual annotation.
    cell_qc_logic: str = "1H_min1L"    # 1H_1L | 1H_min1L | 1H | 1H_min1L_or_min1H_1L
    strict_heavy: bool = False         # True = R-faithful exactly-1-heavy (drop multi-heavy)
    annotate_dual: bool = False        # annotate dual-chain info instead of discarding it
    # How a cell's representative receptor is chosen (10x only).
    #   "chain_count"   : cell_qc_logic/strict_heavy above -- a cell with an
    #                     extra productive heavy is discarded.
    #   "dominant_pair" : keep the top-UMI H+L pair and treat the extra chain as
    #                     evidence (ambient vs doublet) rather than grounds for
    #                     removal, so ambient VDJ from an expanded plasma-cell
    #                     clone stops preferentially deleting plasma cells.
    cell_qc_method: str = "chain_count"
    # dominant_pair thresholds. None -> the defaults in repseq.dominant_pair.
    # These are exploratory values, not biological constants: run
    # `repseq.cli.dominant_pair --diagnose-only` on the data and look at the
    # second-heavy UMI/ratio distributions before pinning them.
    dp_ambient_ratio: Optional[float] = None
    dp_ambient_abs_umi: Optional[float] = None
    dp_doublet_ratio: Optional[float] = None
    dp_recurrence_min_cells: Optional[int] = None
    dp_drop_doublets: bool = False     # False = flag only; combine with GEX doublet calls
    presto_cleanup: bool = True        # auto-remove intermediate files after pipeline
    nproc: int = 4
    species: str = "Homo_sapiens"
    locus: str = "IG"
    organism: str = "human"
    seqtype: str = "Ig"
    c_region_db: str = "ncbi_human_c_genes"
    # IMGT-GAPPED references, not the ungapped concat_no_dup_* set.
    # annotate.py deliberately feeds MakeDb the gapped references, so
    # sequence_alignment is IMGT-gapped and makedb.py records
    # v_germline_end as a GAPPED column index. Reconstructing the germline
    # from an ungapped reference therefore frameshifts it from the first
    # IMGT gap onward: on a real run this produced a germline that diverged
    # from its own sequence at 199/382 positions and a median SHM frequency
    # of 0.71 -- biologically impossible (real BCR SHM is a few percent),
    # and 0/1086 agreement with real Change-O CreateGermlines. With the
    # gapped references it is 1086/1086 identical to Change-O.
    imgt_v_concat: str = "concat_gapped_V.fasta"
    imgt_d_concat: str = "concat_gapped_D.fasta"
    imgt_j_concat: str = "concat_gapped_J.fasta"
    col_v_genotyped: str = "v_call_genotyped"
    # Grouping column for per-subject concat/genotype/clone steps. Default
    # "subject_id" pools all samples of a donor; set to "sample_id" to treat
    # each sample independently. Any samplesheet column works.
    col_subject: str = "subject_id"
    col_seq_alignment: str = "sequence_alignment"
    col_germ_alignment: str = "germline_alignment"
    col_seq_id: str = "sequence_id"
    col_clone: str = "clone_id"
    col_duplicate_count: str = "duplicate_count"
    col_preserve: str = "seq_type"
    val_preserve: str = "mAb"
    col_distinct: str = "sample_id,prcons"
    input_type: str = "fasta"  # fasta, fastq, or 10x
    samplesheet: str | None = None  # path to airrflow-style samplesheet CSV
    # Auto-discover a 10x row's demux table in the run's 05_demultiplexing/ dir
    # when the samplesheet gives no demux_file. Samples without one are left
    # unsplit. Set False to demultiplex only where demux_file is explicit.
    demux_auto: bool = True
    # Reuse a sample's existing annotate output instead of re-running it.
    # annotate records the parameters that produced each sample's output and
    # re-runs the sample when they no longer match, so changing cell_qc_logic /
    # strict_heavy / qc_col_na / annotate_c / cell_qc_method / a dp_* threshold /
    # the IMGT reference invalidates the cached result rather than being
    # silently ignored. Output written before fingerprinting existed has no
    # record and is re-run once.
    annotate_skip_existing: bool = True
    # Preprocess deletes a sample's output folder before regenerating it, so a
    # re-run with this off destroys the previous result before producing
    # anything -- and these runs routinely symlink data/presto at an archived
    # copy shared with other runs, where "regenerate" means "delete the
    # archive". Reuse is gated on a full parameter + read-content fingerprint,
    # so anything that would actually change the output still recomputes.
    preprocess_skip_existing: bool = True
    # Figures + compartment-sharing tables from the finished clone table.
    # Off unless asked for: it is reporting, not analysis, and its honeycombs
    # assume the tissue/cell_type/seq_type columns the samplesheet supplies.
    clone_report: bool = False
    clone_report_mab_decision: str = ""
    clone_report_scopes: str = "characterized,all_mab"
    clone_report_formats: str = "png,eps"
    clone_report_circos_split: str = "tissue"
    clone_report_span_mode: str = "r"
    # Put the subject's clone table beside its figures (zipped) so the report
    # folder is self-contained -- worth it when the folder gets copied to
    # shared storage, pointless when it stays next to data/combined/.
    clone_report_copy_table: bool = False
    # Config keys the YAML set explicitly; empty when built in code or from
    # CLI flags alone. See from_yaml and _auto_disable_tigger_for_10x.
    _explicit_keys: frozenset = frozenset()
    # Minimum reads backing a UMI consensus for it to reach annotation. pRESTO
    # writes both the full set and an "_atleast-2" subset; 2 drops singleton-UMI
    # consensus sequences, which carry uncorrected sequencing error because a
    # single read has nothing to be corrected against. Set 1 to annotate every
    # consensus sequence instead.
    presto_min_reads: int = 2
    # tigger::inferGenotype(find_unmutated=). TRUE restricts genotyping to
    # sequences that exactly match a germline, which is what tigger, its own R
    # wrapper (old/bcr_tigger.R) and this package's CLI all default to; the
    # pipeline used to hardcode FALSE here with no stated reason, and the flag
    # never reached the genotyper anyway.
    tigger_find_unmutated: bool = True
    # "frequency" (tigger::inferGenotype) or "bayesian" (inferGenotypeBayesian,
    # which also reports k_diff -- how decisively the winning zygosity model
    # beat the next one, so a marginal call is visible rather than implied).
    tigger_genotype_method: str = "frequency"
    # Novel-allele inference. On by default, matching dandelion's own tigger
    # wrapper (external/immcantation/tigger-genotype.R, tigger.py), which
    # defaults NOVEL="YES" -- including for 10x, despite its shallower
    # per-cell assembly meaning fewer full-length, low-noise sequences per V
    # gene to separate a true germline polymorphism from assembly noise.
    # Only makes sense once the genotype germline set reaches
    # create_germlines, which it does (see _germline_v_reference), so a
    # name findNovelAlleles puts in v_call_genotyped is never orphaned.
    tigger_find_novel: bool = True
    tigger_novel_germline_min: int = 50   # sequences before a germline is examined
    tigger_novel_min_seqs: int = 50       # sequences that must carry the candidate
    # Cross-sample contamination: BCRs sharing both a UMI and a sequence across
    # samples are one molecule counted twice. "drop_minor" removes the trace
    # copy (the sample whose read support is contamination_min_ratio-fold
    # lower), "diagnose_only" reports without changing the data, "off" skips it.
    contamination_action: str = "drop_minor"
    contamination_min_ratio: float = 10.0
    run_igblast: bool = False  # run igblastn before MakeDb (set True for fresh FASTA input)
    annotate_c: bool = True   # annotate C-region (requires c_region_db)
    # TIgGER personalized V-gene genotyping. Its novel-allele test needs enough
    # full-length, low-noise sequences per V gene to tell true germline
    # polymorphism from assembly noise (see MIN_SEQS_FOR_NOVEL in tigger.py) —
    # an assumption tuned for bulk AIRR-seq depth, not 10x's shallower
    # per-cell contig assembly. Set False to skip it; downstream steps
    # (partition/dtn_calc/infer_clone/create_germlines) then use the raw
    # ``v_call`` instead of ``v_call_genotyped`` (see __post_init__).
    run_tigger: bool = True
    # collapse_duplicates merges rows within a clone whose sequence_alignment
    # is byte-identical -- a hygiene step for bulk AIRR-seq, where identical
    # reads can be PCR/sequencing duplicates of one molecule with no way to
    # tell that apart from independent reads. 10x already resolves that
    # ambiguity at the cell-barcode+UMI level: every row surviving cell-level
    # QC is already a distinct, confirmed single cell, so there are no
    # duplicate reads left to collapse. Running it anyway would instead merge
    # rows across DIFFERENT cells whenever they happen to share a sequence,
    # silently destroying real clonal-expansion information (how many cells
    # share a clone). The reference analysis never runs this step for 10x
    # (no collapse_dup/ output, no collapse_count column anywhere) -- so
    # run_type="10x" with run_collapse left at its True default is refused
    # (see preflight/collapse_duplicates) rather than silently diverging from
    # the reference methodology. Set run_collapse: false explicitly for 10x.
    run_collapse: bool = True
    qc_col_na: str = ""       # set automatically in __post_init__ based on input_type
    # Sequence-level QC thresholds (previously hardcoded literals in
    # _annotate_cmd with no way to override). qc_max_nonatgc's old default (4)
    # was stricter than the reference analysis: comparing against real 10x
    # data, every disagreement between old and this pipeline where old passed
    # a row this pipeline failed had a non-ATGC count of 5-10 (germline-relative,
    # i.e. genuine indels/ambiguous bases, not IMGT alignment gaps — those are
    # already excluded). 10 — matching qc_max_n — covers the full observed
    # range with no disagreements left.
    qc_max_n: int = 10
    qc_max_nonatgc: int = 10
    # Preprocessing (only used when input_type=fastq)
    preprocess: dict | None = None

    # qc_col_na defaults per input_type. c_call is deliberately absent: not
    # every productive, clonally-usable contig gets an isotype call (incomplete
    # C-region capture/depth), and requiring one turned out stricter than the
    # reference analysis — real data showed it rejecting otherwise-clean,
    # productive, in-frame contigs for no reason but a missing isotype.
    _QC_COL_NA_FASTQ: str = "prcons, cregion, germline_alignment, cdr3, productive"
    _QC_COL_NA_FASTA: str = "cdr3, productive"

    def __post_init__(self) -> None:
        if not self.qc_col_na:
            if self.input_type == "fastq":
                self.qc_col_na = self._QC_COL_NA_FASTQ
            else:
                self.qc_col_na = self._QC_COL_NA_FASTA
        if not self.run_tigger and self.col_v_genotyped == "v_call_genotyped":
            self.col_v_genotyped = "v_call"

    # --- internal path for resolving relative references ---
    _config_dir: Path | None = None  # directory of the YAML config file

    def package_root(self) -> Path:
        """Root of the repseq package installation (src/repseq/cli -> 3 levels up)."""
        return Path(__file__).resolve().parent.parent.parent.parent

    def _resolve(self, p: str | Path) -> Path:
        """Resolve a path: absolute stays absolute, relative resolved from config dir,
        ${REPSEQ_ROOT} expands to package root."""
        s = str(p)
        s = s.replace("${REPSEQ_ROOT}", str(self.package_root()))
        result = Path(s).expanduser()
        if not result.is_absolute() and self._config_dir:
            result = (self._config_dir / result).resolve()
        return result

    def run_root(self) -> Path:
        return self.dataset_root / self.run_id

    def aux_dir(self) -> Path:
        return self.run_root() / "aux"

    def data_dir(self) -> Path:
        return self.run_root() / "data"

    def imgt_root(self) -> Path:
        imgt_dir = (
            self.dataset_root
            / "ref_germline"
            / "imgt_select"
            / self.imgt_release
            / self.species
            / self.locus
        )
        if self.imgt_release == "latest":
            actual = self.resolved_imgt_release()
            if actual != "latest":
                log.info("imgt_release 'latest' resolved to %s", actual)
        return imgt_dir

    def resolved_imgt_release(self) -> str:
        """Actual release name behind imgt_release, following the 'latest' symlink.

        Returns imgt_release unchanged when it is already a concrete name, or
        when 'latest' cannot be resolved (missing symlink) -- callers record
        this verbatim, so it must never raise.
        """
        if self.imgt_release != "latest":
            return self.imgt_release
        imgt_select = self.dataset_root / "ref_germline" / "imgt_select"
        try:
            resolved = (imgt_select / "latest").resolve()
        except OSError:
            return "latest"
        if not resolved.exists():
            return "latest"
        name = resolved.name
        return name if name != "latest" else "latest"

    def imgt_version_txt(self) -> dict[str, str]:
        """Parse imgtdb_base/<release>/version.txt (key=value) if it is present."""
        release = self.resolved_imgt_release()
        if release == "latest":
            return {}
        # setup.py puts imgtdb_base and output/ side by side under the package
        # root, and dataset_root is normally that output/ dir -- so check the
        # sibling location too, not just below dataset_root.
        candidates = [
            self.dataset_root / "imgtdb_base" / release / "version.txt",
            self.dataset_root.parent / "imgtdb_base" / release / "version.txt",
        ]
        out: dict[str, str] = {}
        for vf in candidates:
            if not vf.is_file():
                continue
            try:
                for line in vf.read_text().splitlines():
                    if "=" in line:
                        k, _, v = line.partition("=")
                        out[k.strip()] = v.strip()
            except OSError:
                continue
            return out
        return out

    def igblast_root(self) -> Path:
        return self.dataset_root / self.igblast_dirname

    def igblast_binary(self) -> Path:
        return self.igblast_root() / "bin" / "igblastn"

    @classmethod
    def from_yaml(cls, path: str | Path) -> "WorkflowConfig":
        """Load config from a YAML file. Missing keys use defaults.

        Paths in the config can use:
        - Absolute paths: /home/user/data
        - Relative paths: resolved from the config file's directory
        - ${REPSEQ_ROOT}: expands to the repseq package installation root
        """
        if yaml is None:
            raise ImportError("PyYAML is required to load config files: pip install pyyaml")
        config_path = Path(path).resolve()
        data, explicit = _load_yaml_with_extends(config_path)
        # Normalize dataset_root to Path
        if "dataset_root" in data:
            data["dataset_root"] = Path(data["dataset_root"]).expanduser()
        # Filter to only known fields (preprocess is a nested dict, kept as-is)
        known = {f.name for f in cls.__dataclass_fields__.values()}
        unknown = set(data.keys()) - known
        if unknown:
            raise ValueError(
                f"Unknown key(s) in config YAML {config_path}: {sorted(unknown)}. "
                f"A typo here (e.g. clone_thresold) used to be dropped silently "
                f"and the run proceeded with that field's default instead -- "
                f"which for something like clone_threshold changes the result "
                f"without any error. Remove or fix the key(s), or check "
                f"WorkflowConfig for the correct name."
            )
        obj = cls(**data)
        obj._config_dir = config_path.parent
        # Which keys the file actually set, so a later default-override (e.g.
        # turning tigger off for 10x) can tell "the user did not say" from
        # "the user asked for this" and leave an explicit choice alone.
        obj._explicit_keys = frozenset(explicit)
        obj.validate()
        return obj

    def validate(self) -> None:
        """Check config values that are silently wrong otherwise.

        An unrecognized enum-like string (e.g. ``input_type: 10X``) or an
        out-of-range number does not raise on its own -- it just makes some
        later ``if c.input_type == "10x"`` branch not match, so the run
        takes the wrong code path with no error pointing back at the config.
        Call this once, after all overrides (YAML + CLI flags) are applied.
        """
        from repseq.qc import _RECOGNIZED_HL

        errors: list[str] = []

        def _enum(name: str, value, allowed) -> None:
            if value not in allowed:
                errors.append(f"{name}={value!r} must be one of {sorted(allowed)}")

        _enum("input_type", self.input_type, {"fasta", "fastq", "10x"})
        _enum("locus", self.locus, {"IG", "TR"})
        _enum("clone_mode", self.clone_mode, {"heavy", "hl", "propagate"})
        _enum("cell_qc_method", self.cell_qc_method, {"chain_count", "dominant_pair"})
        _enum("cell_qc_logic", self.cell_qc_logic, _RECOGNIZED_HL)
        _enum("tigger_genotype_method", self.tigger_genotype_method,
              {"frequency", "bayesian"})
        _enum("contamination_action", self.contamination_action,
              {"drop_minor", "diagnose_only", "off"})

        if self.nproc < 1:
            errors.append(f"nproc must be >= 1; got {self.nproc}")

        # One value, or one per subject as a comma-separated list -- infer_clone
        # (_parse_threshold_map) takes both, and this string is handed to it
        # verbatim, so validating only the scalar form rejected configs the
        # pipeline itself supports.
        parts = [p.strip() for p in str(self.clone_threshold).split(",") if p.strip()]
        if not parts:
            errors.append(f"clone_threshold must not be empty; got {self.clone_threshold!r}")
        for part in parts:
            try:
                thresh = float(part)
            except (TypeError, ValueError):
                errors.append(
                    f"clone_threshold must be a number, or one number per subject "
                    f"separated by commas; got {self.clone_threshold!r}")
                break
            if not (0 < thresh <= 1):
                errors.append(
                    f"clone_threshold must be in (0, 1] (a normalized distance "
                    f"threshold); got {thresh}")

        for name, value, lo, hi in [
            ("dp_ambient_ratio", self.dp_ambient_ratio, 0, 1),
            ("dp_doublet_ratio", self.dp_doublet_ratio, 0, 1),
        ]:
            if value is not None and not (lo <= value <= hi):
                errors.append(f"{name} must be in [{lo}, {hi}]; got {value}")

        for name, value in [
            ("dp_ambient_abs_umi", self.dp_ambient_abs_umi),
            ("contamination_min_ratio", self.contamination_min_ratio),
        ]:
            if value is not None and value < 0:
                errors.append(f"{name} must be >= 0; got {value}")

        if self.dp_recurrence_min_cells is not None and self.dp_recurrence_min_cells < 1:
            errors.append(
                f"dp_recurrence_min_cells must be >= 1; got {self.dp_recurrence_min_cells}")

        for name, value in [
            ("tigger_novel_germline_min", self.tigger_novel_germline_min),
            ("tigger_novel_min_seqs", self.tigger_novel_min_seqs),
        ]:
            if value < 1:
                errors.append(f"{name} must be >= 1; got {value}")

        # Not just ">= 1": pRESTO only ever writes the unfiltered set (1) and
        # the at-least-2 subset (2) (SplitSeq --num 2 in bulk_abseq). Any
        # other value named a file that would never exist, failing much
        # later in _annotate_csv_row -- often after preprocess had already
        # run to completion.
        if self.presto_min_reads not in (1, 2):
            errors.append(
                f"presto_min_reads must be 1 or 2 (pRESTO writes no other "
                f"subset); got {self.presto_min_reads}")

        if errors:
            raise ValueError(
                "WorkflowConfig.validate: " + "; ".join(errors))


# ---------------------------------------------------------------------------
# Workflow
# ---------------------------------------------------------------------------

# Canonical step names for --start-from / --stop-after
STEP_NAMES = [
    "preprocess",
    "annotate",
    "tcr_clone",          # locus=TR only; replaces the SHM-based chain below
    "tigger",
    "partition",
    "dtn_calc",
    "dtn_visualize",
    "infer_clone",
    "create_germlines",
    "collapse_duplicates",
    "mutation",
    "combine_mutation",
    "clone_report",
]


class BCRWorkflow:
    def __init__(self, config: WorkflowConfig) -> None:
        self.config = config
        self._samplesheet_rows: list[dict[str, str]] | None = None
        # run_types that _generate_annotate_csv actually wrote a CSV for (e.g.
        # ["fasta", "10x"] for a mixed bulk+10x samplesheet). Falls back to
        # [c.run_type] when no samplesheet was given (pre-existing CSV mode).
        self._annotate_run_types: list[str] | None = None
        # Set by mutation(); combine_mutation uses it to ignore stale files.
        # Stays None with --start-from combine_mutation, where every file on
        # disk is by definition from an earlier run and must be combined.
        self._mutation_started_at: float | None = None
        # Combined tables combine_mutation wrote in THIS run. clone_report
        # keys on it so it cannot report on a file left by an earlier run.
        self._combined_written: list = []
        # Steps --start-from skipped in this run. See clone_report.
        self._skipped_steps: list = []

    # -----------------------------------------------------------------
    # Provenance
    # -----------------------------------------------------------------

    def _git_commit(self) -> str | None:
        """repseq git commit this run was launched from, or None outside a repo."""
        pkg_root = Path(__file__).resolve().parents[3]
        try:
            proc = subprocess.run(
                ["git", "-C", str(pkg_root), "rev-parse", "HEAD"],
                capture_output=True, text=True, timeout=10,
            )
        except (OSError, subprocess.SubprocessError):
            return None
        if proc.returncode != 0:
            return None
        commit = proc.stdout.strip()
        if not commit:
            return None
        dirty = subprocess.run(
            ["git", "-C", str(pkg_root), "status", "--porcelain"],
            capture_output=True, text=True, timeout=10,
        )
        if dirty.returncode == 0 and dirty.stdout.strip():
            commit += "-dirty"
        return commit

    def write_run_manifest(self, dry_run: bool = False) -> Path | None:
        """Record which references and code produced this run.

        Without this the IMGT release lives only in the config and in a stderr
        log line, so a result directory carries no evidence of which germline
        set it was built against. Written to aux/run_manifest_<run_id>.json at
        the start of every real run.
        """
        import json
        from datetime import datetime

        c = self.config
        if dry_run:
            log.info("[manifest] (dry-run) skipped")
            return None

        release = c.resolved_imgt_release()
        imgt_root = c.imgt_root()
        gapped = {
            seg: (imgt_root / f"concat_gapped_{seg}.fasta").is_file()
            for seg in ("V", "D", "J")
        }

        payload = {
            "run_id": c.run_id,
            "written_at": datetime.now().astimezone().isoformat(timespec="seconds"),
            "repseq": {
                "version": __version__,
                "git_commit": self._git_commit(),
                "argv": sys.argv,
            },
            "imgt": {
                # configured may be "latest"; resolved is what was actually used
                "configured": c.imgt_release,
                "resolved": release,
                "version_txt": c.imgt_version_txt(),
                "reference_root": str(imgt_root),
                "reference_root_exists": imgt_root.is_dir(),
                "gapped_reference_present": gapped,
            },
            "igblast": {"dirname": c.igblast_dirname, "c_region_db": c.c_region_db},
            "config": {
                "run_type": c.run_type,
                "input_type": c.input_type,
                "species": c.species,
                "locus": c.locus,
                "organism": c.organism,
                "dataset_root": str(c.dataset_root),
                "samplesheet": str(c.samplesheet) if c.samplesheet else None,
                "clone_threshold": c.clone_threshold,
                "clone_engine": c.clone_engine,
                "clone_mode": c.clone_mode,
                "nproc": c.nproc,
            },
        }

        c.aux_dir().mkdir(parents=True, exist_ok=True)
        out = c.aux_dir() / f"run_manifest_{c.run_id}.json"
        out.write_text(json.dumps(payload, indent=2) + "\n")

        log.info("[manifest] IMGT release: %s -> %s", c.imgt_release, release)
        if not all(gapped.values()):
            missing = [k for k, v in gapped.items() if not v]
            log.warning(
                "[manifest] gapped reference missing for %s in %s "
                "(Change-O MakeDb.py needs concat_gapped_V.fasta)",
                ",".join(missing), imgt_root,
            )
        log.info("[manifest] wrote %s", out)
        return out

    def run(
        self,
        dry_run: bool = False,
        preflight_only: bool = False,
        start_from: str | None = None,
        stop_after: str | None = None,
    ) -> None:
        """Execute the workflow steps in order."""
        self.preflight()
        if preflight_only:
            log.info("[preflight] OK")
            return

        c = self.config

        # Record references/code before any step runs, so a failed run still
        # leaves evidence of what it was pointed at.
        self.write_run_manifest(dry_run=dry_run)

        # If samplesheet provided, parse it and generate initial CSVs
        has_fastq_rows = False
        if c.samplesheet:
            self._samplesheet_rows = parse_samplesheet(Path(c.samplesheet))
            detected = detect_input_type(self._samplesheet_rows)
            if c.input_type == "fasta":
                c.input_type = detected
            # Re-apply qc_col_na default now that input_type is known.
            # __post_init__ only fills qc_col_na when it is falsy, so it must be
            # cleared first — otherwise the fasta default assigned at construction
            # time sticks and a fastq run silently QCs on c_call instead of
            # prcons/cregion (columns pRESTO produces and MakeDb does not).
            if not c.qc_col_na or (c.qc_col_na == c._QC_COL_NA_FASTA and c.input_type == "fastq"):
                c.qc_col_na = ""
                c.__post_init__()
            log.info("[samplesheet] %d samples, input_type=%s", len(self._samplesheet_rows), c.input_type)
            # Whether to run preprocess is decided per-row (a samplesheet may mix
            # fastq rows needing pRESTO with already-assembled fasta/10x rows),
            # not from the single batch-wide c.input_type default.
            has_fastq_rows = any(
                input_type_spec(t).needs_preprocess
                for t in group_rows_by_input_type(self._samplesheet_rows, c.input_type)
            )
            self._auto_disable_tigger_for_10x()
            self._generate_annotate_csv(dry_run=dry_run)
            if self._annotate_run_types and len(self._annotate_run_types) > 1:
                log.info("[samplesheet] mixed batch detected -> annotate run_types=%s",
                          self._annotate_run_types)
        else:
            has_fastq_rows = input_type_spec(c.input_type).needs_preprocess

        # Build step list: (display_name, method_name, is_bridge)
        steps: list[tuple[str, str, bool]] = []
        if has_fastq_rows:
            steps.append(("preprocess", "preprocess", False))
        steps.extend([
            ("annotate", "annotate", False),
            # Runs on the per-sample annotate output, before concat merges the
            # samples together and the evidence (which sample a molecule came
            # from) is gone.
            ("_bridge_contamination", "_bridge_contamination", True),
            ("_bridge_annotate_to_tigger", "_bridge_annotate_to_tigger", True),
        ])

        if c.locus == "TR":
            # TCR takes a different route from clone definition onward.
            #
            # T cells do not undergo somatic hypermutation, so every
            # SHM-dependent stage is either meaningless or actively wrong for
            # them:
            #   * tigger infers novel V alleles from mutation patterns -- with
            #     no SHM there is no signal to infer from.
            #   * partition/dtn_calc/infer_clone define clones by sequence
            #     DISTANCE, which assumes a bimodal distance-to-nearest
            #     distribution created by SHM. On real TCR data every subject
            #     failed threshold estimation ("distance-to-nearest density
            #     has NO valley (unimodal)") and fell back to a 95th
            #     percentile that the code itself labels "NOT a clonal
            #     threshold" -- and the configured BCR default (0.15) was then
            #     applied regardless.
            #   * create_germlines/collapse_duplicates/mutation/baseline all
            #     exist to quantify SHM.
            # The correct TCR definition -- same V, same J, same junction
            # length, identical junction -- is repseq.tcr_clone, used here.
            steps.append(("tcr_clone", "tcr_clone", False))
        else:
            steps.extend([
                ("tigger", "tigger", False),
                ("_bridge_tigger_to_partition", "_bridge_tigger_to_partition", True),
                ("partition", "partition", False),
                ("_bridge_partition_to_dtn", "_bridge_partition_to_dtn", True),
                ("dtn_calc", "dtn_calc", False),
                ("_bridge_dtn_to_downstream", "_bridge_dtn_to_downstream", True),
                ("dtn_visualize", "dtn_visualize", False),
                ("infer_clone", "infer_clone", False),
                ("create_germlines", "create_germlines", False),
                ("_bridge_germlines_to_collapse", "_bridge_germlines_to_collapse", True),
                ("collapse_duplicates", "collapse_duplicates", False),
                ("_bridge_collapse_to_mutation", "_bridge_collapse_to_mutation", True),
                ("mutation", "mutation", False),
                ("combine_mutation", "combine_mutation", False),
                ("clone_report", "clone_report", False),
            ])

        # start_from/stop_after must name a step that actually exists in
        # THIS run's dynamically-built list -- argparse only checks against
        # the static union of every possible step (STEP_NAMES), which still
        # accepts e.g. --start-from tigger on a locus="TR" run, where "tigger"
        # never appears (TR uses tcr_clone instead). Unvalidated, that made
        # start_from skip every step silently (0 steps run, exit 0) and
        # stop_after never match (running the whole pipeline instead of
        # stopping early) -- the exact opposite of what was asked, with
        # nothing to say so.
        visible_steps = [name for name, _, is_bridge in steps if not is_bridge]
        for label, requested in (("start_from", start_from), ("stop_after", stop_after)):
            if requested is not None and requested not in visible_steps:
                raise ValueError(
                    f"{label}={requested!r} is not a step in this run "
                    f"(locus={c.locus!r}, has_fastq_rows={has_fastq_rows}). "
                    f"Steps for this run: {visible_steps}"
                )

        # --start-from: skip steps until we reach the target
        skipping = bool(start_from)
        for step_name, method_name, is_bridge in steps:
            if skipping:
                if step_name == start_from:
                    skipping = False
                else:
                    # Recorded, not just skipped: a later step needs to tell
                    # "the step that produces my input did not run this time,
                    # so the file on disk is the intended input" from "it ran
                    # and produced nothing, so there is no input".
                    self._skipped_steps.append(step_name)
                    continue

            fn = getattr(self, method_name)
            if is_bridge:
                if not dry_run:
                    log.info("[bridge] %s", step_name)
                    fn()
            else:
                log.info("[step] %s", step_name)
                fn(dry_run=dry_run)

            # Free pRESTO intermediates as soon as preprocess is done rather
            # than waiting for the whole pipeline to finish: annotate onward
            # only ever reads the "-final_..." files presto_cleanup keeps
            # (see KEEP_PATTERNS), so nothing downstream depends on the
            # intermediate files this removes. Without this, a single bulk
            # run can sit on tens of GB of removable intermediates for the
            # entire annotate/tigger/.../mutation tail -- multiplied across
            # concurrent runs, that is what actually exhausts disk, not the
            # final per-run footprint.
            # Skip when stop_after=="preprocess": that call still exists to
            # let you stop right there and inspect the raw intermediates, and
            # cleaning them out from under that would defeat the point.
            if (not dry_run and step_name == "preprocess" and has_fastq_rows
                    and stop_after != "preprocess"
                    and getattr(c, "presto_cleanup", True)):
                self._presto_cleanup()

            # --stop-after: break after the target step completes
            if stop_after and step_name == stop_after:
                log.info("[stop-after] Stopping after '%s'", stop_after)
                break

        # Auto-cleanup pRESTO intermediate files after full pipeline
        if not dry_run and has_fastq_rows and not stop_after:
            if getattr(c, "presto_cleanup", True):
                self._presto_cleanup()

    # -----------------------------------------------------------------------
    # Samplesheet → initial annotate CSV
    # -----------------------------------------------------------------------

    def _generate_annotate_csv(self, *, dry_run: bool = False) -> None:
        """Generate bcr_input_annotate CSV(s) from samplesheet rows.

        Each row's *effective* input type is decided independently via
        ``row_input_type`` (its own single_cell flag), so a single samplesheet
        may mix bulk (fasta) and 10x rows under the same subject_id — matching
        the biological reality that a donor can be profiled by both bulk AbSeq
        and 10x scBCR. Rows are grouped by effective type and one CSV is
        written per group (``self._annotate_run_types`` records which run_types
        actually got a CSV, so ``annotate()`` knows how many batches to run).

        If a row has 'demux_file', split contigs by subject before annotation
        (10x rows only — demux is a single-cell multiplexing concept).
        """
        c = self.config
        rows = self._samplesheet_rows
        if not rows:
            return

        c.aux_dir().mkdir(parents=True, exist_ok=True)

        # Check for demux rows and split if needed. A 10x row is demultiplexed
        # only when a barcode->donor table actually exists for it: an explicit
        # demux_file in the samplesheet, else an auto-discovered one in the run's
        # 05_demultiplexing/ directory. Rows with neither pass through whole,
        # which is what single-donor samples in a mixed run need.
        from repseq.demux import find_demux_file

        expanded_rows = []
        n_auto = 0
        for row in rows:
            if row_input_type(row, c.input_type) != "10x":
                expanded_rows.append(row)
                continue
            demux_file = row.get("demux_file", "").strip()
            if not demux_file and c.demux_auto:
                demux_file = find_demux_file(row.get("filename", ""), row["sample_id"]) or ""
                if demux_file:
                    row = dict(row, demux_file=demux_file)
                    n_auto += 1
                    log.info("[demux] %s -> %s (auto)", row["sample_id"], Path(demux_file).name)
            if demux_file:
                expanded_rows.extend(self._demux_split(row, dry_run=dry_run))
            else:
                log.info("[demux] %s: no demux table found, not splitting", row["sample_id"])
                expanded_rows.append(row)
        if n_auto:
            log.info("[demux] auto-discovered demux tables for %d sample(s) in %s/",
                     n_auto, "05_demultiplexing")

        # Group rows by effective input type so bulk and 10x rows land in
        # separate CSVs (and are annotated in separate batches — see annotate()).
        rows_by_type = group_rows_by_input_type(expanded_rows, c.input_type)

        for eff_type, type_rows in rows_by_type.items():
            out_path = c.aux_dir() / f"bcr_input_annotate_{c.run_id}_{eff_type}.csv"
            with out_path.open("w", newline="") as fh:
                writer = csv.writer(fh)
                writer.writerow(["sample_id", "path_input_ig", "run_type", "path_10x_dir"])
                for row in type_rows:
                    writer.writerow(self._annotate_csv_row(row, eff_type))
            log.info("[samplesheet] Generated %s (%d samples)", out_path.name, len(type_rows))

        # Update samplesheet rows for downstream bridges
        self._samplesheet_rows = expanded_rows
        self._annotate_run_types = sorted(rows_by_type)

    def _annotate_csv_row(self, row: dict, eff_type: str) -> list[str]:
        """Build one annotate-CSV row: [sample_id, path_input_ig, run_type, path_10x_dir].

        The only per-input-type difference is where annotate reads sequences
        from: fastq rows point at what pRESTO will produce, 10x rows also carry
        the Cell Ranger directory so MakeDb can merge contig annotations, and
        everything else is an already-assembled FASTA given by ``filename``.
        """
        c = self.config
        sample_id = row["sample_id"]

        if eff_type == "fastq":
            # pRESTO has not run yet when this CSV is written; name the output it
            # will produce (annotate runs after preprocess).
            #
            # The file is chosen from config, NOT from what happens to be on
            # disk. Testing existence here made the choice depend on whether the
            # run had been executed before: this CSV is written before
            # preprocess, so a fresh run never saw the atleast-2 file and
            # silently fell back to the unfiltered one, while a re-run of the
            # same config picked atleast-2 and analysed a different (5x smaller)
            # set of sequences.
            presto_dir = c.data_dir() / "presto" / sample_id
            if c.presto_min_reads == 1:
                name = f"{sample_id}-final_collapse-unique.fasta"
            elif c.presto_min_reads == 2:
                name = f"{sample_id}-final_collapse-unique_atleast-2.fasta"
            else:
                # preprocess splits at 2 (SplitSeq --num 2 in bulk_abseq) and
                # converts only those two outputs to FASTA, so any other value
                # names a file that will never exist -- and annotate would fail
                # with a missing input long after preprocess finished.
                raise SystemExit(
                    f"ERROR: presto_min_reads={c.presto_min_reads} is not "
                    "available. pRESTO writes only the unfiltered set (1) and "
                    "the at-least-2 subset (2)."
                )
            return [sample_id, str(presto_dir / name), eff_type, ""]

        fn = row.get("filename", "")
        if input_type_spec(eff_type).uses_10x_annotations:
            # Raw Cell Ranger rows follow the convention that outs/ holds both the
            # contig FASTA and filtered_contig_annotations.csv, so the FASTA's
            # parent directory is enough. Demux-split rows do not: their
            # per-subject annotations are written next to the split FASTA under a
            # different name, so _demux_split records the exact file and it wins.
            tenx = row.get("path_10x_annot", "") or (str(Path(fn).parent) if fn else "")
            return [sample_id, fn, eff_type, tenx]
        return [sample_id, fn, eff_type, ""]

    def _demux_split(self, row: dict, *, dry_run: bool = False) -> list[dict]:
        """Split a multiplexed sample by demux assignment."""
        from repseq.demux import parse_demux_file, split_contigs_by_subject

        c = self.config
        sample_id = row["sample_id"]
        demux_file = c._resolve(row["demux_file"])
        demux_format = row.get("demux_format", "auto")
        fasta_path = row.get("filename", "")
        annot_path = str(Path(fasta_path).parent / "filtered_contig_annotations.csv")

        log.info("[demux] Splitting %s using %s", sample_id, demux_file)

        if dry_run:
            return [row]

        demux_df = parse_demux_file(demux_file, fmt=demux_format)
        label_to_subject = _parse_demux_subject_map(row.get("demux_subject_map", ""))
        split_dir = c.data_dir() / "demux" / sample_id
        results = split_contigs_by_subject(
            contig_fasta=fasta_path,
            contig_annot=annot_path if Path(annot_path).exists() else None,
            demux_df=demux_df,
            output_dir=split_dir,
            sample_id=sample_id,
            label_to_subject=label_to_subject,
        )

        expanded = []
        for r in results:
            if r["subject_id"] == "unassigned":
                continue
            new_row = dict(row)
            new_row["sample_id"] = r["sample_id"]
            new_row["subject_id"] = r["subject_id"]
            new_row["filename"] = r["fasta_path"]
            # Carry the split annotations file through to _annotate_csv_row.
            # Dropping it here is what previously left demuxed 10x samples
            # pointing at a non-existent filtered_contig_annotations.csv.
            if r.get("annot_path"):
                new_row["path_10x_annot"] = r["annot_path"]
            new_row.pop("demux_file", None)
            expanded.append(new_row)

        log.info("[demux] %s -> %d subjects (%d contigs)",
                 sample_id, len(expanded),
                 sum(r["n_contigs"] for r in results if r["subject_id"] != "unassigned"))
        # demux_subject_map is an explicit declaration of which donors this well
        # is supposed to contain. A declared donor that yields no contig is a
        # real finding (bad VDJ capture, barcode mismatch), not a detail — it
        # would otherwise just be missing from every downstream table.
        if label_to_subject:
            got = {r["subject_id"] for r in expanded}
            absent = sorted(set(label_to_subject.values()) - got)
            if absent:
                log.warning("[demux] %s: %d declared donor(s) got ZERO contigs "
                            "and will be absent from all downstream output: %s",
                            sample_id, len(absent), ", ".join(absent))
        return expanded

    # -----------------------------------------------------------------------
    # Bridge methods: auto-generate intermediate CSVs
    # -----------------------------------------------------------------------

    def _get_sample_ids(self) -> list[str]:
        """Get sample IDs from samplesheet or by scanning annotate input CSV."""
        import pandas as pd
        c = self.config
        if self._samplesheet_rows:
            return [r["sample_id"] for r in self._samplesheet_rows]
        csv_path = c.aux_dir() / f"bcr_input_annotate_{c.run_id}_{c.run_type}.csv"
        if csv_path.exists():
            df = pd.read_csv(csv_path)
            return df["sample_id"].astype(str).tolist()
        return []

    def _get_subject_sample_map(self) -> dict[str, list[str]]:
        """Return ordered dict of {group_key: [sample_id, ...]} from samplesheet.

        The grouping column is whatever ``config.col_subject`` points to — the
        caller decides whether to group per sample (``sample_id``) or per donor
        (``subject_id``) simply by setting that one config value. Falls back to
        ``sample_id`` when the chosen column is absent/empty for a row.
        Preserves insertion order so grouping is deterministic.
        """
        group_col = self.config.col_subject
        result: dict[str, list[str]] = {}
        # Stays None when the run was started from pre-existing annotate CSVs
        # instead of a samplesheet; the fallback below recovers sample ids from
        # that CSV, so treat it as "no rows" rather than iterating None.
        for row in self._samplesheet_rows or []:
            sample_id = row["sample_id"]
            group_key = str(row.get(group_col, "") or "").strip() or sample_id
            result.setdefault(group_key, []).append(sample_id)
        if not result:
            for sample_id in self._get_sample_ids():
                result.setdefault(sample_id, []).append(sample_id)
        return result

    def _concat_tsvs_for_subject(
        self,
        subject_id: str,
        sample_ids: list[str],
        input_dir: Path | list[Path],
        suffix: str,
        output_dir: Path,
        out_prefix: str,
    ) -> Path | None:
        """Concatenate per-sample TSVs into one subject-level TSV.

        ``input_dir`` may be a single directory or a list of candidate
        directories to search (e.g. ``annotate_fasta/`` and ``annotate_10x/``
        when a subject's samples were annotated in separate bulk/10x batches
        — see ``annotate()``/``_generate_annotate_csv``). Each sample_id is
        looked up in ``{dir}/{sample_id}/{sample_id}{suffix}`` (nested) or
        ``{dir}/{sample_id}{suffix}`` (flat), trying each candidate dir in order.
        Writes combined file to ``{output_dir}/{out_prefix}_{subject_id}.tsv``.
        Returns the output path, or None if no input files were found.
        """
        import pandas as pd

        input_dirs = [input_dir] if isinstance(input_dir, Path) else list(input_dir)

        # When pooling >1 sample under one subject, 10x cell barcodes can collide
        # across samples (shared whitelist). Prefix cell_id with sample_id so they
        # stay distinct; heavy and light are prefixed identically (same sample_id)
        # so per-cell H/L pairing is preserved. Single-sample subjects are left
        # unchanged for backward compatibility.
        multi_sample = len(sample_ids) > 1
        sample_meta = {r["sample_id"]: r for r in (self._samplesheet_rows or [])}
        dfs: list[pd.DataFrame] = []
        for sample_id in sample_ids:
            path = None
            matched_dir = None
            for d in input_dirs:
                nested = d / sample_id / f"{sample_id}{suffix}"
                flat = d / f"{sample_id}{suffix}"
                path = nested if nested.exists() else flat if flat.exists() else None
                if path is not None:
                    matched_dir = d
                    break
            if path is None:
                log.warning("  [concat] no file for sample %s (suffix=%s)", sample_id, suffix)
                continue
            df = pd.read_csv(path, sep="\t", low_memory=False)
            # Provenance columns added once, here, at the first point samples get
            # pooled under a subject — every later step (tigger/partition/clone/
            # germline/collapse/mutation) just reads and rewrites a TSV, so
            # whatever isn't already attached by this point never gets a second
            # chance to reappear.
            # Overwrite rather than insert: an input that already carries these
            # (AIRR-TSV passthrough) would make df.insert raise.
            df["subject_id"] = str(subject_id)
            df["sample_id"] = str(sample_id)
            for col in ("sample_id", "subject_id"):  # reversed -> subject_id ends up first
                df.insert(0, col, df.pop(col))
            if "cdr3" in df.columns:
                # .str.len() (not .astype(str).str.len()) so a missing CDR3 stays
                # NaN instead of becoming len("nan") == 3.
                df["cdr3_length"] = df["cdr3"].str.len()
            if "locus" in df.columns:
                # Heavy locus is IGH for BCR and TRB/TRD for TCR.
                df["is_hvy"] = (
                    df["locus"].astype(str).str.upper().isin({"IGH", "TRB", "TRD"}).astype(int)
                )
            # See _resolve_seq_type. Never clobber a seq_type the input
            # already carries (AIRR-TSV passthrough).
            meta = sample_meta.get(sample_id, {})
            if matched_dir is not None and "seq_type" not in df.columns:
                df["seq_type"] = _resolve_seq_type(
                    meta, matched_dir.name.removeprefix("annotate_")
                )
            if multi_sample and "cell_id" in df.columns:
                df["cell_id"] = f"{sample_id}_" + df["cell_id"].astype(str)
            # Carry through any populated biological/provenance samplesheet
            # columns (see SAMPLESHEET_METADATA_PASSTHROUGH) -- e.g. two draws
            # of the same sample_id at different timepoints would otherwise be
            # indistinguishable by the time collapse_duplicates() groups by
            # col_distinct_vec. Never clobber a column the input already
            # carries (AIRR-TSV passthrough), and skip blank values so an
            # unused column doesn't show up as an empty-string column.
            for col in SAMPLESHEET_METADATA_PASSTHROUGH:
                val = meta.get(col, "")
                out_col = SAMPLESHEET_METADATA_RENAME.get(col, col)
                # Not just "" -- a samplesheet round-tripped through
                # DataFrame.to_csv() writes missing values as the literal text
                # "nan", which is truthy and would be written verbatim into
                # tissue/cell_type for every row of that sample, then flow
                # unfiltered into collapse's grouping and every report keyed
                # on those columns. Same sentinel set qc.py already uses.
                if str(val).strip().lower() in _NA_TEXT:
                    continue
                if val and out_col not in df.columns:
                    df[out_col] = val
            dfs.append(df)

        if not dfs:
            return None

        output_dir.mkdir(parents=True, exist_ok=True)
        out_path = output_dir / f"{out_prefix}_{subject_id}.tsv"
        pd.concat(dfs, ignore_index=True).to_csv(out_path, sep="\t", index=False)
        log.info("  [concat] %s: %d samples → %s (%d rows)",
                 subject_id, len(dfs), out_path.name,
                 sum(len(d) for d in dfs))
        return out_path

    def _write_step_csv(self, filename: str, rows: list[dict], step_label: str = "") -> Path:
        """Write a step input CSV to aux_dir. Raises if rows is empty."""
        import pandas as pd
        if not rows:
            raise RuntimeError(
                f"Bridge produced 0 rows for {filename}. "
                f"Previous step ({step_label}) may have failed — check output files."
            )
        c = self.config
        out_path = c.aux_dir() / filename
        pd.DataFrame(rows).to_csv(out_path, index=False)
        log.info("  -> %s (%d rows)", out_path.name, len(rows))
        return out_path

    def _bridge_contamination(self, *, dry_run: bool = False) -> None:
        """Diagnose, and optionally clean, cross-sample contamination.

        A UMI is a random per-molecule barcode and each sample is its own
        library prep, so the same UMI on the same sequence in two samples means
        one molecule was counted twice -- index hopping or handling carryover.
        Sequence identity alone means nothing here, since one donor carries the
        same clone in several tissues; the UMI is what separates the two.

        This matters most for exactly the question these datasets are usually
        asked: a molecule left in the sample it never occupied shows up as
        cross-tissue clone sharing that did not happen.
        """
        import pandas as pd

        from repseq.qc import (
            check_cross_sample_contamination,
            drop_contaminant_minor_copies,
        )

        c = self.config
        if c.contamination_action == "off":
            return

        # Only bulk is testable. The check keys on (UMI, sequence) and takes
        # the UMI from sequence_id, which for pRESTO bulk output IS the UMI
        # barcode -- but not for the other modalities:
        #
        #   10x   sequence_id is the contig name (<cell barcode>_contig_N).
        #         Cell barcodes come from a fixed shared whitelist, so two 10x
        #         samples collide on them routinely, and a collided cell
        #         carrying the donor's genuinely shared clone gives an
        #         identical sequence too -- the pair then looks like
        #         contamination and drop_minor deletes real cross-tissue
        #         evidence.
        #   mAb   sequence_id is a plate well ID (SNU08_1A03). A cloned,
        #         Sanger-read panel has no UMI and no library prep to hop
        #         between, so there is nothing for this test to find; it has
        #         never matched one in practice. Excluding it says so rather
        #         than leaving a plate ID one collision away from deleting a
        #         panel antibody.
        #
        # No UMI, no test.
        # row_input_type(), not c.input_type: the batch default is only a
        # fallback for rows that declare nothing, and a sheet may legitimately
        # mix formats. Passing the batch value classified a single_cell row as
        # bulk whenever the batch looked like fastq (so 10x went INTO the
        # test, which is the data-loss path this gate exists to close), and
        # classified every bulk row as 10x whenever the YAML said
        # input_type: "10x" (so the test never ran at all).
        modality = {
            r["sample_id"]: _resolve_seq_type(r, row_input_type(r, c.input_type))
            for r in (self._samplesheet_rows or [])
        }
        candidates = sorted(
            p for d in c.data_dir().glob("annotate_*")
            for p in d.glob("*/*_qc-pass.tsv")
        )
        paths, skipped = [], {}
        for p in candidates:
            # A sample absent from the sheet keeps the old behaviour (tested),
            # since its directory is the only evidence available.
            kind = modality.get(p.parent.name, "10x" if p.parent.parent.name == "annotate_10x" else "bulk")
            if kind == "bulk":
                paths.append(p)
            else:
                skipped.setdefault(kind, []).append(p.parent.name)
        for kind, names in sorted(skipped.items()):
            log.info(
                "[contamination] skipping %d %s sample(s) (%s): sequence_id is "
                "not a UMI there, so the (UMI, sequence) test cannot tell "
                "contamination from genuine clone sharing",
                len(names), kind, ", ".join(names),
            )
        if len(paths) < 2:
            log.info("[contamination] fewer than 2 samples; nothing to compare")
            return
        if dry_run:
            log.info("[contamination] (dry-run) would check %d samples", len(paths))
            return

        dfs = {p.parent.name: pd.read_csv(p, sep="\t", low_memory=False) for p in paths}
        by_name = {p.parent.name: p for p in paths}

        overlaps = check_cross_sample_contamination(dfs)
        c.aux_dir().mkdir(parents=True, exist_ok=True)
        report = c.aux_dir() / "cross_sample_contamination.csv"
        overlaps.to_csv(report, index=False)

        if overlaps.empty:
            log.info("[contamination] none detected across %d samples", len(dfs))
            return

        worst = max(overlaps["pct_of_s1"].max(), overlaps["pct_of_s2"].max())
        log.info("[contamination] %d sample pairs share molecules, worst %.2f%% "
                 "-> %s", len(overlaps), worst, report)
        if worst >= 1.0:
            # Below a percent this is background carryover; at a percent it is
            # enough to move a cross-sample comparison and wants a human.
            log.warning("[contamination] %.2f%% of a sample is shared with "
                        "another; inspect %s before trusting cross-sample "
                        "comparisons", worst, report)

        if c.contamination_action != "drop_minor":
            return

        cleaned, dropped = drop_contaminant_minor_copies(
            dfs, min_ratio=c.contamination_min_ratio
        )
        if dropped.empty:
            log.info("[contamination] no pair had a clear enough read-depth "
                     "winner (min ratio %g); nothing removed", c.contamination_min_ratio)
            return

        dropped.to_csv(c.aux_dir() / "contamination_dropped.csv", index=False)

        # Removing the rows from _qc-pass.tsv alone changes nothing: the bridge
        # into tigger reads the per-chain splits (_qc-pass_heavy_pr.tsv and
        # friends) that annotate wrote from the uncleaned table, so the rows
        # survive into the analysis while the log claims they were removed.
        # Drop the identified (UMI, sequence) pairs from every qc-pass file.
        n_rows = 0
        for name, df in cleaned.items():
            gone = set(dfs[name].index) - set(df.index)
            if not gone:
                continue
            key = dfs[name].loc[sorted(gone)].apply(
                lambda r: f"{r['sequence_id']}|{r['sequence_alignment']}", axis=1
            )
            keys = set(key)
            for path in sorted(by_name[name].parent.glob(f"{name}_qc-pass*.tsv")):
                t = pd.read_csv(path, sep="\t", low_memory=False)
                if t.empty or "sequence_id" not in t.columns:
                    continue
                mask = (
                    t["sequence_id"].astype(str) + "|"
                    + t["sequence_alignment"].astype(str)
                ).isin(keys)
                if mask.any():
                    t[~mask].to_csv(path, sep="\t", index=False)
                    n_rows += int(mask.sum())
        log.info("[contamination] removed %d trace copies (%d rows across the "
                 "qc-pass tables) -> %s", len(dropped), n_rows,
                 c.aux_dir() / "contamination_dropped.csv")

    def _bridge_annotate_to_tigger(self) -> None:
        """After annotate: concat per-sample TSVs by subject, generate tigger input CSV."""
        c = self.config
        # A subject's samples may have been split across bulk/10x annotate
        # batches (see annotate()/_generate_annotate_csv), each writing to its
        # own annotate_{run_type}/ dir. Search all of them so a subject with
        # e.g. one bulk sample + one 10x sample gets both concatenated together.
        run_types = self._annotate_run_types or [c.run_type]
        annotate_dir = [c.data_dir() / f"annotate_{rt}" for rt in run_types]
        concat_dir = c.data_dir() / "concat_by_subject"
        subject_map = self._get_subject_sample_map()
        rows = []
        for subject_id, sample_ids in subject_map.items():
            heavy = self._concat_tsvs_for_subject(
                subject_id, sample_ids, annotate_dir,
                "_qc-pass_heavy_pr.tsv", concat_dir, "annotate_heavy",
            )
            if heavy is None:
                # fallback: try _qc-pass.tsv (no heavy/light split)
                heavy = self._concat_tsvs_for_subject(
                    subject_id, sample_ids, annotate_dir,
                    "_qc-pass.tsv", concat_dir, "annotate_heavy",
                )
            light = self._concat_tsvs_for_subject(
                subject_id, sample_ids, annotate_dir,
                "_qc-pass_light_pr.tsv", concat_dir, "annotate_light",
            )
            if heavy is None:
                log.warning("  no annotate output found for subject %s", subject_id)
                continue
            row: dict = {"subj": subject_id, "path_db_heavy": str(heavy)}
            if light is not None:
                row["path_db_light"] = str(light)
            rows.append(row)

        self._write_step_csv(
            f"bcr_input_tigger_{c.run_id}_{c.run_type}.csv", rows, "annotate"
        )

    def _bridge_tigger_to_partition(self) -> None:
        """After tigger: scan for subject-level tigger output, generate partition input CSV.

        Tigger outputs one file per subject (subject_id). For propagate/hl mode,
        falls back to concat_by_subject light files if tigger didn't produce light output.
        """
        c = self.config
        tigger_dir = c.data_dir() / "tigger"
        concat_dir = c.data_dir() / "concat_by_subject"
        need_light = c.clone_mode in ("hl", "propagate")
        subject_map = self._get_subject_sample_map()
        rows = []
        for subject_id in subject_map:
            if c.run_tigger:
                heavy = tigger_dir / f"tigger_heavy_{subject_id}.tsv"
            else:
                # tigger skipped entirely -> feed partition the pre-genotyping
                # concat file directly (its v_call is what col_v_genotyped now
                # points at, per __post_init__).
                heavy = concat_dir / f"annotate_heavy_{subject_id}.tsv"
            # Same gate as heavy: with tigger off, a tigger_light_*.tsv on
            # disk is a PREVIOUS run's output, not this one's.
            light = (tigger_dir / f"tigger_light_{subject_id}.tsv" if c.run_tigger
                     else concat_dir / f"annotate_light_{subject_id}.tsv")
            # Fallback: light from concat_by_subject (tigger only processes heavy)
            if not light.exists() and need_light:
                light = concat_dir / f"annotate_light_{subject_id}.tsv"
            if heavy.exists():
                row: dict = {"subj": subject_id, "path_db_heavy": str(heavy)}
                if light.exists() and need_light:
                    row["path_db_light"] = str(light)
                elif need_light:
                    log.warning("  [bridge] subject %s: NO light input (%s) — "
                                "light chain absent from all downstream output",
                                subject_id, light.name)
                rows.append(row)
            else:
                log.warning("  no tigger output found for subject %s", subject_id)

        self._write_step_csv(
            f"bcr_input_partition_{c.run_id}_{c.run_type}.csv", rows, "tigger"
        )

    def _bridge_partition_to_dtn(self) -> None:
        """After partition: generate dtn_calc input CSV pointing to partition outputs."""
        c = self.config
        partition_dir = c.data_dir() / "partition"
        # propagate also partitions by HL (see partition()'s hl_flag) — only the
        # later clustering step in infer_clone stays heavy-only for it.
        out_suffix = "_groupByHL" if c.clone_mode in ("hl", "propagate") else "_groupByHonly"
        subject_map = self._get_subject_sample_map()
        rows = []
        for subject_id in subject_map:
            heavy = partition_dir / f"dtn{out_suffix}_{subject_id}.tsv"
            if heavy.exists():
                rows.append({"subj": subject_id, "path_db_heavy": str(heavy)})
            else:
                log.warning("  no partition output found for subject %s", subject_id)
        self._write_step_csv(
            f"bcr_input_dtn_{c.run_id}_{c.run_type}.csv", rows, "partition"
        )

    def _bridge_dtn_to_downstream(self) -> None:
        """After dtn_calc: generate dtn_visual CSV and infer_clone CSV."""
        c = self.config
        dtn_dir = c.data_dir() / "dtn_calc"
        concat_dir = c.data_dir() / "concat_by_subject"
        tigger_dir = c.data_dir() / "tigger"
        heavy_light = c.clone_mode in ("hl", "propagate")
        out_suffix = "_groupByHL" if heavy_light else "_groupByHonly"

        vis_rows = []
        clone_rows = []
        subject_map = self._get_subject_sample_map()
        for subject_id in subject_map:
            dtn_file = dtn_dir / f"dtn{out_suffix}_{subject_id}.tsv"
            if dtn_file.exists():
                vis_rows.append({"subj": subject_id})
                row: dict = {"subj": subject_id, "path_dtn": str(dtn_dir)}
                # For propagate mode: pass subject-level light chain path to
                # infer_clone. Prefer tigger's light output, exactly as the
                # partition bridge does: create_germlines later reads both
                # chains with col_v_genotyped ("v_call_genotyped"), a column
                # only the tigger table carries, so handing over the pre-tigger
                # concat left every light germline unbuildable and the light
                # germ-pass file deleted as empty.
                if c.clone_mode == "propagate":
                    # Gated on run_tigger like the heavy side. Without the
                    # gate, a re-run in an existing run dir with tigger off
                    # picked up the PREVIOUS run's tigger_light_*.tsv while
                    # heavy came from this run's concat -- two tables of
                    # different vintage, possibly a different IMGT release,
                    # fed to the same clone call.
                    light = None
                    if c.run_tigger:
                        cand = tigger_dir / f"tigger_light_{subject_id}.tsv"
                        light = cand if cand.exists() else None
                    if light is None:
                        cand = concat_dir / f"annotate_light_{subject_id}.tsv"
                        light = cand if cand.exists() else None
                    if light is not None:
                        row["path_db_light"] = str(light)
                clone_rows.append(row)
            else:
                log.warning("  no dtn output found for subject %s", subject_id)

        self._write_step_csv(
            f"bcr_input_dtn_visual_{c.run_id}_{c.run_type}.csv", vis_rows, "dtn_calc"
        )
        self._write_step_csv(
            f"bcr_input_infer_clone_{c.run_id}_{c.run_type}.csv", clone_rows, "dtn_calc"
        )

    def _bridge_germlines_to_collapse(self) -> None:
        """After create_germlines: scan for subject-level germ-pass files, generate collapse CSV."""
        c = self.config
        create_dir = c.data_dir() / "create_germline"
        subject_map = self._get_subject_sample_map()
        rows = []
        for subject_id in subject_map:
            heavy = create_dir / f"{subject_id}_heavy_germ-pass.tsv"
            light = create_dir / f"{subject_id}_light_germ-pass.tsv"
            if not heavy.exists():
                candidates = sorted(create_dir.glob(f"{subject_id}_heavy*germ-pass*.tsv"))
                if candidates:
                    heavy = candidates[0]
            if heavy.exists():
                row: dict = {"subj": subject_id, "path_db_heavy": str(heavy)}
                if light.exists():
                    row["path_db_light"] = str(light)
                elif c.clone_mode == "propagate":
                    # Only propagate produces light output; in heavy/hl mode its
                    # absence is expected, not a problem.
                    log.warning("  [bridge] subject %s: NO light input (%s) — "
                                "light chain absent from all downstream output",
                                subject_id, light.name)
                rows.append(row)
            else:
                log.warning("  no germline output found for subject %s", subject_id)

        self._write_step_csv(
            f"bcr_input_collapse_duplicate_{c.run_id}_{c.run_type}.csv", rows, "create_germlines"
        )

    def _bridge_collapse_to_mutation(self) -> None:
        """After collapse: scan for subject-level collapsed files, generate mutation CSV."""
        c = self.config
        collapse_dir = c.data_dir() / "collapse_dup"
        create_dir = c.data_dir() / "create_germline"
        subject_map = self._get_subject_sample_map()
        rows = []
        for subject_id in subject_map:
            if c.run_collapse:
                heavy = collapse_dir / f"collapse_dups_heavy_{subject_id}.tsv"
                light = collapse_dir / f"collapse_dups_light_{subject_id}.tsv"
            else:
                # collapse_duplicates skipped entirely (10x) -> feed mutation
                # the germ-pass files directly, unchanged.
                heavy = create_dir / f"{subject_id}_heavy_germ-pass.tsv"
                light = create_dir / f"{subject_id}_light_germ-pass.tsv"
            if heavy.exists():
                row: dict = {"subj": subject_id, "path_db_heavy": str(heavy)}
                if light.exists():
                    row["path_db_light"] = str(light)
                elif c.clone_mode == "propagate":
                    # Only propagate produces light output; in heavy/hl mode its
                    # absence is expected, not a problem.
                    log.warning("  [bridge] subject %s: NO light input (%s) — "
                                "light chain absent from all downstream output",
                                subject_id, light.name)
                rows.append(row)
            else:
                log.warning("  no collapse output found for subject %s", subject_id)

        self._write_step_csv(
            f"bcr_input_mutation_{c.run_id}_{c.run_type}.csv", rows, "collapse_duplicates"
        )

    # -----------------------------------------------------------------------
    # Utilities
    # -----------------------------------------------------------------------

    def _ensure_dirs(self, *paths: Path) -> None:
        for path in paths:
            path.mkdir(parents=True, exist_ok=True)

    def _run_cmd(
        self,
        cmd: Sequence[str],
        *,
        dry_run: bool = False,
        retries: int = 0,
        retry_sleep_s: float = 1.0,
    ) -> None:
        final_cmd: List[str] = list(cmd)
        if self.config.conda_env:
            final_cmd = [
                "conda",
                "run",
                "--no-capture-output",
                "-n",
                self.config.conda_env,
                *cmd,
            ]

        log.info(" ".join(final_cmd))
        if not dry_run:
            for attempt in range(retries + 1):
                try:
                    subprocess.run(final_cmd, check=True)
                    break
                except subprocess.CalledProcessError:
                    if attempt >= retries:
                        raise
                    time.sleep(retry_sleep_s)

    def _repo_script(self, name: str) -> Path:
        return self.config.repo_root() / name

    def _repo_or_old_script(self, name: str) -> Path:
        in_root = self._repo_script(name)
        if in_root.exists():
            return in_root
        in_old = self._repo_script("old") / name
        if in_old.exists():
            return in_old
        raise FileNotFoundError(f"Required script not found in repo root or old/: {name}")

    @staticmethod
    def _assert_exists(path: Path, label: str) -> None:
        if not path.exists():
            raise FileNotFoundError(f"Missing {label}: {path}")

    @staticmethod
    def _assert_command(name: str) -> None:
        if shutil.which(name) is None:
            raise FileNotFoundError(f"Required executable not found in PATH: {name}")

    def _ensure_reference(self) -> None:
        """Build the IMGT germline + IgBLAST database if they are not there yet.

        Downloads from IMGT (scripts/fetch_imgt.py) and builds the BLAST
        databases (scripts/setup_igblast.py). Both are skipped when the target
        already exists, so this is a no-op on every run after the first.

        Set ``auto_fetch_reference: false`` to keep the old behaviour of failing
        with "IMGT root not found" -- appropriate on an offline machine, or when
        the reference is deliberately pinned and must not be re-fetched.
        """
        c = self.config
        if not getattr(c, "auto_fetch_reference", True):
            return
        imgt_ok = c.imgt_root().exists()
        blast_ok = c.igblast_binary().exists()
        if imgt_ok and blast_ok:
            return

        scripts = Path(__file__).resolve().parents[3] / "scripts"
        fetch, setup = scripts / "fetch_imgt.py", scripts / "setup_igblast.py"
        if not fetch.exists() or not setup.exists():
            log.warning("[preflight] reference missing and %s not found; "
                        "cannot auto-build", scripts)
            return

        imgtdb = Path(c.dataset_root).parent / "imgtdb_base"
        # 'latest' is fetch_imgt.py's own default (it scrapes the current IMGT
        # release), so pass the label through only when it is pinned.
        rel = [] if c.imgt_release in ("", "latest") else ["--imgt-release", c.imgt_release]

        if not imgt_ok:
            log.info("[preflight] IMGT reference not found at %s -- downloading", c.imgt_root())
            self._run_step_cmd(
                [sys.executable, str(fetch), "-o", str(imgtdb),
                 "--species", c.species.replace("_", " "), "--locus", c.locus, *rel],
                "fetch_imgt")
        if not blast_ok or not imgt_ok:
            log.info("[preflight] building IgBLAST database under %s", c.dataset_root)
            self._run_step_cmd(
                [sys.executable, str(setup), "--imgtdb", str(imgtdb),
                 "--output", str(c.dataset_root), "--locus", c.locus, *rel],
                "setup_igblast")

    def _run_step_cmd(self, cmd: list[str], label: str) -> None:
        log.info("[%s] %s", label, " ".join(cmd))
        r = subprocess.run(cmd)
        if r.returncode != 0:
            raise SystemExit(
                f"{label} failed (exit {r.returncode}). Build the reference manually:\n"
                f"  python scripts/fetch_imgt.py -o imgtdb_base\n"
                f"  python scripts/setup_igblast.py --imgtdb imgtdb_base --output <dataset_root>\n"
                f"or set auto_fetch_reference: false in the config to skip this step."
            )

    def preflight(self) -> None:
        c = self.config
        log.info("[preflight] input_type=%s, run_type=%s", c.input_type, c.run_type)

        # Runtime tools.
        if c.conda_env:
            self._assert_command("conda")
        else:
            self._assert_command("python")

        # Core run paths (create if needed when samplesheet is provided).
        self._assert_exists(c.dataset_root, "dataset root")
        if c.samplesheet:
            # Auto-create run directory structure
            c.run_root().mkdir(parents=True, exist_ok=True)
            c.aux_dir().mkdir(parents=True, exist_ok=True)
            c.data_dir().mkdir(parents=True, exist_ok=True)
        else:
            self._assert_exists(c.run_root(), "run directory")
            self._assert_exists(c.aux_dir(), "aux directory")

        # Samplesheet validation
        if c.samplesheet:
            self._assert_exists(Path(c.samplesheet), "samplesheet")

        # A samplesheet may mix fastq rows (need pRESTO) with already-assembled
        # fasta/10x rows (need IgBLAST only) under the same subject_id, so both
        # sets of prerequisites are checked independently based on what's
        # actually present, rather than treating input_type as one exclusive mode.
        if c.samplesheet:
            present = group_rows_by_input_type(parse_samplesheet(Path(c.samplesheet)), c.input_type)
            has_fastq = any(input_type_spec(t).needs_preprocess for t in present)
            has_fasta_or_10x = any(not input_type_spec(t).needs_preprocess for t in present)
            has_10x = "10x" in present
        else:
            has_fastq = input_type_spec(c.input_type).needs_preprocess
            has_fasta_or_10x = not has_fastq
            has_10x = c.run_type == "10x"

        if has_10x and c.run_collapse:
            raise SystemExit(
                "config error: run_collapse=true (the default) is not supported for 10x "
                "data, but this run includes 10x samples (run_type='10x'). "
                "collapse_duplicates merges rows within a clone whose sequence_alignment "
                "is byte-identical -- a hygiene step for bulk AIRR-seq, where an identical "
                "read could be a PCR/sequencing duplicate of one molecule with no way to "
                "tell that apart from an independent read. 10x already resolves that "
                "ambiguity at the cell-barcode+UMI level: every row surviving cell-level QC "
                "is already a distinct, confirmed single cell, so there are no duplicate "
                "reads left to collapse. Running it anyway would instead merge rows across "
                "DIFFERENT cells whenever they happen to share a sequence, silently "
                "destroying real clonal-expansion information (how many cells share a "
                "clone). The reference analysis never runs this step for 10x (no "
                "collapse_dup/ output, no collapse_count column anywhere in it). "
                "Set run_collapse: false in the config (or pass --no-collapse) for 10x runs."
            )

        if has_fastq:
            if not c.samplesheet:
                sample_list = c.aux_dir() / f"sample_list_{c.run_id}.csv"
                self._assert_exists(sample_list, "sample list CSV for FASTQ preprocessing")
            pp = c.preprocess or {}
            if not pp:
                log.warning("[preflight] samplesheet has fastq rows but no preprocess config found")

        if has_fasta_or_10x:
            # FASTA/10x rows: need IgBLAST + an IMGT germline reference.
            # scripts/fetch_imgt.py + scripts/setup_igblast.py can build both,
            # but nothing used to invoke them, so a fresh checkout failed here
            # with a bare "IMGT root not found" and no hint about the fix.
            self._ensure_reference()
            self._assert_exists(c.igblast_root(), "igblast root")
            self._assert_exists(c.igblast_binary(), "igblast binary")
            self._assert_exists(c.imgt_root(), "IMGT root")
            if not c.samplesheet:
                annotate_csv = c.aux_dir() / f"bcr_input_annotate_{c.run_id}_{c.run_type}.csv"
                self._assert_exists(annotate_csv, "annotate input CSV")

        # Verify repseq package is importable
        try:
            import repseq  # noqa: F401
        except ImportError:
            log.warning("[preflight] repseq package not installed; run 'pip install -e .'")


    # -----------------------------------------------------------------------
    # Cleanup
    # -----------------------------------------------------------------------

    def _presto_cleanup(self) -> None:
        """Log pRESTO intermediate file counts and remove them."""
        c = self.config
        presto_dir = c.data_dir() / "presto"
        if not presto_dir.is_dir():
            return
        log.info("[cleanup] Summarizing and cleaning pRESTO intermediates")
        cmd = [
            sys.executable, "-m", "repseq.cli.presto_cleanup",
            str(presto_dir), "--clean",
        ]
        try:
            self._run_cmd(cmd, dry_run=False)
        except Exception as e:
            log.warning("[cleanup] pRESTO cleanup failed: %s", e)

    # -----------------------------------------------------------------------
    # Steps
    # -----------------------------------------------------------------------

    def preprocess(self, *, dry_run: bool = False) -> None:
        """Run pRESTo preprocessing (FASTQ → FASTA) for the samplesheet's fastq rows.

        A samplesheet may mix fastq rows with already-assembled fasta/10x rows
        (see row_input_type); the underlying tools require filename_R1/filename_R2
        on every row given, so only the fastq subset is written to a filtered
        samplesheet before being passed through.

        ``preprocess.protocol`` selects which pRESTO pipeline shape to run:
          * "abseq" (default) -- template-switch protocols (AbSeq): Read 2 carries
            a generic TS primer with no isotype info, so isotype is recovered via
            a separate post-assembly C-region alignment (path_ic, required).
          * "dual_primer" -- protocols where BOTH reads carry a real gene-specific
            primer (e.g. Vollmers2013, Stern2014): isotype is already known from
            the C-primer identity, so path_ic is not used; mp_uidlen (UMI length
            before the Read 2 primer) is required, and mp_r1_start (default 0)
            covers protocols where Read 1 also carries its own leading UMI.
          * "no_umi" -- paired-end, dual gene-specific primer, but NO UMI at all
            (e.g. Greiff2014): AssemblePairs runs directly on the raw mates
            (no BuildConsensus/PairSeq), and PCR duplicates are removed via
            CollapseSeq's own DUPCOUNT instead of a summed CONSCOUNT.
          * "single_end" -- single-end, MID-multiplexed, non-UMI (e.g. Jiang2013,
            Roche 454): one read per sample, no pairing/assembly at all. This
            shape doesn't fit the batch's shared R1/R2 samplesheet (see
            row_input_type), so it requires its OWN dedicated samplesheet
            (preprocess.samplesheet, columns sample_id + filename) rather than
            reusing the run's main c.samplesheet.
        """
        c = self.config
        pp = c.preprocess or {}
        protocol = pp.get("protocol", "abseq")
        # Reject unknown protocols outright: without this, a typo
        # ("no_umi_typo", "No_UMI", "greiff2014") silently falls through to
        # the abseq branch and runs a completely different pipeline, failing
        # much later on a missing path_ic/ref_v key with a message that never
        # mentions the protocol.
        _KNOWN_PROTOCOLS = ("abseq", "dual_primer", "no_umi", "single_end")
        if protocol not in _KNOWN_PROTOCOLS:
            raise ValueError(
                f"unknown preprocess.protocol {protocol!r}; expected one of: "
                f"{', '.join(_KNOWN_PROTOCOLS)}"
            )
        if protocol == "single_end":
            required_keys = ["primer_mid", "primer_v", "primer_c", "samplesheet"]
            missing = [k for k in required_keys if k not in pp]
            if missing:
                raise ValueError(
                    f"fastq preprocessing (protocol=single_end) requires preprocess "
                    f"config keys: {', '.join(missing)}\n"
                    "Uncomment and fill the 'preprocess:' section in pipeline_config.yml"
                )
            cmd = [
                sys.executable, "-m", "repseq.cli.bulk_single_end",
                "-J", c.run_id,
                "-T", str(c.dataset_root),
                "-Y", str(c.nproc),
                "-H", str(c._resolve(pp["primer_mid"])),
                "-V", str(c._resolve(pp["primer_v"])),
                "-C", str(c._resolve(pp["primer_c"])),
                "--fs-minlen", str(pp.get("fs_minlen", 300)),
                "-N", str(pp.get("cs_miss", 20)),
                "--samplesheet", str(c._resolve(pp["samplesheet"])),
            ]
            self._run_cmd(cmd, dry_run=dry_run)
            return
        if protocol == "no_umi":
            # No ref_v: AssemblePairs runs in "align" mode (raw overlap-based
            # assembly), unlike bulk_abseq.py's reference-guided "sequential" mode.
            # Role-named keys (primer_v / primer_c), NOT read-indexed
            # (primer_r1 / primer_r2) as the abseq/dual_primer branches use.
            # bulk_no_umi assembles the mates FIRST and then finds both
            # primers on the single assembled read, so "which read" is not
            # the useful question -- and read-indexed names actively invite
            # the wrong mapping here, since this protocol carries the
            # V-segment primer on Read 2 and the C-region primer on Read 1
            # (the reverse of the abseq/dual_primer convention). Matches how
            # the single_end branch names its keys.
            required_keys = ["primer_v", "primer_c"]
            missing = [k for k in required_keys if k not in pp]
            if missing:
                raise ValueError(
                    f"fastq preprocessing (protocol=no_umi) requires preprocess "
                    f"config keys: {', '.join(missing)}\n"
                    "Uncomment and fill the 'preprocess:' section in pipeline_config.yml"
                )
            cmd = [
                sys.executable, "-m", "repseq.cli.bulk_no_umi",
                "-J", c.run_id,
                "-T", str(c.dataset_root),
                "-Y", str(c.nproc),
                "-H", str(c._resolve(pp["primer_v"])),
                "-I", str(c._resolve(pp["primer_c"])),
                "--mp-v-start", str(pp.get("mp_v_start", 4)),
                "--mp-c-start", str(pp.get("mp_c_start", 4)),
                "-M", pp.get("coord", "sra"),
                "-N", str(pp.get("cs_miss", 20)),
            ]
            if c.samplesheet:
                fastq_rows = [
                    r for r in (self._samplesheet_rows or [])
                    if input_type_spec(row_input_type(r, c.input_type)).needs_preprocess
                ]
                all_fastq = self._samplesheet_rows is not None and len(fastq_rows) == len(self._samplesheet_rows)
                if all_fastq:
                    cmd += ["--samplesheet", str(c._resolve(c.samplesheet))]
                else:
                    fastq_sheet = c.aux_dir() / f"samplesheet_fastq_{c.run_id}.csv"
                    if not dry_run:
                        self._write_filtered_samplesheet(fastq_sheet, fastq_rows)
                    cmd += ["--samplesheet", str(fastq_sheet)]
            self._run_cmd(cmd, dry_run=dry_run)
            return
        if protocol == "dual_primer":
            required_keys = ["primer_r1", "primer_r2", "ref_v", "mp_uidlen"]
            missing = [k for k in required_keys if k not in pp]
            if missing:
                raise ValueError(
                    f"fastq preprocessing (protocol=dual_primer) requires preprocess "
                    f"config keys: {', '.join(missing)}\n"
                    "Uncomment and fill the 'preprocess:' section in pipeline_config.yml"
                )
            cmd = [
                sys.executable, "-m", "repseq.cli.bulk_dual_primer",
                "-J", c.run_id,
                "-T", str(c.dataset_root),
                "-Y", str(c.nproc),
                "-H", str(c._resolve(pp["primer_r1"])),
                "-I", str(c._resolve(pp["primer_r2"])),
                "-L", str(c._resolve(pp["ref_v"])),
                "--mp-uidlen", str(pp["mp_uidlen"]),
                "--mp-r1-start", str(pp.get("mp_r1_start", 0)),
                "-M", pp.get("coord", "illumina"),
                "-N", str(pp.get("cs_keep", "false")),
            ]
            if c.samplesheet:
                fastq_rows = [
                    r for r in (self._samplesheet_rows or [])
                    if input_type_spec(row_input_type(r, c.input_type)).needs_preprocess
                ]
                all_fastq = self._samplesheet_rows is not None and len(fastq_rows) == len(self._samplesheet_rows)
                if all_fastq:
                    cmd += ["--samplesheet", str(c._resolve(c.samplesheet))]
                else:
                    fastq_sheet = c.aux_dir() / f"samplesheet_fastq_{c.run_id}.csv"
                    if not dry_run:
                        self._write_filtered_samplesheet(fastq_sheet, fastq_rows)
                    cmd += ["--samplesheet", str(fastq_sheet)]
            self._run_cmd(cmd, dry_run=dry_run)
            return

        required_keys = ["primer_r1", "primer_r2", "path_ic", "ref_v"]
        missing = [k for k in required_keys if k not in pp]
        if missing:
            raise ValueError(
                f"fastq preprocessing requires preprocess config keys: {', '.join(missing)}\n"
                "Uncomment and fill the 'preprocess:' section in pipeline_config.yml"
            )
        cmd = [
            sys.executable, "-m", "repseq.cli.bulk_abseq",
            "-J", c.run_id,
            "-T", str(c.dataset_root),
            "-Y", str(c.nproc),
            "-A", str(pp.get("run_phix_removal", "false")),
            "-P", "false",
            "-B", "true",
            "-H", str(c._resolve(pp["primer_r1"])),
            "-I", str(c._resolve(pp["primer_r2"])),
            "-K", str(c._resolve(pp["path_ic"])),
            "-L", str(c._resolve(pp["ref_v"])),
            "-M", pp.get("coord", "illumina"),
            "-N", str(pp.get("cs_keep", "false")),
            "--sample-workers", str(pp.get("sample_workers", 1)),
            # bulk_abseq.py itself defaults to 17, so this was easy to miss:
            # without forwarding it explicitly, a config that overrides
            # mp_uidlen to something other than 17 is silently ignored and
            # Read 2's UMI gets cut at the wrong position.
            "--mp-uidlen", str(pp.get("mp_uidlen", 17)),
            "--skip-existing", "true" if c.preprocess_skip_existing else "false",
        ]
        if pp.get("script_phix_removal"):
            cmd += ["-C", str(c._resolve(pp["script_phix_removal"]))]
        if pp.get("script_fastq2fasta"):
            cmd += ["-E", str(c._resolve(pp["script_fastq2fasta"]))]
        if pp.get("ref_phix"):
            cmd += ["-G", str(c._resolve(pp["ref_phix"]))]
        if c.samplesheet:
            fastq_rows = [
                r for r in (self._samplesheet_rows or [])
                if input_type_spec(row_input_type(r, c.input_type)).needs_preprocess
            ]
            all_fastq = self._samplesheet_rows is not None and len(fastq_rows) == len(self._samplesheet_rows)
            if all_fastq:
                cmd += ["--samplesheet", str(c._resolve(c.samplesheet))]
            else:
                fastq_sheet = c.aux_dir() / f"samplesheet_fastq_{c.run_id}.csv"
                if not dry_run:
                    self._write_filtered_samplesheet(fastq_sheet, fastq_rows)
                cmd += ["--samplesheet", str(fastq_sheet)]
        self._run_cmd(cmd, dry_run=dry_run)

    def _write_filtered_samplesheet(self, out_path: Path, rows: list[dict]) -> None:
        """Write a subset of samplesheet rows to a new CSV, preserving columns."""
        if not rows:
            raise RuntimeError("No fastq rows found in samplesheet; nothing to preprocess.")
        fieldnames = list(rows[0].keys())
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with out_path.open("w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)

    def _annotate_cmd(self, run_type: str) -> list[str]:
        c = self.config
        # Self-documenting long flags (the annotate parser accepts both; the short
        # forms previously here are how the "-T false" 10x bug went unnoticed).
        # --chain-type drives QC's chain-prefix checks (check_valid_vj /
        # check_chain_consistency expect "IG*" gene calls unless told
        # otherwise) — leaving this at annotate.py's "bcr" default silently
        # fails every TCR row ("TRAV..." doesn't start with "IG").
        chain_type = "bcr" if c.locus == "IG" else "tcr"
        cmd = [
            sys.executable, "-m", "repseq.cli.annotate",
            "--project-id", c.run_id,
            "--run-type", run_type,
            "--annotator", "igblast",
            "--chain-type", chain_type,
            "--top-dir", str(c.dataset_root),
            "--nproc", str(c.nproc),
            "--bool-ig", "true" if c.run_igblast else "false",
            "--bool-mk", "true",
            "--bool-qc", "true",
            "--bool-sp", "true",
            "--path-igdata", str(c.igblast_root()),
            "--path-igblastn", str(c.igblast_binary()),
            "--path-refs", str(c.imgt_root()) + "/",
            "--ig-organism", c.organism,
            "--ig-seqtype", c.seqtype,
            "--ig-vdb", c.imgt_v,
            "--ig-ddb", c.imgt_d,
            "--ig-jdb", c.imgt_j,
            "--bool-align-c", "true" if c.annotate_c else "false",
            "--ig-cdb", c.c_region_db,
            "--ig-format", "blast",
            # MakeDb --10x: for 10x input, merge Cell Ranger filtered_contig_annotations.csv
            # so c_call (isotype) and umi/read counts are populated. IgBLAST's blast
            # output (-outfmt 7) + MakeDb does not carry the C-gene call on its own.
            "--mk-10x", "true" if input_type_spec(run_type).uses_10x_annotations else "false",
            "--mk-format", "airr",
            "--path-qc-wrapper", "repseq.qc",
            "--path-qc-helper", "repseq.qc",
            "--qc-seq", "true",
            "--qc-cell", "false",
            "--qc-sequential", "false",
            "--qc-col-v", "v_call",
            "--qc-col-d", "d_call",
            "--qc-col-j", "j_call",
            "--qc-col-c", "c_call",
            "--qc-col-obsv", "sequence_alignment",
            "--qc-col-germ", "germline_alignment",
            "--qc-max-n", str(c.qc_max_n),
            "--qc-col-n", "cdr3",
            "--qc-last-pos-n", "NA",
            "--qc-as-perc-n", "false",
            "--qc-max-nonatgc", str(c.qc_max_nonatgc),
            "--qc-as-perc-nonatgc", "false",
            "--qc-col-none-empty", "germline_alignment",
            "--qc-col-na", c.qc_col_na,
            "--qc-col-len-mod3", "cdr3",
            "--qc-col-locus", "locus",
            "--qc-col-cell", "NA",
            # True UMI (molecule) count, not consensus_count (PCR read depth) —
            # used to pick the winning contig when a cell has 2+ of one chain.
            "--qc-col-umi", "umi_count",
            "--qc-logic-num-hl", c.cell_qc_logic,
            "--sp-col-v", "v_call",
            "--sp-col-prod", "productive",
            "--sp-val-prod", "true",
            "--strict-heavy", "true" if c.strict_heavy else "false",
            "--annotate-dual", "true" if c.annotate_dual else "false",
            "--skip-existing", "true" if c.annotate_skip_existing else "false",
            "--cell-qc-method", c.cell_qc_method,
        ]
        if c.cell_qc_method == "dominant_pair":
            # Only forward thresholds that were actually configured; annotate
            # leaves the rest to repseq.dominant_pair's own defaults.
            for flag, val in [
                ("--dp-ambient-ratio", c.dp_ambient_ratio),
                ("--dp-ambient-abs-umi", c.dp_ambient_abs_umi),
                ("--dp-doublet-ratio", c.dp_doublet_ratio),
                ("--dp-recurrence-min-cells", c.dp_recurrence_min_cells),
            ]:
                if val is not None:
                    cmd += [flag, str(val)]
            cmd += ["--dp-drop-doublets", "true" if c.dp_drop_doublets else "false"]
        return cmd

    def annotate(self, *, dry_run: bool = False) -> None:
        c = self.config
        # A samplesheet may mix bulk (fasta) and 10x rows under the same
        # subject_id (e.g. one donor profiled by both AbSeq and 10x scBCR).
        # Each run_type needs its own annotate.py invocation because bulk vs
        # 10x differ in what MakeDb merges in (--mk-10x), how cell_id is
        # derived, and whether cell-level H/L pairing QC applies at all — see
        # _generate_annotate_csv. run_types with no CSV are skipped instead of
        # erroring, since --start-from can resume mid-pipeline without one.
        run_types = self._annotate_run_types or [c.run_type]
        for run_type in run_types:
            csv_path = c.aux_dir() / f"bcr_input_annotate_{c.run_id}_{run_type}.csv"
            if not dry_run and not csv_path.exists():
                log.warning("[annotate] skip run_type=%s: %s not found", run_type, csv_path.name)
                continue
            log.info("[annotate] run_type=%s", run_type)
            self._run_cmd(self._annotate_cmd(run_type), dry_run=dry_run)

    def tcr_clone(self, *, dry_run: bool = False) -> None:
        """Define TCR clones by exact junction identity within a V+J+length group.

        Replaces the whole tigger -> partition -> dtn_calc -> infer_clone ->
        create_germlines -> ... chain for ``locus == "TR"`` (see run()). T cells
        have no somatic hypermutation, so there is no SHM-driven sequence
        divergence for a distance threshold to separate, and nothing downstream
        of clone definition (germline reconstruction, mutation frequency,
        BASELINe selection) is defined for them.
        """
        c = self.config
        tcr_dir = c.data_dir() / "tcr_clone"
        concat_dir = c.data_dir() / "concat_by_subject"
        self._ensure_dirs(tcr_dir)

        # Single-cell mode pairs each cell's VDJ (TRB/TRD) clone with its VJ
        # (TRA/TRG) clone, so a cell's clone identity reflects BOTH chains.
        # Without it, clones are called per contig and one TRB clone can span
        # cells carrying different TRA clones -- measured on real data: 30 TRB
        # clones spanned 72 cells with distinct TRA clones.
        single_cell = c.run_type == "10x"

        # tcr_clone takes VDJ and VJ as separate files, but concat_by_subject
        # writes one table per subject holding both (TRB and TRA together), so
        # split it here rather than handing the same path in twice (which would
        # duplicate every row).
        rows = []
        for subject_id in self._get_subject_sample_map():
            combined = concat_dir / f"annotate_heavy_{subject_id}.tsv"
            if not combined.exists():
                log.warning("  no concat output found for subject %s (%s)",
                            subject_id, combined.name)
                continue
            if single_cell and not dry_run:
                import pandas as pd
                db = pd.read_csv(combined, sep="\t", low_memory=False)
                locus = db["locus"].astype(str).str.upper()
                vdj_path = tcr_dir / f"input_vdj_{subject_id}.tsv"
                vj_path = tcr_dir / f"input_vj_{subject_id}.tsv"
                db[locus.isin({"TRB", "TRD"})].to_csv(vdj_path, sep="\t", index=False)
                db[locus.isin({"TRA", "TRG"})].to_csv(vj_path, sep="\t", index=False)
                rows.append({"subj": subject_id,
                             "path_vdj": str(vdj_path), "path_vj": str(vj_path)})
            elif single_cell:
                rows.append({
                    "subj": subject_id,
                    "path_vdj": str(tcr_dir / f"input_vdj_{subject_id}.tsv"),
                    "path_vj": str(tcr_dir / f"input_vj_{subject_id}.tsv"),
                })
            else:
                rows.append({"subj": subject_id, "path_vdj": str(combined)})
        if not dry_run:
            csv_path = self._write_step_csv(
                f"bcr_input_tcr_clone_{c.run_id}_{c.run_type}.csv", rows, "annotate"
            )
        else:
            csv_path = c.aux_dir() / f"bcr_input_tcr_clone_{c.run_id}_{c.run_type}.csv"
        cmd = [
            sys.executable, "-m", "repseq.cli.tcr_clone",
            "--pathCSV", str(csv_path),
            "--pathWork", str(tcr_dir) + "/",
            "--pathAux", str(c.aux_dir()) + "/",
            # Always the raw v_call: tigger is unconditionally skipped for
            # locus=TR (see tigger()), so v_call_genotyped is never produced.
            # Honouring run_tigger here would ask for a column that cannot
            # exist ("Missing column: v_call_genotyped").
            "--colV", "v_call",
            "--colJ", "j_call",
            "--colJuncLen", "junction_length",
            "--colJunc", "junction",
            "--colCell", "cell_id",
            "--colLocus", "locus",
            "--colClone", c.col_clone,
            "--singleCellMode", "TRUE" if single_cell else "FALSE",
            # useOnlyVDJ=FALSE in single-cell mode so the clone id reflects the
            # paired VDJ+VJ identity, not the VDJ chain alone.
            "--useOnlyVDJ", "FALSE" if single_cell else "TRUE",
            "--createGermlinesCSV", "FALSE",
        ]
        self._run_cmd(cmd, dry_run=dry_run)
        if dry_run:
            return

        # Namespace clone_id (and cell_uid) by subject.
        #
        # tcr_clone numbers clones per subject starting from G1_1, so ids
        # collide across subjects -- measured here: 14,364 of 52,320 ids
        # appeared under more than one subject, meaning any pooled analysis
        # silently merged unrelated people's T-cell clones. The BCR route gets
        # this from combine_mutation, which never runs for TR (see run()), so
        # it has to happen here instead.
        import pandas as pd
        n_files = 0
        for f in sorted(tcr_dir.glob("cluster-*.tsv")):
            m = re.search(r"_chain-(?:vdj|vj)_(.+)\.tsv$", f.name)
            if not m:
                continue
            subject_id = m.group(1)
            db = pd.read_csv(f, sep="\t", low_memory=False)
            if db.empty:
                continue
            changed = False
            if "subject_id" not in db.columns:
                db.insert(0, "subject_id", subject_id)
                changed = True
            for col in (c.col_clone, "cell_id"):
                if col not in db.columns:
                    continue
                prefix = f"{subject_id}@"
                vals = db[col].astype(str)
                if vals.str.startswith(prefix).all():
                    continue          # already namespaced (idempotent re-run)
                target = "cell_uid" if col == "cell_id" else col
                present = db[col].notna()
                db[target] = pd.NA
                db.loc[present, target] = prefix + vals[present]
                changed = True
            if changed:
                db.to_csv(f, sep="\t", index=False)
                n_files += 1
        log.info("[tcr_clone] namespaced clone_id/cell_uid by subject in %d file(s)",
                 n_files)

        log.info("[tcr_clone] TCR clones written to %s", tcr_dir)
        log.info("[tcr_clone] SHM-dependent stages (tigger, dtn_calc, "
                 "create_germlines, collapse_duplicates, mutation) are not "
                 "run for locus=TR: T cells do not somatically hypermutate.")

    def _auto_disable_tigger_for_10x(self) -> None:
        """Turn TIgGER off for an all-10x batch unless the config asked for it.

        findNovelAlleles decides that a position's variation is polymorphism
        rather than SHM by looking at many sequences carrying the same V call,
        which is a bulk-AIRR-seq assumption. 10x gives a few hundred to a few
        thousand heavy chains per subject; spread over ~50 functional IGHV
        genes that is tens per gene, and the low-usage genes -- the ones IMGT
        covers worst, and so the ones worth examining -- get single digits.
        Sorted or antigen-enriched libraries make it worse by removing the
        unmutated sequences the test rests on.

        Running anyway is not an error, it just produces a thin genotype that
        downstream steps then trust as if it were well-powered, so the default
        is off and the run says so. An explicit run_tigger in the config wins:
        a deep, unsorted 10x library is a real case, and this should not
        silently overrule someone who knows their data.

        Only an ALL-10x batch is switched. A mixed samplesheet still has the
        bulk rows to genotype from, and those are what tigger would key on.
        """
        c = self.config
        rows = self._samplesheet_rows or []
        if not rows or c.locus == "TR" or not c.run_tigger:
            return
        # By modality, not by file format. An mAb panel arrives as a FASTA, so
        # a 10x batch carrying one grouped as {"10x", "fasta"} and read as
        # "mixed -- bulk supplies the depth", when what it actually has is 10x
        # contigs plus a few hundred cloned, hypermutated panel antibodies.
        grouped: dict[str, list] = {}
        for r in rows:
            kind = _resolve_seq_type(r, row_input_type(r, c.input_type))
            grouped.setdefault(kind, []).append(r)
        # A panel is a reference spike-in, not repertoire depth, so it does not
        # make a batch "mixed" for this purpose.
        kinds = {k for k in grouped if k.lower() != "mab"}
        if kinds != {"10x"}:
            if "10x" in kinds:
                # Mixed batches keep tigger on, because the genotype is a fact
                # about the DONOR, not about an assay: one genotype per subject
                # is inferred from everything they contributed and applied to
                # all of it, which is also what stops the 10x rows from
                # reaching create_germlines with no v_call_genotyped (germline
                # then comes out all-"N" and every SHM frequency is NaN).
                #
                # The composition is logged rather than turned into a
                # threshold: row counts are a poor stand-in for depth -- one
                # bulk sample is millions of reads and one 10x sample a few
                # thousand cells -- and sequence counts do not exist yet at
                # this point in the run. A batch that is mostly 10x with a
                # token bulk sample is effectively a 10x genotype, and this
                # line is what makes that visible.
                log.info(
                    "[tigger] mixed batch (%s): genotyping from all of them, "
                    "since the genotype is per-subject. Bulk supplies the "
                    "depth -- check that is what you have here.",
                    ", ".join(f"{k}={len(v)} sample(s)" for k, v in sorted(grouped.items())),
                )
            return
        if "run_tigger" in getattr(c, "_explicit_keys", frozenset()):
            log.warning(
                "[tigger] run_tigger is set for an all-10x batch. Novel-allele "
                "inference assumes bulk per-V-gene depth that 10x contig "
                "assembly rarely reaches; expect a thin genotype. Set "
                "tigger_find_novel: false to genotype known alleles only."
            )
            return
        c.run_tigger = False
        c.__post_init__()   # re-apply the col_v_genotyped -> v_call redirect
        log.info(
            "[tigger] all-10x batch: skipping novel-allele inference and "
            "genotyping (needs bulk per-V-gene depth). Downstream steps use "
            "%s. Set run_tigger: true in the config to force it.",
            c.col_v_genotyped,
        )

    def tigger(self, *, dry_run: bool = False) -> None:
        c = self.config
        if c.locus == "TR":
            log.info("[tigger] skipped for locus=TR: novel-allele inference "
                     "needs SHM, which T cells do not have.")
            return
        if not c.run_tigger:
            log.info("[tigger] run_tigger=False, skipping (downstream steps use raw %s)",
                     c.col_v_genotyped)
            return
        tigger_dir = c.data_dir() / "tigger"
        self._ensure_dirs(tigger_dir)
        cmd = [
            sys.executable, "-m", "repseq.cli.tigger",
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_tigger_{c.run_id}_{c.run_type}.csv"),
            "--pathIMGT",
            str(c.imgt_root() / c.imgt_v_concat),
            "--pathWork",
            str(tigger_dir) + "/",
            # Without this, tigger only genotypes heavy. The light table then
            # reaches partition/create_germlines without v_call_genotyped, the
            # column arrives as all-NaN, germline_alignment is built as all-"N",
            # and every light mutation frequency comes out NaN — silently.
            "--heavyLight",
            "TRUE" if c.clone_mode in ("hl", "propagate") else "FALSE",
            "--findUnmutated",
            "TRUE" if c.tigger_find_unmutated else "FALSE",
            "--genotypeMethod", c.tigger_genotype_method,
            "--findNovel", "TRUE" if c.tigger_find_novel else "FALSE",
            "--germlineMin", str(c.tigger_novel_germline_min),
            "--minSeqsNovel", str(c.tigger_novel_min_seqs),
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def partition(self, *, dry_run: bool = False) -> None:
        c = self.config
        if c.locus == "TR":
            raise SystemExit(
                "partition is not defined for locus=TR. T cells do not undergo "
                "somatic hypermutation, so clone definition by sequence distance has no SHM-driven signal to separate. Use the tcr_clone step "
                "(run() selects it automatically for locus=TR); reaching this "
                "means a --start-from/--stop-after targeted an SHM-only step."
            )
        partition_dir = c.data_dir() / "partition"
        self._ensure_dirs(partition_dir)
        # propagate mode partitions (VJL-groups) using the paired heavy+light
        # signature too, same as "hl" — it only diverges at infer_clone, which
        # clusters on heavy CDR3 alone and propagates the assignment to light
        # (see infer_clone()'s hl_flag/prop_flag). Matches the reference
        # analysis: see test/prev_res/*/computingEnv_*.txt ("Partition using
        # both heavy and light: TRUE" / "Propagate clone assignment ...: TRUE").
        hl_flag = "TRUE" if c.clone_mode in ("hl", "propagate") else "FALSE"
        cmd = [
            sys.executable, "-m", "repseq.cli.partition",
            "--calcBetween", "TRUE",
            "--calcWithin", "TRUE",
            "--colV", c.col_v_genotyped,
            "--heavyLight", hl_flag,
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_partition_{c.run_id}_{c.run_type}.csv"),
            "--pathWork", str(partition_dir),
            "--colSubj", c.col_subject,
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def dtn_calc(self, *, dry_run: bool = False) -> None:
        c = self.config
        if c.locus == "TR":
            raise SystemExit(
                "dtn_calc is not defined for locus=TR. T cells do not undergo "
                "somatic hypermutation, so the distance-to-nearest distribution is unimodal and yields no clonal threshold. Use the tcr_clone step "
                "(run() selects it automatically for locus=TR); reaching this "
                "means a --start-from/--stop-after targeted an SHM-only step."
            )
        dtn_dir = c.data_dir() / "dtn_calc"
        self._ensure_dirs(dtn_dir)
        # Reads partition's output, which is HL-grouped for propagate too (see
        # partition()'s hl_flag) — keep this in sync with that.
        hl_flag = "TRUE" if c.clone_mode in ("hl", "propagate") else "FALSE"
        cmd = [
            sys.executable, "-m", "repseq.cli.dtn_calc",
            "--calcBetween", "FALSE",
            "--calcWithin", "TRUE",
            "--colV", c.col_v_genotyped,
            "--heavyLight", hl_flag,
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_dtn_{c.run_id}_{c.run_type}.csv"),
            "--pathWork", str(dtn_dir) + "/",
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def dtn_visualize(self, *, dry_run: bool = False) -> None:
        c = self.config
        dtn_dir = c.data_dir() / "dtn_calc"
        infer_clone_dir = c.data_dir() / "infer_clone"
        self._ensure_dirs(infer_clone_dir)
        cmd = [
            sys.executable, "-m", "repseq.cli.dtn_visualize",
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_dtn_visual_{c.run_id}_{c.run_type}.csv"),
            "--pathWork", str(dtn_dir) + "/",
            "--pathHelper", "repseq.compat",
            # Must match dtn_calc()'s hl_flag: it decides which dtn_groupBy*
            # filename to read. Mismatched, every subject hits a silent
            # `continue` and the step produces zero plots while exiting 0.
            "--heavyLight",
            "TRUE" if c.clone_mode in ("hl", "propagate") else "FALSE",
            "--plotWithin", "TRUE",
            "--plotBetween", "FALSE",
            "--colSubj", c.col_subject,
            "--manualThresh", c.clone_threshold,
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def infer_clone(self, *, dry_run: bool = False) -> None:
        c = self.config
        if c.locus == "TR":
            raise SystemExit(
                "infer_clone is not defined for locus=TR. T cells do not undergo "
                "somatic hypermutation, so distance-threshold clustering assumes SHM-driven divergence. Use the tcr_clone step "
                "(run() selects it automatically for locus=TR); reaching this "
                "means a --start-from/--stop-after targeted an SHM-only step."
            )
        infer_clone_dir = c.data_dir() / "infer_clone"
        self._ensure_dirs(infer_clone_dir)
        # cli/infer_clone.py's --heavyLight does double duty: it picks the input
        # filename suffix to read (dtn_groupByHL_* vs dtn_groupByHonly_*) AND,
        # when TRUE, filters those rows down to locus==IGH before clustering.
        # propagate mode's input IS the HL-grouped file (see partition()/
        # dtn_calc() above), so it needs heavyLight=TRUE to find it and to get
        # heavy-only rows for clustering; propagateToLight then copies that
        # heavy clone_id back onto the filtered-out light rows separately.
        hl_flag = "TRUE" if c.clone_mode in ("hl", "propagate") else "FALSE"
        prop_flag = "TRUE" if c.clone_mode == "propagate" else "FALSE"
        cmd = [
            sys.executable, "-m", "repseq.cli.infer_clone",
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_infer_clone_{c.run_id}_{c.run_type}.csv"),
            "--pathWork", str(infer_clone_dir) + "/",
            "--pathAux", str(c.aux_dir()) + "/",
            "--threshold", c.clone_threshold,
            "--heavyLight", hl_flag,
            "--propagateToLight", prop_flag,
            "--parallel", "TRUE",
            "--nproc", str(c.nproc),
            "--createGermlinesCSV", "TRUE",
            "--engine", getattr(c, "clone_engine", "scipy"),
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def _germline_v_reference(self) -> Path:
        """V germlines that create_germlines should build against.

        When genotyping ran it may have written names the stock reference does
        not carry -- a novel allele it inferred, or the D-paralog form of an
        allele -- and a germline cannot be built for a name that is not there.
        tigger solves this by handing downstream the *sequences* rather than
        names (genotypeFasta), and this is that file: the reference plus
        anything genotyping added.

        Falls back to the stock reference when tigger did not run or the file is
        absent, so nothing depends on the optional step having happened.
        """
        c = self.config
        stock = c.imgt_root() / c.imgt_v_concat
        if not c.run_tigger:
            return stock
        mode = "heavy"
        # Exclude the merged file this function writes, or a re-run folds its
        # own previous output back in as though it were another subject.
        candidates = sorted(
            f for f in (c.data_dir() / "tigger").glob(f"genotype_v_{mode}_*.fasta")
            if f.name != f"genotype_v_{mode}_merged.fasta"
        )
        if not candidates:
            log.warning(
                "[create_germlines] no genotype V FASTA from tigger; using %s. "
                "A novel or renamed allele would have no germline here.", stock.name,
            )
            return stock
        if len(candidates) == 1:
            log.info("[create_germlines] V germlines from %s", candidates[0].name)
            return candidates[0]

        # create_germlines runs once for every subject in subj_info, but takes a
        # single V reference. Handing it one subject's file would leave every
        # other subject's novel alleles without a germline, dropping their rows
        # -- the very failure this function exists to prevent. Merge instead:
        # a novel allele's name encodes its gene and substitutions, so the same
        # name from two subjects is the same sequence, and the reference part is
        # identical across files.
        from repseq.tigger import _load_imgt_references, write_genotype_fasta

        merged: dict[str, str] = {}
        conflicts: set[str] = set()
        for path in candidates:
            for name, seq in _load_imgt_references(path).items():
                if name in merged and merged[name] != seq:
                    conflicts.add(name)
                merged[name] = seq
        if conflicts:
            # A reference-integrity error, not a warning-worthy one: silently
            # picking "the last subject's sequence" would use the WRONG
            # germline for every OTHER subject calling that allele name, with
            # nothing in their output to show it happened.
            raise ValueError(
                f"[create_germlines] {len(conflicts)} allele name(s) differ "
                f"between subjects' genotype FASTAs: {sorted(conflicts)[:5]}"
                f"{' (+more)' if len(conflicts) > 5 else ''}. The same allele "
                f"name must mean the same sequence across every subject -- "
                f"this usually means two subjects' novel-allele inference "
                f"produced conflicting sequences under the same inferred name."
            )
        out = c.data_dir() / "tigger" / f"genotype_v_{mode}_merged.fasta"
        write_genotype_fasta(out, merged)
        log.info("[create_germlines] V germlines from %d subject files -> %s",
                 len(candidates), out.name)
        return out

    def create_germlines(self, *, dry_run: bool = False) -> None:
        c = self.config
        if c.locus == "TR":
            raise SystemExit(
                "create_germlines is not defined for locus=TR. T cells do not undergo "
                "somatic hypermutation, so germline reconstruction exists to measure mutation away from germline. Use the tcr_clone step "
                "(run() selects it automatically for locus=TR); reaching this "
                "means a --start-from/--stop-after targeted an SHM-only step."
            )
        create_dir = c.data_dir() / "create_germline"
        self._ensure_dirs(create_dir)
        # subj_info_createGermlines.csv already carries a light-chain path per
        # subject — but ONLY for propagate: cli/infer_clone.py appends that third
        # column inside `if propagate_to_light`, so in "hl" mode the CSV has two
        # columns and -M true would make create_germlines.py raise. Without -M
        # for propagate, the light path went unused and no light germ-pass /
        # collapse / mutation output was ever produced.
        need_light = c.clone_mode == "propagate"
        cmd = [
            sys.executable, "-m", "repseq.cli.create_germlines",
            "-A", str(c.aux_dir() / "subj_info_createGermlines.csv"),
            "-B", str(create_dir),
            "-C", str(self._germline_v_reference()),
            "-D", str(c.imgt_root() / c.imgt_d_concat),
            "-E", str(c.imgt_root() / c.imgt_j_concat),
            "-G", c.col_seq_alignment,
            "-H", c.col_v_genotyped,
            "-I", "d_call",
            "-J", "j_call",
            "-K", c.col_clone,
            "-L", "airr",
            "-M", "true" if need_light else "false",
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def collapse_duplicates(self, *, dry_run: bool = False) -> None:
        c = self.config
        if not c.run_collapse:
            log.info("[collapse_duplicates] run_collapse=False, skipping "
                     "(downstream steps read create_germline output directly)")
            return
        if c.run_type == "10x" or (self._annotate_run_types and "10x" in self._annotate_run_types):
            # Belt-and-suspenders: preflight() already refuses this combination
            # before any step runs, but --start-from collapse_duplicates or a
            # config mutated after preflight could still reach here.
            raise SystemExit(
                "refusing to run collapse_duplicates on 10x data (run_type='10x'): "
                "10x already resolves duplicate-vs-distinct-cell ambiguity at the "
                "cell-barcode+UMI level, so collapsing sequence_alignment duplicates "
                "here would merge rows across different cells and destroy real "
                "clonal-expansion information. Set run_collapse: false (or --no-collapse)."
            )
        collapse_dir = c.data_dir() / "collapse_dup"
        self._ensure_dirs(collapse_dir)
        # Without --heavyLight, cli/collapse.py only ever processes "heavy" —
        # the light germ-pass files _bridge_germlines_to_collapse already
        # found (path_db_light) would go untouched. Only propagate produces
        # light output at all (see create_germlines above).
        need_light = c.clone_mode == "propagate"
        cmd = [
            sys.executable, "-m", "repseq.cli.collapse",
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_collapse_duplicate_{c.run_id}_{c.run_type}.csv"),
            "--colID", c.col_seq_id,
            "--colNumFields", c.col_duplicate_count,
            "--pathWork", str(collapse_dir) + "/",
            "--colPreserve", c.col_preserve,
            "--valPreserveVec", c.val_preserve,
            "--colDistinctVec", c.col_distinct,
            "--nproc", str(c.nproc),
        ]
        if need_light:
            cmd.append("--heavyLight")
        self._run_cmd(cmd, dry_run=dry_run)

    def mutation(self, *, dry_run: bool = False) -> None:
        import time

        c = self.config
        if c.locus == "TR":
            raise SystemExit(
                "mutation is not defined for locus=TR. T cells do not undergo "
                "somatic hypermutation, so there are no somatic mutations to "
                "quantify. Use the tcr_clone step (run() selects it "
                "automatically for locus=TR); reaching this means a "
                "--start-from/--stop-after targeted an SHM-only step."
            )
        mutation_dir = c.data_dir() / "mutation"
        self._ensure_dirs(mutation_dir)
        # Stamp the start so combine_mutation can tell this run's output from
        # files an earlier, differently-configured run left in the same dir.
        # 1s slack absorbs filesystem mtime granularity.
        self._mutation_started_at = time.time() - 1
        # Same story as collapse_duplicates: without --heavyLight, cli/mutation.py
        # only computes mutation stats for "heavy", silently skipping light.
        need_light = c.clone_mode == "propagate"
        cmd = [
            sys.executable, "-m", "repseq.cli.mutation",
            "--saveAsTSV", "TRUE",
            "--heavyLight", "TRUE" if need_light else "FALSE",
            "--colGerm", c.col_germ_alignment,
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_mutation_{c.run_id}_{c.run_type}.csv"),
            "--pathWork", str(mutation_dir),
            "--useFull", "FALSE",
            "--segmentLimits", c.heavy_segment_limits,
            "--nproc", str(c.nproc),
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def clone_report(self, *, dry_run: bool = False) -> None:
        """Figures and compartment-sharing tables, per subject.

        Reporting, not analysis: it reads combine_mutation's output and writes
        alongside it, so re-running it never changes a clone call. Skipped
        unless clone_report is set, and skipped for TR, where the honeycomb's
        GC/MBC/PC compartments have no meaning.
        """
        c = self.config
        if not c.clone_report:
            return
        if c.locus == "TR":
            log.info("[clone_report] skipped for locus=TR")
            return

        combined_dir = c.data_dir() / "combined"
        report_root = c.run_root() / "report"
        # Heavy only: the honeycombs and circos are built on heavy-chain
        # clones, and a light table would silently produce a second, different
        # set of figures under the same names.
        # What combine_mutation wrote in THIS run, not whatever is on disk.
        # combine_mutation deliberately ignores per-subject files an earlier,
        # differently-configured run left behind, and then returns early
        # writing nothing -- at which point globbing the directory hands
        # clone_report the PREVIOUS run's table and it reports on that,
        # silently, under this run's name.
        written = [p for p in getattr(self, "_combined_written", [])
                   if p.name.startswith("mu_freq_heavy")]
        if dry_run:
            # Nothing is written in a dry run, so "this run wrote no table" is
            # always true here and says nothing. Preview against the file on
            # disk, which is what a real run would produce.
            sources = sorted(combined_dir.glob("mu_freq_heavy_all_subjects.csv"))
        elif written:
            sources = sorted(set(written))
        elif "combine_mutation" in (getattr(self, "_skipped_steps", None) or ()):
            # --start-from clone_report never ran combine_mutation, so the
            # file on disk is the intended input.
            sources = sorted(combined_dir.glob("mu_freq_heavy_all_subjects.csv"))
        else:
            sources = []
        if not sources:
            log.warning(
                "[clone_report] combine_mutation wrote no heavy table in this run; "
                "skipping rather than reporting on whatever is in %s from an "
                "earlier one", combined_dir)
            return

        import pandas as pd

        for src in sources:
            subjects = (pd.read_csv(src, usecols=["subject_id"], dtype=str)["subject_id"]
                        .dropna().unique())
            for subject in subjects:
                out = report_root / str(subject)
                cmd = [
                    sys.executable, "-m", "repseq.cli.clone_report",
                    "-i", str(src), "-o", str(out), "--subject", str(subject),
                    "--scopes", c.clone_report_scopes,
                    "--formats", c.clone_report_formats,
                    "--circos-split", c.clone_report_circos_split,
                    "--span-mode", c.clone_report_span_mode,
                ]
                if c.clone_report_mab_decision:
                    cmd += ["--mab-decision", str(c._resolve(c.clone_report_mab_decision))]
                if c.clone_report_copy_table:
                    cmd += ["--copy-table"]
                self._run_cmd(cmd, dry_run=dry_run)

    def combine_mutation(self, *, dry_run: bool = False) -> None:
        """Concatenate every subject's mu_freq_*.tsv into one combined table.

        tigger/partition/clone/germline/mutation all execute per subject (one
        subject's data must never leak into another's genotyping or clustering),
        so mutation's output is naturally N per-subject files. That per-subject
        split has no reason to survive as the final deliverable — a repertoire-
        wide summary or cross-subject comparison needs one table. Runs in-process
        (plain concat, no subprocess) since there is no statistics left to do.
        """
        import pandas as pd

        c = self.config
        mutation_dir = c.data_dir() / "mutation"
        combined_dir = c.data_dir() / "combined"

        # subject_id itself may contain underscores with no reliable delimiter
        # against the chain name, so recover it from the actual subject list
        # this run produced (via _get_subject_sample_map) rather than guessing
        # from the filename pattern alone.
        subject_map = self._get_subject_sample_map()
        known_subjects = sorted(subject_map, key=len, reverse=True)

        def _split_name(stem: str) -> tuple[str, str] | None:
            # stem = "mu_freq_{chain}_{subject_id}"; chain names (e.g. "heavy",
            # "light") never contain the subject_id, so match the longest known
            # subject_id as a suffix and take the remainder (minus "mu_freq_"
            # and one separating underscore) as the chain.
            for subj in known_subjects:
                suffix = f"_{subj}"
                if stem.endswith(suffix):
                    chain = stem[len("mu_freq_"):-len(suffix)]
                    if chain:
                        return chain, subj
            return None

        files = sorted(mutation_dir.glob("mu_freq_*.tsv")) if mutation_dir.exists() else []
        # Only combine files this run actually produced. Nothing deletes prior
        # step output, so a previous run with a different clone_mode can leave
        # e.g. mu_freq_light_*.tsv behind; globbing blindly would splice that
        # stale chain into the "final" table alongside fresh heavy data.
        run_start = getattr(self, "_mutation_started_at", None)
        if run_start is not None:
            fresh = [f for f in files if f.stat().st_mtime >= run_start]
            stale = [f for f in files if f not in fresh]
            if stale:
                log.warning("[combine_mutation] ignoring %d file(s) not written by "
                            "this run (stale from an earlier config): %s",
                            len(stale), ", ".join(f.name for f in stale))
            files = fresh
        by_chain: dict[str, list[tuple[str, Path]]] = {}
        for f in files:
            parsed = _split_name(f.stem)
            if parsed is None:
                log.warning("[combine_mutation] can't match subject_id in %s, skipping", f.name)
                continue
            chain, subject_id = parsed
            by_chain.setdefault(chain, []).append((subject_id, f))

        if dry_run:
            for chain, entries in sorted(by_chain.items()):
                log.info("[combine_mutation] would combine %d subject file(s) for chain=%s",
                         len(entries), chain)
            return

        if not by_chain:
            log.warning("[combine_mutation] no mu_freq_*.tsv files found under %s", mutation_dir)
            return

        combined_dir.mkdir(parents=True, exist_ok=True)
        for chain, entries in sorted(by_chain.items()):
            dfs = []
            for subject_id, path in sorted(entries):
                # Force the id columns to str: a purely-numeric subject_id (a
                # hospital number here) otherwise round-trips through the TSV as
                # int64, so `df["subject_id"] == "10000001"` silently matches
                # nothing while clone_id/cell_uid embed the string form.
                df = pd.read_csv(path, sep="\t", low_memory=False,
                                 dtype={"subject_id": str, "sample_id": str})
                # subject_id/sample_id are normally already attached back in
                # _concat_tsvs_for_subject (the first point samples get pooled).
                # Only reconstruct them here for older runs/files that predate
                # that, so this step keeps working either way.
                if "subject_id" not in df.columns:
                    df.insert(0, "subject_id", subject_id)
                if "clone_id" in df.columns:
                    # clone_id is only unique WITHIN the subject it was inferred
                    # for (infer_clone clusters each subject independently, so
                    # e.g. two unrelated subjects can both produce "G42_L18_1").
                    # Namespacing here — where subjects are first flattened into
                    # one table — is what keeps a naive groupby("clone_id") from
                    # silently merging unrelated people's clones.
                    df["clone_id"] = subject_id + "@" + df["clone_id"].astype(str)
                sample_ids = subject_map.get(subject_id, [])
                if "cell_id" in df.columns:
                    if "sample_id" not in df.columns:
                        if len(sample_ids) > 1:
                            prefixes = sorted(sample_ids, key=len, reverse=True)

                            def _sample_of(cid: str, prefixes=prefixes, subject_id=subject_id) -> str:
                                for sid in prefixes:
                                    if cid.startswith(f"{sid}_"):
                                        return sid
                                return subject_id  # unprefixed / unrecognized cell_id
                            sample_col = df["cell_id"].astype(str).map(_sample_of)
                        else:
                            sample_col = sample_ids[0] if sample_ids else subject_id
                        df.insert(1, "sample_id", sample_col)
                    # cell_id has the same cross-subject collision risk clone_id
                    # has (the same 10x barcode can recur in unrelated subjects),
                    # and is only disambiguated by sample_id WITHIN a subject
                    # (see the sample-prefixing note above _concat_tsvs_for_subject).
                    # cell_uid is the fully-qualified key, safe to group by alone.
                    # Bulk rows pooled into a mixed bulk+10x subject have no
                    # cell_id; leave those NaN rather than collapsing every one
                    # of them onto a single "{subject}@nan" key.
                    has_cell = df["cell_id"].notna()
                    df["cell_uid"] = pd.NA
                    df.loc[has_cell, "cell_uid"] = (
                        subject_id + "@" + df.loc[has_cell, "cell_id"].astype(str)
                    )
                dfs.append(df)
            combined = pd.concat(dfs, ignore_index=True)

            # AIRR integer fields must not be written as "6.0". A column with
            # any missing value (D-segment fields are absent for ~3% of heavy
            # rows, and always for light) is promoted to float64 by pandas,
            # and the CSV then carries "6.0" where the AIRR spec requires an
            # integer. Real Change-O parses these with int() and fails on the
            # decimal point, so the output is unusable by external AIRR tools.
            # Int64 (nullable) keeps the missing values while writing "6".
            for col in combined.columns:
                if not (col.endswith(("_length", "_start", "_end"))
                        or col in ("consensus_count", "umi_count", "duplicate_count")):
                    continue
                s = combined[col]
                if not pd.api.types.is_float_dtype(s):
                    continue
                nonnull = s.dropna()
                if nonnull.empty or (nonnull % 1 == 0).all():
                    combined[col] = s.astype("Int64")

            # subject_id / sample_id are identifiers, not quantities. A purely
            # numeric subject_id (a hospital number here) otherwise round-trips
            # through the CSV as int64, so a downstream
            # `df["subject_id"] == "10000003"` silently matches nothing while
            # clone_id/cell_uid embed the string form.
            for col in ("subject_id", "sample_id"):
                if col in combined.columns:
                    combined[col] = combined[col].astype(str)

            out_path = combined_dir / f"mu_freq_{chain}_all_subjects.csv"
            combined.to_csv(out_path, index=False)
            self._combined_written.append(out_path)
            log.info("[combine_mutation] chain=%s: %d subjects, %d rows -> %s",
                     chain, len(dfs), len(combined), out_path)
            # A subject that silently lost this chain upstream is invisible in
            # the row count alone — say so explicitly.
            missing = sorted(set(subject_map) - {s for s, _ in entries})
            if missing:
                log.warning("[combine_mutation] chain=%s: %d subject(s) absent: %s",
                            chain, len(missing), ", ".join(missing))


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run the BCR pipeline steps.")
    parser.add_argument("--input", default=None,
                        help="Path to airrflow-style samplesheet CSV. Auto-generates all intermediate CSVs.")
    parser.add_argument("--config", default=None,
                        help="Path to pipeline_config.yml. CLI flags override config file values.")
    parser.add_argument("--run-id", default=None, help="Run identifier used in file names.")
    parser.add_argument("--run-type", default=None, help="Run type string used in file names.")
    parser.add_argument("--dataset-root", default=None,
                        help="Root path that contains the run directory and reference assets.")
    parser.add_argument("--conda-env", default=None,
                        help="Conda environment name for tool execution. Use '' to disable.")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print commands without executing them.")
    parser.add_argument("--nproc", type=int, default=None,
                        help="Parallel worker count for clone inference and duplicate collapse.")
    parser.add_argument("--clone-threshold", default=None,
                        help="Clone threshold used by distance visualization and inference.")
    parser.add_argument("--segment-limits", default=None,
                        help="CDR segment limits passed to mutation stats.")
    parser.add_argument("--imgt-release", default=None, help="IMGT release folder name.")
    parser.add_argument("--igblast-dirname", default=None,
                        help="Directory name holding the IgBLAST installation.")
    parser.add_argument("--input-type", default=None, choices=["fasta", "fastq", "10x"],
                        help="Input type: fasta (default), fastq (needs pRESTo preprocessing), or 10x.")
    parser.add_argument("--no-demux-auto", action="store_true",
                        help="Do not auto-discover demux tables in 05_demultiplexing/; "
                             "demultiplex only rows with an explicit demux_file.")
    parser.add_argument("--no-tigger", action="store_true",
                        help="Skip TIgGER V-gene genotyping (recommended for 10x: its "
                             "novel-allele test assumes bulk-AIRR-seq depth per V gene). "
                             "Downstream steps use raw v_call instead of v_call_genotyped.")
    parser.add_argument("--no-collapse", action="store_true",
                        help="Skip collapse_duplicates (required for 10x: see run_collapse "
                             "in WorkflowConfig for why running it on 10x data is refused).")
    parser.add_argument("--start-from", default=None, choices=STEP_NAMES,
                        help="Resume pipeline from this step (skip earlier steps). "
                             f"Choices: {', '.join(STEP_NAMES)}")
    parser.add_argument("--stop-after", default=None, choices=STEP_NAMES,
                        help="Stop pipeline after this step completes.")
    parser.add_argument(
        "--preflight-only",
        action="store_true",
        help="Validate required files/dependencies and exit without running pipeline steps.",
    )
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="Enable DEBUG-level logging.")
    return parser.parse_args(argv)


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)

    # Setup logging
    level = logging.DEBUG if args.verbose else logging.INFO
    logging.basicConfig(
        format="%(asctime)s %(levelname)-7s %(message)s",
        datefmt="%H:%M:%S",
        level=level,
    )

    # Start from config file or defaults
    if args.config:
        cfg = WorkflowConfig.from_yaml(args.config)
    else:
        cfg = WorkflowConfig()

    # CLI flags override config file values
    if args.input is not None:
        cfg.samplesheet = args.input
    if args.run_id is not None:
        cfg.run_id = args.run_id
    if args.run_type is not None:
        cfg.run_type = args.run_type
    if args.dataset_root is not None:
        cfg.dataset_root = Path(args.dataset_root).expanduser()
    if args.conda_env is not None:
        cfg.conda_env = args.conda_env or None
    if args.nproc is not None:
        cfg.nproc = args.nproc
    if args.no_demux_auto:
        cfg.demux_auto = False
    if args.no_tigger:
        cfg.run_tigger = False
        cfg.__post_init__()  # re-apply the col_v_genotyped -> v_call redirect
    if args.no_collapse:
        cfg.run_collapse = False
    if args.clone_threshold is not None:
        cfg.clone_threshold = args.clone_threshold
    if args.segment_limits is not None:
        cfg.heavy_segment_limits = args.segment_limits
    if args.imgt_release is not None:
        cfg.imgt_release = args.imgt_release
    if args.igblast_dirname is not None:
        cfg.igblast_dirname = args.igblast_dirname
    if args.input_type is not None:
        cfg.input_type = args.input_type

    cfg.validate()
    workflow = BCRWorkflow(cfg)
    workflow.run(
        dry_run=args.dry_run,
        preflight_only=args.preflight_only,
        start_from=args.start_from,
        stop_after=args.stop_after,
    )


if __name__ == "__main__":
    main()
