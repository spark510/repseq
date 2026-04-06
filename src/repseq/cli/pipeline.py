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

log = logging.getLogger("repseq")


# ---------------------------------------------------------------------------
# Samplesheet
# ---------------------------------------------------------------------------

SAMPLESHEET_REQUIRED = {"sample_id", "subject_id", "species", "pcr_target_locus", "single_cell"}
SAMPLESHEET_OPTIONAL = {
    "filename_R1", "filename_R2", "filename_I1", "filename",
    "tissue", "sex", "age", "biomaterial_provider",
    "intervention", "disease_diagnosis",
    "collection_time_point_relative", "cell_subset",
}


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
    """Auto-detect input type from samplesheet columns.

    - If filename_R1 is populated → fastq
    - If filename is populated and single_cell=TRUE → 10x
    - If filename is populated and single_cell=FALSE → fasta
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


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

@dataclass
class WorkflowConfig:
    """Configuration for building the workflow commands."""

    run_id: str = "run_251202_snu"
    run_type: str = "bulk"
    dataset_root: Path = Path("~/bcr_2024/wu_practice").expanduser()
    conda_env: str | None = "repseq"
    imgt_release: str = "IMGT_vquest_release202518-3"
    igblast_dirname: str = "igblast-1.22.0"
    imgt_v: str = "imgt_no_dup_hs_IG_V_202518-3"
    imgt_d: str = "imgt_no_dup_hs_IG_D_202518-3"
    imgt_j: str = "imgt_no_dup_hs_IG_J_202518-3"
    heavy_segment_limits: str = "19,312"
    clone_threshold: str = "0.15"
    clone_engine: str = "scipy"        # scipy or mmseqs2
    presto_cleanup: bool = True        # auto-remove intermediate files after pipeline
    nproc: int = 4
    species: str = "Homo_sapiens"
    locus: str = "IG"
    organism: str = "human"
    seqtype: str = "Ig"
    c_region_db: str = "ncbi_human_c_genes"
    imgt_v_concat: str = "concat_no_dup_V.fasta"
    imgt_d_concat: str = "concat_no_dup_D.fasta"
    imgt_j_concat: str = "concat_no_dup_J.fasta"
    col_v_genotyped: str = "v_call_genotyped"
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
    run_igblast: bool = False  # run igblastn before MakeDb (set True for fresh FASTA input)
    annotate_c: bool = True   # annotate C-region (requires c_region_db)
    qc_col_na: str = "PRCONS, CREGION, germline_alignment, cdr3, productive"
    # Preprocessing (only used when input_type=fastq)
    preprocess: dict | None = None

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
        # Resolve 'latest' symlink for logging purposes
        if self.imgt_release == "latest" and imgt_dir.exists():
            resolved = imgt_dir.resolve()
            # Extract actual release name from resolved path
            parts = resolved.parts
            try:
                idx = parts.index("imgt_select")
                actual = parts[idx + 1]
                if actual != "latest":
                    log.info("imgt_release 'latest' resolved to %s", actual)
            except (ValueError, IndexError):
                pass
        return imgt_dir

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
        with open(config_path) as fh:
            data = yaml.safe_load(fh) or {}
        # Normalize dataset_root to Path
        if "dataset_root" in data:
            data["dataset_root"] = Path(data["dataset_root"]).expanduser()
        # Filter to only known fields (preprocess is a nested dict, kept as-is)
        known = {f.name for f in cls.__dataclass_fields__.values()}
        unknown = set(data.keys()) - known
        if unknown:
            log.warning("Unknown keys in config YAML (typo?): %s", ", ".join(sorted(unknown)))
        filtered = {k: v for k, v in data.items() if k in known}
        obj = cls(**filtered)
        obj._config_dir = config_path.parent
        return obj


# ---------------------------------------------------------------------------
# Workflow
# ---------------------------------------------------------------------------

# Canonical step names for --start-from / --stop-after
STEP_NAMES = [
    "preprocess",
    "annotate",
    "tigger",
    "partition",
    "dtn_calc",
    "dtn_visualize",
    "infer_clone",
    "create_germlines",
    "collapse_duplicates",
    "mutation",
]


class BCRWorkflow:
    def __init__(self, config: WorkflowConfig) -> None:
        self.config = config
        self._samplesheet_rows: list[dict[str, str]] | None = None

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

        # If samplesheet provided, parse it and generate initial CSVs
        if c.samplesheet:
            self._samplesheet_rows = parse_samplesheet(Path(c.samplesheet))
            detected = detect_input_type(self._samplesheet_rows)
            if c.input_type == "fasta":
                c.input_type = detected
            log.info("[samplesheet] %d samples, input_type=%s", len(self._samplesheet_rows), c.input_type)
            self._generate_annotate_csv(dry_run=dry_run)

        # Build step list: (display_name, method_name, is_bridge)
        steps: list[tuple[str, str, bool]] = []
        if c.input_type == "fastq":
            steps.append(("preprocess", "preprocess", False))
        steps.extend([
            ("annotate", "annotate", False),
            ("_bridge_annotate_to_tigger", "_bridge_annotate_to_tigger", True),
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
        ])

        # --start-from: skip steps until we reach the target
        skipping = bool(start_from)
        for step_name, method_name, is_bridge in steps:
            if skipping:
                if step_name == start_from:
                    skipping = False
                else:
                    continue

            fn = getattr(self, method_name)
            if is_bridge:
                if not dry_run:
                    log.info("[bridge] %s", step_name)
                    fn()
            else:
                log.info("[step] %s", step_name)
                fn(dry_run=dry_run)

            # --stop-after: break after the target step completes
            if stop_after and step_name == stop_after:
                log.info("[stop-after] Stopping after '%s'", stop_after)
                break

        # Auto-cleanup pRESTO intermediate files after full pipeline
        if not dry_run and c.input_type == "fastq" and not stop_after:
            if getattr(c, "presto_cleanup", True):
                self._presto_cleanup()

    # -----------------------------------------------------------------------
    # Samplesheet → initial annotate CSV
    # -----------------------------------------------------------------------

    def _generate_annotate_csv(self, *, dry_run: bool = False) -> None:
        """Generate bcr_input_annotate CSV from samplesheet rows."""
        c = self.config
        rows = self._samplesheet_rows
        if not rows:
            return

        c.aux_dir().mkdir(parents=True, exist_ok=True)
        out_path = c.aux_dir() / f"bcr_input_annotate_{c.run_id}_{c.run_type}.csv"

        with out_path.open("w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["sample_id", "path_input_ig", "run_type", "path_10x_dir"])
            for row in rows:
                sample_id = row["sample_id"]
                single_cell = row.get("single_cell", "FALSE").upper() in ("TRUE", "T", "1")
                if c.input_type == "fastq":
                    # After pRESTO preprocessing, FASTA is at data/presto/{sample_id}/
                    presto_dir = c.data_dir() / "presto" / sample_id
                    fasta_atleast2 = presto_dir / f"{sample_id}-final_collapse-unique_atleast-2.fasta"
                    fasta_unique = presto_dir / f"{sample_id}-final_collapse-unique.fasta"
                    # Prefer atleast-2; fall back to unique
                    fasta_path = fasta_atleast2 if fasta_atleast2.exists() else fasta_unique
                    writer.writerow([sample_id, str(fasta_path), c.run_type, ""])
                elif c.input_type == "10x":
                    fn = row.get("filename", "")
                    # For 10x, filename can be FASTA or AIRR TSV
                    # path_10x_dir is the parent directory containing filtered_contig_annotations.csv
                    tenx_dir = str(Path(fn).parent) if fn else ""
                    writer.writerow([sample_id, fn, "10x", tenx_dir])
                else:
                    # fasta mode: filename column has the assembled FASTA path
                    fn = row.get("filename", "")
                    writer.writerow([sample_id, fn, c.run_type, ""])

        log.info("[samplesheet] Generated %s (%d samples)", out_path.name, len(rows))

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

    def _bridge_annotate_to_tigger(self) -> None:
        """After annotate: scan for split output, generate tigger input CSV."""
        c = self.config
        annotate_dir = c.data_dir() / f"annotate_{c.run_type}"
        rows = []
        for sample_id in self._get_sample_ids():
            sample_dir = annotate_dir / sample_id
            heavy = sample_dir / f"{sample_id}_qc-pass_heavy_pr.tsv"
            light = sample_dir / f"{sample_id}_qc-pass_light_pr.tsv"
            if not heavy.exists():
                heavy = sample_dir / f"{sample_id}_qc-pass.tsv"
            if heavy.exists():
                row: dict = {"subj": sample_id, "path_db_heavy": str(heavy)}
                if light.exists():
                    row["path_db_light"] = str(light)
                rows.append(row)
            else:
                log.warning("  no annotate output found for %s", sample_id)

        self._write_step_csv(
            f"bcr_input_tigger_{c.run_id}_{c.run_type}.csv", rows, "annotate"
        )

    def _bridge_tigger_to_partition(self) -> None:
        """After tigger: scan for tigger output, generate partition input CSV."""
        c = self.config
        tigger_dir = c.data_dir() / "tigger"
        rows = []
        for sample_id in self._get_sample_ids():
            heavy = tigger_dir / f"tigger_heavy_{sample_id}.tsv"
            light = tigger_dir / f"tigger_light_{sample_id}.tsv"
            if heavy.exists():
                row: dict = {"subj": sample_id, "path_db_heavy": str(heavy)}
                if light.exists():
                    row["path_db_light"] = str(light)
                rows.append(row)
            else:
                log.warning("  no tigger output found for %s", sample_id)

        self._write_step_csv(
            f"bcr_input_partition_{c.run_id}_{c.run_type}.csv", rows, "tigger"
        )

    def _bridge_partition_to_dtn(self) -> None:
        """After partition: generate dtn_calc input CSV pointing to partition outputs."""
        c = self.config
        partition_dir = c.data_dir() / "partition"
        out_suffix = "_groupByHonly"
        rows = []
        for sample_id in self._get_sample_ids():
            heavy = partition_dir / f"dtn{out_suffix}_{sample_id}.tsv"
            if heavy.exists():
                rows.append({"subj": sample_id, "path_db_heavy": str(heavy)})
            else:
                log.warning("  no partition output found for %s", sample_id)
        self._write_step_csv(
            f"bcr_input_dtn_{c.run_id}_{c.run_type}.csv", rows, "partition"
        )

    def _bridge_dtn_to_downstream(self) -> None:
        """After dtn_calc: generate dtn_visual CSV and infer_clone CSV."""
        c = self.config
        dtn_dir = c.data_dir() / "dtn_calc"
        heavy_light = False
        out_suffix = "_groupByHL" if heavy_light else "_groupByHonly"

        vis_rows = []
        clone_rows = []
        for sample_id in self._get_sample_ids():
            dtn_file = dtn_dir / f"dtn{out_suffix}_{sample_id}.tsv"
            if dtn_file.exists():
                vis_rows.append({"subj": sample_id})
                clone_rows.append({"subj": sample_id, "path_dtn": str(dtn_dir)})
            else:
                log.warning("  no dtn output found for %s", sample_id)

        self._write_step_csv(
            f"bcr_input_dtn_visual_{c.run_id}_{c.run_type}.csv", vis_rows, "dtn_calc"
        )
        self._write_step_csv(
            f"bcr_input_infer_clone_{c.run_id}_{c.run_type}.csv", clone_rows, "dtn_calc"
        )

    def _bridge_germlines_to_collapse(self) -> None:
        """After create_germlines: scan for germ-pass files, generate collapse CSV."""
        c = self.config
        create_dir = c.data_dir() / "create_germline"
        rows = []
        for sample_id in self._get_sample_ids():
            heavy = create_dir / f"{sample_id}_heavy_germ-pass.tsv"
            light = create_dir / f"{sample_id}_light_germ-pass.tsv"
            if not heavy.exists():
                candidates = sorted(create_dir.glob(f"{sample_id}_heavy*germ-pass*.tsv"))
                if candidates:
                    heavy = candidates[0]
            if heavy.exists():
                row: dict = {"subj": sample_id, "path_db_heavy": str(heavy)}
                if light.exists():
                    row["path_db_light"] = str(light)
                rows.append(row)
            else:
                log.warning("  no germline output found for %s", sample_id)

        self._write_step_csv(
            f"bcr_input_collapse_duplicate_{c.run_id}_{c.run_type}.csv", rows, "create_germlines"
        )

    def _bridge_collapse_to_mutation(self) -> None:
        """After collapse: scan for collapsed files, generate mutation CSV."""
        c = self.config
        collapse_dir = c.data_dir() / "collapse_dup"
        rows = []
        for sample_id in self._get_sample_ids():
            heavy = collapse_dir / f"collapse_dups_heavy_{sample_id}.tsv"
            light = collapse_dir / f"collapse_dups_light_{sample_id}.tsv"
            if heavy.exists():
                row: dict = {"subj": sample_id, "path_db_heavy": str(heavy)}
                if light.exists():
                    row["path_db_light"] = str(light)
                rows.append(row)
            else:
                log.warning("  no collapse output found for %s", sample_id)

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

        if c.input_type == "fastq":
            if not c.samplesheet:
                sample_list = c.aux_dir() / f"sample_list_{c.run_id}.csv"
                self._assert_exists(sample_list, "sample list CSV for FASTQ preprocessing")
            pp = c.preprocess or {}
            if not pp:
                log.warning("[preflight] input_type=fastq but no preprocess config found")
        else:
            # FASTA/10x mode: need IgBLAST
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
        """Run pRESTo preprocessing (FASTQ → FASTA). Only for input_type=fastq."""
        c = self.config
        pp = c.preprocess or {}
        required_keys = ["primer_r1", "primer_r2", "path_ic", "ref_v"]
        missing = [k for k in required_keys if k not in pp]
        if missing:
            raise ValueError(
                f"input_type=fastq requires preprocess config keys: {', '.join(missing)}\n"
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
        ]
        if pp.get("script_phix_removal"):
            cmd += ["-C", str(c._resolve(pp["script_phix_removal"]))]
        if pp.get("script_fastq2fasta"):
            cmd += ["-E", str(c._resolve(pp["script_fastq2fasta"]))]
        if pp.get("ref_phix"):
            cmd += ["-G", str(c._resolve(pp["ref_phix"]))]
        if c.samplesheet:
            cmd += ["--samplesheet", str(c._resolve(c.samplesheet))]
        self._run_cmd(cmd, dry_run=dry_run)

    def annotate(self, *, dry_run: bool = False) -> None:
        c = self.config
        cmd = [
            sys.executable, "-m", "repseq.cli.annotate",
            "-A", c.run_id,
            "-B", c.run_type,
            "-C", "igblast",
            "-D", str(c.dataset_root),
            "-E", str(c.nproc),
            "-F", "true" if c.run_igblast else "false",
            "-G", "true",
            "-H", "true",
            "-I", "true",
            "-J", str(c.igblast_root()),
            "-K", str(c.igblast_binary()),
            "-L", str(c.imgt_root()) + "/",
            "-M", c.organism,
            "-N", c.seqtype,
            "-O", c.imgt_v,
            "-P", c.imgt_d,
            "-Q", c.imgt_j,
            "-r", "true" if c.annotate_c else "false",
            "-s", c.c_region_db,
            "-R", "blast",
            "-T", "false",
            "-W", "airr",
            "-X", "repseq.qc",
            "-Y", "repseq.qc",
            "-Z", "true",
            "-1", "false",
            "-2", "false",
            "-3", "v_call",
            "-4", "d_call",
            "-5", "j_call",
            "-6", "c_call",
            "-7", "sequence_alignment",
            "-8", "germline_alignment",
            "-9", "10",
            "-a", "cdr3",
            "-b", "NA",
            "-c", "false",
            "-d", "4",
            "-e", "false",
            "-f", "germline_alignment",
            "-g", c.qc_col_na,
            "-i", "cdr3",
            "-j", "locus",
            "-k", "NA",
            "-m", "sequence_id",
            "-n", "NA",
            "-o", "v_call",
            "-p", "productive",
            "-q", "true",
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def tigger(self, *, dry_run: bool = False) -> None:
        c = self.config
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
            "--findUnmutated",
            "FALSE",
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def partition(self, *, dry_run: bool = False) -> None:
        c = self.config
        partition_dir = c.data_dir() / "partition"
        self._ensure_dirs(partition_dir)
        cmd = [
            sys.executable, "-m", "repseq.cli.partition",
            "--calcBetween", "TRUE",
            "--calcWithin", "TRUE",
            "--colV", c.col_v_genotyped,
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_partition_{c.run_id}_{c.run_type}.csv"),
            "--pathWork", str(partition_dir),
            "--colSubj", c.col_subject,
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def dtn_calc(self, *, dry_run: bool = False) -> None:
        c = self.config
        dtn_dir = c.data_dir() / "dtn_calc"
        self._ensure_dirs(dtn_dir)
        cmd = [
            sys.executable, "-m", "repseq.cli.dtn_calc",
            "--calcBetween", "FALSE",
            "--calcWithin", "TRUE",
            "--colV", c.col_v_genotyped,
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
            "--plotWithin", "TRUE",
            "--plotBetween", "FALSE",
            "--colSubj", c.col_subject,
            "--manualThresh", c.clone_threshold,
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def infer_clone(self, *, dry_run: bool = False) -> None:
        c = self.config
        infer_clone_dir = c.data_dir() / "infer_clone"
        self._ensure_dirs(infer_clone_dir)
        cmd = [
            sys.executable, "-m", "repseq.cli.infer_clone",
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_infer_clone_{c.run_id}_{c.run_type}.csv"),
            "--pathWork", str(infer_clone_dir) + "/",
            "--pathAux", str(c.aux_dir()) + "/",
            "--threshold", c.clone_threshold,
            "--parallel", "TRUE",
            "--nproc", str(c.nproc),
            "--createGermlinesCSV", "TRUE",
            "--engine", getattr(c, "clone_engine", "scipy"),
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def create_germlines(self, *, dry_run: bool = False) -> None:
        c = self.config
        create_dir = c.data_dir() / "create_germline"
        self._ensure_dirs(create_dir)
        cmd = [
            sys.executable, "-m", "repseq.cli.create_germlines",
            "-A", str(c.aux_dir() / "subj_info_createGermlines.csv"),
            "-B", str(create_dir),
            "-C", str(c.imgt_root() / c.imgt_v_concat),
            "-D", str(c.imgt_root() / c.imgt_d_concat),
            "-E", str(c.imgt_root() / c.imgt_j_concat),
            "-G", c.col_seq_alignment,
            "-H", c.col_v_genotyped,
            "-I", "d_call",
            "-J", "j_call",
            "-K", c.col_clone,
            "-L", "airr",
            "-M", "false",
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def collapse_duplicates(self, *, dry_run: bool = False) -> None:
        c = self.config
        collapse_dir = c.data_dir() / "collapse_dup"
        self._ensure_dirs(collapse_dir)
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
        self._run_cmd(cmd, dry_run=dry_run)

    def mutation(self, *, dry_run: bool = False) -> None:
        c = self.config
        mutation_dir = c.data_dir() / "mutation"
        self._ensure_dirs(mutation_dir)
        cmd = [
            sys.executable, "-m", "repseq.cli.mutation",
            "--saveAsTSV", "TRUE",
            "--colGerm", c.col_germ_alignment,
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_mutation_{c.run_id}_{c.run_type}.csv"),
            "--pathWork", str(mutation_dir),
            "--useFull", "FALSE",
            "--segmentLimits", c.heavy_segment_limits,
            "--nproc", str(c.nproc),
        ]
        self._run_cmd(cmd, dry_run=dry_run)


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

    workflow = BCRWorkflow(cfg)
    workflow.run(
        dry_run=args.dry_run,
        preflight_only=args.preflight_only,
        start_from=args.start_from,
        stop_after=args.stop_after,
    )


if __name__ == "__main__":
    main()
