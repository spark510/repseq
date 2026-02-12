"""Orchestrate the BCR analysis workflow using the repository scripts.

The workflow mirrors the manual shell/R invocations used in production. It
assembles the commands programmatically so they can be executed in sequence
with consistent arguments.
"""
from __future__ import annotations

import argparse
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Sequence


@dataclass
class WorkflowConfig:
    """Configuration for building the workflow commands."""

    run_id: str = "run_251202_snu"
    run_type: str = "bulk"
    dataset_root: Path = Path("~/bcr_2024/wu_practice").expanduser()
    conda_env: str | None = "bcr_igblast"
    imgt_release: str = "IMGT_vquest_release202518-3"
    igblast_dirname: str = "igblast-1.22.0"
    imgt_v: str = "imgt_no_dup_hs_IG_V_202518-3"
    imgt_d: str = "imgt_no_dup_hs_IG_D_202518-3"
    imgt_j: str = "imgt_no_dup_hs_IG_J_202518-3"
    heavy_segment_limits: str = "19,312"
    clone_threshold: str = "0.15"
    nproc: int = 4

    def repo_root(self) -> Path:
        return Path(__file__).resolve().parent

    def run_root(self) -> Path:
        return self.dataset_root / self.run_id

    def aux_dir(self) -> Path:
        return self.run_root() / "aux"

    def data_dir(self) -> Path:
        return self.run_root() / "data"

    def imgt_root(self) -> Path:
        return (
            self.dataset_root
            / "ref_germline"
            / "imgt_select"
            / self.imgt_release
            / "Homo_sapiens"
            / "IG"
        )

    def igblast_root(self) -> Path:
        return self.dataset_root / self.igblast_dirname

    def igblast_binary(self) -> Path:
        return self.igblast_root() / "bin" / "igblastn"


class BCRWorkflow:
    def __init__(self, config: WorkflowConfig) -> None:
        self.config = config

    def run(self, dry_run: bool = False) -> None:
        """Execute the workflow steps in order."""

        steps = [
            ("Annotate", self.annotate),
            ("Genotype with Tigger", self.tigger),
            ("Partition", self.partition),
            ("Distance calculation", self.dtn_calc),
            ("Visualize distances", self.dtn_visualize),
            ("Infer clones", self.infer_clone),
            ("Create germlines", self.create_germlines),
            ("Collapse duplicates", self.collapse_duplicates),
            ("Mutation stats", self.mutation),
        ]

        for name, fn in steps:
            print(f"\n[step] {name}")
            fn(dry_run=dry_run)

    # Utilities -----------------------------------------------------------------
    def _ensure_dirs(self, *paths: Path) -> None:
        for path in paths:
            path.mkdir(parents=True, exist_ok=True)

    def _run_cmd(self, cmd: Sequence[str], *, dry_run: bool = False) -> None:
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

        print(" ".join(final_cmd))
        if not dry_run:
            subprocess.run(final_cmd, check=True)

    def _repo_script(self, name: str) -> Path:
        return self.config.repo_root() / name

    # Steps ---------------------------------------------------------------------
    def annotate(self, *, dry_run: bool = False) -> None:
        c = self.config
        cmd = [
            str(self._repo_script("bcr_annotate.sh")),
            "-A",
            c.run_id,
            "-B",
            c.run_type,
            "-C",
            "igblast",
            "-D",
            str(c.dataset_root),
            "-E",
            "12",
            "-F",
            "false",
            "-G",
            "true",
            "-H",
            "true",
            "-I",
            "true",
            "-J",
            str(c.igblast_root()),
            "-K",
            str(c.igblast_binary()),
            "-L",
            str(c.imgt_root()) + "/",
            "-M",
            "human",
            "-N",
            "Ig",
            "-O",
            c.imgt_v,
            "-P",
            c.imgt_d,
            "-Q",
            c.imgt_j,
            "-r",
            "true",
            "-s",
            f"{c.imgt_j}/concat_no_dup_C.fasta",
            "-R",
            "blast",
            "-T",
            "false",
            "-W",
            "airr",
            "-X",
            str(self._repo_script("bcr_qc_wrapper.R")),
            "-Y",
            str(self._repo_script("bcr_qc.R")),
            "-Z",
            "true",
            "-1",
            "false",
            "-2",
            "false",
            "-3",
            "v_call",
            "-4",
            "d_call",
            "-5",
            "j_call",
            "-6",
            "c_call",
            "-7",
            "sequence_alignment",
            "-8",
            "germline_alignment",
            "-9",
            "10",
            "-a",
            "cdr3",
            "-b",
            "NA",
            "-c",
            "false",
            "-d",
            "4",
            "-e",
            "false",
            "-f",
            "germline_alignment",
            "-g",
            "PRCONS, CREGION, germline_alignment, cdr3, productive",
            "-i",
            "cdr3",
            "-j",
            "locus",
            "-k",
            "NA",
            "-m",
            "sequence_id",
            "-n",
            "NA",
            "-o",
            "v_call",
            "-p",
            "productive",
            "-q",
            "true",
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def tigger(self, *, dry_run: bool = False) -> None:
        c = self.config
        tigger_dir = c.data_dir() / "tigger"
        self._ensure_dirs(tigger_dir)
        cmd = [
            "Rscript",
            str(self._repo_script("bcr_tigger_wrapper.R")),
            "--pathRunTigger",
            str(self._repo_script("bcr_tigger.R")),
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_tigger_{c.run_id}_{c.run_type}.csv"),
            "--pathIMGT",
            str(c.imgt_root() / "concat_no_dup_V.fasta"),
            "--pathHelper",
            str(self._repo_script("bcr_sequence_processing.R")),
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
            "Rscript",
            str(self._repo_script("bcr_partition.R")),
            "--calcBetween",
            "TRUE",
            "--calcWithin",
            "TRUE",
            "--colV",
            "v_call_genotyped",
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_partition_{c.run_id}_{c.run_type}.csv"),
            "--pathWork",
            str(partition_dir),
            "--colSubj",
            "subject_id",
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def dtn_calc(self, *, dry_run: bool = False) -> None:
        c = self.config
        dtn_dir = c.data_dir() / "dtn_calc"
        self._ensure_dirs(dtn_dir)
        cmd = [
            "Rscript",
            str(self._repo_script("bcr_dtn_calc.R")),
            "--calcBetween",
            "FALSE",
            "--calcWithin",
            "TRUE",
            "--colV",
            "v_call_genotyped",
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_partition_{c.run_id}_{c.run_type}.csv"),
            "--pathWork",
            str(dtn_dir) + "/",
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def dtn_visualize(self, *, dry_run: bool = False) -> None:
        c = self.config
        dtn_dir = c.data_dir() / "dtn_calc"
        infer_clone_dir = c.data_dir() / "infer_clone"
        self._ensure_dirs(infer_clone_dir)
        cmd = [
            "Rscript",
            str(self._repo_script("bcr_dtn_visualize.R")),
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_dtn_visual_{c.run_id}_{c.run_type}.csv"),
            "--pathWork",
            str(dtn_dir) + "/",
            "--pathHelper",
            str(self._repo_script("bcr_plot_between_subject_distance.R")),
            "--plotWithin",
            "TRUE",
            "--plotBetween",
            "FALSE",
            "--colSubj",
            "subject_id",
            "--manualThresh",
            c.clone_threshold,
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def infer_clone(self, *, dry_run: bool = False) -> None:
        c = self.config
        infer_clone_dir = c.data_dir() / "infer_clone"
        self._ensure_dirs(infer_clone_dir)
        cmd = [
            "Rscript",
            str(self._repo_script("bcr_infer_clone_wrapper.R")),
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_infer_clone_{c.run_id}_{c.run_type}.csv"),
            "--pathWork",
            str(infer_clone_dir) + "/",
            "--pathHelper",
            str(self._repo_script("bcr_infer_clone.R")),
            "--pathAux",
            str(c.aux_dir()) + "/",
            "--threshold",
            c.clone_threshold,
            "--parallel",
            "TRUE",
            "--nproc",
            str(c.nproc),
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def create_germlines(self, *, dry_run: bool = False) -> None:
        c = self.config
        create_dir = c.data_dir() / "create_germline"
        self._ensure_dirs(create_dir)
        cmd = [
            str(self._repo_script("bcr_createGermlines.sh")),
            "-A",
            str(c.aux_dir() / "subj_info_createGermlines.csv"),
            "-B",
            str(create_dir),
            "-C",
            str(c.imgt_root() / "concat_no_dup_V.fasta"),
            "-D",
            str(c.imgt_root() / "concat_no_dup_D.fasta"),
            "-E",
            str(c.imgt_root() / "concat_no_dup_J.fasta"),
            "-G",
            "sequence_alignment",
            "-H",
            "v_call_genotyped",
            "-I",
            "d_call",
            "-J",
            "j_call",
            "-K",
            "clone_id",
            "-L",
            "airr",
            "-M",
            "false",
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def collapse_duplicates(self, *, dry_run: bool = False) -> None:
        c = self.config
        collapse_dir = c.data_dir() / "collapse_dup"
        self._ensure_dirs(collapse_dir)
        cmd = [
            "Rscript",
            str(self._repo_script("bcr_collapse_duplicates_wrapper.R")),
            "--pathHelper",
            str(self._repo_script("bcr_collapse_duplicates.R")),
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_collapse_duplicate_{c.run_id}_{c.run_type}.csv"),
            "--colID",
            "sequence_id",
            "--colNumFields",
            "duplicate_count",
            "--pathWork",
            str(collapse_dir) + "/",
            "--colPreserve",
            "seq_type",
            "--valPreserveVec",
            "mAb",
            "--colDistinctVec",
            "sample_id,prcons",
            "--nproc",
            str(c.nproc),
        ]
        self._run_cmd(cmd, dry_run=dry_run)

    def mutation(self, *, dry_run: bool = False) -> None:
        c = self.config
        mutation_dir = c.data_dir() / "mutation"
        self._ensure_dirs(mutation_dir)
        cmd = [
            "Rscript",
            str(self._repo_script("bcr_mutation_wrapper.R")),
            "--pathHelper",
            str(self._repo_script("bcr_mutation_functions.R")),
            "--saveAsTSV",
            "TRUE",
            "--colGerm",
            "germline_alignment",
            "--pathCSV",
            str(c.aux_dir() / f"bcr_input_mutation_{c.run_id}_{c.run_type}.csv"),
            "--pathWork",
            str(mutation_dir),
            "--useFull",
            "FALSE",
            "--segmentLimits",
            c.heavy_segment_limits,
            "--nproc",
            str(c.nproc),
        ]
        self._run_cmd(cmd, dry_run=dry_run)


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run the BCR pipeline steps.")
    parser.add_argument("--run-id", default="run_251202_snu", help="Run identifier used in file names.")
    parser.add_argument("--run-type", default="bulk", help="Run type string used in file names.")
    parser.add_argument(
        "--dataset-root",
        default=str(Path("~/bcr_2024/wu_practice").expanduser()),
        help="Root path that contains the run directory and reference assets.",
    )
    parser.add_argument("--conda-env", default="bcr_igblast", help="Conda environment name for tool execution. Use '' to disable.")
    parser.add_argument("--dry-run", action="store_true", help="Print commands without executing them.")
    parser.add_argument("--nproc", type=int, default=4, help="Parallel worker count for clone inference and duplicate collapse.")
    parser.add_argument("--clone-threshold", default="0.15", help="Clone threshold used by distance visualization and inference.")
    parser.add_argument("--segment-limits", default="19,312", help="CDR segment limits passed to mutation stats.")
    parser.add_argument("--imgt-release", default="IMGT_vquest_release202518-3", help="IMGT release folder name.")
    parser.add_argument("--igblast-dirname", default="igblast-1.22.0", help="Directory name holding the IgBLAST installation.")
    return parser.parse_args(argv)


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)
    cfg = WorkflowConfig(
        run_id=args.run_id,
        run_type=args.run_type,
        dataset_root=Path(args.dataset_root).expanduser(),
        conda_env=args.conda_env or None,
        nproc=args.nproc,
        clone_threshold=args.clone_threshold,
        heavy_segment_limits=args.segment_limits,
        imgt_release=args.imgt_release,
        igblast_dirname=args.igblast_dirname,
    )
    workflow = BCRWorkflow(cfg)
    workflow.run(dry_run=args.dry_run)


if __name__ == "__main__":
    main()
