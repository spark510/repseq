#!/usr/bin/env python3
"""
Preprocess bulk BCR data from non-UMI, dual-primer, paired-end Illumina
protocols using pRESTO Python commands directly.

Distinct from bulk_abseq.py (template-switch, UMI on Read 2 only) and
bulk_dual_primer.py (dual gene-specific primers, UMI on the C-region read):
this protocol shape carries NO unique molecular identifier at all, on
either read, so there is no BuildConsensus step and no mid-pipeline
PairSeq -- PairSeq exists only to re-synchronize R1/R2 after a UMI-aware
step (MaskPrimers --barcode, BuildConsensus) may have dropped reads
independently on each mate; with no such step, R1 and R2 stay paired as
they came straight off the sequencer, so AssemblePairs can run on the raw
mates directly, with no synchronization step needed beforehand.

Because there is no consensus/UMI collapsing step, PCR/optical duplicates
are instead removed directly from the assembled, primer-identified reads
via CollapseSeq's own DUPCOUNT bookkeeping (--act set), rather than by
summing a CONSCOUNT field carried over from BuildConsensus.

This also means AssemblePairs must run FIRST, before any quality
filtering or primer identification -- the opposite order from
bulk_abseq.py/bulk_dual_primer.py, where consensus building (which
requires primer-masked, quality-filtered reads) always precedes
assembly. Read 2 carries the V-segment (framework-region) primer and is
the alignment "head"; Read 1 carries the isotype-specific C-region
primer and is the "tail" -- matching AssemblePairs' --rc tail (Read 1 is
reverse complemented before stitching). Isotype is therefore known
directly from the C-primer identity (CPRIMER) as soon as MaskPrimers
runs, exactly as in bulk_dual_primer.py's reasoning -- but even more
directly, since there is no BuildConsensus/PRCONS middleman.

This matches pRESTO's own documented reference pipeline for exactly this
shape of data (paired-end Illumina BCR mRNA, no UMI, no template switch --
see presto.readthedocs.io/en/stable/workflows/Greiff2014_Workflow.html).

Pipeline (via the run_presto_no_umi engine below):
  AssemblePairs (align) -> FilterSeq -> MaskPrimers (V, mask) ->
  MaskPrimers (C, cut+revpr) -> CollapseSeq -> SplitSeq ->
  ParseHeaders table -> ParseLog
"""

from __future__ import annotations

import argparse
from functools import partial
from pathlib import Path
from typing import Iterable, List

from repseq.cli._bulk_common import run_cmd, run_paired_end_cli, working_dir


def run_presto_no_umi(
    sample_id: str,
    r1: Path,
    r2: Path,
    primer_v: Path,
    primer_c: Path,
    outdir: Path,
    coord: str,
    nproc: int,
    log_path: Path,
    # Pipeline parameters (Greiff2014_Workflow doc defaults)
    fs_qual: int = 20,
    mp_v_start: int = 4,
    mp_c_start: int = 4,
    mp_maxerr: float = 0.2,
    ap_maxerr: float = 0.3,
    ap_minlen: int = 8,
    ap_maxlen: int = 1000,
    ap_alpha: float = 1e-5,
    ap_scanrev: bool = False,
    cs_miss: int = 20,
    cs_keep: bool = False,
) -> None:
    """Run pRESTO no-UMI (Greiff2014_Workflow) preprocessing directly (no shell script).

    r1 : Read 1 -- carries the isotype-specific C-region primer (tail;
         reverse complemented by AssemblePairs' --rc tail).
    r2 : Read 2 -- carries the V-segment (framework-region) primer (head).
    """
    outdir.mkdir(parents=True, exist_ok=True)
    logdir = outdir / "logs"
    logdir.mkdir(exist_ok=True)
    (outdir / "report").mkdir(exist_ok=True)

    N = sample_id

    with working_dir(outdir):
        # Step 1: AssemblePairs align -- runs directly on the raw, still-paired
        # mates. No UMI/consensus step precedes it, so no PairSeq is needed to
        # re-synchronize R1/R2 first.
        assemble_cmd = [
            "AssemblePairs.py", "align",
            "-1", str(r2), "-2", str(r1),
            "--coord", coord, "--rc", "tail",
            "--alpha", str(ap_alpha), "--maxerror", str(ap_maxerr),
            "--minlen", str(ap_minlen), "--maxlen", str(ap_maxlen),
            "--nproc", str(nproc),
            "--log", str(logdir / "AP.log"), "--outname", N, "--outdir", ".",
        ]
        if ap_scanrev:
            assemble_cmd.append("--scanrev")
        run_cmd(assemble_cmd, log_path)

        # Step 2: FilterSeq quality (on the assembled read)
        run_cmd([
            "FilterSeq.py", "quality",
            "-s", f"{N}_assemble-pass.fastq.gz", "-q", str(fs_qual),
            "--nproc", str(nproc),
            "--outname", N, "--outdir", ".",
            "--log", str(logdir / "FS.log"),
        ], log_path)

        # Step 3: MaskPrimers score -- V-segment primer, mask mode
        run_cmd([
            "MaskPrimers.py", "score",
            "-s", f"{N}_quality-pass.fastq.gz", "-p", str(primer_v),
            "--start", str(mp_v_start), "--maxerror", str(mp_maxerr),
            "--mode", "mask", "--pf", "VPRIMER",
            "--nproc", str(nproc),
            "--log", str(logdir / "MPV.log"), "--outname", f"{N}-FWD", "--outdir", ".",
        ], log_path)

        # Step 4: MaskPrimers score -- C-region (isotype) primer, cut mode,
        # matched against the reverse complement (--revpr) since it sits at
        # the tail end of the assembled read.
        run_cmd([
            "MaskPrimers.py", "score",
            "-s", f"{N}-FWD_primers-pass.fastq.gz", "-p", str(primer_c),
            "--start", str(mp_c_start), "--maxerror", str(mp_maxerr),
            "--mode", "cut", "--revpr", "--pf", "CPRIMER",
            "--nproc", str(nproc),
            "--log", str(logdir / "MPC.log"), "--outname", f"{N}-REV", "--outdir", ".",
        ], log_path)

        # Step 5: CollapseSeq -- dedup directly (no CONSCOUNT to sum; DUPCOUNT
        # is produced implicitly by CollapseSeq itself).
        collapse_cmd = [
            "CollapseSeq.py",
            "-s", f"{N}-REV_primers-pass.fastq.gz", "-n", str(cs_miss),
            "--inner", "--uf", "CPRIMER", "--cf", "VPRIMER", "--act", "set",
            "--outname", N,
        ]
        if cs_keep:
            collapse_cmd.append("--keepmiss")
        run_cmd(collapse_cmd, log_path)

        # Step 6: SplitSeq group (DUPCOUNT >= 2)
        run_cmd([
            "SplitSeq.py", "group",
            "-s", f"{N}_collapse-unique.fastq.gz",
            "-f", "DUPCOUNT", "--num", "2", "--outname", N,
        ], log_path)

        # Step 7: ParseHeaders table
        run_cmd([
            "ParseHeaders.py", "table",
            "-s", f"{N}_collapse-unique.fastq.gz",
            "-f", "ID", "DUPCOUNT", "CPRIMER", "VPRIMER",
            "--outname", "final-unique", "--outdir", str(logdir),
        ], log_path)
        run_cmd([
            "ParseHeaders.py", "table",
            "-s", f"{N}_atleast-2.fastq.gz",
            "-f", "ID", "DUPCOUNT", "CPRIMER", "VPRIMER",
            "--outname", "final-atleast2", "--outdir", str(logdir),
        ], log_path)

        # Step 8: ParseLog
        # NOTE: AssemblePairs *align* mode never sets REFID/EVALUE/IDENTITY
        # (those are only populated by reference-guided assembly modes) and
        # never sets GAP either (only join/reference modes do) -- confirmed
        # against the installed pRESTO 0.7.8 source
        # (presto/Sequence.py:alignAssembly + bin/AssemblePairs.py's
        # per-record log construction). Requesting those fields here would
        # silently produce empty columns, so they are omitted.
        parse_log_cmds: List[List[str]] = [
            [
                "ParseLog.py", "-l", str(logdir / "MPV.log"), str(logdir / "MPC.log"),
                "-f", "ID", "PRSTART", "PRIMER", "ERROR",
                "--outdir", str(logdir),
            ],
            [
                "ParseLog.py", "-l", str(logdir / "AP.log"),
                "-f", "ID", "LENGTH", "OVERLAP", "ERROR", "PVALUE",
                "--outdir", str(logdir),
            ],
        ]
        for cmd in parse_log_cmds:
            run_cmd(cmd, log_path)


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Preprocess bulk non-UMI, dual-primer, paired-end BCR data "
                    "(pRESTO Greiff2014_Workflow) using pRESTO directly."
    )
    p.add_argument("-J", "--project-id", required=True)
    p.add_argument("-T", "--top-dir", required=True)
    p.add_argument("-Y", "--nproc", type=int, required=True)
    p.add_argument("-H", "--primer-v", required=True,
                   help="V-segment (framework-region) primer FASTA -- masked on the "
                        "assembled read's head end (Read 2).")
    p.add_argument("-I", "--primer-c", required=True,
                   help="Isotype-specific C-region primer FASTA -- identified+cut on "
                        "the assembled read's tail end (Read 1).")
    p.add_argument("--mp-v-start", type=int, default=4,
                   help="Fixed offset before the V-segment primer (default 4).")
    p.add_argument("--mp-c-start", type=int, default=4,
                   help="Fixed offset before the C-region primer, measured from the "
                        "tail end since --revpr is used (default 4).")
    p.add_argument("-M", "--coord", default="sra",
                   help="Sequence header coordinate format for AssemblePairs (default sra, "
                        "matching pRESTO's Greiff2014_Workflow example).")
    p.add_argument("-N", "--cs-miss", type=int, default=20,
                   help="Max missing nucleotides allowed for CollapseSeq (default 20, "
                        "matching the pRESTO doc's -n 20).")
    p.add_argument("--samplesheet", default=None,
                   help="CSV/TSV samplesheet; generates sample_list_<proj>.csv automatically.")
    return p.parse_args(argv)


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)

    engine = partial(
        run_presto_no_umi,
        primer_v=Path(args.primer_v).expanduser().resolve(),
        primer_c=Path(args.primer_c).expanduser().resolve(),
        coord=args.coord,
        mp_v_start=args.mp_v_start,
        mp_c_start=args.mp_c_start,
        cs_miss=args.cs_miss,
    )

    run_paired_end_cli(
        project_id=args.project_id,
        top_dir=args.top_dir,
        nproc=args.nproc,
        samplesheet=(
            Path(args.samplesheet).expanduser().resolve() if args.samplesheet else None
        ),
        module_log_tag="bulk_no_umi",
        header_lines=[
            f"V-segment primer (Read 2, head): {args.primer_v}",
            f"C-region/isotype primer (Read 1, tail): {args.primer_c}",
            f"V primer start offset: {args.mp_v_start}",
            f"C primer start offset: {args.mp_c_start}",
            f"AssemblePairs coord: {args.coord}",
            f"CollapseSeq max missing (-n): {args.cs_miss}",
        ],
        engine=engine,
        final_fastq_names=lambda sample_id: (
            f"{sample_id}_atleast-2.fastq.gz",
            f"{sample_id}_collapse-unique.fastq.gz",
        ),
    )


if __name__ == "__main__":
    main()
