#!/usr/bin/env python3
"""
Preprocess bulk BCR data from a single-end, MID-multiplexed, non-UMI Roche 454
protocol using pRESTO Python commands directly.

Distinct from bulk_abseq.py and bulk_dual_primer.py: those both cover
paired-end (R1+R2) Illumina protocols that carry a UMI and therefore need
PairSeq/BuildConsensus/AssemblePairs to synchronize mates, build a UMI
consensus, and merge the pair into one contig. This protocol has none of
that -- 454 reads are single-end, sample identity comes from a Multiplex
IDentifier (MID) barcode read off the very start of the sequence rather than
a UMI, and there is nothing to pair or assemble: one read is one record,
start to finish.

This matches pRESTO's own documented reference pipeline for exactly this
shape of data (single-end Roche 454 BCR mRNA, MID-multiplexed -- see
presto.readthedocs.io/en/stable/workflows/Jiang2013_Workflow.html).

Pipeline (via the run_presto_single_end engine):
  FilterSeq length -> FilterSeq quality -> MaskPrimers score (MID demux) ->
  MaskPrimers align (V-segment) -> MaskPrimers align (C-region/isotype) ->
  CollapseSeq -> SplitSeq -> ParseHeaders table -> ParseLog

Key differences vs. the paired-end modules:
  - No R1/R2 concept -- one fastq file per sample. _bulk_common.py's
    read_sample_list_single()/write_sample_list_from_samplesheet_single()
    (3-column: sample_id, directory, filename) are the single-end equivalents
    of read_sample_list()/write_sample_list_from_samplesheet(), which
    hard-assume 2 files per sample and cannot be reused as-is; this module
    calls them via run_single_end_cli(), the shared single-end CLI driver.
  - MID demultiplexing (MaskPrimers score, fixed position 0) happens BEFORE
    V/C primer identification. The V and C primers are found via alignment
    (MaskPrimers align), not fixed-position scoring, because 454 reads carry
    more indel-type errors than Illumina -- a fixed offset downstream of the
    (variable-length, now-removed) MID cannot be assumed reliable the way it
    can for AbSeq/Stern2014-style Illumina reads.
  - No PairSeq/BuildConsensus/AssemblePairs anywhere.
"""

from __future__ import annotations

import argparse
from functools import partial
from pathlib import Path
from typing import Iterable, List

from repseq.cli._bulk_common import run_cmd, run_single_end_cli, working_dir


def run_presto_single_end(
    sample_id: str,
    seq: Path,
    primer_mid: Path,
    primer_v: Path,
    primer_c: Path,
    outdir: Path,
    nproc: int,
    log_path: Path,
    # Pipeline parameters (pRESTO Jiang2013_Workflow tutorial defaults -- note
    # cs_miss=20 matches the Greiff2014/Jiang2013 tutorials' CollapseSeq -n,
    # NOT bulk_abseq.py's presto-abseq.sh default of 0; these are genuinely
    # different pRESTO reference pipelines, not the same default reused.
    fs_minlen: int = 300,
    fs_qual: int = 20,
    mp_mid_maxerr: float = 0.1,
    mp_vc_maxerr: float = 0.3,
    mp_vc_maxlen: int = 50,
    cs_miss: int = 20,
) -> None:
    """Run the pRESTO single-end (Jiang2013-style) preprocessing pipeline directly.

    No UMI, no read pairing/assembly -- one read per record, start to finish.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    logdir = outdir / "logs"
    logdir.mkdir(exist_ok=True)

    N = sample_id
    # Preserve the input's compression state through every intermediate filename.
    # pRESTO tools emit gzip output only when given gzip input (or --gzip-output
    # is passed), and unlike the paired-end modules' typical SRA-derived inputs,
    # this pipeline's raw single-end 454 reads are not reliably pre-gzipped --
    # hardcoding ".fastq.gz" would silently break on plain ".fastq" input.
    suffix = ".fastq.gz" if seq.name.endswith(".gz") else ".fastq"

    with working_dir(outdir):
        # Step 1: FilterSeq length
        run_cmd([
            "FilterSeq.py", "length",
            "-s", str(seq), "-n", str(fs_minlen), "--nproc", str(nproc),
            "--outname", N, "--outdir", ".",
            "--log", str(logdir / "length.log"),
        ], log_path)

        # Step 2: FilterSeq quality
        run_cmd([
            "FilterSeq.py", "quality",
            "-s", f"{N}_length-pass{suffix}", "-q", str(fs_qual), "--nproc", str(nproc),
            "--outname", N, "--outdir", ".",
            "--log", str(logdir / "quality.log"),
        ], log_path)

        # Step 3: MaskPrimers score -- MID demultiplexing. The MID is the sample
        # barcode at a fixed position (--start 0), physically removed via --mode
        # cut and tagged as the MID field.
        run_cmd([
            "MaskPrimers.py", "score",
            "-s", f"{N}_quality-pass{suffix}", "-p", str(primer_mid),
            "--start", "0", "--maxerror", str(mp_mid_maxerr),
            "--mode", "cut", "--pf", "MID", "--nproc", str(nproc),
            "--outname", f"{N}-MID", "--outdir", ".",
            "--log", str(logdir / "primers-mid.log"),
        ], log_path)

        # Step 4: MaskPrimers align -- V-segment (framework-region) primer.
        run_cmd([
            "MaskPrimers.py", "align",
            "-s", f"{N}-MID_primers-pass{suffix}", "-p", str(primer_v),
            "--maxlen", str(mp_vc_maxlen), "--maxerror", str(mp_vc_maxerr),
            "--mode", "mask", "--pf", "VPRIMER", "--nproc", str(nproc),
            "--outname", f"{N}-FWD", "--outdir", ".",
            "--log", str(logdir / "primers-v.log"),
        ], log_path)

        # Step 5: MaskPrimers align -- C-region/isotype primer. Read off the
        # tail end against the reverse complement of the primers (--revpr;
        # --skiprc skips also checking the sample-sequence reverse complement,
        # since a single-end read's orientation is already fixed).
        run_cmd([
            "MaskPrimers.py", "align",
            "-s", f"{N}-FWD_primers-pass{suffix}", "-p", str(primer_c),
            "--maxlen", str(mp_vc_maxlen), "--maxerror", str(mp_vc_maxerr),
            "--mode", "cut", "--pf", "CPRIMER", "--revpr", "--skiprc",
            "--nproc", str(nproc),
            "--outname", f"{N}-REV", "--outdir", ".",
            "--log", str(logdir / "primers-c.log"),
        ], log_path)

        # Step 6: CollapseSeq -- dedupe identical sequences sharing the same
        # MID+CPRIMER combination; VPRIMER identity is retained as a set.
        run_cmd([
            "CollapseSeq.py",
            "-s", f"{N}-REV_primers-pass{suffix}", "-n", str(cs_miss),
            "--inner", "--uf", "MID", "CPRIMER", "--cf", "VPRIMER", "--act", "set",
            "--outname", N, "--outdir", ".",
        ], log_path)

        # Step 7: SplitSeq group -- split off singletons (DUPCOUNT < 2)
        run_cmd([
            "SplitSeq.py", "group",
            "-s", f"{N}_collapse-unique{suffix}",
            "-f", "DUPCOUNT", "--num", "2",
            "--outname", N, "--outdir", ".",
        ], log_path)

        # Step 8: ParseHeaders table (unique + atleast-2, matching
        # bulk_dual_primer.py's habit of producing both).
        run_cmd([
            "ParseHeaders.py", "table",
            "-s", f"{N}_collapse-unique{suffix}",
            "-f", "ID", "DUPCOUNT", "MID", "CPRIMER", "VPRIMER",
            "--outdir", str(logdir), "--outname", "final-unique",
        ], log_path)
        run_cmd([
            "ParseHeaders.py", "table",
            "-s", f"{N}_atleast-2{suffix}",
            "-f", "ID", "DUPCOUNT", "MID", "CPRIMER", "VPRIMER",
            "--outdir", str(logdir), "--outname", "final-atleast2",
        ], log_path)

        # Step 9: ParseLog
        run_cmd([
            "ParseLog.py", "-l", str(logdir / "length.log"),
            "-f", "ID", "LENGTH", "--outdir", str(logdir),
        ], log_path)
        run_cmd([
            "ParseLog.py", "-l", str(logdir / "quality.log"),
            "-f", "ID", "QUALITY", "--outdir", str(logdir),
        ], log_path)
        run_cmd([
            "ParseLog.py", "-l",
            str(logdir / "primers-mid.log"),
            str(logdir / "primers-v.log"),
            str(logdir / "primers-c.log"),
            "-f", "ID", "PRSTART", "PRIMER", "ERROR",
            "--outdir", str(logdir),
        ], log_path)


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Preprocess bulk single-end, MID-multiplexed (Roche 454, "
                    "non-UMI) BCR data using pRESTO directly."
    )
    p.add_argument("-J", "--project-id", required=True)
    p.add_argument("-T", "--top-dir", required=True)
    p.add_argument("-Y", "--nproc", type=int, required=True)
    p.add_argument("-H", "--primer-mid", required=True,
                   help="MID (Multiplex IDentifier) sample-barcode FASTA, matched "
                        "at a fixed position at the very start of the read.")
    p.add_argument("-V", "--primer-v", required=True,
                   help="V-segment (framework-region) primers, found via alignment "
                        "downstream of the MID.")
    p.add_argument("-C", "--primer-c", required=True,
                   help="C-region/isotype primers, found via alignment against the "
                        "reverse complement at the tail of the read.")
    p.add_argument("--fs-minlen", type=int, default=300,
                   help="Minimum sequence length retained by FilterSeq length. "
                        "(default: 300)")
    p.add_argument("-N", "--cs-miss", type=int, default=20,
                   help="Maximum missing (N) nucleotides allowed by CollapseSeq. "
                        "(default: 20)")
    p.add_argument("--samplesheet", default=None,
                   help="CSV/TSV samplesheet (columns: sample_id, filename); "
                        "generates sample_list_<proj>.csv automatically.")
    return p.parse_args(argv)


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)

    engine = partial(
        run_presto_single_end,
        primer_mid=Path(args.primer_mid).expanduser().resolve(),
        primer_v=Path(args.primer_v).expanduser().resolve(),
        primer_c=Path(args.primer_c).expanduser().resolve(),
        fs_minlen=args.fs_minlen,
        cs_miss=args.cs_miss,
    )

    def final_fastq_names(sample_id: str, raw_seq: Path) -> List[str]:
        # NOTE: SplitSeq is invoked with an explicit --outname (sample_id), so its
        # atleast-2 output is "{sample_id}_atleast-2{suffix}" -- NOT
        # "{sample_id}_collapse-unique_atleast-2{suffix}" (that longer form only
        # arises when SplitSeq is left to inherit its outname from the input
        # filename, as in bulk_abseq.py's SplitSeq call). Suffix mirrors the raw
        # input's own compression state (see run_presto_single_end's docstring).
        suffix = ".fastq.gz" if raw_seq.name.endswith(".gz") else ".fastq"
        return [
            f"{sample_id}_atleast-2{suffix}",
            f"{sample_id}_collapse-unique{suffix}",
        ]

    run_single_end_cli(
        project_id=args.project_id,
        top_dir=args.top_dir,
        nproc=args.nproc,
        samplesheet=(
            Path(args.samplesheet).expanduser().resolve() if args.samplesheet else None
        ),
        module_log_tag="bulk_single_end",
        header_lines=[
            f"MID (sample barcode) primers: {args.primer_mid}",
            f"V-segment primers: {args.primer_v}",
            f"C-region/isotype primers: {args.primer_c}",
        ],
        engine=engine,
        final_fastq_names=final_fastq_names,
    )


if __name__ == "__main__":
    main()
