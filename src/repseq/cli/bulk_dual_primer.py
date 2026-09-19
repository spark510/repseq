#!/usr/bin/env python3
"""
Preprocess bulk BCR data from UMI-barcoded, dual-primer (non-template-switch)
protocols using pRESTO Python commands directly.

Distinct from bulk_abseq.py: AbSeq's Read 2 carries a template-switch primer
(no isotype information -- isotype is recovered afterwards via a separate
MaskPrimers align against an internal C-region reference). Protocols in this
family instead prime BOTH ends with real gene-specific primers -- an
isotype-specific C-region primer (with the UMI immediately upstream of it,
via --barcode) on one read, and a V-segment (framework-region) primer on the
other. Isotype is therefore already known as soon as the C-primer is
identified (BuildConsensus's PRCONS field), so the AbSeq-only C-region
realignment step is dropped entirely.

This matches pRESTO's own documented reference pipeline for exactly this
shape of data (UMI Barcoded Illumina MiSeq BCR mRNA, non-template-switch --
see presto.readthedocs.io/en/stable/workflows/Stern2014_Workflow.html), and
covers e.g. the Stern2014 and Vollmers2013 protocol families already under
protocols/ in this repo.

Pipeline (via the shared run_presto_abseq engine, C-region step disabled):
  FilterSeq -> MaskPrimers -> PairSeq -> BuildConsensus -> PairSeq ->
  AssemblePairs -> ParseHeaders -> CollapseSeq -> SplitSeq ->
  ParseHeaders table -> ParseLog
"""

from __future__ import annotations

import argparse
from functools import partial
from pathlib import Path
from typing import Iterable

from repseq.cli._bulk_common import run_paired_end_cli
from repseq.cli.bulk_abseq import run_presto_abseq
from repseq.utils import parse_bool


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Preprocess bulk UMI-barcoded dual-primer (non-template-switch) "
                    "BCR data using pRESTO directly."
    )
    p.add_argument("-J", "--project-id", required=True)
    p.add_argument("-T", "--top-dir", required=True)
    p.add_argument("-Y", "--nproc", type=int, required=True)
    p.add_argument("-H", "--primer-r1", required=True,
                   help="V-segment (framework-region) primers, no barcode -- masked on Read 1.")
    p.add_argument("-I", "--primer-r2", required=True,
                   help="Isotype-specific C-region primers -- masked+barcoded on Read 2, "
                        "immediately downstream of the UMI.")
    p.add_argument("-L", "--ref-v", required=True,
                   help="V-segment reference FASTA for AssemblePairs.")
    p.add_argument("--mp-uidlen", type=int, required=True,
                   help="UMI length preceding the Read 2 (C-region) primer. Protocol-specific "
                        "-- e.g. 8 for Vollmers2013, 15 for Stern2014. Getting this wrong "
                        "silently corrupts barcode extraction, so there is no default.")
    p.add_argument("--mp-r1-start", type=int, default=0,
                   help="Offset before the Read 1 (V-segment) primer, e.g. if Read 1 also "
                        "carries its own leading UMI/random bases (8 for Vollmers2013). "
                        "0 (primer starts at position 0) if Read 1 has no such prefix.")
    p.add_argument("-M", "--coord", default="illumina")
    p.add_argument("-N", "--cs-keep", default="false")
    p.add_argument("--samplesheet", default=None,
                   help="CSV/TSV samplesheet; generates sample_list_<proj>.csv automatically.")
    return p.parse_args(argv)


def main(argv: Iterable[str] | None = None) -> None:
    args = parse_args(argv)

    engine = partial(
        run_presto_abseq,
        primer_r1=Path(args.primer_r1).expanduser().resolve(),
        primer_r2=Path(args.primer_r2).expanduser().resolve(),
        path_ic=None,  # isotype already known from the R2 C-primer's own identity
        ref_v=Path(args.ref_v).expanduser().resolve(),
        coord=args.coord,
        cs_keep=parse_bool(args.cs_keep),
        mp_uidlen=args.mp_uidlen,
        mp_r1_start=args.mp_r1_start,
    )

    run_paired_end_cli(
        project_id=args.project_id,
        top_dir=args.top_dir,
        nproc=args.nproc,
        samplesheet=(
            Path(args.samplesheet).expanduser().resolve() if args.samplesheet else None
        ),
        module_log_tag="bulk_dual_primer",
        header_lines=[
            f"Primers to Read 1 (V-segment): {args.primer_r1}",
            f"Primers to Read 2 (C-region, barcoded): {args.primer_r2}",
            f"UMI length (Read 2): {args.mp_uidlen}",
            f"Read 1 primer start offset: {args.mp_r1_start}",
            f"V segment reference: {args.ref_v}",
        ],
        engine=engine,
        final_fastq_names=lambda sample_id: (
            f"{sample_id}-final_collapse-unique_atleast-2.fastq.gz",
            f"{sample_id}-final_collapse-unique.fastq.gz",
        ),
    )


if __name__ == "__main__":
    main()
