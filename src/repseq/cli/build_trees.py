#!/usr/bin/env python3
"""CLI for clonal lineage tree construction.

Usage:
    python -m repseq.cli.build_trees -i germ_pass.tsv -o trees/
    python -m repseq.cli.build_trees -i germ_pass.tsv -o trees/ --method igphyml --nproc 4
    python -m repseq.cli.build_trees -i germ_pass.tsv -o trees/ --method parsimony --min-seq 5
"""

from __future__ import annotations

import argparse
import logging
import sys

from repseq.trees import run_tree_pipeline

log = logging.getLogger("repseq")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Build clonal lineage trees from AIRR TSV."
    )
    parser.add_argument("-i", "--input", required=True,
                        help="Input AIRR TSV (e.g., *_germ-pass.tsv or *_collapse_dups.tsv)")
    parser.add_argument("-o", "--output", required=True,
                        help="Output directory for trees and plots")
    parser.add_argument("--method", default="igphyml",
                        choices=["igphyml", "parsimony"],
                        help="Tree building method (default: igphyml)")
    parser.add_argument("--clone-col", default="clone_id")
    parser.add_argument("--seq-col", default="sequence_alignment")
    parser.add_argument("--germ-col", default="germline_alignment_d_mask")
    parser.add_argument("--min-seq", type=int, default=2,
                        help="Minimum sequences per clone (default: 2)")
    parser.add_argument("--max-clones", type=int, default=0,
                        help="Max clones to process (0 = all)")
    parser.add_argument("--nproc", type=int, default=4)
    parser.add_argument("--parallel-clones", type=int, default=0,
                        help="Clones to process in parallel (0=auto: nproc/2 for igphyml)")
    parser.add_argument("--no-plot", action="store_true")
    # IgPhyML specific
    parser.add_argument("--partition", default="single",
                        choices=["single", "cf", "hl", "hlf", "hlc", "hlcf"])
    parser.add_argument("--motifs", default="FCH")
    parser.add_argument("--hotness", default="e,e,e,e,e,e")
    parser.add_argument("--optimize", default="lr")

    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(message)s")

    summary = run_tree_pipeline(
        input_tsv=args.input,
        output_dir=args.output,
        method=args.method,
        clone_col=args.clone_col,
        seq_col=args.seq_col,
        germ_col=args.germ_col,
        min_seq=args.min_seq,
        max_clones=args.max_clones,
        nproc=args.nproc,
        parallel_clones=args.parallel_clones,
        plot=not args.no_plot,
        partition=args.partition,
        motifs=args.motifs,
        hotness=args.hotness,
        optimize=args.optimize,
    )

    if summary.empty:
        print("No trees built.", file=sys.stderr)
        sys.exit(1)

    print(f"\nBuilt {len(summary)} trees → {args.output}/")
    print(summary[["clone_id", "n_seqs", "method"]].to_string(index=False))


if __name__ == "__main__":
    main()
