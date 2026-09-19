#!/usr/bin/env python3
"""CLI: render a self-contained HTML summary report for one pipeline run."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

from repseq.report import build_run_report

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Render a self-contained HTML summary report (pipeline funnel, "
                    "repertoire diversity, V/J gene usage, SHM/BASELINe) for one "
                    "repseq pipeline run.")
    p.add_argument("--run-dir", required=True,
                   help="Run directory, i.e. {dataset_root}/{run_id} (contains data/ and aux/).")
    p.add_argument("--output", default=None,
                   help="Output HTML path. Default: {run-dir}/report.html")
    p.add_argument("--run-id", default=None,
                   help="Label shown in the report header. Default: run-dir's basename.")
    p.add_argument("--baseline-max-rows", type=int, default=3000,
                   help="Cap on rows fed into BASELINe selection-strength estimation "
                        "(large combined tables are randomly subsampled for that "
                        "section only). Default: 3000.")
    p.add_argument("--top-n-genes", type=int, default=15,
                   help="Number of V/J genes shown in the gene-usage bar charts. Default: 15.")
    args = p.parse_args(argv)
    # Validate here rather than letting a negative value surface much later as
    # a raw pandas/matplotlib error from inside report rendering.
    if args.baseline_max_rows < 0:
        p.error("--baseline-max-rows must be >= 0 (0 disables the BASELINe section)")
    if args.top_n_genes < 1:
        p.error("--top-n-genes must be >= 1")
    return args


def main(argv: list[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)

    run_dir = Path(args.run_dir)
    output_html = Path(args.output) if args.output else run_dir / "report.html"

    build_run_report(
        run_dir,
        output_html,
        run_id=args.run_id,
        baseline_max_rows=args.baseline_max_rows,
        top_n_genes=args.top_n_genes,
    )
    log.info("report written to %s", output_html)


if __name__ == "__main__":
    main()
