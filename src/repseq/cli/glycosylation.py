#!/usr/bin/env python3
"""CLI: find V-region N-glycosylation sequons that somatic hypermutation created."""

from __future__ import annotations

import argparse
import glob
import logging
from pathlib import Path

import pandas as pd

from repseq.utils import read_airr_table, write_airr_table
from repseq.glycosylation import annotate_sequons, summarize_sequons

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Detect N-X-S/T sequons in the V region and report which "
                    "ones are absent from the germline, i.e. created by SHM. "
                    "Acquired sequons are a hallmark of follicular lymphoma "
                    "(~80-90% of cases) and are strongly enriched in the ACPA "
                    "autoantibodies of rheumatoid arthritis, so they mark SHM "
                    "changing antibody function rather than just affinity.")
    p.add_argument("-i", "--input", nargs="+", required=True,
                   help="One or more AIRR tables (globs allowed).")
    p.add_argument("-o", "--outdir", required=True, help="Output directory.")
    p.add_argument("--col-germ", default="germline_alignment",
                   help="IMGT-gapped germline alignment column.")
    p.add_argument("--col-seq", default="sequence_alignment",
                   help="IMGT-gapped observed alignment column.")
    p.add_argument("--groupby", default=None,
                   help="Column to summarise by (e.g. subject_id, sample_id).")
    p.add_argument("--col-clone", default="clone_id",
                   help="Clone id column. Clone summaries retain within-clone "
                        "sequon-positive fractions and also report any/dominant "
                        "status. Pass '' to count sequences directly.")
    p.add_argument("--col-count", default=None,
                   help="Abundance column used for dominant and abundance-weighted "
                        "clone summaries. Default: auto-detect UMI/count columns; "
                        "dominant status is NA if none is usable.")
    p.add_argument("--include-nxc", action="store_true",
                   help="Also report the rare, weakly glycosylated N-X-C motif.")
    p.add_argument("--skip-missing", action="store_true",
                   help="Proceed with whatever -i patterns matched instead of "
                        "aborting when one matches nothing (e.g. a typo'd "
                        "subject). Off by default: a silently dropped input "
                        "still produces a normal-looking result and exit code.")
    return p.parse_args(argv)


def _load(inputs: list[str], skip_missing: bool = False) -> pd.DataFrame:
    paths: list[str] = []
    missing: list[str] = []
    for pat in inputs:
        hits = glob.glob(pat)
        if hits:
            paths.extend(hits)
        elif Path(pat).exists():
            paths.append(pat)
        else:
            missing.append(pat)
    if missing:
        msg = f"{len(missing)}/{len(inputs)} -i pattern(s) matched nothing: {', '.join(missing)}"
        if not skip_missing:
            raise SystemExit(
                f"{msg}. A silently dropped subject changes a statistical "
                f"comparison without changing the exit code -- pass "
                f"--skip-missing to proceed with the rest anyway.")
        log.warning("%s (continuing: --skip-missing)", msg)
    if not paths:
        raise SystemExit("No input files loaded.")
    log.info("loading %d input file(s): %s", len(paths), ", ".join(paths))
    frames = [read_airr_table(p) for p in paths]
    return pd.concat(frames, ignore_index=True)


def main(argv: list[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)

    df = _load(args.input, skip_missing=args.skip_missing)
    annotated = annotate_sequons(df, col_germ=args.col_germ, col_seq=args.col_seq,
                                 include_nxc=args.include_nxc)
    summary = summarize_sequons(annotated, groupby=args.groupby,
                                col_clone=args.col_clone or None,
                                col_count=args.col_count)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ann_out = outdir / "predicted_nglyc_sequons.tsv"
    write_airr_table(annotated, ann_out)
    log.info("wrote %s (%d rows)", ann_out, len(annotated))

    sum_out = outdir / "predicted_nglyc_summary.tsv"
    summary.to_csv(sum_out, sep="\t", index=False)
    log.info("wrote %s (unit=%s; primary metric=%s; dominant abundance=%s)",
             sum_out, summary.attrs.get("unit", "row"),
             summary.attrs.get("primary_metric", "unknown"),
             summary.attrs.get("dominant_abundance_column") or "unavailable")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
