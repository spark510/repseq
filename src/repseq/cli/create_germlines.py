#!/usr/bin/env python3
"""
CLI wrapper for germline reconstruction — native Python (no Change-O subprocess).

Drop-in replacement for the old bcr_createGermlines.sh interface.
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
from pathlib import Path
from typing import Iterable

from repseq.germline import create_germlines
from repseq.utils import parse_bool

log = logging.getLogger("repseq")


def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create clonal consensus germlines (native Python)."
    )
    parser.add_argument("-A", dest="path_csv", required=True, help="Path to CSV (no header).")
    parser.add_argument("-B", dest="path_work", required=True, help="Output directory.")
    parser.add_argument("-C", dest="path_ref_v", required=True, help="IMGT reference fasta for V.")
    parser.add_argument("-D", dest="path_ref_d", required=True, help="IMGT reference fasta for D.")
    parser.add_argument("-E", dest="path_ref_j", required=True, help="IMGT reference fasta for J.")
    parser.add_argument("-F", dest="path_ref_n", default=None, help="Reference for novel alleles.")
    parser.add_argument("-G", dest="col_seq", required=True, help="Column name of sequence.")
    parser.add_argument("-H", dest="col_v", required=True, help="Column name of V call.")
    parser.add_argument("-I", dest="col_d", required=True, help="Column name of D call.")
    parser.add_argument("-J", dest="col_j", required=True, help="Column name of J call.")
    parser.add_argument("-K", dest="col_clone", required=True, help="Column name of clone ID.")
    parser.add_argument("-L", dest="cg_format", required=True, choices=["airr", "changeo"], help="Output format.")
    parser.add_argument("-M", dest="heavy_light", default="false", help="Run heavy+light (true/false).")
    return parser.parse_args(argv)


def main(argv: Iterable[str] | None = None) -> None:
    logging.basicConfig(format="%(asctime)s %(levelname)-7s %(message)s",
                        datefmt="%H:%M:%S", level=logging.INFO)
    args = parse_args(argv)

    path_csv = Path(args.path_csv).expanduser().resolve()
    path_work = Path(args.path_work).expanduser().resolve()
    path_work.mkdir(parents=True, exist_ok=True)

    heavy_light = parse_bool(args.heavy_light)
    chains = ["heavy", "light"] if heavy_light else ["heavy"]

    ref_paths = [args.path_ref_v, args.path_ref_d, args.path_ref_j]
    if args.path_ref_n:
        ref_paths.append(args.path_ref_n)

    log.info("HEAVY_LIGHT: %s", heavy_light)
    log.info("Input csv: %s", path_csv)
    log.info("References: V=%s D=%s J=%s", args.path_ref_v, args.path_ref_d, args.path_ref_j)

    # The V reference MUST be IMGT-gapped. sequence_alignment is IMGT-gapped
    # and v_germline_end is a gapped column index, so an ungapped reference
    # silently frameshifts every reconstructed germline from the first IMGT
    # gap onward -- yielding germlines that disagree with their own sequence
    # at ~half of all positions and an impossible ~70% mutation frequency,
    # with nothing in the output marking it as wrong. Fail loudly instead.
    from repseq.germline import has_imgt_gaps, read_germline_fastas
    _v_refs = read_germline_fastas([args.path_ref_v])
    if _v_refs and not any(has_imgt_gaps(s) for s in _v_refs.values()):
        raise SystemExit(
            f"V reference {args.path_ref_v} contains no IMGT gap characters. "
            "create_germlines requires the IMGT-GAPPED V reference (e.g. "
            "concat_gapped_V.fasta), because sequence_alignment is IMGT-gapped "
            "and v_germline_end indexes gapped alignment columns. Using an "
            "ungapped reference silently produces frameshifted germlines and "
            "grossly inflated mutation frequencies."
        )

    with path_csv.open(newline="") as fh:
        reader = csv.reader(fh)
        subjects = [row for row in reader if row]

    log.info("N_LINES: %d", len(subjects))

    for idx, row in enumerate(subjects, start=1):
        if len(row) < 2:
            raise ValueError(f"Row {idx} has fewer than 2 columns: {row}")
        subj_id = row[0]
        log.info("IDX: %d; CUR_ID: %s", idx, subj_id)

        for chain in chains:
            if chain == "heavy":
                input_path = row[1]
            else:
                if len(row) < 3:
                    raise ValueError(f"Row {idx} missing light path but heavy_light is True: {row}")
                input_path = row[2]

            log.info(" - %s: %s", chain, input_path)

            # An empty field is not a path. Ragged rows in
            # subj_info_createGermlines.csv (a subject with no light output
            # next to one that has it) pad to "", and Path("") is Path(".") --
            # which exists, so the guard below would wave a directory through
            # into pd.read_csv and abort the whole step.
            if not str(input_path).strip():
                log.warning("Row %d has an empty %s path; skipping", idx, chain)
                continue

            if not Path(input_path).exists():
                log.warning("Input file does not exist: %s", input_path)
                continue

            result = create_germlines(
                db_path=input_path,
                ref_paths=ref_paths,
                seq_field=args.col_seq,
                v_field=args.col_v,
                d_field=args.col_d,
                j_field=args.col_j,
                clone_field=args.col_clone,
                cloned=True,
                germ_types=("full", "dmask", "vonly", "regions"),
                out_dir=str(path_work),
                out_name=f"{subj_id}_{chain}",
            )

            log.info("  pass: %s", result.get("pass"))
            log.info("  fail: %s", result.get("fail"))

    log.info("Finished")


if __name__ == "__main__":
    main(sys.argv[1:])
