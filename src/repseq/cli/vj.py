#!/usr/bin/env python3
"""CLI for V-J gene usage tabulation."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import pandas as pd

from repseq.utils import read_airr_table

from repseq.vj import tabulate_vj

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Tabulate V-J gene usage.")
    p.add_argument("--pathCSV", required=True, help="Subject info CSV (subj, path_db_heavy).")
    p.add_argument("--pathWork", required=True, help="Output directory.")
    p.add_argument("--colV", default="v_call")
    p.add_argument("--colJ", default="j_call")
    p.add_argument("--colSubj", default="subject_id")
    p.add_argument("--sep", default=",", help="Allele ambiguity separator.")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    path_work = Path(args.pathWork)
    path_work.mkdir(parents=True, exist_ok=True)

    subj_info = pd.read_csv(args.pathCSV)
    # --pathCSV is a MANIFEST (one row per subject pointing at that subject's
    # AIRR table), not an AIRR table itself. Handing it a rearrangement file
    # otherwise died with a bare `KeyError: 'path_db_heavy'`.
    missing = [c for c in ("subj", "path_db_heavy") if c not in subj_info.columns]
    if missing:
        raise SystemExit(
            f"{args.pathCSV} is missing column(s) {', '.join(missing)}. "
            f"--pathCSV expects a subject manifest with 'subj' and "
            f"'path_db_heavy' columns, not an AIRR rearrangement table. "
            f"Found: {', '.join(map(str, subj_info.columns))}"
        )

    dfs = []
    for _, row in subj_info.iterrows():
        p = Path(str(row["path_db_heavy"]))
        if not p.exists():
            log.warning("Not found: %s", p)
            continue
        db = read_airr_table(p)
        if args.colSubj not in db.columns:
            db[args.colSubj] = str(row["subj"])
        dfs.append(db)

    if not dfs:
        # Exiting 0 here made "none of the manifest's paths exist" look like a
        # successful run that happened to write nothing.
        raise SystemExit(
            f"No data loaded: none of the {len(subj_info)} path(s) in "
            f"{args.pathCSV} could be read."
        )

    db_all = pd.concat(dfs, ignore_index=True)
    result = tabulate_vj(db_all, col_v=args.colV, col_j=args.colJ, col_subj=args.colSubj, sep=args.sep)

    for subj, df in result["common"].items():
        df.to_csv(path_work / f"vj_common_{subj}.tsv", sep="\t", index=False)

    for subj, df in result["subj_specific"].items():
        df.to_csv(path_work / f"vj_specific_{subj}.tsv", sep="\t", index=False)

    log.info("V-J tabulation complete. Output: %s", path_work)


if __name__ == "__main__":
    main()
