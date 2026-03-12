#!/usr/bin/env python3
from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import pandas as pd
from pycirclize import Circos


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Create a circos-style overlap plot from clone/sector data.")
    p.add_argument("-i", "--input", required=True, help="Input CSV path.")
    p.add_argument("-o", "--output", required=True, help="Output image path (e.g. png).")
    p.add_argument("--clone-col", default="clone_id", help="Column that identifies clone/group IDs.")
    p.add_argument("--sector-col", default="compartment", help="Column that defines sectors.")
    p.add_argument("--min-link-weight", type=int, default=1, help="Hide links with weight below this value.")
    p.add_argument("--space-deg", type=float, default=3.0, help="Gap between sectors in degree.")
    p.add_argument("--title", default="Clonal Overlap Circos", help="Figure title.")
    return p.parse_args()


def build_pair_weights(df: pd.DataFrame, clone_col: str, sector_col: str) -> dict[tuple[str, str], int]:
    pair_weights: dict[tuple[str, str], int] = {}
    grouped = df.groupby(clone_col)[sector_col].apply(lambda x: sorted(set(map(str, x.dropna()))))
    for sectors in grouped:
        if len(sectors) < 2:
            continue
        for left, right in itertools.combinations(sectors, 2):
            pair = (left, right) if left <= right else (right, left)
            pair_weights[pair] = pair_weights.get(pair, 0) + 1
    return pair_weights


def main() -> None:
    args = parse_args()
    input_path = Path(args.input)
    output_path = Path(args.output)
    df = pd.read_csv(input_path)

    missing = [col for col in (args.clone_col, args.sector_col) if col not in df.columns]
    if missing:
        raise SystemExit(f"Missing columns in {input_path}: {', '.join(missing)}")

    df = df[[args.clone_col, args.sector_col]].dropna()
    if df.empty:
        raise SystemExit("No valid rows after dropping NA values.")

    sectors = sorted(map(str, df[args.sector_col].unique()))
    sizes = {name: 100 for name in sectors}
    circos = Circos(sectors=sizes, space=args.space_deg)

    for sector in circos.sectors:
        track = sector.add_track((88, 100))
        track.axis(fc="#D9E2EC", ec="#324A5F", lw=0.8)
        track.text(
            sector.name,
            r=104,
            size=10,
            color="#102A43",
            orientation="horizontal",
        )

    pair_weights = build_pair_weights(df, args.clone_col, args.sector_col)
    max_weight = max(pair_weights.values()) if pair_weights else 1

    for (left, right), weight in pair_weights.items():
        if weight < args.min_link_weight:
            continue
        alpha = 0.2 + 0.7 * (weight / max_weight)
        color = f"#486581{int(alpha * 255):02x}"
        circos.link((left, 40, 60), (right, 40, 60), color=color, ec="#243B53", lw=0.4)

    fig = circos.plotfig()
    fig.suptitle(args.title, y=1.02, fontsize=13)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()
