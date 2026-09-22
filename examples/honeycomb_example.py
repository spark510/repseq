#!/usr/bin/env python3
"""Generate honeycomb example figures from synthetic data.

Deliberately synthetic: the figures this produces are meant for documentation,
and the repository does not carry images derived from study data (see the
patient-identifying entries in .gitignore). Run it against your own table with
`python -m repseq.cli.honeycomb` instead.

    python examples/honeycomb_example.py -o /tmp/honeycomb_demo
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from repseq.clone_info import summarize_clone
from repseq.honeycomb import counts_to_dict, pack_clones, plot_honeycomb

# Tissue/cell-type palette; the light/dark pairing keeps the two tissues
# distinguishable while grouping each cell type by hue.
PALETTE = {
    "Ad_PC": "#ffd45d", "To_PC": "#ffad7d",
    "Ad_GC": "#a0e1ff", "To_GC": "#c6e1ff",
    "Ad_MBC": "#b7ffb5", "To_MBC": "#e9caff",
}
ISOTYPE_PALETTE = {
    "IGHG": "#4d96ff", "IGHA": "#f9844a", "IGHM": "#90be6d", "IGHD": "#9b5de5",
}


def synthetic_repertoire(seed: int = 0) -> pd.DataFrame:
    """A repertoire shaped like a real one: a few big clones, a long tail.

    Clone sizes follow a power law and the expanded clones are biased toward
    plasma cells and class-switched isotypes, which is what makes the honeycomb
    worth looking at — an even repertoire would just be a uniform field.
    """
    rng = np.random.default_rng(seed)
    rows: list[dict] = []

    def add(clone: str, n: int, tissue_p, ctype_p, iso_p) -> None:
        for _ in range(n):
            rows.append({
                "clone_id": clone,
                "tissue": rng.choice(["Ad", "To"], p=tissue_p),
                "cell_type": rng.choice(["PC", "GC", "MBC"], p=ctype_p),
                "isotype": rng.choice(["IGHG", "IGHA", "IGHM", "IGHD"], p=iso_p),
            })

    # Expanded, plasma-cell-dominated, class-switched.
    for i, size in enumerate([420, 260, 180, 120, 95, 70, 55, 40]):
        add(f"clone_{i:03d}", size, [0.3, 0.7], [0.7, 0.15, 0.15], [0.6, 0.3, 0.08, 0.02])
    # Mid-sized germinal-centre clones.
    for i in range(8, 60):
        add(f"clone_{i:03d}", int(rng.integers(8, 35)),
            [0.5, 0.5], [0.2, 0.5, 0.3], [0.45, 0.2, 0.3, 0.05])
    # Long tail of small/unexpanded clones.
    for i in range(60, 300):
        add(f"clone_{i:03d}", int(rng.integers(1, 7)),
            [0.5, 0.5], [0.15, 0.25, 0.6], [0.35, 0.15, 0.45, 0.05])

    df = pd.DataFrame(rows)
    df["tis_ctype"] = df["tissue"] + "_" + df["cell_type"]
    return df


def render(df: pd.DataFrame, facet: str, palette: dict, out: Path,
           title: str, min_size: int = 1, label: str | None = None) -> None:
    summary = summarize_clone(df, col_clone="clone_id", col_vec=[facet],
                              order_by_size="decreasing")
    if min_size > 1:
        summary = summary[summary["clone_size"] >= min_size]
    categories = [c for c in palette if c in summary.columns]
    summary = counts_to_dict(summary, categories)

    layout = pack_clones(summary)
    if label:
        layout[label] = layout["clone_id"]
    plot_honeycomb(
        layout, {c: palette[c] for c in categories},
        col_label=label, label_fontsize=5,
        figsize=(10, 10), title=title, save_path=str(out), dpi=110,
    )
    print(f"wrote {out}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-o", "--outdir", default="honeycomb_demo")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    df = synthetic_repertoire(args.seed)
    print(f"synthetic repertoire: {len(df):,} sequences, "
          f"{df['clone_id'].nunique():,} clones")

    render(df, "tis_ctype", PALETTE, outdir / "honeycomb_tissue_celltype.png",
           "Synthetic repertoire by tissue / cell type", min_size=3)
    render(df, "isotype", ISOTYPE_PALETTE, outdir / "honeycomb_isotype.png",
           "Synthetic repertoire by isotype", min_size=8, label="clone_id")


if __name__ == "__main__":
    main()
