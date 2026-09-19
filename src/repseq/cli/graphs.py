#!/usr/bin/env python3
"""CLI for BCR network graph building."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import pandas as pd

from repseq.utils import read_airr_table

from repseq.graphs import get_bcr_network

log = logging.getLogger("repseq")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build BCR network graph.")
    p.add_argument("--input", required=True, help="Input TSV file.")
    p.add_argument("--output", required=True, help="Output GraphML file.")
    p.add_argument("--colClone", default="clone_id")
    p.add_argument("--colSeq", default="cdr3")
    p.add_argument("--threshold", type=float, default=0.15)
    p.add_argument("--ntOrAa", default="nt", choices=["nt", "aa"],
                   help="Alphabet label for the sequence column. Hamming "
                        "distance is alphabet-agnostic, so this only labels the "
                        "run -- pass an amino-acid column via --colSeq to "
                        "actually compare amino acids.")
    p.add_argument("--normalize", default="TRUE")
    p.add_argument("--mst", default="TRUE",
                   help="Reduce to a minimum spanning tree (layout skeleton). "
                        "Use FALSE if the graph feeds clone_degree / "
                        "clone_centrality, which expect the full network.")
    return p.parse_args(argv)


def _graphml_safe(db: pd.DataFrame) -> pd.DataFrame:
    """Coerce columns to a single GraphML-expressible type per column.

    networkx types each GraphML ``<key>`` from the values it encounters, so a
    column mixing NaN (float) with strings emits two ``<key>`` declarations
    carrying the same ``attr.name`` but conflicting ``attr.type`` -- an invalid
    document that strict readers (Gephi, Cytoscape) can reject.
    """
    out = db.copy()
    for col in out.columns:
        if pd.api.types.is_numeric_dtype(out[col]) or pd.api.types.is_bool_dtype(out[col]):
            continue
        out[col] = out[col].astype(object).where(out[col].notna(), "").astype(str)
    return out


def main(argv: list[str] | None = None) -> None:
    try:
        import networkx as nx
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise SystemExit(
            "networkx is required for repseq-graphs. Install with: "
            "pip install 'repseq[network]'  (or: pip install networkx)"
        ) from exc

    args = parse_args(argv)
    db = read_airr_table(args.input)

    norm = args.normalize.strip().lower() in {"true", "t", "1"}
    mst = args.mst.strip().lower() in {"true", "t", "1"}

    G = get_bcr_network(
        _graphml_safe(db), col_clone=args.colClone, col_seq=args.colSeq,
        threshold=args.threshold, nt_or_aa=args.ntOrAa,
        normalize=norm, use_mst=mst,
    )

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    nx.write_graphml(G, str(output))
    log.info("Saved graph: %s (nodes=%d, edges=%d)", output, G.number_of_nodes(), G.number_of_edges())


if __name__ == "__main__":
    main()
