#!/usr/bin/env python3
"""BCR network graph building.

Port of old/bcr_graphs.R get_bcr_network() function.
Uses networkx instead of igraph.
"""

from __future__ import annotations

import warnings
from typing import Optional

import numpy as np
import pandas as pd

try:
    import networkx as nx
except ImportError:
    nx = None  # type: ignore[assignment]

from repseq.utils import norm_hamming


def _pairwise_hamming_matrix(seqs: list[str], nt_or_aa: str = "nt",
                             normalize: bool = True) -> np.ndarray:
    """Pairwise Hamming distance matrix for a list of sequences.

    With ``normalize=True`` distances are divided by the sequence length; with
    ``normalize=False`` they are raw mismatch counts. Unequal-length pairs are
    NaN in both modes (Hamming distance is undefined there), so a caller
    comparing against a threshold never draws an edge for them.

    ``nt_or_aa`` does not change the arithmetic -- Hamming distance is
    alphabet-agnostic, and which alphabet is compared is decided by the column
    the caller passes in. It is validated and kept for labelling only.

    Vectorized via numpy when all sequences are equal length (the common case
    for CDR3s within a V-J-length clone group) — ~18x faster than the scalar
    double loop. Falls back to the scalar loop for ragged lengths.
    """
    if nt_or_aa not in ("nt", "aa"):
        raise ValueError(f"nt_or_aa must be 'nt' or 'aa', got {nt_or_aa!r}")

    n = len(seqs)
    if n == 0:
        return np.zeros((0, 0), dtype=float)
    seqs = [str(s).upper() for s in seqs]
    for s in seqs:
        if not s.isascii():
            raise ValueError(
                f"non-ASCII character in sequence {s!r}; expected a "
                f"nucleotide or amino-acid string"
            )
    lengths = {len(s) for s in seqs}

    if len(lengths) == 1 and seqs[0]:
        L = len(seqs[0])
        mat = np.frombuffer("".join(seqs).encode("ascii"),
                            dtype=np.uint8).reshape(n, L)
        mtx = (mat[:, None, :] != mat[None, :, :]).sum(axis=2).astype(float)
        if normalize:
            mtx /= L
        np.fill_diagonal(mtx, 0.0)
        return mtx

    # Ragged lengths: scalar fallback.
    mtx = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            d = norm_hamming(seqs[i], seqs[j])
            if not normalize and np.isfinite(d):
                d *= len(seqs[i])
            mtx[i, j] = d
            mtx[j, i] = d
    return mtx


def get_bcr_network(
    db: pd.DataFrame,
    col_clone: str,
    col_seq: str,
    threshold: float,
    nt_or_aa: str = "nt",
    normalize: bool = True,
    use_mst: bool = True,
) -> "nx.Graph":
    """Build a BCR sequence network for clones using networkx.

    Args:
        db: DataFrame containing BCR data.
        col_clone: Column name for clone IDs.
        col_seq: Column name for sequences (e.g. CDR3).
        threshold: Hamming distance threshold for drawing edges.
        nt_or_aa: 'nt' for nucleotide or 'aa' for amino acid.
        normalize: Normalize distance by sequence length.
        use_mst: Convert to minimum spanning tree. Note that an MST keeps only
            n-1 edges per component, so the result is a *layout* skeleton --
            pass ``False`` if the graph is going into :func:`clone_degree` or
            :func:`clone_centrality`.

    Returns:
        networkx.Graph with one node per row in db.

    Rows whose sequence is missing get no edges: ``str(np.nan)`` is ``"nan"``,
    which is a perfectly valid 3-character string, so every unassembled contig
    in a clone would otherwise be distance 0 from every other one and form a
    fully connected phantom clone.
    """
    if nx is None:
        raise ImportError("networkx is required for get_bcr_network. Install via: pip install networkx")

    if nt_or_aa not in ("nt", "aa"):
        raise ValueError(f"nt_or_aa must be 'nt' or 'aa', got {nt_or_aa!r}")
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError(
            f"threshold must be finite and >= 0; got {threshold}. A negative "
            f"or NaN threshold silently produces a graph with no edges "
            f"instead of raising."
        )

    required = [col_clone, col_seq]
    missing = [c for c in required if c not in db.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    if normalize and threshold > 1:
        raise ValueError(f"Normalized threshold should be <= 1, got {threshold}")

    n = len(db)
    G = nx.Graph()
    G.add_nodes_from(range(n))

    # Copy row data as node attributes. Node ids are POSITIONS (0..n-1), so all
    # row lookups below are positional too -- `db.index.get_loc` returns a slice
    # or a mask, not an int, whenever the caller's index has duplicates (a plain
    # `pd.concat` without ignore_index is enough to produce that).
    for i, (_, row) in enumerate(db.iterrows()):
        for col in db.columns:
            G.nodes[i][col] = row[col]

    print(f"Calculating edges based on {'normalized ' if normalize else ''}"
          f"{nt_or_aa} Hamming distance between '{col_seq}', threshold={threshold}...")

    clone_vals = db[col_clone].to_numpy()
    seq_vals = db[col_seq]
    usable = seq_vals.notna().to_numpy() & (seq_vals.astype(str).str.len() > 0).to_numpy()
    seq_strs = seq_vals.astype(str).to_numpy()

    order = pd.Series(clone_vals).groupby(pd.Series(clone_vals), sort=False).groups
    for _clone_id, pos_index in order.items():
        positions = [p for p in np.asarray(pos_index, dtype=int) if usable[p]]

        if len(positions) <= 1:
            continue

        seqs = [seq_strs[p] for p in positions]
        # Raw counts are computed directly rather than by rescaling the
        # normalized matrix by len(seqs[0]): a clone can hold sequences of
        # several lengths (e.g. heavy and light CDR3s pooled in one table), and
        # multiplying every pair by the first sequence's length inflated the
        # shorter pairs' distances above the threshold, silently dropping edges.
        mtx = _pairwise_hamming_matrix(seqs, nt_or_aa, normalize=normalize)

        for ii in range(len(positions)):
            for jj in range(ii + 1, len(positions)):
                if mtx[ii, jj] <= threshold:   # NaN (ragged pair) is never <=
                    G.add_edge(positions[ii], positions[jj], weight=mtx[ii, jj])

    if use_mst:
        print("Converting graph to minimum spanning tree...")
        G = nx.minimum_spanning_tree(G)

    print(f"Done. Nodes: {G.number_of_nodes()}, Edges: {G.number_of_edges()}")
    assert G.number_of_nodes() == n

    return G


# ---------------------------------------------------------------------------
# Network metrics & layout (dandelion tl.clone_degree / clone_centrality /
# extract_edge_weights / generate_network-layout equivalents)
# ---------------------------------------------------------------------------

def extract_edge_weights(G: "nx.Graph") -> pd.DataFrame:
    """Edge list with weights as a DataFrame (columns: source, target, weight)."""
    if nx is None:
        raise ImportError("networkx is required.")
    rows = [(u, v, d.get("weight", 1.0)) for u, v, d in G.edges(data=True)]
    return pd.DataFrame(rows, columns=["source", "target", "weight"])


def _warn_if_tree(G: "nx.Graph", func: str) -> None:
    """Warn when a network metric is being computed on an MST skeleton.

    dandelion's ``tl.clone_degree``/``tl.clone_centrality`` read the FULL clone
    network (``vdj.graph[0]``), not the minimum spanning tree it keeps for
    layout. Since :func:`get_bcr_network` defaults to ``use_mst=True``, the easy
    mistake is to hand it the tree: on a real subject that drops 2469 edges to
    396 and mean degree from 4.55 to 0.73, while pushing some betweenness values
    *up* 6x. Detected here rather than documented only, because the returned
    numbers look perfectly plausible either way.
    """
    if G.number_of_nodes() and nx.is_forest(G):
        warnings.warn(
            f"{func}: the graph has no cycles, which is what a minimum spanning "
            f"tree looks like. If it came from get_bcr_network(use_mst=True), "
            f"these metrics describe the layout skeleton, not the clone network "
            f"-- rebuild with use_mst=False to match dandelion.",
            stacklevel=2,
        )


def clone_degree(
    G: "nx.Graph",
    col_clone: Optional[str] = None,
    weight: Optional[str] = None,
) -> pd.Series:
    """Node degree in the clone network.

    If ``col_clone`` is given, returns mean degree per clone (grouping nodes by
    that node attribute); otherwise per-node degree.

    Expects the FULL network (``get_bcr_network(..., use_mst=False)``).
    """
    if nx is None:
        raise ImportError("networkx is required.")
    _warn_if_tree(G, "clone_degree")
    deg = dict(G.degree(weight=weight))
    s = pd.Series(deg, name="degree")
    if col_clone is None:
        return s
    clones = pd.Series({n: G.nodes[n].get(col_clone) for n in G.nodes}, name=col_clone)
    return s.groupby(clones).mean().rename("mean_degree")


def clone_centrality(
    G: "nx.Graph",
    kind: str = "betweenness",
    col_clone: Optional[str] = None,
    weight: Optional[str] = None,
) -> pd.Series:
    """Per-node (or per-clone) centrality.

    kind: 'degree' | 'betweenness' | 'closeness' | 'eigenvector'.

    Expects the FULL network (``get_bcr_network(..., use_mst=False)``).
    """
    if nx is None:
        raise ImportError("networkx is required.")
    _warn_if_tree(G, "clone_centrality")
    if kind == "degree":
        cent = nx.degree_centrality(G)
    elif kind == "betweenness":
        cent = nx.betweenness_centrality(G, weight=weight)
    elif kind == "closeness":
        cent = nx.closeness_centrality(G)
    elif kind == "eigenvector":
        try:
            cent = nx.eigenvector_centrality(G, weight=weight, max_iter=1000)
        except nx.PowerIterationFailedConvergence:
            cent = {n: float("nan") for n in G.nodes}
    else:
        raise ValueError(f"unknown centrality kind: {kind}")
    s = pd.Series(cent, name=f"{kind}_centrality")
    if col_clone is None:
        return s
    clones = pd.Series({n: G.nodes[n].get(col_clone) for n in G.nodes}, name=col_clone)
    return s.groupby(clones).mean()


def layout_network(
    G: "nx.Graph",
    method: str = "fr",
    seed: int = 42,
    weight: Optional[str] = "weight",
) -> dict:
    """2-D layout coordinates for plotting a clone network.

    method: 'fr'/'spring' (Fruchterman-Reingold), 'kamada', 'circular'.
    Returns {node: (x, y)}.
    """
    if nx is None:
        raise ImportError("networkx is required.")
    if method in ("fr", "spring"):
        return nx.spring_layout(G, seed=seed, weight=weight)
    if method == "kamada":
        return nx.kamada_kawai_layout(G, weight=weight)
    if method == "circular":
        return nx.circular_layout(G)
    raise ValueError(f"unknown layout method: {method}")


def plot_clone_network(
    G: "nx.Graph",
    layout: Optional[dict] = None,
    color_by: Optional[str] = None,
    node_size: float = 20,
    ax=None,
):
    """Draw the clone network coloured by a node attribute (e.g. 'c_call')."""
    if nx is None:
        raise ImportError("networkx is required.")
    import matplotlib.pyplot as plt
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 6))
    pos = layout if layout is not None else layout_network(G)
    node_color = "C0"
    if color_by is not None:
        vals = [G.nodes[n].get(color_by) for n in G.nodes]
        cats = {c: i for i, c in enumerate(sorted(set(map(str, vals))))}
        node_color = [cats[str(v)] for v in vals]
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.3, width=0.5)
    nx.draw_networkx_nodes(G, pos, ax=ax, node_size=node_size,
                           node_color=node_color, cmap="tab20")
    ax.axis("off")
    return ax
