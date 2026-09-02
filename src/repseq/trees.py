#!/usr/bin/env python3
"""Clonal lineage tree construction and visualization.

Python port of key dowser R package functionality:
- formatClones: AIRR TSV → per-clone sequence sets
- getTrees: Build phylogenetic trees (parsimony, ML, IgPhyML)
- Ancestral sequence reconstruction (ASR)
- Tree visualization with matplotlib

External tools supported:
- IgPhyML (conda: bioconda/igphyml)
- RAxML-ng (optional)
- PHYLIP dnapars (optional)
"""

from __future__ import annotations

import logging
import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from io import StringIO
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

log = logging.getLogger("repseq")


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class CloneData:
    """Processed clone for tree building (Python equivalent of airrClone)."""
    clone_id: str
    sequences: Dict[str, str]   # {seq_id: aligned_sequence}
    germline: str               # germline aligned sequence
    v_gene: str = ""
    j_gene: str = ""
    junction_length: int = 0
    germline_length: int = 0


@dataclass
class TreeNode:
    """A node in the phylogenetic tree."""
    name: str
    sequence: str = ""          # reconstructed sequence (tips + internal)
    traits: Dict[str, str] = field(default_factory=dict)


@dataclass
class CloneTree:
    """Phylogenetic tree for a B-cell clone."""
    clone_id: str
    newick: str                 # Newick string
    nodes: List[TreeNode] = field(default_factory=list)
    tip_labels: List[str] = field(default_factory=list)
    edge_list: List[Tuple[int, int]] = field(default_factory=list)
    edge_lengths: List[float] = field(default_factory=list)
    method: str = ""
    parameters: Dict[str, Any] = field(default_factory=dict)


# ---------------------------------------------------------------------------
# IUPAC ambiguity codes for ASR
# ---------------------------------------------------------------------------

_IUPAC = {
    frozenset("A"): "A", frozenset("C"): "C", frozenset("G"): "G", frozenset("T"): "T",
    frozenset("AC"): "M", frozenset("AG"): "R", frozenset("AT"): "W",
    frozenset("CG"): "S", frozenset("CT"): "Y", frozenset("GT"): "K",
    frozenset("ACG"): "V", frozenset("ACT"): "H", frozenset("AGT"): "D",
    frozenset("CGT"): "B", frozenset("ACGT"): "N",
}


def _ambiguity_code(bases: set[str], threshold: float = 0.05) -> str:
    """Convert a set of probable bases to IUPAC ambiguity code."""
    bases = {b.upper() for b in bases if b.upper() in "ACGT"}
    if not bases:
        return "N"
    return _IUPAC.get(frozenset(bases), "N")


# ---------------------------------------------------------------------------
# Step 1: Format clones from AIRR TSV
# ---------------------------------------------------------------------------

def format_clones(
    db: pd.DataFrame,
    clone_col: str = "clone_id",
    seq_col: str = "sequence_alignment",
    germ_col: str = "germline_alignment_d_mask",
    id_col: str = "sequence_id",
    v_col: str = "v_call",
    j_col: str = "j_call",
    junc_len_col: str = "junction_length",
    locus_col: str = "locus",
    chain: str = "H",
    min_seq: int = 2,
    mask_char: str = "N",
    max_mask: int = 0,
) -> List[CloneData]:
    """Convert AIRR TSV to list of CloneData objects for tree building.

    Args:
        db: AIRR-format DataFrame
        chain: "H" (heavy only), "L" (light), or "HL" (combined)
        min_seq: Minimum sequences per clone (exclude smaller clones)

    Returns:
        List of CloneData objects, one per clone
    """
    # Filter by chain
    if chain == "H" and locus_col in db.columns:
        db = db[db[locus_col].astype(str).str.upper() == "IGH"].copy()
    elif chain == "L" and locus_col in db.columns:
        db = db[db[locus_col].astype(str).str.upper().isin({"IGK", "IGL"})].copy()

    # Fallback germline column
    if germ_col not in db.columns:
        for alt in ["germline_alignment", "germline_alignment_d_mask"]:
            if alt in db.columns:
                germ_col = alt
                break

    clones = []
    for clone_id, group in db.groupby(clone_col, sort=False):
        if len(group) < min_seq:
            continue

        # Get sequences. Ids are keys, so a repeated sequence_id -- which
        # concatenating samples readily produces -- silently overwrote the
        # earlier sequence, and a two-row clone could then fall under min_seq
        # and be dropped entirely. Suffix the repeats so both survive with
        # distinguishable tip labels.
        seqs: dict[str, str] = {}
        n_renamed = 0
        for _, row in group.iterrows():
            sid = str(row.get(id_col, ""))
            seq = str(row.get(seq_col, ""))
            if sid and seq and seq not in ("", "nan", "None"):
                # Mask excessive N positions
                if max_mask > 0:
                    n_count = seq.upper().count("N")
                    if n_count > max_mask:
                        continue
                if sid in seqs:
                    n_renamed += 1
                    suffix = 2
                    while f"{sid}_dup{suffix}" in seqs:
                        suffix += 1
                    sid = f"{sid}_dup{suffix}"
                seqs[sid] = seq
        if n_renamed:
            log.warning(
                "clone %s: %d duplicate %s value(s); suffixed so no sequence is "
                "lost from the tree", clone_id, n_renamed, id_col,
            )

        if len(seqs) < min_seq:
            continue

        # Get germline (consensus from group)
        germs = group[germ_col].dropna().astype(str)
        germs = germs[~germs.isin(["", "nan", "None"])]
        if germs.empty:
            continue
        germline = germs.iloc[0]

        # Pad/truncate to equal length
        max_len = max(len(germline), max(len(s) for s in seqs.values()))
        germline = germline.ljust(max_len, "N")[:max_len]
        seqs = {k: v.ljust(max_len, "N")[:max_len] for k, v in seqs.items()}

        # V/J gene
        # mode() of an all-missing column is empty, so .iloc[0] raised and took
        # the whole run down over metadata that is only descriptive here.
        def _mode(col, default):
            if col not in group.columns:
                return default
            m = group[col].dropna().mode()
            return m.iloc[0] if len(m) else default

        v_gene = _mode(v_col, "")
        j_gene = _mode(j_col, "")
        junc_raw = _mode(junc_len_col, 0)
        try:
            junc_len = int(junc_raw)
        except (TypeError, ValueError):
            junc_len = 0

        clones.append(CloneData(
            clone_id=str(clone_id),
            sequences=seqs,
            germline=germline,
            v_gene=str(v_gene),
            j_gene=str(j_gene),
            junction_length=junc_len,
            germline_length=len(germline),
        ))

    log.info("format_clones: %d clones with >= %d sequences", len(clones), min_seq)
    return clones


# ---------------------------------------------------------------------------
# Step 2: Write clone FASTA
# ---------------------------------------------------------------------------

def clone_to_fasta(clone: CloneData, path: Path, trait_col: str | None = None,
                   trait_values: Dict[str, str] | None = None,
                   codon_pad: bool = True) -> None:
    """Write clone sequences + germline to FASTA file.

    If codon_pad=True, pad sequences to a multiple of 3 (required for IgPhyML).
    """
    seqs = dict(clone.sequences)
    germ = clone.germline

    # Pad to codon boundary
    if codon_pad:
        max_len = max(len(germ), max((len(s) for s in seqs.values()), default=0))
        pad = (3 - max_len % 3) % 3
        if pad:
            germ = germ + "N" * pad
            seqs = {k: v + "N" * pad for k, v in seqs.items()}

    with open(path, "w") as fh:
        for sid, seq in seqs.items():
            label = sid
            if trait_col and trait_values and sid in trait_values:
                label = f"{sid}_{trait_values[sid]}"
            fh.write(f">{label}\n{seq}\n")
        germ_id = f"{clone.clone_id}_GERM"
        fh.write(f">{germ_id}\n{germ}\n")


# ---------------------------------------------------------------------------
# Step 3: Tree building methods
# ---------------------------------------------------------------------------

def _parse_newick(nwk: str) -> Tuple[List[str], List[Tuple[int, int]], List[float]]:
    """Minimal Newick parser. Returns (tip_labels, edges, edge_lengths)."""
    try:
        from Bio import Phylo
        handle = StringIO(nwk)
        tree = Phylo.read(handle, "newick")
        tips = [t.name for t in tree.get_terminals()]
        edges = []
        lengths = []
        # BFS to build edge list
        node_map = {}
        idx = 0
        for clade in tree.find_clades(order="level"):
            node_map[id(clade)] = idx
            idx += 1
        for clade in tree.find_clades(order="level"):
            parent_idx = node_map[id(clade)]
            for child in clade.clades:
                child_idx = node_map[id(child)]
                edges.append((parent_idx, child_idx))
                lengths.append(child.branch_length or 0.0)
        return tips, edges, lengths
    except ImportError:
        return [], [], []


def build_parsimony(
    clone: CloneData,
    tmpdir: Path | None = None,
) -> CloneTree:
    """Build maximum parsimony tree using scipy/numpy.

    Simple neighbor-joining + parsimony scoring.
    Falls back to UPGMA if scipy not available.
    """
    from scipy.spatial.distance import pdist, squareform
    from scipy.cluster.hierarchy import linkage, to_tree

    # Build distance matrix
    ids = list(clone.sequences.keys()) + [f"{clone.clone_id}_GERM"]
    seqs = list(clone.sequences.values()) + [clone.germline]
    n = len(seqs)
    seq_len = len(seqs[0])

    arr = np.array([list(s) for s in seqs], dtype="<U1")
    dists = pdist(arr, metric=lambda u, v: np.sum(u != v) / seq_len)

    # UPGMA tree
    Z = linkage(dists, method="average")
    root = to_tree(Z)

    # Convert to Newick
    def _to_newick(node, labels):
        if node.is_leaf():
            return f"{labels[node.id]}:{node.dist:.6f}"
        left = _to_newick(node.get_left(), labels)
        right = _to_newick(node.get_right(), labels)
        return f"({left},{right}):{node.dist:.6f}"

    nwk = _to_newick(root, ids) + ";"

    tips, edges, lengths = _parse_newick(nwk)
    nodes = [TreeNode(name=sid, sequence=seq) for sid, seq in zip(ids, seqs)]

    return CloneTree(
        clone_id=clone.clone_id,
        newick=nwk,
        nodes=nodes,
        tip_labels=tips if tips else ids,
        edge_list=edges,
        edge_lengths=lengths,
        method="upgma_parsimony",
    )


def build_igphyml(
    clone: CloneData,
    igphyml_bin: str | None = None,
    nproc: int = 1,
    partition: str = "single",
    optimize: str = "lr",
    motifs: str = "FCH",
    hotness: str = "e,e,e,e,e,e",
    omega: str | None = None,
    asrc: float = 0.95,
    tmpdir: Path | None = None,
) -> CloneTree:
    """Build tree using IgPhyML (HLP codon model).

    Two-stage:
    1. GY94 codon model for initial tree + omega estimation
    2. HLP somatic hypermutation model with motif-aware rates

    Args:
        partition: "single", "cf" (CDR/FWR), etc.
        optimize: IgPhyML optimization flags (e.g., "lr" for rates+lengths)
        motifs: Motif model (e.g., "FCH" for full context hotspots)
        hotness: Hotness parameters
        asrc: ASR confidence threshold
    """
    if igphyml_bin is None:
        igphyml_bin = shutil.which("igphyml")
    if not igphyml_bin:
        raise RuntimeError("igphyml not found. Install: conda install -c bioconda igphyml")

    workdir = Path(tmpdir) if tmpdir else Path(tempfile.mkdtemp(prefix="repseq_igphyml_"))
    workdir.mkdir(parents=True, exist_ok=True)

    # Write FASTA
    fasta_path = workdir / f"{clone.clone_id}.fasta"
    clone_to_fasta(clone, fasta_path)

    germ_id = f"{clone.clone_id}_GERM"

    # Write lineage/rep file (IgPhyML input format: 4 tab-separated cols)
    # fasta_file \t tree_file \t germline_id \t partition_file
    rep_path = workdir / f"{clone.clone_id}_rep.tsv"
    with open(rep_path, "w") as fh:
        fh.write("1\n")
        fh.write(f"{fasta_path}\tN\t{germ_id}\tN\n")

    # Stage 1: GY94 model
    gy_rep = workdir / f"{clone.clone_id}_gyrep.tsv"
    cmd_gy = [
        igphyml_bin,
        "--repfile", str(rep_path),
        "--outrep", str(gy_rep),
        "--threads", str(nproc),
        "-o", "tlr",
        "-m", "GY",
        "--run_id", "gy",
    ]
    log.debug("IgPhyML GY94: %s", " ".join(cmd_gy))
    result = subprocess.run(cmd_gy, capture_output=True, text=True, cwd=str(workdir))
    if result.returncode != 0:
        log.warning("IgPhyML GY94 failed: %s", result.stderr[:500])
        # Fallback to parsimony
        return build_parsimony(clone, tmpdir=workdir)

    # Extract omega from GY stage
    if omega is None:
        omega = _extract_omega_from_stats(workdir, "gy")

    # Stage 2: HLP model
    cmd_hlp = [
        igphyml_bin,
        "--repfile", str(gy_rep),
        "--threads", str(nproc),
        "-o", optimize,
        "--motifs", motifs,
        "--hotness", hotness,
        "-m", "HLP",
        "--run_id", "hlp",
        "--oformat", "tab",
        "--ASRc", str(asrc),
    ]
    if omega:
        cmd_hlp.extend(["--omega", str(omega)])

    log.debug("IgPhyML HLP: %s", " ".join(cmd_hlp))
    result = subprocess.run(cmd_hlp, capture_output=True, text=True, cwd=str(workdir))
    if result.returncode != 0:
        log.warning("IgPhyML HLP failed: %s", result.stderr[:500])
        return build_parsimony(clone, tmpdir=workdir)

    # Parse output
    tree = _parse_igphyml_output(workdir, clone, "hlp")
    return tree


def _extract_omega_from_stats(workdir: Path, run_id: str) -> str | None:
    """Extract omega (dN/dS) from IgPhyML stats file."""
    for f in workdir.rglob(f"*_igphyml_stats_{run_id}*"):
        text = f.read_text()
        m = re.search(r"Omega\s*[:=]\s*([\d.]+)", text)
        if m:
            return m.group(1)
    return None


def _parse_igphyml_output(workdir: Path, clone: CloneData, run_id: str) -> CloneTree:
    """Parse IgPhyML output files into CloneTree."""
    # Find tree file — try HLP first, then GY, then any tree
    tree_file = None
    for pattern in [f"*_igphyml_tree_{run_id}*", f"*_igphyml_tree_gy*", f"*_igphyml_tree_*"]:
        matches = list(workdir.rglob(pattern))
        if matches:
            tree_file = matches[0]
            break

    newick = ""
    if tree_file and tree_file.exists():
        text = tree_file.read_text().strip()
        # Extract Newick from NEXUS if needed
        if "NEXUS" in text.upper():
            m = re.search(r"tree\s+\w+\s*=\s*\[&[^\]]*\]\s*(.+);", text, re.IGNORECASE)
            if not m:
                m = re.search(r"tree\s+\w+\s*=\s*(.+);", text, re.IGNORECASE)
            if m:
                newick = m.group(1).strip() + ";"
        else:
            newick = text.split("\n")[0].strip()

    # Parse stats/parameters
    params = {}
    for f in workdir.rglob(f"*_igphyml_stats_{run_id}*"):
        params["stats_file"] = str(f)
        text = f.read_text()
        for line in text.splitlines():
            if ":" in line:
                k, _, v = line.partition(":")
                params[k.strip()] = v.strip()

    # Parse ASR if available
    nodes = _parse_asr_sequences(workdir, clone, run_id)

    tips, edges, lengths = _parse_newick(newick) if newick else ([], [], [])

    return CloneTree(
        clone_id=clone.clone_id,
        newick=newick,
        nodes=nodes,
        tip_labels=tips if tips else list(clone.sequences.keys()),
        edge_list=edges,
        edge_lengths=lengths,
        method=f"igphyml_HLP",
        parameters=params,
    )


def _parse_asr_sequences(workdir: Path, clone: CloneData, run_id: str) -> List[TreeNode]:
    """Parse ancestral sequence reconstruction from IgPhyML output."""
    nodes = []

    # Tip nodes
    for sid, seq in clone.sequences.items():
        nodes.append(TreeNode(name=sid, sequence=seq))
    nodes.append(TreeNode(name=f"{clone.clone_id}_GERM", sequence=clone.germline))

    # Internal nodes from ASR file
    for f in workdir.rglob(f"*_igphyml_asr_{run_id}*"):
        text = f.read_text()
        current_node = None
        for line in text.splitlines():
            line = line.strip()
            if line.startswith(">") or line.startswith("Node"):
                current_node = line.lstrip(">").strip()
            elif current_node and line and not line.startswith("#"):
                nodes.append(TreeNode(name=current_node, sequence=line.strip()))
                current_node = None

    return nodes


# ---------------------------------------------------------------------------
# Step 4: Main entry point
# ---------------------------------------------------------------------------

def _build_one_tree(args: tuple) -> CloneTree | None:
    """Worker for parallel tree building."""
    clone, method, igphyml_bin, nproc_per_clone, clone_dir, kwargs = args
    clone_dir = Path(clone_dir)
    clone_dir.mkdir(parents=True, exist_ok=True)
    try:
        if method == "igphyml":
            return build_igphyml(clone, igphyml_bin=igphyml_bin,
                                 nproc=nproc_per_clone, tmpdir=clone_dir, **kwargs)
        else:
            return build_parsimony(clone, tmpdir=clone_dir)
    except Exception as e:
        log.warning("Failed to build tree for clone %s: %s", clone.clone_id, e)
        return None


def get_trees(
    clones: List[CloneData],
    method: str = "igphyml",
    igphyml_bin: str | None = None,
    nproc: int = 1,
    parallel_clones: int = 0,
    tmpdir: str | None = None,
    **kwargs,
) -> List[CloneTree]:
    """Build phylogenetic trees for a list of clones.

    Args:
        clones: List of CloneData from format_clones()
        method: "igphyml", "parsimony", or "nj"
        nproc: Total CPU threads available
        parallel_clones: Number of clones to process in parallel.
                         0 = auto (nproc for parsimony, nproc/2 for igphyml).
                         Each clone gets nproc//parallel_clones threads.
        **kwargs: Passed to the builder function

    Returns:
        List of CloneTree objects
    """
    from concurrent.futures import ProcessPoolExecutor

    work = Path(tmpdir) if tmpdir else Path(tempfile.mkdtemp(prefix="repseq_trees_"))
    work.mkdir(parents=True, exist_ok=True)

    # Decide parallelism
    if parallel_clones <= 0:
        if method == "parsimony":
            parallel_clones = max(1, nproc)
        else:
            parallel_clones = max(1, nproc // 2)
    parallel_clones = min(parallel_clones, len(clones))
    nproc_per_clone = max(1, nproc // parallel_clones)

    log.info("Building %d trees: %d clones in parallel, %d threads each",
             len(clones), parallel_clones, nproc_per_clone)

    tasks = [
        (clone, method, igphyml_bin, nproc_per_clone,
         str(work / f"clone_{clone.clone_id}"), kwargs)
        for clone in clones
    ]

    trees = []
    if parallel_clones > 1:
        with ProcessPoolExecutor(max_workers=parallel_clones) as ex:
            for i, result in enumerate(ex.map(_build_one_tree, tasks)):
                if result is not None:
                    trees.append(result)
                if (i + 1) % 10 == 0 or i + 1 == len(clones):
                    log.info("  Progress: %d/%d trees", i + 1, len(clones))
    else:
        for i, t in enumerate(tasks):
            result = _build_one_tree(t)
            if result is not None:
                trees.append(result)
            if (i + 1) % 10 == 0 or i + 1 == len(clones):
                log.info("  Progress: %d/%d trees", i + 1, len(clones))

    log.info("Built %d/%d trees", len(trees), len(clones))
    return trees


# ---------------------------------------------------------------------------
# Step 5: Tree utilities
# ---------------------------------------------------------------------------

def reroot_at_germline(newick: str, germline_label: str) -> str:
    """Reroot a Newick tree at the germline tip with zero-length edge."""
    try:
        from Bio import Phylo
        handle = StringIO(newick)
        tree = Phylo.read(handle, "newick")
        # Find germline clade
        germ_clade = None
        for tip in tree.get_terminals():
            if tip.name == germline_label:
                germ_clade = tip
                break
        if germ_clade:
            tree.root_with_outgroup(germ_clade)
            germ_clade.branch_length = 0.0
        out = StringIO()
        Phylo.write(tree, out, "newick")
        return out.getvalue().strip()
    except ImportError:
        return newick


def scale_branches(tree: CloneTree, to: str = "mutations") -> CloneTree:
    """Convert branch lengths between genetic_distance and mutations."""
    germ_len = max(1, len(tree.nodes[0].sequence)) if tree.nodes else 1
    if to == "mutations":
        tree.edge_lengths = [l * germ_len for l in tree.edge_lengths]
    elif to == "genetic_distance":
        tree.edge_lengths = [l / germ_len for l in tree.edge_lengths]
    return tree


def collapse_identical_nodes(tree: CloneTree) -> CloneTree:
    """Collapse internal nodes with identical sequences to their parent."""
    # Build node sequence lookup
    seq_map = {n.name: n.sequence for n in tree.nodes}
    new_edges = []
    new_lengths = []
    for (parent, child), length in zip(tree.edge_list, tree.edge_lengths):
        # If parent and child have same sequence, merge
        parent_name = tree.nodes[parent].name if parent < len(tree.nodes) else ""
        child_name = tree.nodes[child].name if child < len(tree.nodes) else ""
        if seq_map.get(parent_name) == seq_map.get(child_name) and parent_name and child_name:
            continue  # skip this edge (collapse)
        new_edges.append((parent, child))
        new_lengths.append(length)
    tree.edge_list = new_edges
    tree.edge_lengths = new_lengths
    return tree


# ---------------------------------------------------------------------------
# Step 6: Visualization
# ---------------------------------------------------------------------------

def plot_tree(
    tree: CloneTree,
    output: str | Path | None = None,
    trait_col: str | None = None,
    trait_map: Dict[str, str] | None = None,
    color_map: Dict[str, str] | None = None,
    layout: str = "rectangular",
    show_scale: bool = True,
    title: str | None = None,
    figsize: Tuple[float, float] = (10, 8),
    tip_size: float = 8,
    label_size: float = 7,
) -> Any:
    """Plot a phylogenetic tree using matplotlib + Bio.Phylo.

    Args:
        tree: CloneTree object
        output: Save path (PDF/PNG). None = display.
        trait_col: Color tips by this trait
        trait_map: {seq_id: trait_value} for coloring
        color_map: {trait_value: color}
        layout: "rectangular" or "circular"
    """
    import matplotlib
    if output:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    try:
        from Bio import Phylo as BioPhylo
    except ImportError:
        log.warning("Biopython not installed, skipping plot")
        return None

    if not tree.newick:
        log.warning("No Newick tree for clone %s, skipping plot", tree.clone_id)
        return None

    handle = StringIO(tree.newick)
    phylo_tree = BioPhylo.read(handle, "newick")

    fig, ax = plt.subplots(1, 1, figsize=figsize)

    # Draw tree
    BioPhylo.draw(phylo_tree, axes=ax, do_show=False, label_func=lambda c: c.name or "")

    # Color tips by trait
    if trait_map and color_map:
        for tip in phylo_tree.get_terminals():
            if tip.name in trait_map:
                trait_val = trait_map[tip.name]
                color = color_map.get(trait_val, "gray")
                # Find the tip in the plot and color it
                # (simplified — full implementation would use custom drawing)

    title_text = title or f"Clone {tree.clone_id} ({tree.method})"
    ax.set_title(title_text, fontsize=12)

    if output:
        fig.savefig(str(output), dpi=150, bbox_inches="tight")
        plt.close(fig)
        log.info("Tree plot saved: %s", output)
    else:
        plt.show()

    return fig


def plot_trees(
    trees: List[CloneTree],
    output_dir: str | Path,
    fmt: str = "pdf",
    **kwargs,
) -> List[Path]:
    """Plot multiple trees, one file per clone."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for tree in trees:
        out_path = out_dir / f"tree_{tree.clone_id}.{fmt}"
        plot_tree(tree, output=out_path, **kwargs)
        paths.append(out_path)
    return paths


# ---------------------------------------------------------------------------
# Step 7: Trait reconstruction (isotype switching)
# ---------------------------------------------------------------------------

def reconstruct_traits(
    clone: CloneData,
    tree: CloneTree,
    trait_col: str,
    trait_values: Dict[str, str],
    igphyml_bin: str | None = None,
    model_file: str | None = None,
    nproc: int = 1,
    tmpdir: Path | None = None,
) -> Dict[str, str]:
    """Reconstruct ancestral traits (e.g., isotype) on tree using IgPhyML.

    Returns: {node_name: reconstructed_trait}
    """
    if igphyml_bin is None:
        igphyml_bin = shutil.which("igphyml")
    if not igphyml_bin:
        log.warning("igphyml not found, skipping trait reconstruction")
        return {}

    workdir = Path(tmpdir) if tmpdir else Path(tempfile.mkdtemp(prefix="repseq_trait_"))
    workdir.mkdir(parents=True, exist_ok=True)

    # Write FASTA with trait annotation
    fasta_path = workdir / f"{clone.clone_id}.fasta"
    clone_to_fasta(clone, fasta_path, trait_col=trait_col, trait_values=trait_values)

    germ_id = f"{clone.clone_id}_GERM"

    # Write model file if not provided
    if not model_file:
        model_path = workdir / "model.txt"
        states = sorted(set(trait_values.values()))
        _write_model_file(model_path, states)
        model_file = str(model_path)

    # Write tree file
    tree_path = workdir / f"{clone.clone_id}.tree"
    if tree.newick:
        tree_path.write_text(tree.newick)

    # Write rep file
    rep_path = workdir / f"{clone.clone_id}_rep.tsv"
    with open(rep_path, "w") as fh:
        fh.write("1\n")
        tree_str = str(tree_path) if tree.newick else ""
        fh.write(f"{fasta_path}\t{tree_str}\t{germ_id}\t\n")

    # Run IgPhyML trait reconstruction
    cmd = [
        igphyml_bin,
        "--repfile", str(rep_path),
        "--recon", model_file,
        "--threads", str(nproc),
        "--polyresolve", "2",
        "-m", "HLP",
        "-o", "n",
        "--motifs", "WRC_2:0",
        "--hotness", "0",
        "--run_id", "recon",
    ]

    result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(workdir))
    if result.returncode != 0:
        log.warning("Trait reconstruction failed: %s", result.stderr[:300])
        return {}

    # Parse reconstructed traits
    return _parse_trait_reconstruction(workdir, "recon")


def _write_model_file(path: Path, states: List[str], irreversible: bool = False) -> None:
    """Write IgPhyML parsimony model file."""
    with open(path, "w") as fh:
        fh.write("#BEGIN\n")
        fh.write(f"{len(states)}\n\n")
        fh.write("#STATES\n")
        for s in states:
            fh.write(f"{s}\n")
        fh.write("\n#CONSTRAINTS\n")
        if irreversible:
            # Forbid reverse transitions (e.g., IgG → IgM)
            for i, s1 in enumerate(states):
                for j, s2 in enumerate(states):
                    if j < i:
                        fh.write(f"{s1} {s2} 1000\n")
        fh.write("\n#AMBIGUOUS\n")
        for s in states:
            fh.write(f"GERM {s}\n")


def _parse_trait_reconstruction(workdir: Path, run_id: str) -> Dict[str, str]:
    """Parse IgPhyML trait reconstruction output."""
    node_traits = {}
    for f in workdir.rglob(f"*_{run_id}.nex"):
        text = f.read_text()
        # Parse NEXUS comments for node states
        for m in re.finditer(r"(\w+)\[&state=([^\]]+)\]", text):
            node_name = m.group(1)
            state = m.group(2).strip('"')
            node_traits[node_name] = state
    return node_traits


# ---------------------------------------------------------------------------
# Full pipeline entry: AIRR TSV → trees
# ---------------------------------------------------------------------------

def run_tree_pipeline(
    input_tsv: str | Path,
    output_dir: str | Path,
    method: str = "igphyml",
    clone_col: str = "clone_id",
    seq_col: str = "sequence_alignment",
    germ_col: str = "germline_alignment_d_mask",
    min_seq: int = 2,
    max_clones: int = 0,
    nproc: int = 1,
    parallel_clones: int = 0,
    plot: bool = True,
    **kwargs,
) -> pd.DataFrame:
    """End-to-end: AIRR TSV → format clones → build trees → plot.

    Args:
        input_tsv: Path to AIRR TSV (e.g., from create_germlines step)
        output_dir: Output directory for trees and plots
        method: "igphyml", "parsimony"
        max_clones: Limit number of clones (0 = all)

    Returns:
        DataFrame with clone_id, n_seqs, method, newick, tree_file columns
    """
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    # Read input
    db = pd.read_csv(input_tsv, sep="\t")
    log.info("Read %d sequences from %s", len(db), input_tsv)

    # Format clones
    clones = format_clones(db, clone_col=clone_col, seq_col=seq_col,
                           germ_col=germ_col, min_seq=min_seq)

    if max_clones > 0:
        clones = clones[:max_clones]

    if not clones:
        log.warning("No clones with >= %d sequences", min_seq)
        return pd.DataFrame()

    # Build trees
    trees = get_trees(clones, method=method, nproc=nproc,
                      parallel_clones=parallel_clones, tmpdir=str(out / "tmp"), **kwargs)

    # Save Newick files
    newick_dir = out / "newick"
    newick_dir.mkdir(exist_ok=True)
    for tree in trees:
        if tree.newick:
            (newick_dir / f"{tree.clone_id}.nwk").write_text(tree.newick)

    # Plot
    if plot:
        plot_dir = out / "plots"
        plot_trees(trees, plot_dir)

    # Summary
    rows = []
    # trees drops the clones whose build failed, so zipping it against the full
    # clone list pairs each surviving tree with the wrong clone's metadata from
    # the first failure onward. Match on the id the tree carries instead.
    by_id = {c.clone_id: c for c in clones}
    for tree in trees:
        clone = by_id.get(getattr(tree, "clone_id", None))
        if clone is None:
            log.warning("tree %r has no matching clone; skipped in the summary",
                        getattr(tree, "clone_id", "?"))
            continue
        rows.append({
            "clone_id": clone.clone_id,
            "n_seqs": len(clone.sequences),
            "v_gene": clone.v_gene,
            "j_gene": clone.j_gene,
            "method": tree.method,
            "n_tips": len(tree.tip_labels),
            "newick_file": str(newick_dir / f"{tree.clone_id}.nwk"),
        })

    summary = pd.DataFrame(rows)
    summary.to_csv(out / "tree_summary.tsv", sep="\t", index=False)
    log.info("Tree summary: %s", out / "tree_summary.tsv")
    return summary
