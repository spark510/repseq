#!/usr/bin/env python3
"""Standalone isotype (c_call) assignment via blastn against a C-region DB.

dandelion-style ``pp.assign_isotypes`` equivalent for bulk / FASTA input where
Cell Ranger's ``c_gene`` is not available. For 10x data prefer the MakeDb
``--10x`` merge (more accurate; see pipeline annotate step).
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Optional

import pandas as pd


def assign_isotype_blastn(
    sequences: "pd.DataFrame | str | Path",
    blastdb: str | Path,
    seq_col: str = "sequence",
    id_col: str = "sequence_id",
    evalue: float = 1e4,
    nproc: int = 1,
    blastn_bin: str = "blastn",
) -> pd.DataFrame:
    """Assign c_call to each sequence by best blastn hit against a C-region DB.

    Parameters
    ----------
    sequences : AIRR DataFrame (uses ``seq_col``/``id_col``) or a FASTA path.
    blastdb   : path prefix of a nucleotide BLAST DB of constant-region genes
                (e.g. dandelion's ``human_BCR_C.fasta`` or ``ncbi_human_c_genes``).
    evalue    : permissive e-value (dandelion default 1e4); best hit is taken.

    Returns
    -------
    DataFrame with columns: sequence_id, c_call, c_identity, c_score.
    """
    if shutil.which(blastn_bin) is None:
        raise FileNotFoundError(f"'{blastn_bin}' not found in PATH")

    if isinstance(sequences, (str, Path)):
        query = Path(sequences)
        if not query.is_file():
            raise FileNotFoundError(f"FASTA not found: {query}")
    elif isinstance(sequences, pd.DataFrame):
        missing = {seq_col, id_col} - set(sequences.columns)
        if missing:
            raise ValueError(
                f"sequences is missing column(s) {sorted(missing)}; "
                f"has: {list(sequences.columns)}")
        query = None
    else:
        raise TypeError(
            f"sequences must be a DataFrame or a FASTA path, got {type(sequences).__name__}")

    with tempfile.TemporaryDirectory(prefix="repseq_iso_") as tmp_str:
        tmp = Path(tmp_str)

        if query is None:
            query = tmp / "query.fasta"
            with query.open("w") as fh:
                for _, r in sequences.iterrows():
                    seq = str(r[seq_col]).replace("-", "").replace(".", "")
                    if seq and seq.lower() != "nan":
                        fh.write(f">{r[id_col]}\n{seq}\n")

        out = tmp / "blast.tsv"
        cmd = [
            blastn_bin, "-query", str(query), "-db", str(blastdb),
            "-outfmt", "6 qseqid sseqid pident bitscore",
            "-evalue", str(evalue), "-max_target_seqs", "5",
            "-num_threads", str(nproc),
        ]
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            raise RuntimeError(
                f"blastn failed (exit {result.returncode}): {result.stderr[-2000:]}")
        out.write_text(result.stdout)

        hits = pd.read_csv(out, sep="\t",
                           names=["sequence_id", "sseqid", "pident", "bitscore"])

    if hits.empty:
        return pd.DataFrame(columns=["sequence_id", "c_call", "c_identity", "c_score"])

    # best hit per query by bitscore
    hits = hits.sort_values("bitscore", ascending=False).drop_duplicates("sequence_id")
    hits["c_call"] = hits["sseqid"].str.replace(r"\*.*", "", regex=True)
    return hits[["sequence_id", "c_call", "pident", "bitscore"]].rename(
        columns={"pident": "c_identity", "bitscore": "c_score"}
    ).reset_index(drop=True)
