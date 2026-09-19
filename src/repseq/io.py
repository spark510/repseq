#!/usr/bin/env python3
"""Multi-platform V(D)J readers -> normalized AIRR DataFrame.

Equivalents of dandelion's ``read_10x_vdj`` / ``read_airr`` / ``read_bd_airr`` /
``read_parse_airr``: load a vendor contig table and rename columns to the AIRR
rearrangement schema so the rest of repseq can consume it uniformly.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from repseq.utils import read_airr_table

# Cell Ranger filtered_contig_annotations.csv -> AIRR
_TENX_MAP = {
    "barcode": "cell_id",
    "contig_id": "sequence_id",
    "v_gene": "v_call",
    "d_gene": "d_call",
    "j_gene": "j_call",
    "c_gene": "c_call",
    "cdr3": "junction_aa",
    "cdr3_nt": "junction",
    "umis": "umi_count",
    "reads": "consensus_count",
    "chain": "locus",
    "productive": "productive",
}

# BD Rhapsody AIRR-ish export -> AIRR (common variants)
_BD_MAP = {
    "Cell_Index": "cell_id",
    "BCR_Contig_ID": "sequence_id",
    "V_gene": "v_call",
    "D_gene": "d_call",
    "J_gene": "j_call",
    "C_gene": "c_call",
    "CDR3_Nucleotide": "junction",
    "CDR3_Translation": "junction_aa",
    "Read_Count": "consensus_count",
    "Molecule_Count": "umi_count",
}

# Parse Biosciences -> AIRR
_PARSE_MAP = {
    "bc_wells": "cell_id",
    "contig_id": "sequence_id",
    "v_gene": "v_call",
    "d_gene": "d_call",
    "j_gene": "j_call",
    "c_gene": "c_call",
    "cdr3_nt": "junction",
    "cdr3": "junction_aa",
    "umi_count": "umi_count",
    "read_count": "consensus_count",
}


# Valid AIRR loci. Cell Ranger's ``chain`` column also emits "Multi" (a contig
# matching more than one locus) and "None" (no locus assigned); both are absent
# calls, not loci, and must not survive as literal strings.
_VALID_LOCI = {"IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG"}


def _read_table(path: str | Path) -> pd.DataFrame:
    # Delimiter by extension. A hand-rolled ``path.suffix in (".tsv", ".txt")``
    # check gets ".tsv.gz" wrong (``suffix`` is ".gz") and misses ".tab"
    # entirely, silently returning a one-column frame.
    return read_airr_table(path)


def _normalize(df: pd.DataFrame, mapping: dict) -> pd.DataFrame:
    df = df.rename(columns={k: v for k, v in mapping.items() if k in df.columns})
    if "locus" in df.columns:
        locus = df["locus"].astype("string").str.strip().str.upper()
        # NaN -> "NAN" and "Multi" -> "MULTI" would otherwise become real loci
        # and be carried into every downstream per-locus split.
        df["locus"] = locus.where(locus.isin(_VALID_LOCI))
    return df


def read_airr(path: str | Path) -> pd.DataFrame:
    """Read an AIRR rearrangement TSV (passthrough)."""
    return _read_table(path)


def read_10x_vdj(path: str | Path) -> pd.DataFrame:
    """Read Cell Ranger ``filtered_contig_annotations.csv`` -> AIRR columns."""
    return _normalize(_read_table(path), _TENX_MAP)


def read_bd_airr(path: str | Path) -> pd.DataFrame:
    """Read a BD Rhapsody contig table -> AIRR columns."""
    return _normalize(_read_table(path), _BD_MAP)


def read_parse_airr(path: str | Path) -> pd.DataFrame:
    """Read a Parse Biosciences contig table -> AIRR columns."""
    return _normalize(_read_table(path), _PARSE_MAP)
