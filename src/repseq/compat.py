#!/usr/bin/env python3
"""Re-exports from dedicated modules for backward compatibility.

All implementations have been moved to dedicated modules:
- bcr_utils: norm_hamming, pairwise_nearest, parse_bool
- bcr_qc: perform_qc, split_db
- bcr_mutation: calc_mutation_metrics, translate_sequence
- bcr_collapse: collapse_duplicates, verify_collapse
- bcr_tigger: genotype_v_call
- bcr_partition_ops: partition_by_vjl
- bcr_distance: dist_to_nearest_within, dist_to_nearest_between, estimate_threshold
- bcr_clone_info: summarize_clone
- tcr_clone: define_tcr_clone
"""

from __future__ import annotations

# Re-export constants and functions
from repseq.utils import ACGT, norm_hamming as _norm_hamming, pairwise_nearest as _pairwise_nearest  # noqa: F401
from repseq.partition import partition_by_vjl  # noqa: F401
from repseq.distance import (  # noqa: F401
    dist_to_nearest_within,
    dist_to_nearest_between,
    estimate_threshold,
    DensityThreshold,
)
from repseq.mutation import calc_mutation_metrics, translate_sequence, CODON_TABLE  # noqa: F401
from repseq.qc import perform_qc, split_db  # noqa: F401
from repseq.tigger import genotype_v_call  # noqa: F401
from repseq.collapse import collapse_duplicates, verify_collapse  # noqa: F401
from repseq.germline import (  # noqa: F401
    build_germline,
    build_clonal_germline,
    create_germlines,
    read_germline_fastas,
)
from repseq.makedb import make_db, read_fasta_dict  # noqa: F401
