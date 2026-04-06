# repseq

Python toolkit for BCR/TCR repertoire sequencing analysis.

End-to-end pipeline: raw FASTQ &rarr; pRESTO preprocessing &rarr; IgBLAST annotation &rarr; genotyping &rarr; clone inference &rarr; lineage trees &rarr; mutation analysis.

## Quick Start

```bash
# 1. Install
git clone https://github.com/spark510/repseq.git
cd repseq
conda env create -f environment.yml
conda activate repseq
pip install -e .

# 2. Setup databases (one-time)
python -m repseq.cli.setup

# 3. Run pipeline
python -m repseq.cli.pipeline --config pipeline_config.yml
```

## Installation

### Requirements

- Python 3.11+
- Conda (Miniconda or Mamba recommended)

### Step 1: Create conda environment

```bash
conda env create -f environment.yml
conda activate repseq
pip install -e .
```

This installs all dependencies:

| Package | Purpose |
|---------|---------|
| igblast | V(D)J annotation |
| presto | FASTQ preprocessing (UMI, primers, assembly) |
| changeo | MakeDb.py (IgBLAST output parsing) |
| igphyml | Clonal lineage tree construction |
| mmseqs2 | Fast sequence clustering (optional) |
| scipy | Hierarchical clustering, statistics |
| pandas / numpy | Data processing |
| matplotlib | Visualization |
| biopython | Tree I/O |

### Step 2: Setup IMGT + IgBLAST databases

```bash
python -m repseq.cli.setup
```

This single command:
- Downloads IMGT germline references (auto-detects latest release)
- Downloads IMGT-gapped references (required for MakeDb.py)
- Builds IgBLAST BLAST databases
- Downloads NCBI C-region database
- Creates `latest` symlink for version management

```bash
# Options
python -m repseq.cli.setup --species human --locus IG     # default
python -m repseq.cli.setup --species mouse --locus IG      # mouse BCR
python -m repseq.cli.setup --imgt-release IMGT_vquest_release202518-3  # specific version
python -m repseq.cli.setup --list-versions                 # list installed versions
```

## Usage

### 1. Prepare samplesheet

Create a CSV file with your samples:

```csv
sample_id,filename_R1,filename_R2,subject_id,species,pcr_target_locus,single_cell
Sample1,/data/S1_R1.fastq.gz,/data/S1_R2.fastq.gz,Donor1,human,IG,FALSE
Sample2,/data/S2_R1.fastq.gz,/data/S2_R2.fastq.gz,Donor1,human,IG,FALSE
```

For pre-assembled FASTA (e.g., mAb):

```csv
sample_id,filename,subject_id,species,pcr_target_locus,single_cell
mAb_HC,/data/mab_heavy.fasta,Donor1,human,IG,FALSE
```

### 2. Create config file

```bash
cp pipeline_config.yml /path/to/my_project/
```

Edit 3 lines:

```yaml
run_id: "my_experiment"
dataset_root: "./output"
samplesheet: "./samplesheet.csv"
```

All other paths use `${REPSEQ_ROOT}` macro and resolve automatically.

### 3. Run pipeline

```bash
python -m repseq.cli.pipeline --config pipeline_config.yml
```

### 4. Build lineage trees (optional)

```bash
python -m repseq.cli.build_trees \
  -i output/my_experiment/data/create_germline/Sample1_heavy_germ-pass.tsv \
  -o output/my_experiment/data/trees/ \
  --method igphyml \
  --min-seq 5 \
  --nproc 8
```

## Pipeline Steps

```
FASTQ input
  |
  v
[1] preprocess ---- pRESTO: QC, primer masking, UMI consensus, assembly, collapse
  |
  v
[2] annotate ------ IgBLAST + Change-O MakeDb + QC + heavy/light split
  |
  v
[3] tigger -------- V-gene genotyping (novel allele detection)
  |
  v
[4] partition ----- Group by V-J-junction length (VJL partitioning)
  |
  v
[5] dtn_calc ------ Distance-to-nearest for threshold estimation
  |
  v
[6] dtn_visualize - Threshold distribution plots
  |
  v
[7] infer_clone --- Clone inference (single-linkage clustering)
  |
  v
[8] create_germlines  Reconstruct clonal germline sequences
  |
  v
[9] collapse ------ Deduplicate sequences within clones
  |
  v
[10] mutation ----- Somatic hypermutation (R/S) analysis
  |
  v
[optional] build_trees  IgPhyML clonal lineage trees
```

For pre-assembled FASTA input (`input_type: "fasta"`), step 1 is skipped.

## Output Structure

```
output/{run_id}/
├── aux/                          # Intermediate CSVs, logs
├── data/
│   ├── presto/{sample}/          # Preprocessed FASTA
│   │   └── presto_summary.tsv    # Per-step sequence counts
│   ├── annotate_bulk/{sample}/   # IgBLAST + MakeDb + QC results
│   ├── tigger/                   # Genotyped heavy/light TSVs
│   ├── partition/                # VJL-grouped data
│   ├── dtn_calc/                 # Distance-to-nearest + threshold
│   ├── infer_clone/              # Clone assignments
│   ├── create_germline/          # Germline-reconstructed TSVs
│   ├── collapse_dup/             # Deduplicated TSVs
│   ├── mutation/                 # Final mutation analysis TSVs
│   └── trees/                    # Lineage trees (Newick + plots)
```

### Final output columns (`mutation/mu_freq_heavy_*.tsv`)

| Column | Description |
|--------|-------------|
| `sequence_id` | Unique sequence identifier |
| `v_call` / `v_call_genotyped` | V gene assignment (original / genotyped) |
| `d_call` / `j_call` | D and J gene assignments |
| `cregion` | Isotype (IgG, IgA, IgM, etc.) |
| `clone_id` | Clone cluster ID |
| `sequence_alignment` | IMGT-aligned observed sequence |
| `germline_alignment` | IMGT-aligned germline sequence |
| `cdr3` | CDR3 nucleotide sequence |
| `productive` | Productive rearrangement (T/F) |
| `duplicate_count` | Number of collapsed duplicates |
| `nuc_R_19_312` | Replacement mutations (V-region) |
| `nuc_S_19_312` | Silent mutations (V-region) |
| `nuc_RS_freq_19_312` | SHM frequency |

## Configuration Reference

### pipeline_config.yml

```yaml
# --- Required ---
run_id: "my_run"                     # Run identifier
dataset_root: "./output"             # Output directory (relative to config file)
samplesheet: "./samplesheet.csv"     # Sample sheet path

# --- Preprocessing (FASTQ only) ---
input_type: "fastq"                  # fastq, fasta, or 10x
preprocess:
  primer_r1: "${REPSEQ_ROOT}/protocols/AbSeq/AbSeq_R1_Human_IG_Primers.fasta"
  primer_r2: "${REPSEQ_ROOT}/protocols/AbSeq/AbSeq_R2_TS.fasta"
  path_ic:   "${REPSEQ_ROOT}/protocols/AbSeq/AbSeq_Human_IG_InternalCRegion.fasta"
  ref_v:     "${REPSEQ_ROOT}/output/ref_germline/imgt_select/latest/Homo_sapiens/IG/imgt_human_ig_v.fasta"
  coord: "illumina"
  cs_keep: false

# --- Database ---
igblast_dirname: "igblast_db"        # IgBLAST directory name under dataset_root
imgt_release: "latest"               # or specific: "IMGT_vquest_release202518-3"
species: "Homo_sapiens"
locus: "IG"                          # IG (BCR) or TR (TCR)

# --- Analysis ---
clone_threshold: "0.15"              # Hamming distance threshold for clones
clone_engine: "scipy"                # scipy or mmseqs2
nproc: 4                             # CPU threads
presto_cleanup: true                 # Auto-clean intermediate files

# --- Advanced ---
# organism: "human"
# seqtype: "Ig"
# heavy_segment_limits: "19,312"
# qc_col_na: "prcons, cregion, germline_alignment, cdr3, productive"
```

### Path macros

| Macro | Expands to |
|-------|-----------|
| `${REPSEQ_ROOT}` | repseq package installation root |
| `~/` | User home directory |
| Relative paths | Resolved from config file directory |

## CLI Commands

### Pipeline

```bash
# Full pipeline
python -m repseq.cli.pipeline --config config.yml

# Dry run (show commands without executing)
python -m repseq.cli.pipeline --config config.yml --dry-run

# Resume from a specific step
python -m repseq.cli.pipeline --config config.yml --start-from annotate

# Stop after a specific step
python -m repseq.cli.pipeline --config config.yml --stop-after tigger
```

### Lineage Trees

```bash
# IgPhyML trees (recommended)
python -m repseq.cli.build_trees -i germ_pass.tsv -o trees/ \
  --method igphyml --nproc 8 --min-seq 5

# Fast parsimony trees
python -m repseq.cli.build_trees -i germ_pass.tsv -o trees/ \
  --method parsimony --min-seq 5

# Limit to top N clones
python -m repseq.cli.build_trees -i germ_pass.tsv -o trees/ \
  --max-clones 50 --min-seq 10
```

### Database Management

```bash
# Setup (auto-detect latest IMGT)
python -m repseq.cli.setup

# List installed IMGT versions
python -m repseq.cli.setup --list-versions

# Install specific version
python -m repseq.cli.setup --imgt-release IMGT_vquest_release202612-4
```

### Utilities

```bash
# Summarize pRESTO intermediate files
python -m repseq.cli.presto_cleanup /path/to/presto/

# Clean intermediate files (keeps final + logs)
python -m repseq.cli.presto_cleanup /path/to/presto/ --clean
```

### Individual Steps

Each pipeline step can be run independently:

```bash
python -m repseq.cli.annotate [options]
python -m repseq.cli.tigger [options]
python -m repseq.cli.partition [options]
python -m repseq.cli.dtn_calc [options]
python -m repseq.cli.infer_clone [options]
python -m repseq.cli.create_germlines [options]
python -m repseq.cli.collapse [options]
python -m repseq.cli.mutation [options]
```

## IMGT Version Management

repseq supports multiple IMGT germline reference versions side by side:

```
output/ref_germline/imgt_select/
├── IMGT_vquest_release202518-3/
├── IMGT_vquest_release202612-4/
└── latest -> IMGT_vquest_release202612-4   # symlink
```

- Set `imgt_release: "latest"` in config to always use the newest
- Set a specific version for reproducibility
- Run `python -m repseq.cli.setup` to update to the latest IMGT release

## Clone Clustering Engines

| Engine | Command | Best for |
|--------|---------|----------|
| `scipy` (default) | `clone_engine: "scipy"` | Small-medium datasets, exact results |
| `mmseqs2` | `clone_engine: "mmseqs2"` | Large datasets (100K+ sequences) |

## License

MIT
