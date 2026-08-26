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

### 4. Adding new samples later

Add new rows to `samplesheet.csv` with the same `subject_id` as existing samples, then re-run:

```bash
python -m repseq.cli.pipeline --config pipeline_config.yml
```

- **Annotate** skips samples whose output already exists — only new samples are re-annotated
- **TIgGER → mutation** re-runs for the entire subject (all samples pooled together)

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
  |                 (per sample)
  v
[2] annotate ------ IgBLAST + Change-O MakeDb + QC + heavy/light split
  |                 (per sample — skips samples with existing output)
  v
  +-- concat ------  Pool samples by subject_id into one TSV per subject
  |
  v
[3] tigger -------- V-gene genotyping using all samples from same subject
  |                 (per subject)
  v
[4] partition ----- Group by V-J-junction length (VJL partitioning)
  |                 (per subject)
  v
[5] dtn_calc ------ Distance-to-nearest for threshold estimation
  |                 (per subject)
  v
[6] dtn_visualize - Threshold distribution plots
  |                 (per subject)
  v
[7] infer_clone --- Clone inference (single-linkage clustering)
  |                 (per subject — clones are shared across samples)
  v
[8] create_germlines  Reconstruct clonal germline sequences
  |                 (per subject)
  v
[9] collapse ------ Deduplicate sequences within clones
  |                 (per subject)
  v
[10] mutation ----- Somatic hypermutation (R/S) analysis
  |                 (per subject — sample_id column preserved for downstream filtering)
  v
[optional] build_trees  IgPhyML clonal lineage trees
```

For pre-assembled FASTA input (`input_type: "fasta"`), step 1 is skipped.

> **subject_id grouping**: Steps 3–10 operate on all samples from the same `subject_id` pooled together. This ensures clones are defined consistently across tissue compartments or time points from the same donor. The `sample_id` column is preserved in all output TSVs for per-sample filtering.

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
  ref_v:     "${REPSEQ_ROOT}/output/ref_germline/imgt_select/IMGT_vquest_release202518-3/Homo_sapiens/IG/imgt_human_ig_v.fasta"
  coord: "illumina"
  cs_keep: false

# --- Database ---
igblast_dirname: "igblast_db"        # IgBLAST directory name under dataset_root
imgt_release: "IMGT_vquest_release202518-3"   # pin a release; see IMGT Version Management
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
python -m repseq.cli.pipeline --config config.yml --start-from tigger

# Stop after a specific step
python -m repseq.cli.pipeline --config config.yml --stop-after annotate

# Run a single step only
python -m repseq.cli.pipeline --config config.yml \
  --start-from infer_clone --stop-after infer_clone

# Add new samples → re-annotate new only, re-run subject steps
# (just add rows to samplesheet.csv and re-run — no flags needed)
python -m repseq.cli.pipeline --config config.yml
```

Available step names for `--start-from` / `--stop-after`:

```
preprocess → annotate → tigger → partition → dtn_calc → dtn_visualize
→ infer_clone → create_germlines → collapse_duplicates → mutation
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
# Setup (installs the current IMGT release)
python -m repseq.cli.setup

# List releases IMGT publishes (current + archived)
python -m repseq.cli.setup --list-releases

# List releases installed here
python -m repseq.cli.setup --list-versions

# Install a specific release, current or archived
python -m repseq.cli.setup --imgt-release 202518-3

# TCR references
python -m repseq.cli.setup --imgt-release 202518-3 --locus TR
```

References come from the IMGT/V-QUEST reference directory: the current release
from `/download/V-QUEST/`, older ones from `/download/V-QUEST/archives/`.
Archived downloads carry their own `IMGT_vquest_release.txt`, which setup
checks against the requested release and refuses to install on a mismatch.

That directory is IMGT-gapped, so one download yields both forms setup needs:
the gapped FASTAs are kept as-is for Change-O (`concat_gapped_*.fasta`) and the
ungapped ones are derived by dropping the `.` spacers for the IgBLAST search
database (`imgt_human_ig_*.fasta`, `concat_no_dup_*.fasta`).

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
└── IMGT_vquest_release202518-3/
```

Install as many as you need -- `--imgt-release` fetches any release IMGT still
archives, so a past reference set can always be reproduced rather than only
whatever is current today.

**Pin an explicit release in `imgt_release` for any analysis run.** The IMGT
germline set is not static: between 202518-3 and 202631-1 the functional human
IGHV set gains `IGHV1-2*09`, `IGHV3-20*05`, `IGHV3-30-7*01`, `IGHV3-30-9*01`,
`IGHV4-30-6*01` and `IGHV4-30-8*01`. A moving pointer therefore means the same
config can produce different V/J calls before and after a re-run of setup.

`python -m repseq.cli.setup` also maintains a `latest` symlink next to the
release directories. It tracks the highest release code installed, not the one
installed most recently, so fetching an archived release afterwards leaves it
where it is. It is a convenience for exploration and for checking what the
newest release contains -- do not point an analysis config at it.

Every run records the release it actually used in
`<run_id>/aux/run_manifest_<run_id>.json`, including the resolved name when
`latest` was used, so a finished result can always be traced back to its
reference set.

To move to a newer release, run `python -m repseq.cli.setup` and then update
`imgt_release` in the config explicitly.

## Clone Clustering Engines

| Engine | Command | Best for |
|--------|---------|----------|
| `scipy` (default) | `clone_engine: "scipy"` | Small-medium datasets, exact results |
| `mmseqs2` | `clone_engine: "mmseqs2"` | Large datasets (100K+ sequences) |

## Clone Modes (scBCR)

For single-cell BCR data with paired heavy+light chains:

```yaml
clone_mode: "heavy"      # Default: clone by heavy chain only (bulk + sc)
clone_mode: "hl"         # Paired: group by heavy+light V/J/junction (sc only)
clone_mode: "propagate"  # Heavy-first: clone by heavy → propagate to light (sc only)
```

| Mode | Grouping | Use case |
|------|----------|----------|
| `heavy` | IGH V/J/junction only | Bulk BCR, any data |
| `hl` | IGH+IGK/IGL V/J/junction (per cell) | 10x scBCR with paired chains |
| `propagate` | Clone by heavy → copy clone_id to light via cell_id | 10x scBCR, preserves H-L pairing |

## 10x Single-Cell BCR

### Basic usage

```yaml
# scrna_config.yml
run_id: "my_10x_bcr"
run_type: "10x"
input_type: "10x"
samplesheet: "./scrna_samplesheet.csv"
clone_mode: "heavy"   # or "hl" / "propagate"
```

```csv
# scrna_samplesheet.csv
sample_id,filename,subject_id,species,pcr_target_locus,single_cell
VDJ1,/data/VDJ1/outs/filtered_contig.fasta,Donor1,human,IG,TRUE
VDJ2,/data/VDJ2/outs/filtered_contig.fasta,Donor2,human,IG,TRUE
```

### Multiplexed samples (demux)

For multiplexed 10x libraries (CellPlex, hashtag, etc.), add `demux_file` and `demux_format`:

```csv
sample_id,filename,subject_id,demux_file,demux_format,...,single_cell
VDJ1,/data/VDJ1/outs/filtered_contig.fasta,multi,/data/VDJ1/souporcell/clusters.tsv,souporcell,...,TRUE
```

The pipeline automatically:
1. Parses the demux file (singlets only)
2. Splits contigs by subject (barcode → subject mapping)
3. Runs each subject independently through all steps

Supported demux formats:

| Format | File | Key columns |
|--------|------|-------------|
| `souporcell` | clusters.tsv | barcode, status, cluster |
| `vireo` | donor_ids.tsv | cell, donor_id |
| `hashtag` | any CSV/TSV | auto-detects barcode + subject columns |
| `auto` | any | auto-detects format from header |

### Demux utilities

```bash
# Validate demux assignment before running pipeline
python -m repseq.cli.demux validate \
  --contigs /data/VDJ1/outs/filtered_contig_annotations.csv \
  --demux /data/VDJ1/souporcell/clusters.tsv

# Manual split (outside pipeline)
python -m repseq.cli.demux split \
  --fasta /data/VDJ1/outs/filtered_contig.fasta \
  --demux /data/VDJ1/souporcell/clusters.tsv \
  --sample-id VDJ1 -o /output/split/

# Generate samplesheet from split results
python -m repseq.cli.demux samplesheet --input-dir /output/split/ -o samplesheet.csv
```

## License

MIT
