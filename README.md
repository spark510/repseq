# repseq — BCR/TCR Repertoire Sequencing Toolkit

Python toolkit for BCR/TCR repertoire sequencing analysis.

## Installation

```bash
pip install -e .
```

This installs the `repseq` package and all `repseq-*` CLI commands.

## Environment setup

```bash
conda env create -f environment.yml
conda activate repseq
pip install -e .
```

IgBLAST is installed via conda (`igblast` package).

## CLI commands

| Command | Description |
|---------|-------------|
| `repseq-pipeline` | Run full BCR/TCR pipeline |
| `repseq-annotate` | IgBLAST annotation + QC |
| `repseq-tigger` | V-gene genotyping |
| `repseq-partition` | VJL partitioning |
| `repseq-dtn-calc` | Distance-to-nearest calculation |
| `repseq-dtn-viz` | Distance-to-nearest visualization |
| `repseq-infer-clone` | Clone inference |
| `repseq-germlines` | Germline reconstruction |
| `repseq-collapse` | Collapse duplicates |
| `repseq-mutation` | Mutation analysis |
| `repseq-clone-info` | Clone summary |
| `repseq-tcr-clone` | TCR clone inference |
| `repseq-circos` | Circos overlap plot |
| `repseq-samplesheet` | Samplesheet converter |
| `repseq-bulk-abseq` | Bulk AbSeq preprocessing |
| `repseq-bulk-abseq-umi` | Bulk AbSeq UMI correction |

## Notes

* `repseq-annotate` requires IgBLAST/IMGT germline reference paths via CLI flags (`-J`, `-K`, `-L`).
