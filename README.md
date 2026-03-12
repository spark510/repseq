# repseq — BCR/TCR Repertoire Sequencing Toolkit

Python toolkit for BCR/TCR repertoire sequencing analysis.

## Installation

```bash
pip install -e .
```

This installs the `repseq` package and all `repseq-*` CLI commands.

## Docker usage

Build:
```bash
docker build -t repseq .
```

Run interactively:
```bash
docker run --rm -it -v "$(pwd):/workspace" repseq
```

Run annotation:
```bash
docker run --rm -it \
  -v "$(pwd):/workspace" \
  -v /path/to/data:/data \
  -v /path/to/references:/refs \
  repseq \
  repseq-annotate [args...]
```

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

* Input data and references should be mounted from host paths when using Docker.
* `repseq-annotate` requires IgBLAST/IMGT resources via CLI flags (`-J`, `-K`, `-L`).
