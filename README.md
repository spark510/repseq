# Computational B Cell Biology (c2b2)

Code for performing day-to-day bioinformatics research at WUSTL

Generally speaking,
* `bcr_*` scripts deal with BCR processing or analysis
* `cellranger_*` scripts help launch Cell Ranger runs
* `vis_*` scripts contain functions for visualization

Documentations are included in each script.

The scripts here are designed to work with these [Docker containers](https://github.com/julianqz/wustl_docker/blob/main/README.md).

## Local Docker usage

Build:
```bash
docker build -t c2b2-bcr .
```

Run interactively:
```bash
docker run --rm -it -v "$(pwd):/workspace" c2b2-bcr
```

Run `bcr_annotate.py` directly:
```bash
docker run --rm -it \
  -v "$(pwd):/workspace" \
  -v /path/to/data:/data \
  -v /path/to/references:/refs \
  c2b2-bcr \
  ./run_bcr_annotate.sh [bcr_annotate.py args...]
```

Notes:
* Keep input data and reference databases mounted from host paths (for example `/data`, `/refs`) rather than copying into the image.
* `bcr_annotate.py` requires explicit paths for IgBLAST/IMGT resources via CLI flags (for example `-J`, `-K`, `-L`).
* QC mode requires a helper R file path (`-Y`) that defines `perform_qc()` and `split_db()`.

## Python circos plot

`circos_plot.py` draws a circos-style overlap chart directly in Python (`pycirclize`).

Example:
```bash
python circos_plot.py \
  -i circos_test_data.csv \
  -o circos_from_python.png \
  --clone-col clone_id \
  --sector-col compartment
```
