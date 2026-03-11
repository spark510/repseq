FROM mambaorg/micromamba:2.3.3

USER root

# Base runtime utilities used by the pipeline wrappers.
RUN apt-get update && apt-get install -y --no-install-recommends \
    bash \
    ca-certificates \
    coreutils \
    procps \
    && rm -rf /var/lib/apt/lists/*

USER $MAMBA_USER

# Pure Python environment — no R dependencies needed.
# Includes:
# - Python runtime
# - IgBLAST binary
# - Change-O (MakeDb.py, CreateGermlines.py)
# - pandas, numpy, matplotlib for data processing and visualization
RUN micromamba install -y -n base -c conda-forge -c bioconda \
    python=3.11 \
    pip=24.* \
    matplotlib=3.8.* \
    pycirclize=1.6.* \
    igblast=1.22.* \
    changeo=1.3.* \
    airr=1.5.* \
    pandas=2.2.* \
    numpy=1.26.* \
    scipy=1.12.* \
    pyyaml=6.* \
    && micromamba clean --all --yes

WORKDIR /workspace
COPY . /workspace

ENV PYTHONUNBUFFERED=1

# Default shell in container
CMD ["bash"]
