# Container for all python-based demorigin modules.
#   docker build -f containers/Dockerfile -t demorigin-python:<version> containers/
#   nextflow run . -profile docker --python_container demorigin-python:<version> ...
# Without Docker: bash containers/build_singularity.sh <folder>  (same recipe), or -profile conda.
FROM mambaorg/micromamba:1.5.8
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -a -y
ENV PATH=/opt/conda/bin:$PATH MPLBACKEND=Agg
USER root
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*
