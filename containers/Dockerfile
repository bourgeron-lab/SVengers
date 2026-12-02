# Docker image for SVengers. Build from the repository root:
#   docker build -f containers/Dockerfile -t svengers:latest .
# Published for every release as ghcr.io/bourgeron-lab/svengers:<version>.
# The image carries the filter model (/opt/svengers/models/v15) and the generic
# GRCh38 config (/opt/svengers/configs/grch38.toml); the reference files are mounted
# from the directory built by workflows/build_grch38_resources.sh (docs/RESOURCES.md).
# Two stages: `build` compiles svengers' Cython extension into a wheel, against the
# pysam of the lock; the runtime image installs the lock and that wheel, no compiler.

# base image pinned by digest (tag 1.5.8), so a rebuild gets the same micromamba
FROM mambaorg/micromamba:1.5.8@sha256:475730daef12ff9c0733e70092aeeefdf4c373a584c952dac3f7bdb739601990 AS build

# the runtime lock, then the build tools over it (containers/build-environment.yml:
# C compiler, Cython, setuptools); --freeze-installed leaves the lock's packages as they are
COPY --chown=$MAMBA_USER:$MAMBA_USER containers/environment.linux-64.lock /tmp/environment.lock
COPY --chown=$MAMBA_USER:$MAMBA_USER containers/build-environment.yml /tmp/build-environment.yml
RUN micromamba install -y -n base -f /tmp/environment.lock && \
    micromamba install -y -n base --freeze-installed -f /tmp/build-environment.yml && \
    micromamba clean -a -y

COPY --chown=$MAMBA_USER:$MAMBA_USER pyproject.toml setup.py MANIFEST.in README.md LICENSE /opt/svengers/
COPY --chown=$MAMBA_USER:$MAMBA_USER src /opt/svengers/src
# --no-build-isolation: compiled against the lock's pysam, the one the image runs with
RUN micromamba run -n base pip wheel --no-cache-dir --no-deps --no-build-isolation \
        -w /tmp/wheels /opt/svengers

FROM mambaorg/micromamba:1.5.8@sha256:475730daef12ff9c0733e70092aeeefdf4c373a584c952dac3f7bdb739601990
LABEL org.opencontainers.image.source="https://github.com/bourgeron-lab/SVengers"
LABEL org.opencontainers.image.description="SVengers: multi-evidence germline CNV caller (DEL/DUP)"
LABEL org.opencontainers.image.licenses="MIT"

# exact packages from the explicit lock (containers/environment.linux-64.lock, generated from
# environment.yml by containers/lock.sh): the same versions and checksums on every build
COPY --chown=$MAMBA_USER:$MAMBA_USER containers/environment.linux-64.lock /tmp/environment.lock
RUN micromamba install -y -n base -f /tmp/environment.lock && \
    micromamba clean -a -y

# --no-deps: every dependency comes from the lock, pip adds only the svengers wheel; the
# import of the compiled scan checks it matches the image's pysam
COPY --from=build --chown=$MAMBA_USER:$MAMBA_USER /tmp/wheels /tmp/wheels
RUN micromamba run -n base pip install --no-cache-dir --no-deps /tmp/wheels/svengers-*.whl && \
    rm -rf /tmp/wheels && \
    micromamba run -n base python -c "import svengers.extract.cscan"

COPY --chown=$MAMBA_USER:$MAMBA_USER models/v15 /opt/svengers/models/v15
COPY --chown=$MAMBA_USER:$MAMBA_USER configs/grch38.toml /opt/svengers/configs/grch38.toml

# The environment on PATH as is: Nextflow and Apptainer run commands in the image without its
# ENTRYPOINT (`apptainer exec`, `docker run --entrypoint`), so micromamba never activates it.
# The lock's procps-ng gives them `ps`, which Nextflow reads task CPU and memory with.
ENV PATH=/opt/conda/bin:${PATH}

ENTRYPOINT ["micromamba", "run", "-n", "base", "svengers"]
CMD ["--help"]
