# spimprep-core with the GPU stack (torch 2.5.1+cu124, cupy-cuda12x), pinned by
# deploy/requirements-gpu-linux.txt. Runs on CPU-only machines too.
#   docker build -t spimprep-core spimprep_core
#   docker run --gpus all -v /data:/data spimprep-core run /data/blaze /data/out.ims --channels ...
# Apptainer: apptainer build spimprep-core.sif docker://ghcr.io/khanlab/spimprep-core:<version>
# (or build from deploy/apptainer.def without Docker).
# The CUDA libraries come from the pip wheels (nvidia-*-cu12, registered with
# ldconfig so cupy finds them too); the host provides only the NVIDIA driver
# (>= 525 for CUDA 12.x), via --gpus / apptainer --nv.
FROM python:3.12-slim-bookworm

COPY --from=ghcr.io/astral-sh/uv:0.8.17 /uv /usr/local/bin/uv

ENV VIRTUAL_ENV=/opt/spimprep \
    PATH=/opt/spimprep/bin:$PATH \
    UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_NO_CACHE=1 \
    MPLCONFIGDIR=/tmp/matplotlib

# dependencies first (cached layer; only the lock file invalidates it)
COPY deploy/requirements-gpu-linux.txt /tmp/requirements.txt
RUN uv venv /opt/spimprep \
 && uv pip install --require-hashes --index-strategy unsafe-best-match \
        -r /tmp/requirements.txt \
 && rm /tmp/requirements.txt \
 && ls -d /opt/spimprep/lib/python3.12/site-packages/nvidia/*/lib \
        > /etc/ld.so.conf.d/spimprep-cuda.conf \
 && ldconfig

ARG VERSION=0.0.0
ARG REVISION=unknown
# the build context has no .git, so hatch-vcs gets the version from here
COPY . /tmp/spimprep_core
RUN SETUPTOOLS_SCM_PRETEND_VERSION_FOR_SPIMPREP_CORE=${VERSION} \
    uv pip install --no-deps /tmp/spimprep_core \
 && rm -rf /tmp/spimprep_core \
 && spimprep --version

# recorded in the provenance of every output (spimprep_core.provenance)
ENV SPIMPREP_GIT_COMMIT=${REVISION}
LABEL org.opencontainers.image.title="spimprep-core" \
      org.opencontainers.image.description="Standalone SPIMprep: Blaze lightsheet tiles to stitched OME-Zarr / Imaris" \
      org.opencontainers.image.source="https://github.com/khanlab/SPIMprep" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.version="${VERSION}" \
      org.opencontainers.image.revision="${REVISION}"

WORKDIR /data
ENTRYPOINT ["spimprep"]
CMD ["--help"]
