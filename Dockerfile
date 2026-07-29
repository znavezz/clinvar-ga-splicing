# Reproducible toolchain for the G>A / splicing pipeline — identical on macOS, Windows, and Linux.
#
# Why: the pipeline needs Unix bioinformatics tools (bedtools, tabix/bgzip, samtools) that are
# awkward or impossible to install natively on Windows. This image pins the EXACT toolchain from
# environment.yml, so a collaborator on any OS gets the same build as the paper.
#
# The big raw data (up to 27 GB) and the outputs are NOT baked into the image — they live on the host
# and are mounted at run time, so the image stays small and the data stays reproducible-by-download.
#
#   docker build -t splicing .
#   # everything in one command (download -> build -> self-tests):
#   docker run --rm -v "$PWD/data:/work/data" -v "$PWD/results:/work/results" splicing make reproduce
#
#   # or step by step --
#   # 1) fetch the pinned raw data into the mounted ./data (SpliceAI is ~27 GB; see README):
#   docker run --rm -v "$PWD/data:/work/data" splicing make download
#   # 2) build the table + figures:
#   docker run --rm -v "$PWD/data:/work/data" -v "$PWD/results:/work/results" splicing make all
#   # comparison builds work the same, e.g. the V2 strand build:
#   docker run --rm -v "$PWD/data:/work/data" -v "$PWD/results_mane:/work/results_mane" \
#     splicing make all PROC=data/processed_mane RESULTS=results_mane SHARED=data/processed
#
# On Windows PowerShell replace "$PWD" with "${PWD}"; in cmd.exe use "%cd%".
FROM mambaorg/micromamba:1.5.8

# The pinned env (python/pandas/matplotlib + bedtools/samtools/htslib + make/curl) — one source of truth.
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes
# activate 'base' for the RUN below and for the container's ENTRYPOINT-wrapped CMD
ARG MAMBA_DOCKERFILE_ACTIVATE=1

# Tell the Makefile where the pinned env lives. It defaults to hunting under ~/.conda/envs, which
# does not exist here, so without this the build silently falls through to "toolchain: HOST" —
# reporting an unpinned build even though /opt/conda IS the environment.yml toolchain.
ENV CONDA_ENV=/opt/conda
# matplotlib caches to $HOME, which is not writable for MAMBA_USER; without this every run emits a
# "not a writable directory" warning before doing anything useful. The directory must exist and be
# writable at run time, so create it here rather than only naming it.
ENV MPLCONFIGDIR=/tmp/matplotlib
USER root
RUN mkdir -p /tmp/matplotlib && chmod 1777 /tmp/matplotlib
USER $MAMBA_USER

WORKDIR /work
# code + Makefile + config only; data/ and results*/ are mounted at run time (see .dockerignore)
COPY . /work

# sanity-check the toolchain at build time so a broken image fails here, not mid-analysis
RUN make check-tools && make test

# default action prints the toolchain check; override with a make target, e.g. `... splicing make all`
CMD ["make", "check-tools"]
