FROM mambaorg/micromamba:2.3.2-ubuntu22.04

LABEL maintainer="Johan Abad <jaabad@espol.edu.ec>"
LABEL description="Containerized environment for HPV-PipeSeq pipeline"
LABEL version="1.0.0"

USER root


# ============================================================
# 1. SYSTEM DEPENDENCIES
# ============================================================

RUN apt-get update && apt-get install -y --no-install-recommends \
    procps \
    curl \
    wget \
    ca-certificates \
    gnupg \
    bzip2 \
    gzip \
    coreutils \
    && rm -rf /var/lib/apt/lists/*


# ============================================================
# 2. GOOGLE CHROME
#
# Required by NanoPlot + Plotly + Kaleido.
# ============================================================

RUN mkdir -p /etc/apt/keyrings \
    && curl -fsSL https://dl.google.com/linux/linux_signing_key.pub \
       | gpg --dearmor -o /etc/apt/keyrings/google-chrome.gpg \
    && echo "deb [arch=amd64 signed-by=/etc/apt/keyrings/google-chrome.gpg] http://dl.google.com/linux/chrome/deb/ stable main" \
       > /etc/apt/sources.list.d/google-chrome.list \
    && apt-get update \
    && apt-get install -y --no-install-recommends \
       google-chrome-stable \
    && rm -rf /var/lib/apt/lists/*


# ============================================================
# 3. MAIN BIOINFORMATICS ENVIRONMENT
#
# Medaka is NOT installed here.
# It is installed later in a separate virtual environment.
# ============================================================

RUN micromamba install -y -n base \
    -c conda-forge \
    -c bioconda \
    --strict-channel-priority \
    python=3.10 \
    samtools=1.22 \
    bcftools=1.22 \
    minimap2=2.30 \
    chopper=0.13.0 \
    porechop_abi=0.5.1 \
    cutadapt=5.1 \
    nanoplot=1.48.0 \
    biopython=1.86 \
    pandas=2.3.2 \
    plotly=6.3.0 \
    python-kaleido=1.0.0 \
    && micromamba clean --all --yes


# ============================================================
# 4. MEDAKA 2.2.2 EN ENTORNO VIRTUAL SEPARADO
#
# Installed separately from Conda to avoid dependency
# conflicts between Medaka and HTSlib/BCFtools.
# ============================================================

RUN /opt/conda/bin/python -m venv /opt/medaka-venv \
    && /opt/medaka-venv/bin/python -m pip install --upgrade pip \
    && /opt/medaka-venv/bin/python -m pip install --no-cache-dir \
       medaka==2.2.2


# ============================================================
# 4b. PRE-DOWNLOAD THE MEDAKA MODELS (baked into the image)
#
# Downloaded once here, at build time, instead of once per task
# at runtime. With -profile docker every MEDAKA_CONSENSUS task
# (one per sample per positive genotype) runs in its own
# ephemeral container and would otherwise download the same model
# independently -- dozens of parallel downloads per run, racing each
# other and occasionally failing. Baked in, the image works with zero
# internet access at runtime.
#
# Models included: R10.4.1 / E8.2 / 400 bps (kit 14), the current
# chemistry, for the usual basecalling versions and accuracies:
#   hac and sup  ->  v4.2.0, v4.3.0, v5.0.0, v5.2.0
#   hac          ->  v6.0.0   (no sup model exists yet for v6.0.0)
# The pipeline picks the model from the basecall_model_version_id field
# of the FASTQ header (dna_r10.4.1_e8.2_400bps_hac@v5.2.0 ->
# r1041_e82_400bps_hac_v5.2.0). If the header names a model that is not
# listed here, add it to this list (space-separated) and rebuild, or
# set it explicitly with --medaka_model.
# Not included: R9.4.1 and 260 bps chemistries (legacy).
# ============================================================

RUN /opt/medaka-venv/bin/medaka tools download_models \
       --models \
       r1041_e82_400bps_hac_v4.2.0 r1041_e82_400bps_sup_v4.2.0 \
       r1041_e82_400bps_hac_v4.3.0 r1041_e82_400bps_sup_v4.3.0 \
       r1041_e82_400bps_hac_v5.0.0 r1041_e82_400bps_sup_v5.0.0 \
       r1041_e82_400bps_hac_v5.2.0 r1041_e82_400bps_sup_v5.2.0 \
       r1041_e82_400bps_hac_v6.0.0


# ============================================================
# 5. ENVIRONMENT VARIABLES
#
# IMPORTANT:
#
# Conda comes first in PATH so that:
#
#   python
#   python3
#   pandas
#   Biopython
#   plotly
#   kaleido
#   NanoPlot
#   samtools
#   bcftools
#   minimap2
#   chopper
#   porechop_abi
#
# come from the main environment.
#
# Medaka comes after in PATH and provides:
#
#   medaka
#   medaka_consensus
#
# ============================================================

ENV PATH="/opt/conda/bin:/opt/medaka-venv/bin:${PATH}"

ENV LC_ALL=C.UTF-8
ENV LANG=C.UTF-8
ENV MPLBACKEND=Agg


# ============================================================
# 6. PIPELINE DIRECTORY
# ============================================================

WORKDIR /opt/hpv-pipeseq


# ============================================================
# 7. COPY PIPELINE
# ============================================================

COPY main.nf .
COPY nextflow.config .
COPY bin ./bin
COPY references ./references
COPY logo.png ./logo.png


# ============================================================
# 8. VALIDATION
# ============================================================

RUN echo "============================================" \
    && echo "HPV-PipeSeq Docker validation" \
    && echo "============================================" \
    && echo "--- Python ---" \
    && which python \
    && python --version \
    && echo "--- Python3 ---" \
    && which python3 \
    && python3 --version \
    && echo "--- Medaka ---" \
    && which medaka \
    && medaka --version \
    && echo "--- Medaka consensus ---" \
    && which medaka_consensus \
    && echo "--- Medaka models (offline check) ---" \
    && /opt/medaka-venv/bin/python -c "from medaka.models import resolve_model; ms = 'r1041_e82_400bps_hac_v4.2.0 r1041_e82_400bps_sup_v4.2.0 r1041_e82_400bps_hac_v4.3.0 r1041_e82_400bps_sup_v4.3.0 r1041_e82_400bps_hac_v5.0.0 r1041_e82_400bps_sup_v5.0.0 r1041_e82_400bps_hac_v5.2.0 r1041_e82_400bps_sup_v5.2.0 r1041_e82_400bps_hac_v6.0.0'.split(); [resolve_model(m) for m in ms]; print('MEDAKA MODELS OK:', len(ms))" \
    && echo "--- Samtools ---" \
    && which samtools \
    && samtools --version | head -n 1 \
    && echo "--- BCFtools ---" \
    && which bcftools \
    && bcftools --version | head -n 1 \
    && echo "--- Minimap2 ---" \
    && minimap2 --version \
    && echo "--- Chopper ---" \
    && chopper --version \
    && echo "--- Cutadapt ---" \
    && cutadapt --version \
    && echo "--- Porechop ABI ---" \
    && porechop_abi --version \
    && echo "--- NanoPlot ---" \
    && NanoPlot --version \
    && echo "--- Python packages ---" \
    && python -c "import pandas; print('pandas:', pandas.__version__)" \
    && python -c "import Bio; print('Biopython:', Bio.__version__)" \
    && python -c "import plotly; print('plotly:', plotly.__version__)" \
    && python -c "import kaleido; print('kaleido: installed')" \
    && echo "--- Chrome ---" \
    && google-chrome --version \
    && echo "--- Logo ---" \
    && test -f /opt/hpv-pipeseq/logo.png \
    && echo "LOGO OK: /opt/hpv-pipeseq/logo.png" \
    && echo "--- Reference ---" \
    && test -f /opt/hpv-pipeseq/references/224_references.fasta \
    && echo "REFERENCE OK" \
    && echo "--- Primers ---" \
    && test -f /opt/hpv-pipeseq/references/primers.fasta \
    && echo "PRIMERS OK" \
    && echo "--- Pipeline scripts ---" \
    && test -f /opt/hpv-pipeseq/bin/generate_report.py \
    && test -f /opt/hpv-pipeseq/bin/sanitize_reference.py \
    && echo "PIPELINE SCRIPTS OK" \
    && echo "============================================" \
    && echo "HPV-PipeSeq environment OK" \
    && echo "============================================"


# ============================================================
# 9. WORK DIRECTORY
# ============================================================

WORKDIR /work
