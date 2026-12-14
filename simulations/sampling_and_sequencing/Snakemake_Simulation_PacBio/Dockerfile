# ===========================
# PBSIM + Snakemake container
# ===========================

FROM mambaorg/micromamba:1.5.8

# --- switch to root for system package installation ---
USER root

# --- install build dependencies and compile PBSIM (autotools version) ---
RUN apt-get update && \
    apt-get install -y git build-essential zlib1g-dev autoconf automake libtool && \
    git clone https://github.com/yukiteruono/pbsim2.git /tmp/pbsim2 && \
    cd /tmp/pbsim2 && \
    ./configure && make && make install && \
    # copy model files so PBSIM can find them at runtime
    mkdir -p /usr/local/share/pbsim/data && \
    cp -r /tmp/pbsim2/data/* /usr/local/share/pbsim/data/ && \
    # cleanup
    rm -rf /tmp/pbsim2 && \
    apt-get clean && rm -rf /var/lib/apt/lists/*

# --- return to the micromamba user ---
USER $MAMBA_USER

# --- copy the workflow into the container ---
COPY --chown=$MAMBA_USER:$MAMBA_USER . /workspace
WORKDIR /workspace

# --- install conda-based tools (via micromamba) ---
RUN micromamba install -y -n base -c bioconda -c conda-forge \
    snakemake biopython pyfaidx numpy pandas pysam \
    minimap2 samtools pigz gzip && \
    micromamba clean -a -y

# --- ensure all binaries are available in PATH ---
ENV PATH="/usr/local/bin:/opt/conda/bin:${PATH}"

# --- default command ---
CMD ["snakemake", "-j", "8"]

