FROM mambaorg/micromamba:1.5.8
COPY --chown=$MAMBA_USER:$MAMBA_USER . /workspace
WORKDIR /workspace
RUN micromamba install -y -n base -c conda-forge -c bioconda \
    snakemake biopython pyfaidx numpy pandas pysam pbsim \
    bwa-mem2 minimap2 samtools art pigz && \
    micromamba clean -a -y
CMD ["snakemake","-j","8"]