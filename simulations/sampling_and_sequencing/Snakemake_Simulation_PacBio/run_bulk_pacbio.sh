#!/usr/bin/env bash
set -euo pipefail

# --------------------------
# Parameter sweeps
# --------------------------

# Time in days between transmission and sampling
TIMES=(1 5 10 30 90)

# Mean PacBio read lengths (bp)
READ_LENGTHS=(5000 10000 15000)

# Coverage depths
COVERAGES=(30 100 200)

# Reference fasta (must be in same folder as this script)
REF=reference.fasta

# Random seed
SEED=1337

# --------------------------
# Ensure Docker image exists
# --------------------------

IMAGE_NAME="pneumosim"

if ! docker image inspect "$IMAGE_NAME:latest" >/dev/null 2>&1; then
  echo ">>> Docker image '$IMAGE_NAME' not found — building it now..."
  if [ ! -f Dockerfile ]; then
    echo "ERROR: No Dockerfile found in $(pwd)"
    exit 1
  fi
  docker build -t "$IMAGE_NAME" .
else
  echo ">>> Docker image '$IMAGE_NAME' found locally."
fi

# --------------------------
# Bulk run loop
# --------------------------

for T in "${TIMES[@]}"; do
  for RL in "${READ_LENGTHS[@]}"; do
    for COV in "${COVERAGES[@]}"; do

      OUTDIR="bulk_runs/T${T}_RL${RL}_COV${COV}"
      mkdir -p "$OUTDIR"

      echo ">>> Running PacBio: T=$T, RL=$RL, COV=$COV"

      # Write config.yaml for this run
      cat > "$OUTDIR/config.yaml" <<EOF
# --- Input ---
reference: /workspace/$REF
seed: $SEED

# --- Transmission model ---
transmission:
  mean_snps: 2
  indel_fraction: 0.01
  max_indel_len: 3
  kappa_titv: 3.0

# --- Branch evolution ---
branch:
  mu_year: 1.0e-6
  T_days: $T
  allow_indels: false
  kappa_titv: 3.0
  max_indel_len: 5

# --- Read simulation ---
platforms: ["pacbio"]

pacbio:
  model: "RSII"
  mean_length: $RL
  coverage: $COV

# --- Mapping ---
map_to: input

# --- Performance ---
threads: 4
EOF

      # --------------------------
      # Run Snakemake inside Docker
      # --------------------------
      # NOTE:
      # The Snakemake rule for alignment must include:
      # minimap2 -ax map-pb reference.fasta reads.fq > aln.sam
      # samtools view -bS aln.sam > aln.bam
      # samtools sort -o aln.sorted.bam aln.bam
      # samtools index aln.sorted.bam
      #
      # This guarantees BAMs retain SEQ + QUAL, which Phyloscanner needs.

      docker run --rm \
        -u $(id -u):$(id -g) \
        -v "$(pwd)":/workspace \
        -w /workspace \
        "$IMAGE_NAME" \
        snakemake -j 4 \
          --configfile "$OUTDIR/config.yaml" \
          --directory "$OUTDIR"

    done
  done
done
