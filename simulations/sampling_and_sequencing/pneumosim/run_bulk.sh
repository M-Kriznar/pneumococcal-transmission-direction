#!/usr/bin/env bash
set -euo pipefail

# --------------------------
# Settings
# --------------------------
IMAGE="pneumosim"
REF="reference.fasta"
SEEDS=(1337 2025 31415 424242 987654)
TIMES=(1 5 10 30 90)
READ_LENGTHS=(100 150 250)
COVERAGES=(30 100 200 400 600)
RESULT_STORAGE="result_storage"
LOGFILE="$RESULT_STORAGE/run_log.txt"

# --------------------------
# Prepare folders & logfile
# --------------------------
mkdir -p "$RESULT_STORAGE/failed_runs"
touch "$LOGFILE"

# Build image once
echo ">>> Building Docker image: $IMAGE"
docker build -t "$IMAGE" .

# --------------------------
# Helper function to check previous runs
# --------------------------
already_run() {
    local key="$1"
    grep -q "^$key " "$LOGFILE" 2>/dev/null
}

# --------------------------
# Run all simulations
# --------------------------
for SEED in "${SEEDS[@]}"; do
  for T in "${TIMES[@]}"; do
    for RL in "${READ_LENGTHS[@]}"; do
      for COV in "${COVERAGES[@]}"; do

        KEY="seed=${SEED}_T=${T}_RL=${RL}_COV=${COV}"
        OUTDIR="bulk_runs/seed_${SEED}/T${T}_RL${RL}_COV${COV}"

        # Skip if already completed successfully
        if already_run "$KEY"; then
          echo ">>> Skipping previously completed run: $KEY"
          continue
        fi

        echo ">>> Starting run: $KEY"
        mkdir -p "$OUTDIR"

        # Create config.yaml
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
  mu_year: 1.38e-6
  T_days: $T
  allow_indels: false
  kappa_titv: 3.0
  max_indel_len: 5

# --- Read simulation ---
platforms: ["illumina"]

illumina:
  model: HS25
  read_length: $RL
  fragment_mean: 350
  fragment_sd: 50
  coverage: $COV

# --- Mapping ---
map_to: input

# --- Performance ---
threads: 4
EOF

        # --------------------------
        # Run Snakemake inside Docker
        # --------------------------
        set +e  # catch failures manually
        docker run --rm \
          -u "$(id -u):$(id -g)" \
          -v "$(pwd)":/workspace \
          -w /workspace \
          "$IMAGE" \
          snakemake -j 4 \
            --configfile "$OUTDIR/config.yaml" \
            --directory "$OUTDIR"

        EXIT_CODE=$?
        set -e

        # --------------------------
        # Handle success or failure
        # --------------------------
        if [ $EXIT_CODE -eq 0 ]; then
          echo "$(date +%F_%T) $KEY SUCCESS" >> "$LOGFILE"
          echo ">>> Run successful: $KEY"
        else
          echo "$(date +%F_%T) $KEY FAIL" >> "$LOGFILE"
          echo ">>> Run FAILED: $KEY (exit $EXIT_CODE)"
          mv "$OUTDIR" "$RESULT_STORAGE/failed_runs/seed_${SEED}_T${T}_RL${RL}_COV${COV}_$(date +%F_%H%M%S)" || true
        fi

      done
    done
  done
done

echo ">>> All simulations completed (see $LOGFILE for summary)."
