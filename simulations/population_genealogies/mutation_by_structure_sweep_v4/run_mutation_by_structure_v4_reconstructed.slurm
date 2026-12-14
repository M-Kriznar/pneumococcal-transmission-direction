#!/bin/bash
#SBATCH --job-name=mutation_v4
#SBATCH --partition=compute
#SBATCH --array=0-119
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00

# Reconstructed launcher; not the original HPC submission script.
set -euo pipefail
if [[ -n "${PHYLOSCANNER_SETUP:-}" ]]; then source "$PHYLOSCANNER_SETUP"; fi

: "${RUN_ROOT:?Set RUN_ROOT}"
: "${PHYLOSCANNER_DIR:?Set PHYLOSCANNER_DIR}"
: "${REFERENCE_FASTA:?Set REFERENCE_FASTA}"

MUS=(1 10 1000)
CONDS=(BN1 BN5 T99 CA_32v32_DAY0)

MU="${MUS[$((SLURM_ARRAY_TASK_ID / 40))]}"
COND="${CONDS[$(((SLURM_ARRAY_TASK_ID % 40) / 10))]}"
SEED=$((1034 + SLURM_ARRAY_TASK_ID % 10))

cd "$RUN_ROOT/mu_${MU}x/$COND/seed_${SEED}"

python2 "$PHYLOSCANNER_DIR/phyloscanner_make_trees.py" \
  InputFileList.csv \
  --auto-window-params 5000,0,5001,2100000 \
  --alignment-of-other-refs "$REFERENCE_FASTA" \
  --pairwise-align-to AP017971.1 \
  --x-mafft2 "mafft --thread ${SLURM_CPUS_PER_TASK} --quiet" \
  --output-dir phylo_results
