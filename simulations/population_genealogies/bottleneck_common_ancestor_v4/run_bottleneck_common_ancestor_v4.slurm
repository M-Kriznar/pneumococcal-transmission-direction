#!/bin/bash
#SBATCH --job-name=bnca_v4
#SBATCH --partition=compute
#SBATCH --array=0-6
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --output=bnca_v4_%A_%a.out
#SBATCH --error=bnca_v4_%A_%a.err

set -euo pipefail

# Original environment: samtools 1.17 and a Phyloscanner conda environment.
# Activate the required tools before submitting, or provide a site-specific setup script.
if [[ -n "${PHYLOSCANNER_SETUP:-}" ]]; then source "$PHYLOSCANNER_SETUP"; fi
: "${RUN_ROOT:?Set RUN_ROOT to the runs directory for this experiment}"
: "${PHYLOSCANNER_DIR:?Set PHYLOSCANNER_DIR}"
: "${REFERENCE_FASTA:?Set REFERENCE_FASTA}"

CONDS=(
  BN2
  BN3
  BN5
  CA_4v4_DAY0
  CA_32v32_DAY0
  CA_4v4_SHARED10
  CA_4v4_STAGGER10
)

COND="${CONDS[$SLURM_ARRAY_TASK_ID]}"
RUN_DIR="${RUN_ROOT}/${COND}/seed_1034"

cd "$RUN_DIR"

python2 "$PHYLOSCANNER_DIR/phyloscanner_make_trees.py" \
  InputFileList.csv \
  --auto-window-params 5000,0,5001,2100000 \
  --alignment-of-other-refs "$REFERENCE_FASTA" \
  --pairwise-align-to AP017971.1 \
  --x-mafft2 "mafft --thread ${SLURM_CPUS_PER_TASK} --quiet" \
  --output-dir phylo_results
