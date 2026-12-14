#!/bin/bash
#SBATCH --job-name=symv4ef
#SBATCH --partition=compute
#SBATCH --array=0-3
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --output=symv4ef_%A_%a.out
#SBATCH --error=symv4ef_%A_%a.err

set -euo pipefail

# Original environment: samtools 1.17 and a Phyloscanner conda environment.
# Activate the required tools before submitting, or provide a site-specific setup script.
if [[ -n "${PHYLOSCANNER_SETUP:-}" ]]; then source "$PHYLOSCANNER_SETUP"; fi
: "${RUN_ROOT:?Set RUN_ROOT to the runs directory for this experiment}"
: "${PHYLOSCANNER_DIR:?Set PHYLOSCANNER_DIR}"
: "${REFERENCE_FASTA:?Set REFERENCE_FASTA}"

CONDS=(
  mu_1x
  mu_10x
  mu_100x
  mu_1000x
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
