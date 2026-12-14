#!/bin/bash
set -euo pipefail

# === CONFIGURATION ===
BASE_DIR="${BASE_DIR:?Set BASE_DIR to the input runs directory}"
DEP_DIR="${DEP_DIR:?Set DEP_DIR to the required Phyloscanner dependency directory}"
DOCKER_IMAGE="dockerfile_phyloscanner:latest"
REF_FASTA="KK0981.fasta"

# === LOOP THROUGH RUNS ===
for SUBFOLDER in "$BASE_DIR"/*; do
  PHYLO_INPUT="$SUBFOLDER/results/bam/illumina"
  if [ -d "$PHYLO_INPUT" ]; then
    NAME=$(basename "$SUBFOLDER")             # e.g. T5_RL100_COV600
    RESULTS_DIR="$BASE_DIR/results_$NAME"     # e.g. results_T5_RL100_COV600
    echo ">>> Processing $PHYLO_INPUT"
    mkdir -p "$RESULTS_DIR"

    # --- Create a container that stays alive ---
    CONTAINER_ID=$(docker create -v "$SUBFOLDER":/work -w /work "$DOCKER_IMAGE" tail -f /dev/null)

    # Copy dependencies into /
    docker cp "$DEP_DIR/." "$CONTAINER_ID":/
    echo "Dependencies copied into $CONTAINER_ID"

    # Start it
    docker start "$CONTAINER_ID" >/dev/null

    # --- Run pipeline inside container ---
    docker exec "$CONTAINER_ID" bash -c "
      set -ex
      echo 'Running inside container...'

      INPUT_DIR='results/bam/illumina'
      [ -d \"\$INPUT_DIR\" ] || { echo \"Error: \$INPUT_DIR not found in container.\" >&2; exit 1; }

      echo 'Contents of input directory:'
      ls -lh \"\$INPUT_DIR\"

      # Step 1: build InputFileList.csv BEFORE copying fasta
      : > InputFileList.csv
      for i in \$INPUT_DIR/*.bam; do
        [ -e \"\$i\" ] || { echo \"No BAM files found in \$INPUT_DIR\" >&2; exit 1; }
        RefFile=\"\$INPUT_DIR/$REF_FASTA\"
        ID=\$(basename \"\${i%.bam}\")
        echo \"\$i,\$RefFile,\$ID\" >> InputFileList.csv
      done
      echo '--- InputFileList.csv ---'
      cat InputFileList.csv
      echo '------------------------'

      # Step 2: copy fasta into the input dir
      cp /$REF_FASTA \"\$INPUT_DIR/\"

      # Step 3: run make_trees
      /phyloscanner/phyloscanner_make_trees.py InputFileList.csv \
        --auto-window-params 100,0,1,2100000 \
        --alignment-of-other-refs /$REF_FASTA \
        --pairwise-align-to AP017971.1 \
        --x-mafft2 \"mafft --thread 12 --quiet\" \
        --output-dir phylo_results

      # Step 4: run analyse_trees (if present)
      if [ -x /phyloscanner/phyloscanner_analyse_trees.R ]; then
        /phyloscanner/phyloscanner_analyse_trees.R \
          phylo_results/RAxMLfiles/ myoutput s,20 \
          -og AP017971.1 -m g -amt -ct \
          -v 1 -tfe raxml.bestTree --overwrite || true
      fi
    "

    # --- Copy everything from /work (inputs + outputs) back to results folder ---
    docker cp "$CONTAINER_ID":/work/. "$RESULTS_DIR"/

    # --- Cleanup ---
    docker stop "$CONTAINER_ID" >/dev/null || true
    docker rm "$CONTAINER_ID"   >/dev/null || true

    echo ">>> Finished $SUBFOLDER → results saved in $RESULTS_DIR"
  fi
done

