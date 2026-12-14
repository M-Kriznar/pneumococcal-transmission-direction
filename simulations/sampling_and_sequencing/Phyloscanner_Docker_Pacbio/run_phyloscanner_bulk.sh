#!/bin/bash
set -euo pipefail

# -----------------------------
# CONFIG
# -----------------------------
BASE_DIR="${BASE_DIR:?Set BASE_DIR to the input runs directory}"
DEP_DIR="${DEP_DIR:?Set DEP_DIR to the required Phyloscanner dependency directory}"
DOCKER_IMAGE="dockerfile_phyloscanner:latest"
REF_FASTA="KK0981.fasta"

# -----------------------------
# MAIN LOOP
# -----------------------------
for SUBFOLDER in "$BASE_DIR"/*; do
  PACBIO_DIR="$SUBFOLDER/results/bam/pacbio"
  if [ -d "$PACBIO_DIR" ]; then
    echo ">>> Processing PacBio BAMs in: $PACBIO_DIR"

    RESULTS_DIR="$SUBFOLDER/results"
    mkdir -p "$RESULTS_DIR"

    echo ">>> Cleaning previous host-side PhyloScanner files..."
    find "$SUBFOLDER" -maxdepth 1 -type f \( \
        -name 'InWindow_*' -o \
        -name 'RAxML_*' -o \
        -name 'ReadNames_InWindow_*.csv.gz' \
      \) -delete || true
    rm -rf "$SUBFOLDER/phylo_results" "$SUBFOLDER/myoutput"* || true

    CONTAINER_ID=$(docker create -v "$SUBFOLDER":/work -w /work "$DOCKER_IMAGE" tail -f /dev/null)
    docker cp "$DEP_DIR/." "$CONTAINER_ID":/
    echo ">>> Dependencies copied into $CONTAINER_ID"
    docker start "$CONTAINER_ID" >/dev/null

    docker exec "$CONTAINER_ID" bash -c "
      set -ex
      cd /work

      echo 'Cleaning inside container...'
      rm -rf phylo_results myoutput* ReadNames_InWindow_*.csv.gz InWindow_* RAxML_* || true
      mkdir -p Phyloscanner_Input phylo_results

      # ------------------------------------------------
      # Patch phyloscanner_make_trees.py correctly
      # ------------------------------------------------
      echo '>>> Patching phyloscanner_make_trees.py safely...'
      PATCH_FILE=/tmp/phyloscanner_patch.py
      cat <<'PYEOF' > \$PATCH_FILE
import io, re, sys
path = '/phyloscanner/phyloscanner_make_trees.py'
txt = open(path).read().splitlines()
out = []
patched = False
for line in txt:
    if not patched and re.search(r'read\\.query_qualities = \\[106 for base in range\\(len\\(read\\.query_sequence\\)\\)\\]', line):
        indent = re.match(r'(\\s*)', line).group(1)
        out.append(f\"{indent}if read.query_sequence is None:\")
        out.append(f\"{indent}    continue\")
        out.append(line)
        patched = True
    else:
        out.append(line)
open(path, 'w').write('\\n'.join(out))
print('Patched successfully' if patched else 'Pattern not found', file=sys.stderr)
PYEOF
      python3 \$PATCH_FILE
      rm -f \$PATCH_FILE

      # Step 1: Build InputFileList.csv
      : > InputFileList.csv
      for i in results/bam/pacbio/*.bam; do
        RefFile=\"Phyloscanner_Input/$REF_FASTA\"
        ID=\$(basename \"\${i%.bam}\")
        echo \"\$i,\$RefFile,\$ID\" >> InputFileList.csv
      done
      cat InputFileList.csv

      cp \"/$REF_FASTA\" Phyloscanner_Input/

      /phyloscanner/phyloscanner_make_trees.py InputFileList.csv \
        --auto-window-params 1500,0,1,2100000 \
        --alignment-of-other-refs \"/$REF_FASTA\" \
        --pairwise-align-to AP017971.1 \
        --x-mafft2 \"mafft --thread 12 --quiet\" \
        --output-dir phylo_results

      /phyloscanner/phyloscanner_analyse_trees.R \
        phylo_results/RAxMLfiles/ myoutput s,20 \
        -og AP017971.1 -m g -amt -ct \
        -x \"^(source|sink).*\" \
        -v 1 -tfe raxml.bestTree --overwrite

      mkdir -p results
      cp -r phylo_results myoutput* results/
    "

    docker stop "$CONTAINER_ID" >/dev/null || true
    docker rm "$CONTAINER_ID" >/dev/null || true
    echo ">>> Finished $SUBFOLDER"
  fi
done
