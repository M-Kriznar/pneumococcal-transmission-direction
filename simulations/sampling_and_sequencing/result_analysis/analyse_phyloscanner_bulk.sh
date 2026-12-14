#!/bin/bash
set -Euo pipefail

# === Configuration ===
BASE_DIR="${BASE_DIR:?Set BASE_DIR to the input runs directory}"
DOCKER_IMAGE="dockerfile_phyloscanner:latest"
OUT_PREFIX="myoutput"
OUTGROUP="AP017971.1"
FAILED_LOG="$BASE_DIR/failed_runs.txt" 

# === Preflight: Ensure Docker is up ===
if ! docker info >/dev/null 2>&1; then
  echo "ERROR: Docker is not running or not reachable. Start Docker Desktop and retry."
  exit 1
fi

# Reset failed log
echo "# Failed runs (timestamp: $(date))" > "$FAILED_LOG"

# === Loop through each subfolder ===
for SUBFOLDER in "$BASE_DIR"/*; do
  [ -d "$SUBFOLDER" ] || continue
  NAME=$(basename "$SUBFOLDER")
  RESULTS_DIR="$SUBFOLDER/analysis_results"
  mkdir -p "$RESULTS_DIR"

  echo ">>> Scanning $SUBFOLDER"

  # --- Locate RAxML directory ---
  RAXML_DIR="$(find "$SUBFOLDER" -type d -name 'RAxMLfiles' -print -quit || true)"
  if [[ -z "$RAXML_DIR" ]]; then
    echo ">>> Skipping $SUBFOLDER (no 'RAxMLfiles' directory found)"
    continue
  fi

  # --- Count bestTree files ---
  TREE_COUNT="$(find "$RAXML_DIR" -type f -name '*.raxml.bestTree' | wc -l | tr -d ' ')"
  if [[ "$TREE_COUNT" -eq 0 ]]; then
    echo ">>> Skipping $SUBFOLDER (no .raxml.bestTree files)"
    continue
  fi

  TREE_DIR_REL="${RAXML_DIR#"$SUBFOLDER"/}"

  echo ">>> Processing $SUBFOLDER"
  echo "    Using tree dir: $RAXML_DIR (bestTree files: $TREE_COUNT)"

  # --- Create and start container ---
  CONTAINER_ID="$(docker create -v "$SUBFOLDER":/work -w /work "$DOCKER_IMAGE" tail -f /dev/null)"
  docker start "$CONTAINER_ID" >/dev/null

  # Record files before analysis
  docker exec "$CONTAINER_ID" bash -c "ls -1p | grep -v / || true" > before.txt

  echo ">>> Running phyloscanner_analyse_trees.R inside container..."
  
  # --- Run analysis (safe mode) ---
  set +e
  docker exec "$CONTAINER_ID" bash -c "
    set -ex
    # Maximize stack size
    ulimit -s unlimited
    # Clean up any lingering R/tmp data
    rm -rf /tmp/* ~/.RData || true
    # Run with clean R environment and max recursion
    Rscript --vanilla -e 'options(expressions=500000); Sys.setenv(R_CStackLimit=0);' >/dev/null 2>&1 || true
    # Execute analysis
    Rscript --vanilla /phyloscanner/phyloscanner_analyse_trees.R \
      \"$TREE_DIR_REL\" \"$OUT_PREFIX\" s,20 \
      -og \"$OUTGROUP\" -m g -amt -ct \
      -v 1 -tfe raxml.bestTree --overwrite
  " >"$RESULTS_DIR/run_log.txt" 2>&1
  EXIT_CODE=$?
  set -e

  # --- Record files after analysis ---
  docker exec "$CONTAINER_ID" bash -c "ls -1p | grep -v / || true" > after.txt
  NEW_FILES=$(comm -13 before.txt after.txt || true)

  # --- Copy outputs (even partial ones) ---
  if [[ -n "$NEW_FILES" ]]; then
    echo ">>> Copying new/updated files..."
    for f in $NEW_FILES; do
      docker cp "$CONTAINER_ID":/work/"$f" "$RESULTS_DIR"/ 2>/dev/null || true
    done
  else
    echo ">>> No new files detected in $SUBFOLDER"
  fi

  # --- Cleanup container ---
  rm -f before.txt after.txt
  docker stop "$CONTAINER_ID" >/dev/null || true
  docker rm "$CONTAINER_ID" >/dev/null || true

  # --- Handle success or failure ---
  if [[ "$EXIT_CODE" -ne 0 ]]; then
    echo ">>> ⚠️  Analysis failed for $SUBFOLDER (exit code $EXIT_CODE)"
    echo "$SUBFOLDER (exit code $EXIT_CODE)" >> "$FAILED_LOG"
    echo ">>> See $RESULTS_DIR/run_log.txt for details"
    echo ">>> Skipping to next folder..."
    echo
    continue
  fi

  echo ">>> ✅ Finished $SUBFOLDER → results in $RESULTS_DIR"
  echo
  sleep 2
done

echo "=== All runs complete ==="
echo "Failed runs (if any) listed in: $FAILED_LOG"
