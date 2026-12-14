#!/bin/bash
set -Euo pipefail

BASE_DIR="${BASE_DIR:?Set BASE_DIR to the input runs directory}"
DOCKER_IMAGE="dockerfile_phyloscanner:latest"
OUT_PREFIX="myoutput"
OUTGROUP="AP017971.1"
FAILED_LOG="$BASE_DIR/failed_runs.txt"

# Pruning thresholds
PRUNE_MAX_DEPTH=3
PRUNE_MIN_DIST="1e-5"

# Sampling proportion (0.0–1.0). 1.0 means use all pruned trees.
# Use: PROPORTION=0.25 ./analyse_phyloscanner_bulk.sh
PROPORTION="${PROPORTION:-1.0}"

# --- Preflight: ensure Docker is up ---
if ! docker info >/dev/null 2>&1; then
  echo "ERROR: Docker is not running or not reachable. Start Docker Desktop and retry."
  exit 1
fi

# Start fresh log
echo "# Failed runs (timestamp: $(date))" > "$FAILED_LOG"

for SUBFOLDER in "$BASE_DIR"/*; do
  [ -d "$SUBFOLDER" ] || continue
  NAME=$(basename "$SUBFOLDER")
  RESULTS_DIR="$SUBFOLDER/analysis_results"
  mkdir -p "$RESULTS_DIR"

  echo ">>> Scanning $SUBFOLDER"

  # Find RAxMLfiles folder
  RAXML_DIR="$(find "$SUBFOLDER" -type d -name 'RAxMLfiles' -print -quit || true)"
  if [[ -z "$RAXML_DIR" ]]; then
    echo ">>> Skipping $SUBFOLDER (no 'RAxMLfiles' directory found)"
    continue
  fi

  # Count .raxml.bestTree files
  TREE_COUNT="$(find "$RAXML_DIR" -type f -name '*.raxml.bestTree' | wc -l | tr -d ' ')"
  if [[ "$TREE_COUNT" -eq 0 ]]; then
    echo ">>> Skipping $SUBFOLDER (no .raxml.bestTree files in RAxMLfiles)"
    continue
  fi

  TREE_DIR_REL="${RAXML_DIR#"$SUBFOLDER"/}"

  echo ">>> Processing $SUBFOLDER"
  echo "    Using tree dir: $RAXML_DIR  (bestTree files: $TREE_COUNT)"

  # === PRUNING STEP ===
  echo ">>> Pruning trees for $NAME ..."
  PRUNED_DIR="$SUBFOLDER/PrunedRAxMLfiles"
  mkdir -p "$PRUNED_DIR"

  export RAXML_DIR PRUNED_DIR PRUNE_MAX_DEPTH PRUNE_MIN_DIST OUTGROUP

  python3 - <<'PY'
import os
from ete3 import Tree
try:
    from ete3.coretype.tree import TreeError
except ImportError:
    class TreeError(Exception): pass

SRC, SNK = "source_read_", "sink_read_"
RAXML_DIR = os.environ["RAXML_DIR"]
PRUNED_DIR = os.environ["PRUNED_DIR"]
OUTGROUP = os.environ.get("OUTGROUP", "")
MAX_DEPTH = int(os.environ.get("PRUNE_MAX_DEPTH", "3"))
MIN_DIST = float(os.environ.get("PRUNE_MIN_DIST", "1e-5"))

os.makedirs(PRUNED_DIR, exist_ok=True)
tree_files = sorted([f for f in os.listdir(RAXML_DIR) if f.endswith(".raxml.bestTree")])
total_trees = len(tree_files)

summary_path = os.path.join(PRUNED_DIR, "filter_summary.tsv")
with open(summary_path, "w") as sf:
    sf.write("File\tSrcTips\tSinkTips\tTotalTips\tTotalPosEdges\tDecision\tTipsRemoved\tRemovedSubtrees\tCollapsedNearRoot\n")

    kept = pruned = dropped = 0
    total_removed_tips = 0

    for idx, fname in enumerate(tree_files, start=1):
        fpath = os.path.join(RAXML_DIR, fname)
        try:
            t = Tree(fpath, format=1)
        except Exception:
            sf.write(f"{fname}\tNA\tNA\tNA\tNA\tPARSE_FAIL\t0\t0\t0\n")
            dropped += 1
            continue

        # Detach outgroup (protect it from pruning)
        outgroup_leaf = None
        for leaf in t.get_leaves():
            if OUTGROUP and OUTGROUP in leaf.name:
                outgroup_leaf = leaf
                break
        if outgroup_leaf:
            outgroup_leaf.detach()

        all_tips = [l.name for l in t.get_leaves()]
        orig_src = sum(SRC in x for x in all_tips)
        orig_snk = sum(SNK in x for x in all_tips)
        orig_total = len(all_tips)

        if orig_src == 0 or orig_snk == 0:
            sf.write(f"{fname}\t{orig_src}\t{orig_snk}\t{orig_total}\t0\tDROP_NO_BOTH\t0\t0\t0\n")
            dropped += 1
            continue

        removed_subtrees = collapsed_root = 0

        # Host-aware pruning
        for node in list(t.traverse("postorder")):
            node_leaves = [l.name for l in node.get_leaves()]
            node_has_src = any(SRC in x for x in node_leaves)
            node_has_snk = any(SNK in x for x in node_leaves)
            if not (node_has_src and node_has_snk):
                continue
            for child in list(node.children):
                child_leaves = [l.name for l in child.get_leaves()]
                child_has_src = any(SRC in x for x in child_leaves)
                child_has_snk = any(SNK in x for x in child_leaves)
                if child_has_src ^ child_has_snk:
                    remaining_has_src = node_has_src and (not child_has_src or any(SRC in x for x in node_leaves if x not in child_leaves))
                    remaining_has_snk = node_has_snk and (not child_has_snk or any(SNK in x for x in node_leaves if x not in child_leaves))
                    if remaining_has_src and remaining_has_snk:
                        child.detach()
                        removed_subtrees += 1

        # Structural pruning near root
        root = t.get_tree_root()
        for node in list(t.traverse("preorder")):
            try:
                depth = node.get_distance(root)
            except TreeError:
                continue
            if depth <= MAX_DEPTH and len(node.children) > 2:
                short_children = [c for c in node.children if (c.dist is not None and c.dist < MIN_DIST)]
                if len(short_children) > 1:
                    short_children.sort(key=lambda c: (c.dist if c.dist is not None else 0.0), reverse=True)
                    for c in short_children[1:]:
                        c.detach()
                        collapsed_root += 1

        for child in list(root.children):
            if child.is_leaf() and (child.dist is not None and child.dist < MIN_DIST):
                child.detach()
                collapsed_root += 1

        tips2 = [l.name for l in t.get_leaves()]
        src2 = sum(SRC in x for x in tips2)
        snk2 = sum(SNK in x for x in tips2)
        total2 = len(tips2)
        pos_edges2 = sum(1 for n in t.traverse() if (n.dist is not None and n.dist > 1e-8))
        tips_removed = orig_total - total2
        total_removed_tips += max(0, tips_removed)

        if total2 <= 3 or src2 == 0 or snk2 == 0 or pos_edges2 < 5:
            decision = "DROP"
            dropped += 1
        else:
            decision = "KEEP_PRUNED"
            if outgroup_leaf:
                t.get_tree_root().add_child(outgroup_leaf, dist=MIN_DIST)
            t.write(outfile=os.path.join(PRUNED_DIR, fname))
            kept += 1
            pruned += 1

        sf.write(f"{fname}\t{src2}\t{snk2}\t{total2}\t{pos_edges2}\t{decision}\t{max(0,tips_removed)}\t{removed_subtrees}\t{collapsed_root}\n")

        if idx % 500 == 0 or idx == total_trees:
            print(f"    Processed {idx}/{total_trees} — kept={kept}, pruned={pruned}, dropped={dropped}")

avg_removed = round(total_removed_tips / total_trees, 2) if total_trees else 0
print(f">>> Pruning complete: kept={kept}, pruned={pruned}, dropped={dropped}, avg_tips_removed={avg_removed}")
PY

  # Check pruned count
  KEPT_COUNT=$(find "$PRUNED_DIR" -type f -name '*.raxml.bestTree' | wc -l)
  if [[ "$KEPT_COUNT" -eq 0 ]]; then
    echo ">>> ⚠️  No pruned trees created for $NAME, skipping Phyloscanner"
    continue
  fi

  # === SAMPLING LAYER (minimal change) ===
  TREE_DIR_FOR_RUN="PrunedRAxMLfiles"
  if python3 - <<PY2
p = float("$PROPORTION")
print("OK" if 0.0 < p < 0.999999 else "ALL")
PY2
  then
    # Use subset
    SAMPLE_DIR="$SUBFOLDER/PrunedRAxMLfiles_sampled"
    rm -rf "$SAMPLE_DIR"
    mkdir -p "$SAMPLE_DIR"
    SAMPLE_N=$(python3 - <<PY3
import math
p=float("$PROPORTION"); n=int("$KEPT_COUNT")
print(max(1, math.ceil(p*n)))
PY3
)
    echo ">>> Sampling $SAMPLE_N of $KEPT_COUNT pruned trees (PROPORTION=$PROPORTION)"
    # random subset (shuf fallback via sort -R if needed)
    if command -v shuf >/dev/null 2>&1; then
      find "$PRUNED_DIR" -type f -name '*.raxml.bestTree' | shuf -n "$SAMPLE_N" | xargs -I{} cp "{}" "$SAMPLE_DIR/"
    else
      find "$PRUNED_DIR" -type f -name '*.raxml.bestTree' | sort -R | head -n "$SAMPLE_N" | xargs -I{} cp "{}" "$SAMPLE_DIR/"
    fi
    TREE_DIR_FOR_RUN="PrunedRAxMLfiles_sampled"
  else
    echo ">>> Using all pruned trees (PROPORTION=$PROPORTION)"
  fi

  echo ">>> Running phyloscanner..."
  # === PHYLOSCANNER ===
  CONTAINER_ID="$(docker create -v "$SUBFOLDER":/work -w /work "$DOCKER_IMAGE" tail -f /dev/null)"
  docker start "$CONTAINER_ID" >/dev/null

  docker exec "$CONTAINER_ID" bash -c "ls -1p | grep -v / || true" > before.txt

  # Run analysis (allow failures)
  set +e
  docker exec "$CONTAINER_ID" bash -c "
    set -ex
    ulimit -s unlimited
    if [ -x /phyloscanner/phyloscanner_analyse_trees.R ]; then
      /phyloscanner/phyloscanner_analyse_trees.R \
        '$TREE_DIR_FOR_RUN' '$OUT_PREFIX' s,20 \
        -og '$OUTGROUP' -m g -amt -ct \
        -v 1 -tfe raxml.bestTree --overwrite
    else
      echo 'ERROR: /phyloscanner/phyloscanner_analyse_trees.R not found or not executable' >&2
      exit 1
    fi
  " >"$RESULTS_DIR/run_log.txt" 2>&1
  EXIT_CODE=$?
  set -e

  docker exec "$CONTAINER_ID" bash -c "ls -1p | grep -v / || true" > after.txt
  NEW_FILES=$(comm -13 before.txt after.txt || true)

  if [[ -n "$NEW_FILES" ]]; then
    echo ">>> Copying result files..."
    for f in $NEW_FILES; do
      docker cp "$CONTAINER_ID":/work/"$f" "$RESULTS_DIR"/ 2>/dev/null || true
    done
  fi

  rm -f before.txt after.txt
  docker stop "$CONTAINER_ID" >/dev/null || true
  docker rm "$CONTAINER_ID" >/dev/null || true

  if [[ "$EXIT_CODE" -ne 0 ]]; then
    echo ">>> ⚠️  Run failed for $SUBFOLDER (exit code $EXIT_CODE)"
    echo "$SUBFOLDER (exit code $EXIT_CODE)" >> "$FAILED_LOG"
    echo ">>> See $RESULTS_DIR/run_log.txt for details"
    echo ">>> Skipping to next folder..."
    echo
    continue
  fi

  echo ">>> ✅ Finished $SUBFOLDER → results in $RESULTS_DIR"
  echo
done

echo "=== All runs complete ==="
echo "Failed runs (if any) listed in: $FAILED_LOG"
