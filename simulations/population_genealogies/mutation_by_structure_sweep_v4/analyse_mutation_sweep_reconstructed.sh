#!/usr/bin/env bash
# Reconstructed from the recovered analyse_all_40.sh R invocation and the
# 120-run mutation-sweep directory layout. Not independently execution-tested.
set -euo pipefail
ROOT="${RUN_ROOT:?Set RUN_ROOT to the 120-run sweep runs directory}"
R_SCRIPT="${PHYLOSCANNER_DIR:?Set PHYLOSCANNER_DIR}/phyloscanner_analyse_trees.R"
for mu in 1 10 1000; do
  for c in BN1 BN5 T99 CA_32v32_DAY0; do
    for seed in {1034..1043}; do
      d="$ROOT/mu_${mu}x/$c/seed_${seed}"
      Rscript "$R_SCRIPT" "$d/phylo_results/RAxMLfiles/InWindow_" \
        "${c}_seed_${seed}" "s,20" -og AP017971.1 -m g -amt -v 1 -ow -tfe .raxml.bestTree
    done
  done
done
