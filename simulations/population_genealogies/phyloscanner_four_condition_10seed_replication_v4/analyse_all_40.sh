#!/bin/bash
set -euo pipefail

ROOT="${RUN_ROOT:?Set RUN_ROOT to the 100x runs directory}"
R_SCRIPT="${PHYLOSCANNER_DIR:?Set PHYLOSCANNER_DIR}/phyloscanner_analyse_trees.R"

CONDS=(BN1 BN5 T99 CA_32v32_DAY0)

for c in "${CONDS[@]}"; do
    for seed in {1034..1043}; do

        d="${ROOT}/${c}/seed_${seed}"

        echo
        echo "============================================================"
        echo "Analysing ${c} seed ${seed}"
        echo "============================================================"

        Rscript "$R_SCRIPT" \
          "$d/phylo_results/RAxMLfiles/InWindow_" \
          "${c}_seed_${seed}" \
          "s,20" \
          -og AP017971.1 \
          -m g \
          -amt \
          -v 1 \
          -ow \
          -tfe .raxml.bestTree

    done
done
