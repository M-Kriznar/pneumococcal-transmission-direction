#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 1 ]]; then echo "Usage: $0 /path/to/validated/best_case_mu_sweep_symmetric_v4" >&2; exit 2; fi
PARENT="$1"; REF="$PARENT/reference.fasta"; HERE="$(cd "$(dirname "$0")" && pwd)"; RUNS="$HERE/runs"; BASE="$HERE/_base_v4"
[[ -f "$REF" ]] || { echo "Missing reference: $REF" >&2; exit 1; }
mkdir -p "$RUNS" "$BASE"
for seed in {1034..1043}; do
  echo "===== BUILD SEED $seed ====="
  b="$BASE/seed_${seed}/sweep_output"
  rm -rf "$BASE/seed_${seed}"
  mkdir -p "$BASE/seed_${seed}"
  # Keep 1x and 10x before 100x so mu_100x remains condition index ci=2,
  # exactly matching the validated v4 RNG scheme used for seed 1034.
  python3 "$HERE/scripts/best_case_mu_sweep_symmetric_v4_original.py" \
    --reference "$REF" --outdir "$b" --multipliers "1,10,100" --seed "$seed"
  python3 "$HERE/scripts/build_four_conditions.py" \
    --base-sweep "$b" --reference "$REF" --outroot "$RUNS" --seed "$seed"
done
echo "Built BN1, BN5, T99, CA_32v32_DAY0 for seeds 1034..1043 under $RUNS"
