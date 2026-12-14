#!/bin/bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
PARENT="${1:?usage: $0 /path/to/validated/best_case_mu_sweep_symmetric_v4}"
OUT="$HERE/runs"
rm -rf "$OUT"
mkdir -p "$OUT"
python3 "$HERE/scripts/generate_bottleneck_family.py" --parent "$PARENT" --outroot "$OUT"
python3 "$HERE/scripts/generate_common_ancestor_family.py" --parent "$PARENT" --outroot "$OUT"
echo
echo "Built 7 conditions under $OUT"
echo "Next: $HERE/map_locally.sh $OUT"
