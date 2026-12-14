#!/bin/bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
PARENT="${1:?usage: $0 /path/to/validated/best_case_mu_sweep_symmetric_v4}"
REF="$PARENT/reference.fasta"
EXISTING100="$PARENT/sweep_output/mu_100x"
OUT="$HERE/runs"
mkdir -p "$OUT"

[[ -f "$REF" ]] || { echo "Missing existing reference: $REF" >&2; exit 1; }
[[ -d "$EXISTING100/source_day30" && -d "$EXISTING100/sink_day30" ]] || {
  echo "Missing existing validated v4 mu_100x genomes: $EXISTING100" >&2
  exit 1
}

# One new genome set: same validated SHALLOW derivative, split days 0.1/0.2.
TMP="$HERE/extreme_shallow_genomes"
rm -rf "$TMP"
python3 "$HERE/scripts/generate_extreme_shallow_from_v4.py" \
  --reference "$REF" \
  --outdir "$TMP"

# Exact existing validated mu_100x genomes; mixture only.
python3 "$HERE/scripts/generate_extreme_mixtures.py" \
  --condition T95 \
  --genome-dir "$EXISTING100" \
  --reference "$REF" \
  --outdir "$OUT/T95/seed_1034"

python3 "$HERE/scripts/generate_extreme_mixtures.py" \
  --condition T99 \
  --genome-dir "$EXISTING100" \
  --reference "$REF" \
  --outdir "$OUT/T99/seed_1034"

# Exact same EXTREME_SHALLOW genome set; mixture only differs.
python3 "$HERE/scripts/generate_extreme_mixtures.py" \
  --condition EXTREME_SHALLOW_T95 \
  --genome-dir "$TMP/EXTREME_SHALLOW" \
  --reference "$REF" \
  --outdir "$OUT/EXTREME_SHALLOW_T95/seed_1034"

python3 "$HERE/scripts/generate_extreme_mixtures.py" \
  --condition EXTREME_SHALLOW_T99 \
  --genome-dir "$TMP/EXTREME_SHALLOW" \
  --reference "$REF" \
  --outdir "$OUT/EXTREME_SHALLOW_T99/seed_1034"

mkdir -p "$HERE/truth"
rm -rf "$HERE/truth/EXTREME_SHALLOW_genomes_100x"
cp -R "$TMP/EXTREME_SHALLOW" "$HERE/truth/EXTREME_SHALLOW_genomes_100x"
cp "$TMP/summary.tsv" "$HERE/truth/EXTREME_SHALLOW_summary.tsv"
cp "$TMP/window_truth.tsv" "$HERE/truth/EXTREME_SHALLOW_window_truth.tsv"
cp "$TMP/transmission_event.tsv" "$HERE/truth/transmission_event.tsv"
cp "$TMP/fixed_genealogy.tsv" "$HERE/truth/EXTREME_SHALLOW_fixed_genealogy.tsv"
rm -rf "$TMP"

echo
echo "Built T95, T99, EXTREME_SHALLOW_T95, EXTREME_SHALLOW_T99 under $OUT"
echo "Next: $HERE/map_locally.sh $OUT"
