#!/bin/bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
PARENT="${1:?usage: $0 /path/to/validated/best_case_mu_sweep_symmetric_v4}"
REF="$PARENT/reference.fasta"
EXISTING100="$PARENT/sweep_output/mu_100x"
OUT="$HERE/runs"
mkdir -p "$OUT"

[[ -f "$REF" ]] || { echo "Missing existing reference: $REF" >&2; exit 1; }
[[ -d "$EXISTING100/source_day30" && -d "$EXISTING100/sink_day30" ]] || { echo "Missing existing v4 mu_100x genomes: $EXISTING100" >&2; exit 1; }

# 1) Generate SHALLOW with the actual v4 machinery, locked to 100x and split days 1/2.
TMP="$HERE/shallow_genomes"
rm -rf "$TMP"
python3 "$HERE/scripts/generate_shallow_from_v4.py" --reference "$REF" --outdir "$TMP"

# 2) SHALLOW reads: equal composition.
python3 "$HERE/scripts/generate_errorfree_mixtures.py" \
  --condition SHALLOW --genome-dir "$TMP/SHALLOW" --reference "$REF" \
  --outdir "$OUT/SHALLOW/seed_1034"

# 3) TURNOVER: exact existing validated v4 mu_100x genomes; only mixture changes.
python3 "$HERE/scripts/generate_errorfree_mixtures.py" \
  --condition TURNOVER --genome-dir "$EXISTING100" --reference "$REF" \
  --outdir "$OUT/TURNOVER/seed_1034"

# 4) SHALLOW_TURNOVER: exact same SHALLOW genomes; only mixture changes.
python3 "$HERE/scripts/generate_errorfree_mixtures.py" \
  --condition SHALLOW_TURNOVER --genome-dir "$TMP/SHALLOW" --reference "$REF" \
  --outdir "$OUT/SHALLOW_TURNOVER/seed_1034"

# Keep genome truth once, not duplicated into every run.
mkdir -p "$HERE/truth"
cp -R "$TMP/SHALLOW" "$HERE/truth/SHALLOW_genomes_100x"
cp "$TMP/summary.tsv" "$HERE/truth/SHALLOW_summary.tsv"
cp "$TMP/window_truth.tsv" "$HERE/truth/SHALLOW_window_truth.tsv"
cp "$TMP/transmission_event.tsv" "$HERE/truth/transmission_event.tsv"
cp "$TMP/fixed_genealogy.tsv" "$HERE/truth/SHALLOW_fixed_genealogy.tsv"
rm -rf "$TMP"

echo "Built SHALLOW, TURNOVER, SHALLOW_TURNOVER under $OUT"
echo "Next: $HERE/map_locally.sh $OUT"
