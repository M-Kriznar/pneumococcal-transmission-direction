#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 /path/to/validated/best_case_mu_sweep_symmetric_v4" >&2
  exit 2
fi

PARENT="$1"
REF="$PARENT/reference.fasta"
HERE="$(cd "$(dirname "$0")" && pwd)"
RUNS="$HERE/runs"
BASE="$HERE/_base_v4"

[[ -f "$REF" ]] || { echo "Missing reference: $REF" >&2; exit 1; }
command -v minimap2 >/dev/null || { echo "minimap2 not found" >&2; exit 1; }
command -v samtools >/dev/null || { echo "samtools not found" >&2; exit 1; }

mkdir -p "$RUNS" "$BASE"

map_audit_cleanup () {
  local d="$1"
  local label="$2"

  echo "===== MAP $label ====="
  for h in source sink; do
    minimap2 -ax map-pb -t 8 "$d/reference.fasta" "$d/${h}.fastq" \
      | samtools sort -@ 4 -o "$d/${h}.bam"
    samtools index "$d/${h}.bam"
  done

  for h in source sink; do
    local total sec supp unm
    total=$(samtools view -c "$d/${h}.bam")
    sec=$(samtools view -c -f 256 "$d/${h}.bam")
    supp=$(samtools view -c -f 2048 "$d/${h}.bam")
    unm=$(samtools view -c -f 4 "$d/${h}.bam")
    printf '%s total=%s secondary=%s supplementary=%s unmapped=%s\n' \
      "$h" "$total" "$sec" "$supp" "$unm"

    [[ "$total" -gt 0 && "$sec" == 0 && "$supp" == 0 && "$unm" == 0 ]] \
      || { echo "BAM audit failed: $label $h; FASTQs retained" >&2; exit 1; }

    [[ -s "$d/${h}.bam" && -s "$d/${h}.bam.bai" ]] \
      || { echo "Missing/empty BAM or BAI: $label $h; FASTQs retained" >&2; exit 1; }
  done

  rm -f "$d/source.fastq" "$d/sink.fastq"
  echo "FASTQs removed after successful BAM/BAI audit: $label"
}

for seed in {1034..1043}; do
  echo "===== BUILD BASE SEED $seed ====="
  b="$BASE/seed_${seed}/sweep_output"
  rm -rf "$BASE/seed_${seed}"
  mkdir -p "$BASE/seed_${seed}"

  # Preserve the validated v4 RNG indexing:
  # 1x=ci0, 10x=ci1, 100x=ci2, 1000x=ci3.
  python3 "$HERE/scripts/best_case_mu_sweep_symmetric_v4_original.py" \
    --reference "$REF" \
    --outdir "$b" \
    --multipliers "1,10,100,1000" \
    --seed "$seed"

  # 100x is deliberately not rebuilt: the existing replicated 100x row is authoritative.
  for mult in 1 10 1000; do
    echo "===== BUILD ${mult}x SEED $seed ====="
    muroot="$RUNS/mu_${mult}x"

    python3 "$HERE/scripts/build_four_conditions.py" \
      --base-sweep "$b" \
      --reference "$REF" \
      --outroot "$muroot" \
      --seed "$seed" \
      --multiplier "$mult"

    for c in BN1 BN5 T99 CA_32v32_DAY0; do
      d="$muroot/$c/seed_$seed"
      map_audit_cleanup "$d" "mu_${mult}x $c seed_$seed"
    done
  done

  # All three new mutation rows for this seed now have audited BAM+BAI files.
  rm -rf "$BASE/seed_${seed}"
  echo "Removed temporary base simulation for seed $seed"
done

rmdir "$BASE" 2>/dev/null || true

echo "DONE: built, mapped, audited and FASTQ-cleaned 120 new runs under $RUNS"
echo "Existing 100x results were not regenerated."
