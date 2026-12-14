#!/bin/bash
set -euo pipefail
ROOT="${1:?usage: $0 /path/to/phyloscanner_extreme_confounding_v4/runs}"

for c in T95 T99 EXTREME_SHALLOW_T95 EXTREME_SHALLOW_T99; do
  d="$ROOT/$c/seed_1034"
  echo "=== $c ==="

  for h in source sink; do
    minimap2 -ax map-pb -t 8 "$d/reference.fasta" "$d/${h}.fastq" \
      | samtools sort -@ 4 -o "$d/${h}.bam"
    samtools index "$d/${h}.bam"
  done

  for h in source sink; do
    printf '%s total=%s secondary=%s supplementary=%s unmapped=%s\n' "$h" \
      "$(samtools view -c "$d/${h}.bam")" \
      "$(samtools view -c -f 256 "$d/${h}.bam")" \
      "$(samtools view -c -f 2048 "$d/${h}.bam")" \
      "$(samtools view -c -f 4 "$d/${h}.bam")"
  done
done
