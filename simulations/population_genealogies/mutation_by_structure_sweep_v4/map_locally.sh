#!/usr/bin/env bash
set -euo pipefail
ROOT="${1:-./runs}"
for c in BN1 BN5 T99 CA_32v32_DAY0; do
  for seed in {1034..1043}; do
    d="$ROOT/$c/seed_$seed"
    echo "===== MAP $c seed_$seed ====="
    for h in source sink; do
      minimap2 -ax map-pb -t 8 "$d/reference.fasta" "$d/${h}.fastq" | samtools sort -@ 4 -o "$d/${h}.bam"
      samtools index "$d/${h}.bam"
    done
    for h in source sink; do
      total=$(samtools view -c "$d/${h}.bam")
      sec=$(samtools view -c -f 256 "$d/${h}.bam")
      supp=$(samtools view -c -f 2048 "$d/${h}.bam")
      unm=$(samtools view -c -f 4 "$d/${h}.bam")
      printf '%s total=%s secondary=%s supplementary=%s unmapped=%s\n' "$h" "$total" "$sec" "$supp" "$unm"
      [[ "$sec" == 0 && "$supp" == 0 && "$unm" == 0 ]] || { echo "BAM audit failed: $c seed_$seed $h" >&2; exit 1; }
    done
  done
done
