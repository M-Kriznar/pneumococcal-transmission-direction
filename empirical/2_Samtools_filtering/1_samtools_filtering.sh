#!/bin/bash
# Usage: ./step1_filter_bams.sh /path/to/bam_dir

set -e

IN_DIR="$1"
OUT_DIR="${IN_DIR%/}_filtered"
mkdir -p "$OUT_DIR"

for bam in "$IN_DIR"/*.bam; do
    sample=$(basename "$bam" .bam)
    echo "Filtering $sample..."
    samtools view -q 30 -F 0x904 -b "$bam" > "$OUT_DIR/${sample}_filtered.bam"
    samtools index "$OUT_DIR/${sample}_filtered.bam"
done

echo "Filtered BAMs saved to $OUT_DIR"
