#!/bin/bash

IN_DIR="$1"
REFERENCE="$2"
OUT_DIR="${IN_DIR}_consensus_filtered"
mkdir -p "$OUT_DIR"

for bam in "$IN_DIR"/*.bam; do
    sample=$(basename "$bam" .bam)
    echo "Processing $sample..."

    # Step 1: Generate pileup and call variants
    bcftools mpileup -Ou -f "$REFERENCE" "$bam" | \
    bcftools call -mv -Ou | \
    bcftools filter -e 'QUAL<30 || DP<10' -Oz -o "$OUT_DIR/${sample}.vcf.gz"

    bcftools index "$OUT_DIR/${sample}.vcf.gz"

    # Step 2: Mask low-coverage regions (<10x) into BED file
    samtools depth -a "$bam" | awk '$3 < 10 {print $1"\t"$2-1"\t"$2}' > "$OUT_DIR/${sample}_lowcov.bed"

    # Step 3: Create masked consensus
    cat "$REFERENCE" | bcftools consensus -m "$OUT_DIR/${sample}_lowcov.bed" "$OUT_DIR/${sample}.vcf.gz" > "$OUT_DIR/${sample}.fa"
done
