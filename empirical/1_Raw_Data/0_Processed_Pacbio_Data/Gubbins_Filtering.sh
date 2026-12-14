#!/bin/bash

set -euo pipefail

### CONFIG ###
REF="KK0981.fasta"
OUTDIR="./gubbins_output"
ALIGNMENT="all_aligned.fasta"
THREADS=4

mkdir -p "$OUTDIR"
cp "$REF" "$OUTDIR/"
cd "$OUTDIR"

echo "📍 Step 1: Generate consensus sequences from BAMs..."

for BAM in ../*_aligned.bam; do
    SAMPLE=$(basename "$BAM" _aligned.bam)
    echo "  ↪ Processing $SAMPLE..."

    samtools mpileup -aa -A -d 1000000 -B -Q 0 -f "$REF" "$BAM" | \
    bcftools call -c -Ov | \
    bcftools consensus -f "$REF" > "${SAMPLE}.fa"
done

echo "📍 Step 2: Concatenate all sequences into a single FASTA alignment..."

cat *.fa > "$ALIGNMENT"

echo "✅ Alignment complete: $ALIGNMENT"

echo "📍 Step 3: Run Gubbins..."
run_gubbins.py --prefix gubbins_result "$ALIGNMENT" --threads "$THREADS"

echo "✅ Gubbins run finished"

echo "📍 Step 4: Mask recombination regions on the reference..."

awk '$3 == "recombination" {print $1"\t"$4-1"\t"$5}' gubbins_result.recombination_predictions.gff > recomb.bed

bedtools maskfasta -fi "$REF" -bed recomb.bed -fo Reference_KK0981_masked.fa

echo "✅ Masked reference saved to: $OUTDIR/Reference_KK0981_masked.fa"
