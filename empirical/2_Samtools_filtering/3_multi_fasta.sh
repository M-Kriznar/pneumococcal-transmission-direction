#!/bin/bash

# Input directory with .fa files (first argument)
INPUT_DIR="$1"

# Output directory based on input folder + "_aligned"
OUT_DIR="${INPUT_DIR}_aligned"
mkdir -p "$OUT_DIR"

# Temporary concatenated fasta file
TEMP_FASTA="$OUT_DIR/all_sequences.fa"

echo "🧬 Concatenating input FASTA files from: $INPUT_DIR"
> "$TEMP_FASTA"  # clear or create empty file

for file in "$INPUT_DIR"/*.fa; do
  sample=$(basename "$file" .fa)
  echo ">$sample" >> "$TEMP_FASTA"
  grep -v "^>" "$file" >> "$TEMP_FASTA"
done

echo "✅ Found $(grep -c '^>' "$TEMP_FASTA") sequences."

# Reference fasta fixed path (quoted to handle spaces)
REF_FASTA="${2:-${REFERENCE_FASTA:?Pass reference FASTA as argument 2 or set REFERENCE_FASTA}}"

echo "🧬 Aligning sequences with Nextclade using reference fasta: $REF_FASTA"
nextclade run \
  --input-ref "$REF_FASTA" \
  --output-fasta "$OUT_DIR/alignment.fasta" \
  --output-all "$OUT_DIR" \
  "$TEMP_FASTA"

echo "🧹 Cleaning ambiguous bases..."
awk '{
  gsub(/[MRWSYKVHDB]/,"N")
  print
}' "$OUT_DIR/alignment.fasta" > "$OUT_DIR/alignment_cleaned.fasta"

echo "✅ Ambiguities replaced with N in $OUT_DIR/alignment_cleaned.fasta"
