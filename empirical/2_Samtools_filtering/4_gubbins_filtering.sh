#!/bin/bash
set -euo pipefail

# Debugging setup
exec 3>&1  # Save original stdout
exec > >(tee -a debug.log) 2>&1  # Log everything

echo "=== DEBUG MODE ==="
echo "Script started at $(date)"
echo "Input directory: $1"

# --------------------------------------------------
# 1. Input Validation (With Full Error Reporting)
# --------------------------------------------------
INPUT_DIR="$1"
ALIGNMENT="${INPUT_DIR}/alignment.fasta"
REFERENCE_FASTA="${2:-${REFERENCE_FASTA:?Pass reference FASTA as argument 2 or set REFERENCE_FASTA}}"

echo -e "\n[1/5] Validating input..."
if [[ ! -d "$INPUT_DIR" ]]; then
    echo "ERROR: Input directory does not exist" >&3
    exit 1
fi

if [[ ! -f "$ALIGNMENT" ]]; then
    echo "ERROR: alignment.fasta not found. Contents of ${INPUT_DIR}:" >&3
    ls -lh "$INPUT_DIR" >&3
    exit 1
fi

if [[ ! -f "$REFERENCE_FASTA" ]]; then
    echo "ERROR: Reference fasta (KK0981.fasta) not found at ${REFERENCE_FASTA}" >&3
    exit 1
fi

# --------------------------------------------------
# 2. Cleaning (With Dry Run Test)
# --------------------------------------------------
echo -e "\n[2/5] Testing FASTA cleaning..."
CLEANED="${INPUT_DIR}/cleaned_alignment.fasta"

# Dry run first 3 sequences
echo "Testing with first 3 sequences..."
awk '/^>/ {if(++c==4) exit; print; next} {if(c>0 && c<4) print}' "$ALIGNMENT" > test.fasta
awk '{
    if(/^>/) print; 
    else {
        seq=toupper($0); 
        gsub(/[KMRSWY]/,"N",seq); 
        print seq
    }
}' test.fasta > test_cleaned.fasta

if [[ ! -s test_cleaned.fasta ]]; then
    echo "ERROR: Cleaning failed on test data" >&3
    exit 1
fi

# Full cleaning
echo "Cleaning full alignment..."
awk '{
    if(/^>/) print; 
    else {
        seq=toupper($0); 
        gsub(/[KMRSWY]/,"N",seq); 
        print seq
    }
}' "$ALIGNMENT" > "$CLEANED"

# --------------------------------------------------
# 3. Gubbins Execution (Optimized for Pneumococcus)
# --------------------------------------------------
echo -e "\n[3/5] Running Gubbins with pneumococcus-optimized parameters..."
GUBBINS_DIR="${INPUT_DIR}_gubbins"
mkdir -p "$GUBBINS_DIR"

# Parameters for closely related pneumococcal sequences
PARAMS=(
    "--prefix" "${GUBBINS_DIR}/output"
    "--threads" "4"                       # Parallel processing
    "--verbose"                           # Detailed logs
    "$CLEANED"
)

echo "Testing Gubbins availability..."
if ! run_gubbins.py --help >/dev/null; then
    echo "ERROR: Gubbins is not in PATH" >&3
    exit 1
fi

echo "Executing command:"
printf "%s " run_gubbins.py "${PARAMS[@]}"
echo

# Run Gubbins
if ! run_gubbins.py "${PARAMS[@]}" > "${GUBBINS_DIR}/stdout.log" 2> "${GUBBINS_DIR}/stderr.log"; then
    echo "ERROR: Gubbins failed. Last 10 lines of stderr:" >&3
    tail -n 10 "${GUBBINS_DIR}/stderr.log" >&3
    echo "Full logs available in ${GUBBINS_DIR}" >&3
    exit 1
fi

# Verify output
if [[ ! -f "${GUBBINS_DIR}/output.recombination_predictions.gff" ]]; then
    echo "ERROR: Missing Gubbins GFF output" >&3
    exit 1
fi

# --------------------------------------------------
# 4. Mask Recombinant Regions in Reference Genome
# --------------------------------------------------
echo -e "\n[4/5] Masking recombinant regions in reference genome..."
MASKED_REFERENCE="${REFERENCE_FASTA%.fasta}_masked.fasta"

# Convert GFF to BED (for bedtools)
echo "Converting GFF to BED format..."
awk 'BEGIN{OFS="\t"} $3=="recombination" {print $1, $4-1, $5}' \
    "${GUBBINS_DIR}/output.recombination_predictions.gff" > \
    "${GUBBINS_DIR}/recombinant_regions.bed"

# Mask reference using bedtools
if ! bedtools maskfasta -fi "$REFERENCE_FASTA" \
    -bed "${GUBBINS_DIR}/recombinant_regions.bed" \
    -fo "$MASKED_REFERENCE" \
    -mc "N"; then
    echo "ERROR: bedtools maskfasta failed" >&3
    exit 1
fi

# Verify masked output
if [[ ! -f "$MASKED_REFERENCE" ]]; then
    echo "ERROR: Masked reference not created" >&3
    exit 1
fi

# --------------------------------------------------
# 5. Final Checks
# --------------------------------------------------
echo -e "\n[5/5] Validating outputs..."
echo "Gubbins output directory: ${GUBBINS_DIR}" >&3
echo "Masked reference created: ${MASKED_REFERENCE}" >&3

# Count masked regions
MASK_COUNT=$(grep -o "N" "$MASKED_REFERENCE" | wc -l | awk '{print $1}')
echo "Total masked bases (N's) in reference: $MASK_COUNT" >&3

echo "=== SUCCESS ===" >&3
