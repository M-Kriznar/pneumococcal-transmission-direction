#!/bin/bash
set -euo pipefail

BASE_DIR="bulk_runs"
INPUTS_DIR="$BASE_DIR/Inputs"

# Make Inputs folder if it doesn't exist
mkdir -p "$INPUTS_DIR"

# Loop through subfolders of bulk_runs
for SAMPLE_DIR in "$BASE_DIR"/*/; do
    SAMPLE_NAME=$(basename "$SAMPLE_DIR")

    RESULTS_DIR="$SAMPLE_DIR/results"
    ILLUMINA_DIR="$RESULTS_DIR/bam/Illumina"
    PHYLO_DIR="$ILLUMINA_DIR/Phyloscanner_Input"

    # Skip if results/Illumina doesn't exist
    if [ ! -d "$ILLUMINA_DIR" ]; then
        echo "Skipping $SAMPLE_NAME: no Illumina directory"
        continue
    fi

    # Make Phyloscanner_Input if missing
    mkdir -p "$PHYLO_DIR"

    # Copy .bam and .bai into Phyloscanner_Input
    shopt -s nullglob
    for f in "$ILLUMINA_DIR"/*.bam "$ILLUMINA_DIR"/*.bai; do
        cp "$f" "$PHYLO_DIR/"
    done
    shopt -u nullglob

    # Create matching subfolder in Inputs
    DEST_DIR="$INPUTS_DIR/$SAMPLE_NAME"
    mkdir -p "$DEST_DIR"

    # Move Phyloscanner_Input into Inputs/<SAMPLE_NAME>
    mv "$PHYLO_DIR" "$DEST_DIR/"

    echo "Processed $SAMPLE_NAME"
done