#!/bin/bash

# Usage: ./analyze_bams.sh /path/to/bam/files
BAM_DIR=$1
OUT_DIR="bam_analysis_output"
mkdir -p "$OUT_DIR"

SUMMARY="$OUT_DIR/bam_summary.csv"
echo "Sample,Total_Reads,Mapped_Reads,Mapping_Rate,Average_Coverage" > "$SUMMARY"

for BAM in "$BAM_DIR"/*.bam; do
    SAMPLE=$(basename "$BAM" .bam)
    echo "Processing $SAMPLE"

    FLAGSTAT="$OUT_DIR/${SAMPLE}_flagstat.txt"
    DEPTHFILE="$OUT_DIR/${SAMPLE}.depth.txt"

    samtools flagstat "$BAM" > "$FLAGSTAT"
    samtools depth -a "$BAM" > "$DEPTHFILE"

    TOTAL=$(grep "in total" "$FLAGSTAT" | awk '{print $1}')
    MAPPED=$(grep " mapped (" "$FLAGSTAT" | head -n1 | awk '{print $1}')
    MAP_RATE=$(grep " mapped (" "$FLAGSTAT" | head -n1 | awk -F '[()%]' '{print $2}')

    AVG_COV=$(awk '{sum+=$3} END {if (NR>0) print sum/NR; else print 0}' "$DEPTHFILE")

    echo "$SAMPLE,$TOTAL,$MAPPED,$MAP_RATE,$AVG_COV" >> "$SUMMARY"
done

echo "✅ Summary written to $SUMMARY"


