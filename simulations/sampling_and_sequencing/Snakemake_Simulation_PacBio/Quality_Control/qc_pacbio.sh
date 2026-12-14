#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."   # go to project root

# -------------------------------
# CONFIGURATION
# -------------------------------
IMAGE="pneumosim"
QC_DIR="Quality_Control/qc"
BULK_DIR="bulk_runs"
REF="reference.fasta"

mkdir -p "$QC_DIR"

echo ">>> Using image: $IMAGE"
echo ">>> QC results will be saved to: $QC_DIR"
echo

# Rebuild summary file
SUMMARY_FILE="$QC_DIR/ALL_QC_summary.tsv"
echo -e "Run\tSample\tTotalReads\tMappedReads\tMeanReadLen\tMeanDepth\tMismatchRate\tInsRate\tDelRate\tAvgMAPQ" > "$SUMMARY_FILE"

# -------------------------------
# MAIN QC LOOP
# -------------------------------
for BAM in $(find "$BULK_DIR" -type f -path "*/results/bam/pacbio/*.bam" | sort); do
    RUN=$(echo "$BAM" | sed -E 's#.*/(T[0-9]+_RL[0-9]+_COV[0-9]+)/.*#\1#')
    SAMPLE=$(basename "$BAM" .bam)
    OUT_PREFIX="$QC_DIR/${RUN}_${SAMPLE}"

    echo ">>> QC: $BAM -> $OUT_PREFIX"

    docker run --rm \
        -u "$(id -u):$(id -g)" \
        -v "$(pwd)":/workspace \
        -w /workspace \
        "$IMAGE" bash -c "
            set -e
            samtools stats $BAM > ${OUT_PREFIX}.stats.txt
            samtools depth -a $BAM > ${OUT_PREFIX}.depth.txt
            awk '{sum+=\$3; n++} END{if(n>0) print sum/n; else print 0}' ${OUT_PREFIX}.depth.txt > ${OUT_PREFIX}.mean_depth.txt
        "

    # Extract core metrics
    TOTAL_READS=$(grep '^SN' ${OUT_PREFIX}.stats.txt | grep 'raw total sequences:' | awk '{print $4}' || echo 0)
    MAPPED_READS=$(grep '^SN' ${OUT_PREFIX}.stats.txt | grep 'reads mapped:' | awk '{print $4}' || echo 0)
    MEAN_READLEN=$(grep '^SN' ${OUT_PREFIX}.stats.txt | grep 'average length:' | awk '{print $4}' || echo 0)
    MISMATCH_RATE=$(grep '^SN' ${OUT_PREFIX}.stats.txt | grep 'mismatches per base:' | awk '{print $5}' || echo 0)
    INS_RATE=$(grep '^SN' ${OUT_PREFIX}.stats.txt | grep 'insertions per base:' | awk '{print $5}' || echo 0)
    DEL_RATE=$(grep '^SN' ${OUT_PREFIX}.stats.txt | grep 'deletions per base:' | awk '{print $5}' || echo 0)
    AVG_MAPQ=$(grep '^SN' ${OUT_PREFIX}.stats.txt | grep 'average quality:' | awk '{print $4}' || echo 0)
    MEAN_DEPTH=$(cat ${OUT_PREFIX}.mean_depth.txt || echo 0)

    echo -e "${RUN}\t${SAMPLE}\t${TOTAL_READS}\t${MAPPED_READS}\t${MEAN_READLEN}\t${MEAN_DEPTH}\t${MISMATCH_RATE}\t${INS_RATE}\t${DEL_RATE}\t${AVG_MAPQ}" >> "$SUMMARY_FILE"

done

echo
echo "=== QC complete ==="
echo "Combined summary: $SUMMARY_FILE"
