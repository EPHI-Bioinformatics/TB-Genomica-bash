#!/bin/bash
set -eo pipefail
set -o errtrace

# =========================================
# Step 5b: Quality Filtering (Sample Selection)
# =========================================

echo -e "\n🔬 Running Step 5b: Quality Filtering (Sample Selection)\n"

# -------------------------
# Load configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

# -------------------------
# HARD VALIDATION
# -------------------------
: "${CSV_DIR:?❌ CSV_DIR not set in 00_config.sh}"
: "${FAILED_DIR:?❌ FAILED_DIR not set in 00_config.sh}"
: "${QUALIMAP_DIR:?❌ QUALIMAP_DIR not set in 00_config.sh}"

# -------------------------
# QC THRESHOLDS
# -------------------------
MIN_MEAN_COVERAGE=19
MIN_10X_BREADTH=0.90

MIN_COV_PCT_DISPLAY=$(echo "$MIN_10X_BREADTH * 100" | bc -l)

echo "🔎 Applying filter thresholds:"
echo "    - Minimum Mean Depth: ${MIN_MEAN_COVERAGE}x"
echo "    - Minimum Genome Breadth at ≥10X: ${MIN_COV_PCT_DISPLAY}%"

QUALIMAP_INPUT_DIR="$QUALIMAP_DIR"

OUTPUT_LIST="$CSV_DIR/high_quality_samples.txt"
FILTERED_SAMPLES_LOG="$CSV_DIR/low_quality_samples_rejected.csv"
QC_TSV="$CSV_DIR/sample_qc_metrics.tsv"
QC_CSV="$CSV_DIR/sample_qc_metrics.csv"

mkdir -p "$CSV_DIR" "$FAILED_DIR"

> "$OUTPUT_LIST"
echo "Sample,Status,Depth,Genome_≥10X,Reason" > "$FILTERED_SAMPLES_LOG"
echo -e "Sample\tDepth\tGenome_≥10X\tStatus" > "$QC_TSV"
echo "Sample,Depth,Genome_≥10X,Status" > "$QC_CSV"

mapfile -t REPORT_DIRS < <(
    find "$QUALIMAP_INPUT_DIR" -mindepth 1 -maxdepth 1 -type d | sort
)

if [[ ${#REPORT_DIRS[@]} -eq 0 ]]; then
    echo -e "\e[31m❌ ERROR: No Qualimap report directories found in $QUALIMAP_INPUT_DIR\e[0m"
    exit 1
fi

echo "📁 Found ${#REPORT_DIRS[@]} samples for quality check."

PASSED_COUNT=0
FAILED_COUNT=0

# -------------------------
# Safe bc wrapper
# -------------------------
safe_bc () {
    echo "$1" | bc -l 2>/dev/null || echo 0
}

for DIR in "${REPORT_DIRS[@]}"; do

    SAMPLE=$(basename "$DIR")
    QUALIMAP_FILE="$DIR/genome_results.txt"

    if [[ ! -f "$QUALIMAP_FILE" ]]; then
        echo "⚠ Skipping $SAMPLE: Missing Qualimap report."
        echo "$SAMPLE,FAILED,N/A,N/A,Missing_Qualimap_Report" >> "$FILTERED_SAMPLES_LOG"
        echo -e "$SAMPLE\tN/A\tN/A\tFAIL" >> "$QC_TSV"
        echo "$SAMPLE,N/A,N/A,FAIL" >> "$QC_CSV"
        continue
    fi

    # Added || true to prevent set -e from killing script if grep finds nothing
    DEPTH=$(grep -m1 "mean coverageData" "$QUALIMAP_FILE" \
        | awk -F'=' '{print $2}' | tr -d 'X[:space:]' || echo "0")

    COV_RAW=$(grep "coverageData >= 10X" "$QUALIMAP_FILE" \
        | head -n 1 | grep -oE '[0-9]+(\.[0-9]+)?' | head -n 1 || echo "0")

    # Sanitize variables: if empty or non-numeric, default to 0
    [[ "$DEPTH" =~ ^[0-9]+(\.[0-9]+)?$ ]] || DEPTH=0
    [[ "$COV_RAW" =~ ^[0-9]+(\.[0-9]+)?$ ]] || COV_RAW=0

    COV_RATIO=$(safe_bc "$COV_RAW / 100")

    PASS=true
    REASON=""

    DEPTH_FAIL=$(safe_bc "$DEPTH < $MIN_MEAN_COVERAGE")
    BREADTH_FAIL=$(safe_bc "$COV_RATIO < $MIN_10X_BREADTH")

    if [[ "$DEPTH_FAIL" -eq 1 ]]; then
        PASS=false
        REASON+="Low_Depth(${DEPTH}x) "
    fi

    if [[ "$BREADTH_FAIL" -eq 1 ]]; then
        PASS=false
        REASON+="Low_≥10X_Breadth(${COV_RAW}%) "
    fi

    if $PASS; then
        echo -e "✅ Passed: \e[32m$SAMPLE\e[0m (Depth: ${DEPTH}x, ≥10X: ${COV_RAW}%)"
        echo "$SAMPLE" >> "$OUTPUT_LIST"
        echo -e "$SAMPLE\t$DEPTH\t$COV_RAW\tPASS" >> "$QC_TSV"
        echo "$SAMPLE,$DEPTH,$COV_RAW,PASS" >> "$QC_CSV"
        PASSED_COUNT=$((PASSED_COUNT + 1))
    else
        echo -e "❌ Rejected: \e[31m$SAMPLE\e[0m (Reason: $REASON)"
        echo "$SAMPLE,REJECTED,${DEPTH}x,${COV_RAW}%,$REASON" >> "$FILTERED_SAMPLES_LOG"
        echo -e "$SAMPLE\t$DEPTH\t$COV_RAW\tFAIL" >> "$QC_TSV"
        echo "$SAMPLE,$DEPTH,$COV_RAW,FAIL" >> "$QC_CSV"
        FAILED_COUNT=$((FAILED_COUNT + 1))
    fi

done

echo -e "\n🎉 Quality Filtering Completed."
echo "    - Total Samples: $((PASSED_COUNT + FAILED_COUNT))"
echo "    - Samples Passed QC: $PASSED_COUNT"
echo "    - Samples Rejected QC: $FAILED_COUNT"

if [[ "$PASSED_COUNT" -eq 0 ]]; then
    echo -e "\n⚠ WARNING: Zero samples passed QC. Downstream steps may be skipped."
fi

# Explicitly exit 0 to ensure Conda sees a success
exit 0
