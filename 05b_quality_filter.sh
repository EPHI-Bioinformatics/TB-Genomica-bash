#!/bin/bash
set -euo pipefail

# =========================================
# Step 5b: Quality filtering (sample selection)
# Thresholds come from 00_config.sh (MIN_MEAN_COVERAGE, MIN_10X_BREADTH)
# so the filter actually applied is the one documented there.
# =========================================
echo -e "\n🔬 Running Step 5b: Quality Filtering (Sample Selection)\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

: "${CSV_DIR:?❌ CSV_DIR not set in 00_config.sh}"
: "${QUALIMAP_DIR:?❌ QUALIMAP_DIR not set in 00_config.sh}"

command -v bc >/dev/null || { echo "❌ 'bc' not found (needed for threshold maths)"; exit 1; }

MIN_COV_PCT_DISPLAY=$(echo "$MIN_10X_BREADTH * 100" | bc -l)

echo "🔎 Filter thresholds:"
printf "    - Minimum mean depth: %sx\n" "$MIN_MEAN_COVERAGE"
printf "    - Minimum genome breadth at >=10X: %.1f%%\n" "$MIN_COV_PCT_DISPLAY"

OUTPUT_LIST="$HIGH_QUALITY_SAMPLES"
FILTERED_SAMPLES_LOG="$CSV_DIR/low_quality_samples_rejected.csv"
QC_TSV="$CSV_DIR/sample_qc_metrics.tsv"
QC_CSV="$CSV_DIR/sample_qc_metrics.csv"

mkdir -p "$CSV_DIR"

: > "$OUTPUT_LIST"
echo "Sample,Status,Depth,Genome_10X,Reason" > "$FILTERED_SAMPLES_LOG"
printf "Sample\tDepth\tGenome_10X\tGenome_20X\tGenome_30X\tStatus\n" > "$QC_TSV"
echo "Sample,Depth,Genome_10X,Genome_20X,Genome_30X,Status" > "$QC_CSV"

mapfile -t REPORT_DIRS < <(find "$QUALIMAP_DIR" -mindepth 1 -maxdepth 1 -type d ! -name logs | sort -V)

if (( ${#REPORT_DIRS[@]} == 0 )); then
    echo -e "\e[31m❌ ERROR: No Qualimap report directories found in $QUALIMAP_DIR\e[0m"
    exit 1
fi

echo "📁 Found ${#REPORT_DIRS[@]} samples for quality check."

PASSED_COUNT=0
FAILED_COUNT=0

safe_bc() { echo "$1" | bc -l 2>/dev/null || echo 0; }

for DIR in "${REPORT_DIRS[@]}"; do
    SAMPLE=$(basename "$DIR")
    QUALIMAP_FILE="$DIR/genome_results.txt"

    if [[ ! -s "$QUALIMAP_FILE" ]]; then
        echo "⚠ Skipping $SAMPLE: missing Qualimap report."
        echo "$SAMPLE,FAILED,NA,NA,Missing_Qualimap_Report" >> "$FILTERED_SAMPLES_LOG"
        printf "%s\tNA\tNA\tNA\tNA\tFAIL\n" "$SAMPLE" >> "$QC_TSV"
        echo "$SAMPLE,NA,NA,NA,NA,FAIL" >> "$QC_CSV"
        FAILED_COUNT=$((FAILED_COUNT + 1))
        continue
    fi

    DEPTH=$(awk -F'=' '/mean coverageData/ {gsub(/[X,[:space:]]/,"",$2); print $2; exit}' "$QUALIMAP_FILE")

    # Qualimap writes one "% of reference with a coverageData >= NX" line per
    # threshold; only the 10X line was read.  20X and 30X were already in the
    # report file, just never extracted.
    breadth_at() {
        grep -m1 "coverageData >= ${1}X" "$QUALIMAP_FILE" 2>/dev/null \
            | grep -oE '[0-9]+(\.[0-9]+)?' | head -n1 || true
    }
    COV_RAW=$(breadth_at 10)
    COV_20=$(breadth_at 20)
    COV_30=$(breadth_at 30)

    [[ "${DEPTH:-}"   =~ ^[0-9]+(\.[0-9]+)?$ ]] || DEPTH=0
    [[ "${COV_RAW:-}" =~ ^[0-9]+(\.[0-9]+)?$ ]] || COV_RAW=0
    # a threshold qualimap did not report stays NA rather than becoming 0,
    # which would read as "no coverage" instead of "not measured"
    [[ "${COV_20:-}"  =~ ^[0-9]+(\.[0-9]+)?$ ]] || COV_20=NA
    [[ "${COV_30:-}"  =~ ^[0-9]+(\.[0-9]+)?$ ]] || COV_30=NA

    COV_RATIO=$(safe_bc "$COV_RAW / 100")

    PASS=true
    REASON=""

    DEPTH_FAIL=$(safe_bc "$DEPTH < $MIN_MEAN_COVERAGE")
    BREADTH_FAIL=$(safe_bc "$COV_RATIO < $MIN_10X_BREADTH")

    if [[ "${DEPTH_FAIL%%.*}" == "1" ]]; then
        PASS=false
        REASON+="Low_Depth(${DEPTH}x) "
    fi
    if [[ "${BREADTH_FAIL%%.*}" == "1" ]]; then
        PASS=false
        REASON+="Low_10X_Breadth(${COV_RAW}%) "
    fi

    if $PASS; then
        echo -e "✅ Passed: \e[32m$SAMPLE\e[0m (depth ${DEPTH}x, >=10X ${COV_RAW}%)"
        echo "$SAMPLE" >> "$OUTPUT_LIST"
        printf "%s\t%s\t%s\t%s\t%s\tPASS\n" "$SAMPLE" "$DEPTH" "$COV_RAW" "$COV_20" "$COV_30" >> "$QC_TSV"
        echo "$SAMPLE,$DEPTH,$COV_RAW,$COV_20,$COV_30,PASS" >> "$QC_CSV"
        PASSED_COUNT=$((PASSED_COUNT + 1))
    else
        echo -e "❌ Rejected: \e[31m$SAMPLE\e[0m ($REASON)"
        echo "$SAMPLE,REJECTED,${DEPTH}x,${COV_RAW}%,${REASON% }" >> "$FILTERED_SAMPLES_LOG"
        printf "%s\t%s\t%s\t%s\t%s\tFAIL\n" "$SAMPLE" "$DEPTH" "$COV_RAW" "$COV_20" "$COV_30" >> "$QC_TSV"
        echo "$SAMPLE,$DEPTH,$COV_RAW,$COV_20,$COV_30,FAIL" >> "$QC_CSV"
        FAILED_COUNT=$((FAILED_COUNT + 1))
    fi
done

echo -e "\n================================================"
echo "✅ STEP 05b COMPLETE"
echo "   Total samples:   $((PASSED_COUNT + FAILED_COUNT))"
echo "   Passed QC:       $PASSED_COUNT"
echo "   Rejected:        $FAILED_COUNT"
echo "   Passing list:    $OUTPUT_LIST"
echo "   Metrics:         $QC_CSV"
echo "================================================"

if (( PASSED_COUNT == 0 )); then
    echo -e "\n⚠ WARNING: Zero samples passed QC. Steps 6–10 will have nothing to work on."
fi

exit 0
