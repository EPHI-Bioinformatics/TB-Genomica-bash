#!/bin/bash
# Step 1: read counts and read-length statistics for the RAW FASTQ files.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

OUTFILE="$CSV_DIR/combined_raw_fastq_summary.csv"
LOG_FILE="$LOG_DIR/01_analyze_raw_reads_$(date +%Y%m%d_%H%M%S).log"

if [[ ! -f "$OUTFILE" ]]; then
    echo "Sample,raw_R1_reads,raw_R2_reads,raw_R1_min,raw_R1_max,raw_R1_avg,raw_R2_min,raw_R2_max,raw_R2_avg" > "$OUTFILE"
fi

echo -e "\n📊 Step 1: analysing RAW FASTQ files in '$RAW_DIR'" | tee -a "$LOG_FILE"
echo "Metrics: $OUTFILE" | tee -a "$LOG_FILE"
echo "Log:     $LOG_FILE"

conda_activate "$ENV_SEQKIT"
trap 'conda deactivate 2>/dev/null || true' EXIT

# One pass per file: read count plus min/max/mean length
calc_stats() {
    zcat -f "$1" 2>/dev/null | awk '
        NR%4==2 {
            len=length($0); sum+=len; count++;
            if (min=="" || len<min) min=len;
            if (len>max) max=len;
        }
        END {
            if (count>0) printf "%d,%d,%d,%.2f", count, min, max, sum/count;
            else printf "0,NA,NA,NA";
        }'
}

discover_samples "$RAW_DIR"
if (( ${#SAMPLES[@]} == 0 )); then
    echo -e "\e[31m❌ No FASTQ files found in $RAW_DIR\e[0m" | tee -a "$LOG_FILE"
    exit 1
fi

TOTAL=${#SAMPLES[@]}
echo "📁 Found $TOTAL samples." | tee -a "$LOG_FILE"

N_NEW=0; N_SKIP=0; I=0
for SAMPLE in "${SAMPLES[@]}"; do
    I=$((I + 1))
    R1="${R1_OF[$SAMPLE]}"
    R2="${R2_OF[$SAMPLE]}"

    if grep -q "^$SAMPLE," "$OUTFILE"; then
        echo "→ [$I/$TOTAL] $SAMPLE — already analysed, skipping" | tee -a "$LOG_FILE"
        N_SKIP=$((N_SKIP + 1)); continue
    fi

    echo -e "→ [$I/$TOTAL] \e[34m$SAMPLE\e[0m" | tee -a "$LOG_FILE"

    R1_ALL=$(calc_stats "$R1")
    R1_COUNT=${R1_ALL%%,*}
    R1_STATS=${R1_ALL#*,}

    if [[ "$R1_COUNT" == "0" ]]; then
        echo -e "\e[31m\tR1 unreadable or empty — skipping sample.\e[0m" | tee -a "$LOG_FILE"
        continue
    fi

    if [[ -n "$R2" ]]; then
        R2_ALL=$(calc_stats "$R2")
        R2_COUNT=${R2_ALL%%,*}
        R2_STATS=${R2_ALL#*,}
        if [[ "$R2_COUNT" == "0" ]]; then
            echo -e "\e[33m\tWARNING: R2 unreadable — recorded as NA.\e[0m" | tee -a "$LOG_FILE"
            R2_COUNT="NA"; R2_STATS="NA,NA,NA"
        elif [[ "$R2_COUNT" != "$R1_COUNT" ]]; then
            echo -e "\e[33m\tWARNING: R1 and R2 read counts differ ($R1_COUNT vs $R2_COUNT).\e[0m" | tee -a "$LOG_FILE"
        fi
    else
        echo -e "\e[33m\tWARNING: no R2 file — treated as single-end.\e[0m" | tee -a "$LOG_FILE"
        R2_COUNT="NA"; R2_STATS="NA,NA,NA"
    fi

    echo "$SAMPLE,$R1_COUNT,$R2_COUNT,$R1_STATS,$R2_STATS" >> "$OUTFILE"
    echo -e "\t- R1 reads: $R1_COUNT, mean length: $(echo "$R1_STATS" | cut -d, -f3)" | tee -a "$LOG_FILE"
    N_NEW=$((N_NEW + 1))
done

echo -e "\n🎉 Raw read analysis complete. CSV: \e[32m$OUTFILE\e[0m" | tee -a "$LOG_FILE"
echo "   Newly analysed: $N_NEW | already present: $N_SKIP | total samples: $TOTAL" | tee -a "$LOG_FILE"
