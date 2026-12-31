#!/bin/bash
# Step 3: read counts and read-length statistics for the TRIMMED FASTQ files.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

OUTFILE="$CSV_DIR/combined_trimmed_fastq_summary.csv"
LOG_FILE="$LOG_DIR/03_analyze_trimmed_reads_$(date +%Y%m%d_%H%M%S).log"

if [[ ! -f "$OUTFILE" ]]; then
    echo "Sample,trim_R1_reads,trim_R2_reads,trim_R1_min,trim_R1_max,trim_R1_mean,trim_R2_min,trim_R2_max,trim_R2_mean" > "$OUTFILE"
fi

echo -e "\n📊 Step 3: analysing TRIMMED FASTQ files in '$FASTP_DIR'" | tee -a "$LOG_FILE"
echo "Metrics: $OUTFILE" | tee -a "$LOG_FILE"

conda_activate "$ENV_SEQKIT"
trap 'conda deactivate 2>/dev/null || true' EXIT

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

discover_samples "$FASTP_DIR"
if (( ${#SAMPLES[@]} == 0 )); then
    echo -e "\e[31m❌ No trimmed FASTQ files found in $FASTP_DIR. Run step 2 first.\e[0m" | tee -a "$LOG_FILE"
    exit 1
fi

TOTAL=${#SAMPLES[@]}
echo "📁 Found $TOTAL trimmed samples." | tee -a "$LOG_FILE"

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
    R1_COUNT=${R1_ALL%%,*}; R1_STATS=${R1_ALL#*,}

    if [[ "$R1_COUNT" == "0" ]]; then
        echo -e "\e[31m\tR1 unreadable or empty — skipping sample.\e[0m" | tee -a "$LOG_FILE"
        continue
    fi

    if [[ -n "$R2" ]]; then
        R2_ALL=$(calc_stats "$R2")
        R2_COUNT=${R2_ALL%%,*}; R2_STATS=${R2_ALL#*,}
        [[ "$R2_COUNT" == "0" ]] && { R2_COUNT="NA"; R2_STATS="NA,NA,NA"; }
    else
        R2_COUNT="NA"; R2_STATS="NA,NA,NA"
    fi

    echo "$SAMPLE,$R1_COUNT,$R2_COUNT,$R1_STATS,$R2_STATS" >> "$OUTFILE"
    N_NEW=$((N_NEW + 1))
done

echo -e "\n🎉 Trimmed read analysis complete. CSV: \e[32m$OUTFILE\e[0m" | tee -a "$LOG_FILE"
echo "   Newly analysed: $N_NEW | already present: $N_SKIP | total samples: $TOTAL" | tee -a "$LOG_FILE"
