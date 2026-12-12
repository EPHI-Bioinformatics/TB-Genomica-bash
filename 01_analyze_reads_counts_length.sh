#!/bin/bash
# Description: Counts total reads and calculates min/max/average read lengths for RAW paired-end FASTQ files.
set -euo pipefail

# -------------------------
# Load global configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

# Define CSV output file and log setup
OUTFILE="$CSV_DIR/combined_raw_fastq_summary.csv"
LOG_FILE="$PROJECT_DIR/logs/01_analyze_reads_counts_length_$(date +%Y%m%d_%H%M%S).log"
mkdir -p "$CSV_DIR" "$PROJECT_DIR/logs"

# Initialize CSV with headers
if [[ ! -f "$OUTFILE" ]]; then
    echo "Sample,raw_R1_reads,raw_R2_reads,raw_R1_min,raw_R1_max,raw_R1_avg,raw_R2_min,raw_R2_max,raw_R2_avg" > "$OUTFILE"
fi

echo -e "\n📊 Starting analysis of RAW FASTQ files in '$RAW_DIR'..." | tee -a "$LOG_FILE"
echo "Metrics will be saved to: $OUTFILE" | tee -a "$LOG_FILE"
echo "Detailed log: $LOG_FILE"

# -------------------------
# Environment activation and cleanup trap
# -------------------------
# Attempt to activate the environment and exit if it fails
if ! conda_activate "$ENV_SEQKIT"; then
    echo -e "\e[31mFATAL ERROR: Failed to activate Conda environment $ENV_SEQKIT.\e[0m" | tee -a "$LOG_FILE"
    exit 1
fi
echo "Conda environment $ENV_SEQKIT activated." | tee -a "$LOG_FILE"

# Use trap to ensure conda deactivate is called upon script exit (success or failure)
trap "conda deactivate; echo -e '\nConda environment deactivated.'" EXIT

# -------------------------
# Function to calculate stats (min, max, mean) using awk
# -------------------------
calc_stats() {
    # $1 is the compressed FASTQ file path
    # Using 'zcat -f' for robustness against minor header issues
    zcat -f "$1" 2>/dev/null | awk '
        NR%4==2 {
            len=length($0);
            sum+=len;
            if(min==""){min=len};
            if(len<min){min=len};
            if(len>max){max=len};
            count++
        } 
        END{
            if(count>0){ avg=sum/count; printf "%d,%d,%.2f", min,max,avg }
            else { printf "NA,NA,NA" }
        }'
}

# -------------------------
# Main loop over R1 files
# -------------------------
shopt -s nullglob
R1_PATTERNS=("$RAW_DIR"/*_R1.fastq.gz "$RAW_DIR"/*_1.fastq.gz)
R1_PROCESSED=()

for R1_FILE in "${R1_PATTERNS[@]}"; do
    [[ -f "$R1_FILE" ]] || continue

    BASENAME=$(basename "$R1_FILE")
    SAMPLE=$(echo "$BASENAME" | sed -E 's/_R?1(_001)?\.fastq\.gz//')

    if [[ " ${R1_PROCESSED[*]} " =~ " ${SAMPLE} " ]]; then
        continue
    fi
    if grep -q "^$SAMPLE," "$OUTFILE"; then
        echo -e "→ Skipping sample \e[33m$SAMPLE\e[0m (already analyzed)" | tee -a "$LOG_FILE"
        R1_PROCESSED+=("$SAMPLE")
        continue
    fi
    
    R1_PROCESSED+=("$SAMPLE")
    echo -e "→ Processing sample: \e[34m$SAMPLE\e[0m" | tee -a "$LOG_FILE"

    # --- R2 DETECTION (Strict) ---
    R2_FILE=""
    if [[ "$BASENAME" =~ "_R1.fastq.gz" ]]; then
        R2_CHECK="${RAW_DIR}/${SAMPLE}_R2.fastq.gz"
        [[ -f "$R2_CHECK" ]] && R2_FILE="$R2_CHECK"
    elif [[ "$BASENAME" =~ "_1.fastq.gz" ]]; then
        R2_CHECK="${RAW_DIR}/${SAMPLE}_2.fastq.gz"
        [[ -f "$R2_CHECK" ]] && R2_FILE="$R2_CHECK"
    fi
    
    # --- R1 STATS ---
    # R1 must succeed or the sample is invalid input
    if ! R1_COUNT=$(( $(zcat -f "$R1_FILE" 2>/dev/null | wc -l) / 4 )); then
        echo -e "\e[31m\tFATAL ERROR: R1 file $R1_FILE failed zcat/wc. INVALID SAMPLE.\e[0m" | tee -a "$LOG_FILE"
        continue # Skip this sample
    fi
    R1_STATS=$(calc_stats "$R1_FILE")
    
    # --- R2 STATS (Treated as optional/recoverable) ---
    if [[ -f "$R2_FILE" ]]; then
        # Check for R2 corruption/failure. Treat non-zero exit from zcat/wc as a recoverable error.
        if ! R2_COUNT=$(( $(zcat -f "$R2_FILE" 2>/dev/null | wc -l) / 4 )); then
            echo -e "\e[33m\tWARNING: R2 file $R2_FILE failed zcat/wc (likely corrupt). Treating as single-end.\e[0m" | tee -a "$LOG_FILE"
            R2_COUNT="NA"
            R2_STATS="NA,NA,NA"
        else
            R2_STATS=$(calc_stats "$R2_FILE")
        fi
    else
        echo -e "\e[33m\tWARNING: Missing expected R2 file for $SAMPLE. Treating as single-end.\e[0m" | tee -a "$LOG_FILE"
        R2_COUNT="NA"
        R2_STATS="NA,NA,NA"
    fi

    # Append to CSV
    echo "$SAMPLE,$R1_COUNT,$R2_COUNT,$R1_STATS,$R2_STATS" >> "$OUTFILE"
    echo -e "\t- Metrics captured: R1 Reads: $R1_COUNT, R1 Avg Len: $(echo "$R1_STATS" | awk -F ',' '{print $3}')" | tee -a "$LOG_FILE"

done

# -------------------------
# Final Summary
# -------------------------
echo -e "\n🎉 Raw read analysis complete! CSV saved to: \e[32m$OUTFILE\e[0m" | tee -a "$LOG_FILE"
echo "Total samples processed: ${#R1_PROCESSED[@]}" | tee -a "$LOG_FILE"

# The trap handles the final `conda deactivate`
