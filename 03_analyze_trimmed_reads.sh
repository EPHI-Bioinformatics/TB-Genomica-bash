#!/bin/bash
# Description: Counts total reads and calculates min/max/average read lengths
# for trimmed paired-end FASTQ files, saving all metrics to a CSV file.
set -euo pipefail

# -------------------------
# Load global configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

# Define CSV output directory and file
OUTFILE="$CSV_DIR/combined_trimmed_fastq_summary.csv" # Changed name to reflect 'trimmed'
mkdir -p "$CSV_DIR"

# Initialize CSV with headers
if [[ ! -f "$OUTFILE" ]]; then
    echo "Sample,trim_R1_reads,trim_R2_reads,trim_R1_min,trim_R1_max,trim_R1_mean,trim_R2_min,trim_R2_max,trim_R2_mean" > "$OUTFILE"
fi

echo -e "\n📊 Starting analysis of TRIMMED FASTQ files in '$FASTP_DIR'...\n"

# -------------------------
# Environment activation (Recommended: Use a utility environment like SeqKit)
# -------------------------
conda_activate "$ENV_SEQKIT"

# -------------------------
# Function to calculate stats (min, max, mean) using awk (Remains unchanged)
# -------------------------
calc_stats() {
    zcat "$1" | awk '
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
# Use FASTP_DIR for input
for R1 in "$FASTP_DIR"/*_R1.fastq.gz "$FASTP_DIR"/*_1.fastq.gz; do
    [[ -f "$R1" ]] || continue

    SAMPLE=$(basename "$R1" | sed -E 's/_R?1(_001)?\.fastq\.gz//')

    # Skip if sample already analyzed
    if grep -q "^$SAMPLE," "$OUTFILE"; then
        echo -e "→ Skipping sample \e[33m$SAMPLE\e[0m (already analyzed)"
        continue
    fi

    # Detect corresponding R2
    R2=""
    for suffix in "_R2.fastq.gz" "_2.fastq.gz" "_R2_001.fastq.gz"; do
        [[ -f "$FASTP_DIR/${SAMPLE}${suffix}" ]] && R2="$FASTP_DIR/${SAMPLE}${suffix}" && break
    done

    echo -e "→ Processing sample: \e[34m$SAMPLE\e[0m"

    # Calculate read counts and stats
    R1_COUNT=$(( $(zcat "$R1" | wc -l) / 4 ))
    R1_STATS=$(calc_stats "$R1")

    if [[ -f "$R2" ]]; then
        R2_COUNT=$(( $(zcat "$R2" | wc -l) / 4 ))
        R2_STATS=$(calc_stats "$R2")
    else
        R2_COUNT="NA"
        R2_STATS="NA,NA,NA"
    fi

    # Append to CSV
    echo "$SAMPLE,$R1_COUNT,$R2_COUNT,$R1_STATS,$R2_STATS" >> "$OUTFILE"
done

conda deactivate
echo -e "\n🎉 Trimmed read analysis complete! CSV saved to: \e[32m$OUTFILE\e[0m\n"
