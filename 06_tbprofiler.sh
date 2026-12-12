#!/bin/bash
# =========================================
# Step 6: TBProfiler Full Pipeline (Fixed SE/PE Detection)
# =========================================

set -euo pipefail
IFS=$'\n\t'

echo -e "\n🦠 Running Step 6: TBProfiler Full Pipeline\n"

# -------------------------
# Load configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

FINAL_DIR="$TBPROFILER_DIR"
TEMP_DIR="$FINAL_DIR/temp_work"
MASTER_CSV="$FINAL_DIR/tbprofiler_collated_summary.csv"
RESULTS_DIR="$FINAL_DIR/reports/results"

# -------------------------
# Load high-quality sample list
# -------------------------
if [[ ! -f "$HIGH_QUALITY_SAMPLES" ]]; then
    echo -e "\e[31m❌ ERROR: High quality sample list ($HIGH_QUALITY_SAMPLES) not found\e[0m"
    exit 1
fi

mapfile -t HQ_SAMPLES < "$HIGH_QUALITY_SAMPLES"
HQ_MAP=","$(IFS=, ; echo "${HQ_SAMPLES[*]}")","
echo "📁 Loaded ${#HQ_SAMPLES[@]} high-quality samples"

conda_activate "$ENV_TBPROFILER"
mkdir -p "$FINAL_DIR" "$TEMP_DIR" "$RESULTS_DIR"

# -------------------------
# Detect FASTQ files
# -------------------------
shopt -s nullglob

# Check FASTP_DIR, fallback to RAW_DIR
SOURCE_DIR="$FASTP_DIR"
ALL_FASTQS=( "$SOURCE_DIR"/*.fastq.gz )
if [[ ${#ALL_FASTQS[@]} -eq 0 ]]; then
    SOURCE_DIR="$RAW_DIR"
    ALL_FASTQS=( "$SOURCE_DIR"/*.fastq.gz )
fi

if [[ ${#ALL_FASTQS[@]} -eq 0 ]]; then
    echo "❌ No FASTQ reads detected in $FASTP_DIR or $RAW_DIR"
    exit 1
fi

# -------------------------
# Run TBProfiler per sample
# -------------------------
NEW_SAMPLES_RUN=0
PROCESSED_SAMPLES=() # Keep track to avoid running R2 as a separate sample

for FILE in "${ALL_FASTQS[@]}"; do
    FILENAME=$(basename "$FILE")
    
    # Extract clean Sample ID: handles _R1, _1, _R2, _2, and standard .fastq.gz
    SAMPLE=$(echo "$FILENAME" | sed -E 's/(_R?1|_R?2)?(_001)?\.fastq\.gz//')

    # Skip if we already handled this sample (as the R1 of a pair)
    if [[ " ${PROCESSED_SAMPLES[@]} " =~ " ${SAMPLE} " ]]; then
        continue
    fi

    # Skip if not in high-quality list
    if [[ ! "$HQ_MAP" =~ ",${SAMPLE}," ]]; then
        continue
    fi

    # Check if results already exist
    if compgen -G "$RESULTS_DIR/${SAMPLE}.results*" > /dev/null; then
        echo "   [✅ Skip] $SAMPLE already analyzed"
        PROCESSED_SAMPLES+=("$SAMPLE")
        continue
    fi

    echo -e "\n🔄 Processing: $SAMPLE"

    # Identify R1 and R2
    # Logic: If the current file is an R2, find its R1. If it's an R1 or SE, find its R2.
    R1=""
    R2=""

    # Try to find a pair
    for s1 in "_R1.fastq.gz" "_1.fastq.gz" "_R1_001.fastq.gz" "_1_001.fastq.gz" ".fastq.gz"; do
        if [[ -f "$SOURCE_DIR/${SAMPLE}${s1}" ]]; then
            R1="$SOURCE_DIR/${SAMPLE}${s1}"
            break
        fi
    done

    for s2 in "_R2.fastq.gz" "_2.fastq.gz" "_R2_001.fastq.gz" "_2_001.fastq.gz"; do
        if [[ -f "$SOURCE_DIR/${SAMPLE}${s2}" ]]; then
            R2="$SOURCE_DIR/${SAMPLE}${s2}"
            break
        fi
    done

    # Final execution logic
    (
        cd "$TEMP_DIR"
        if [[ -n "$R1" && -n "$R2" ]]; then
            echo "   [Pair-end mode]"
            stdbuf -oL -eL tb-profiler profile --read1 "$R1" --read2 "$R2" --threads "$THREADS" --spoligotype --csv --txt --prefix "${SAMPLE}.results"
        elif [[ -n "$R1" ]]; then
            echo "   [Single-end mode]"
            stdbuf -oL -eL tb-profiler profile --read1 "$R1" --threads "$THREADS" --spoligotype --csv --txt --prefix "${SAMPLE}.results"
        fi
    )

    PROCESSED_SAMPLES+=("$SAMPLE")
    NEW_SAMPLES_RUN=$((NEW_SAMPLES_RUN + 1))
done

# -------------------------
# Move, Collate, and Post-process (Logic unchanged)
# -------------------------
if [[ $NEW_SAMPLES_RUN -gt 0 ]]; then
    for DIR in bam vcf results; do
        [[ -d "$TEMP_DIR/$DIR" ]] && mkdir -p "$FINAL_DIR/reports/$DIR" && mv "$TEMP_DIR/$DIR/"* "$FINAL_DIR/reports/$DIR"/ 2>/dev/null || true
    done
    mv "$TEMP_DIR"/*.results.* "$FINAL_DIR/reports"/ 2>/dev/null || true
fi

( cd "$FINAL_DIR/reports" && tb-profiler collate )

awk 'BEGIN{FS=OFS=","} {gsub("\t",","); print}' "$FINAL_DIR/reports/tbprofiler.txt" > "$MASTER_CSV"
sed -i '1s/^sample/Sample/' "$MASTER_CSV"

# Spoligotype Summary Generation
echo -e "\n🧬 Generating Spoligotype Summary"
SPOLO_CSV="$FINAL_DIR/spoligotype_summary.csv"
echo "Sample,Binary,Octal,Family,SIT" > "$SPOLO_CSV"

pushd "$RESULTS_DIR" > /dev/null
for json in *.json; do
    sample=$(basename "$json" .results.json)
    txt="${sample}.results.txt"
    binary=$(jq -r '.spoligotype.binary // "NA"' "$json")
    octal=$(jq -r '.spoligotype.octal // "NA"' "$json")
    family=$(jq -r '.spoligotype.family // "NA"' "$json")
    sit=$(awk -F':' '/^[[:space:]]*SIT[[:space:]]*:/ {gsub(/^[[:space:]]+|[[:space:]]+$/, "", $2); print $2}' "$txt" | head -n1 || echo "NA")
    echo "$sample,$binary,$octal,$family,${sit:-NA}" >> "$SPOLO_CSV"
done
popd > /dev/null

# Merge and Finalize
MERGED_CSV="$FINAL_DIR/tbprofiler_summary.csv"
join -t, -1 1 -2 1 <(tail -n +2 "$SPOLO_CSV" | sort -t, -k1,1) <(tail -n +2 "$MASTER_CSV" | sort -t, -k1,1) > "$FINAL_DIR/tbprofiler_summary_body.csv" || true
echo "Sample,Binary,Octal,Family,SIT,$(head -n1 "$MASTER_CSV" | cut -d, -f2-)" > "$MERGED_CSV"
cat "$FINAL_DIR/tbprofiler_summary_body.csv" >> "$MERGED_CSV"

FINAL_CSV="$FINAL_DIR/tbprofiler_summary_final.csv"
awk -F, 'BEGIN{OFS=","} NR==1{print $0} NR>1{sub(/\.results$/,"",$1); print}' "$MERGED_CSV" > "$FINAL_CSV"

METADATA_CSV="$FINAL_DIR/transmission_dynamics_metadata.csv"
awk -F, 'BEGIN{OFS=","} NR==1{print "Sample,Family,main_lineage,drtype"} NR>1{print $1,$4,$6,$9}' "$FINAL_CSV" > "$METADATA_CSV"

echo -e "\n✅ Process complete. Final Metadata: $METADATA_CSV"
conda deactivate
