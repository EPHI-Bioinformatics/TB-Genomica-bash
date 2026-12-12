#!/bin/bash
set -euo pipefail

# =========================================
# Step 2: fastp - Read Trimming and Filtering
# =========================================
echo -e "\n✂️ Running Step 2: fastp - Read Trimming and Filtering\n"

# -------------------------
# Load configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

# -------------------------
# Variables and Directories
# -------------------------
INPUT_DIR="$RAW_DIR"
OUTPUT_DIR="$FASTP_DIR"
# Log file to track samples dropped due to zero reads
FAILED_LOG="$CSV_DIR/fastp_zero_reads_dropped.csv" 

# Ensure directories exist
mkdir -p "$OUTPUT_DIR"
mkdir -p "$CSV_DIR"

# Initialize failed log with headers if it doesn't exist
if [[ ! -f "$FAILED_LOG" ]]; then
    echo "Sample,Status,Reason" > "$FAILED_LOG"
fi

echo "🧠 Using $THREADS threads."
echo "🔬 Fastp parameters: Min Len $MIN_LEN, Min Qual $MIN_QUAL"

# -------------------------
# Activate Conda environment
# -------------------------
conda_activate "$ENV_FASTP"

# Check fastp command
command -v fastp >/dev/null || { echo "❌ fastp not found"; conda deactivate; exit 1; }

# -------------------------
# Find input files
# -------------------------
shopt -s nullglob
# Find R1 files (using common naming conventions)
R1_FILES=( "$INPUT_DIR"/*_R1*.fastq.gz "$INPUT_DIR"/*_1*.fastq.gz )
shopt -u nullglob

if [[ ${#R1_FILES[@]} -eq 0 ]]; then
    echo "❌ No fastq files found in $INPUT_DIR"
    conda deactivate
    exit 1
fi

echo "📁 Found ${#R1_FILES[@]} samples to process."

# -------------------------
# Process each sample
# -------------------------
for R1 in "${R1_FILES[@]}"; do
    R1_FILENAME=$(basename "$R1")
    # Extract sample name (SRRxxxx)
    SAMPLE=$(echo "$R1_FILENAME" | sed -E 's/(_R?1|_1)(_001)?\.fastq\.gz//')

    # Define output file paths
    OUT_R1="$OUTPUT_DIR/${SAMPLE}_R1.fastq.gz"
    OUT_R2="$OUTPUT_DIR/${SAMPLE}_R2.fastq.gz"
    OUT_JSON="$OUTPUT_DIR/${SAMPLE}.fastp.json"
    OUT_HTML="$OUTPUT_DIR/${SAMPLE}.fastp.html"

    echo -e "\n🔹 Processing sample: \e[34m$SAMPLE\e[0m"

    # Skip if output files already exist (check R1 output)
    if [[ -f "$OUT_R1" ]] && [[ -f "$OUT_R2" ]]; then
        echo -e "\e[33m⚠ Skipping $SAMPLE: Trimmed files already exist.\e[0m"
        continue
    fi

    # Detect R2 file
    R2=""
    for suffix in "_R2.fastq.gz" "_2.fastq.gz" "_R2_001.fastq.gz" "_2_001.fastq.gz"; do
        R2_PATH="${INPUT_DIR}/${SAMPLE}${suffix}"
        [[ -f "$R2_PATH" ]] && R2="$R2_PATH" && break
    done

    # Run fastp
    if [[ -n "$R2" ]]; then
        # Paired-end command
        echo "   Running fastp (Paired-End)..."
        fastp \
            -i "$R1" -I "$R2" \
            -o "$OUT_R1" -O "$OUT_R2" \
            -j "$OUT_JSON" -h "$OUT_HTML" \
            -q "$MIN_QUAL" -l "$MIN_LEN" \
            -w "$THREADS" 
    else
        # Single-end command (Optional: if your pipeline supports SE)
        echo -e "\e[33m   Running fastp (Single-End, R2 missing). Proceeding carefully...\e[0m"
        fastp \
            -i "$R1" \
            -o "$OUT_R1" \
            -j "$OUT_JSON" -h "$OUT_HTML" \
            -q "$MIN_QUAL" -l "$MIN_LEN" \
            -w "$THREADS" 
    fi

    # ----------------------------------------------------
    # 🔥 NEW: Check for empty output files and drop sample 🔥
    # ----------------------------------------------------
    if [[ ! -s "$OUT_R1" ]] || [[ (-n "$R2") && (! -s "$OUT_R2") ]]; then
        echo -e "\e[31m❌ ERROR: Trimmed file(s) for $SAMPLE are empty or missing.\e[0m"
        echo "   Dropping sample from pipeline."
        
        # Log the failure
        echo "$SAMPLE,DROPPED,Zero reads remaining after fastp filtering" >> "$FAILED_LOG"
        
        # Clean up all output files (even if JSON/HTML exist)
        rm -f "$OUT_R1" "$OUT_R2" "$OUT_JSON" "$OUT_HTML" 2>/dev/null || true
        continue
    fi

    echo -e "\e[32m✅ fastp completed for $SAMPLE. Trimmed reads saved.\e[0m"
done

# -------------------------
# Deactivate Conda
# -------------------------
conda deactivate

echo -e "\n================================================"
echo "✅ STEP 02 COMPLETE"
echo "================================================"
