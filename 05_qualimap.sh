#!/bin/bash
set -euo pipefail

# =========================================
# Step 5: Qualimap BAM QC
# =========================================
echo -e "\n📊 Running Step 5: Qualimap BAM QC\n"

# -------------------------
# Load configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

# -------------------------
# Activate Conda environment
# -------------------------
echo "🧠 Using $THREADS threads for Qualimap."
conda_activate "$ENV_QUALIMAP"

# -------------------------
# Input/Output directories
# -------------------------
mkdir -p "$QUALIMAP_DIR"
echo "📁 Qualimap output directory: $QUALIMAP_DIR"

# -------------------------
# Annotation file setup (MANDATORY check)
# -------------------------
# Uses the variable defined in 00_config.sh
ANNOTATION_FILE="$REFERENCE_GFF"
GFF_FLAG="" # Initialize GFF_FLAG

if [[ -f "$ANNOTATION_FILE" ]]; then
    echo "📄 Using annotation file: $ANNOTATION_FILE"
    GFF_FLAG="-gff $ANNOTATION_FILE"
else
    # Making GFF mandatory for comprehensive QC
    echo -e "\e[31m❌ ERROR: GFF annotation file not found at: $ANNOTATION_FILE\e[0m"
    echo "Please place the H37Rv GFF file in the reference_genomes directory."
    conda deactivate
    exit 1
fi

# -------------------------
# Check Snippy BAM files (Updated to match improved Step 4 output)
# -------------------------
# Finds BAM files named 'SAMPLE.bam' inside 'SNIPPY_DIR/SAMPLE/'
mapfile -t BAM_FILES < <(find "$SNIPPY_DIR" -type f -name "*.bam" | sort)

if [[ ${#BAM_FILES[@]} -eq 0 ]]; then 
    echo "❌ No BAM files found in $SNIPPY_DIR. Ensure Snippy (Step 4) completed."
    conda deactivate
    exit 1
fi

echo "📁 Found ${#BAM_FILES[@]} BAM files for QC"

# -------------------------
# Run Qualimap per sample
# -------------------------
for BAM in "${BAM_FILES[@]}"; do
    
    # Extract sample name from the directory structure (SNIPPY_DIR/SAMPLE/SAMPLE.bam)
    SAMPLE=$(basename "$(dirname "$BAM")")
    SAMPLE_OUT="$QUALIMAP_DIR/$SAMPLE"
    mkdir -p "$SAMPLE_OUT"

    echo -e "\n🔹 Sample: \e[34m$SAMPLE\e[0m (BAM: $(basename "$BAM"))"

    # Skip if already processed (Check for the main report file)
    if [[ -f "$SAMPLE_OUT/qualimapReport.html" ]]; then
        echo -e "\e[33m⚠ Skipping $SAMPLE: Qualimap report already exists\e[0m"
        continue
    fi

    # Build and Run Qualimap command, using the GFF_FLAG which is only set if the file exists
    QUALIMAP_CMD=(qualimap bamqc -bam "$BAM" -outdir "$SAMPLE_OUT" -nt "$THREADS" $GFF_FLAG)

    if "${QUALIMAP_CMD[@]}"; then
        echo -e "\e[32m✅ Qualimap completed for $SAMPLE\e[0m"
    else
        echo -e "\e[31m❌ Qualimap failed for $SAMPLE. Check logs in $SAMPLE_OUT\e[0m"
        # Since this failure may indicate a bad sample, we proceed to the next one
        continue
    fi
done

# -------------------------
# Final summary
# -------------------------
PROCESSED_SAMPLES=$(find "$QUALIMAP_DIR" -maxdepth 2 -name "qualimapReport.html" | wc -l)

echo -e "\n🎉 All Qualimap BAM QC steps completed."
echo "🧬 Total samples successfully processed: $PROCESSED_SAMPLES"

# -------------------------
# Deactivate Conda
# -------------------------
conda deactivate
