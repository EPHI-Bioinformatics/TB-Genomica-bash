#!/bin/bash
set -euo pipefail

# =========================================
# Step 4: Snippy Variant Calling (Sequential Execution)
# =========================================
echo -e "\n🧬 Running Step 4: Snippy Variant Calling (Sequential)\n"

# -------------------------
# Load global configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

echo "🧠 Using $THREADS threads for internal Snippy processing."
echo "🔄 Running samples sequentially."
echo "------------------------------------------------"

# -------------------------
# Activate Conda environment
# -------------------------
conda_activate "$ENV_SNIPPY"

# Set output directory
OUTDIR="$SNIPPY_DIR"
mkdir -p "$OUTDIR"

# -------------------------
# Find all R1 input files 
# -------------------------
shopt -s nullglob
R1_FILES=("$FASTP_DIR"/*_R1.fastq.gz)
shopt -u nullglob

if [ ${#R1_FILES[@]} -eq 0 ]; then
    echo -e "\e[31m❌ ERROR: No R1 FASTQ files found in $FASTP_DIR. Ensure Step 2 completed.\e[0m"
    conda deactivate
    exit 1
fi

# -------------------------
# Loop through all samples sequentially
# -------------------------
for R1 in "${R1_FILES[@]}"; do
    
    # 1. Extract Sample ID
    SAMPLE=$(basename "$R1" | sed 's/_R1\.fastq\.gz//')
    
    R2="${FASTP_DIR}/${SAMPLE}_R2.fastq.gz"
    
    # Variables declared without 'local' as they are in the script's global scope
    OUTPUT_VCF="${OUTDIR}/${SAMPLE}/${SAMPLE}.vcf" 

    if [[ ! -f "$R2" ]]; then
        echo "⚠ Skipping sample $SAMPLE: Paired R2 file not found ($R2)"
        continue
    fi
    
    # Skip if output already exists 
    if [[ -f "$OUTPUT_VCF" ]]; then
        echo "→ Skipping sample \e[33m$SAMPLE\e[0m (VCF already exists)"
        continue
    fi

    echo -e "\n🔹 Running Snippy on sample: \e[34m$SAMPLE\e[0m"
    
    # Variables declared without 'local' as they are in the script's global scope
    SAMPLE_OUTDIR="${OUTDIR}/${SAMPLE}"
    mkdir -p "$SAMPLE_OUTDIR"

    # 2. Run Snippy
    snippy --cpus "$THREADS" \
           --outdir "$SAMPLE_OUTDIR" \
           --ref "$REFERENCE_GENOME" \
           --R1 "$R1" --R2 "$R2" \
           --mincov "$SNIPPY_MINCOV" \
           --minqual "$SNIPPY_MINQUAL" \
           --prefix "$SAMPLE" \
           --force

    # ------------------ Post-run Check ------------------
    if [[ $? -ne 0 ]]; then
        echo -e "\e[31m❌ Snippy failed for $SAMPLE\e[0m"
        mv "$SAMPLE_OUTDIR" "$FAILED_DIR/${SAMPLE}_snippy_fail" 2>/dev/null || true
        continue 
    fi

    if [[ -f "$OUTPUT_VCF" ]]; then
        echo -e "\e[32m✅ Snippy completed for $SAMPLE\e[0m"
    else
        echo -e "\e[31m❌ Snippy finished but no VCF produced for $SAMPLE\e[0m"
    fi

done

# -------------------------
# Final Verification (CLEANED UP)
# -------------------------
# Find all unique sample folders - uses 'find' for a reliable list of directories
find "${OUTDIR}" -maxdepth 1 -type d -name "SRR*" | sed 's|.*/||' | sort > snippy_folders.txt

# Find all input FASTQ samples - uses 'find' on files for reliable stripping of path/suffix
find "${FASTP_DIR}" -maxdepth 1 -type f -name "*_R1.fastq.gz" | sed 's|.*/||; s/_R1\.fastq\.gz//' | sort > fastq_samples.txt

echo -e "\n📊 FASTQ pairs count: $(wc -l < fastq_samples.txt)"
echo "📊 Snippy folders count: $(wc -l < snippy_folders.txt)"

if diff fastq_samples.txt snippy_folders.txt >/dev/null; then
    echo "✅ All FASTQ pairs have corresponding Snippy result folders."
else
    echo "⚠ Missing samples detected. Check log and failed folders for errors."
    diff fastq_samples.txt snippy_folders.txt || true
fi

rm -f fastq_samples.txt snippy_folders.txt

conda deactivate
echo -e "\n🎯 Snippy sequential processing complete!"
