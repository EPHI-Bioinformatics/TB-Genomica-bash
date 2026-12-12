#!/bin/bash
set -euo pipefail

# =========================================
# Step 7: TB Variant Filtering (farhat_rlc ONLY)
# Applies the Farhat et al. Recombination/Loci Exclusion (RLC) mask 
# to VCFs from the high-quality sample list, and includes SNP COUNT QC.
# Only minimum SNP threshold is applied now.
# =========================================
echo -e "\n📊 Step 7: TB Variant Filtering — farhat_rlc ONLY (SNP Count QC)\n"

# -------------------------
# Load configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

# -------------------------
# QC thresholds (only min SNPs)
# -------------------------
MIN_RAW_SNPS=50
SNP_FAILED_LOG="$CSV_DIR/rejected_by_snp_count.csv"

REGION_FILTER="farhat_rlc"
MERGED_MASK="$MERGED_MASK_FILE"
SNIPPY_VCF_DIR="$SNIPPY_DIR"

echo "🧠 Using $THREADS threads for logging"

# -------------------------
# Activate Conda environment
# -------------------------
conda_activate "$ENV_TBVARIANTFILTER"

# Check required commands
command -v tb_variant_filter >/dev/null || { echo "❌ tb_variant_filter not found"; conda deactivate; exit 1; }
command -v tb_region_list_to_bed >/dev/null || { echo "❌ tb_region_list_to_bed not found"; conda deactivate; exit 1; }

# -------------------------
# Create BED masking file
# -------------------------
mkdir -p "$MASK_DIR" "$CSV_DIR" "$TB_FILTER_DIR"
RLC_BED="$MASK_DIR/RLC_Marin2022.bed"

# Initialize SNP failure log if needed
if [[ ! -f "$SNP_FAILED_LOG" ]]; then
    echo "Sample,Status,Raw_SNP_Count,Threshold_Min" > "$SNP_FAILED_LOG"
fi

echo "📁 Creating farhat_rlc BED masking file in $MASK_DIR"
tb_region_list_to_bed --chromosome_name H37Rv "$REGION_FILTER" "$RLC_BED"

if [[ ! -s "$RLC_BED" ]]; then
    echo -e "\e[31m❌ ERROR: Failed to create RLC BED file.\e[0m"
    conda deactivate
    exit 1
fi

cp "$RLC_BED" "$MERGED_MASK"
echo -e "✅ BED file created and saved to $MERGED_MASK\n"

# -------------------------
# Load High-Quality Samples
# -------------------------
if [[ ! -f "$HIGH_QUALITY_SAMPLES" ]]; then
    echo -e "\e[31m❌ ERROR: High quality sample list ($HIGH_QUALITY_SAMPLES) not found. Run Step 5b first.\e[0m"
    conda deactivate
    exit 1
fi

mapfile -t HQ_SAMPLES < "$HIGH_QUALITY_SAMPLES"
VCF_FILES=()

for SAMPLE in "${HQ_SAMPLES[@]}"; do
    VCF_PATH="$SNIPPY_VCF_DIR/${SAMPLE}/${SAMPLE}.vcf" 
    if [[ -f "$VCF_PATH" ]]; then
        VCF_FILES+=("$VCF_PATH")
    else
        echo "⚠ Warning: Snippy VCF not found for sample $SAMPLE at $VCF_PATH"
    fi
done

if [[ ${#VCF_FILES[@]} -eq 0 ]]; then
    echo "❌ No VCF files found for high-quality samples."
    conda deactivate
    exit 1
fi

echo "📁 Found ${#VCF_FILES[@]} VCF files for SNP QC and filtering"
echo "📉 SNP Count QC threshold: Min=${MIN_RAW_SNPS}"
echo "----------------------------------------"

# -------------------------
# Filter VCFs
# -------------------------
FILTERED_VCF_PATHS=()

for VCF in "${VCF_FILES[@]}"; do
    SAMPLE=$(basename "$(dirname "$VCF")")
    OUTPUT_VCF="$TB_FILTER_DIR/${SAMPLE}_snps.filtered.vcf"

    echo -e "\n🔹 Sample: $SAMPLE"

    if [[ -f "$OUTPUT_VCF" ]]; then
        echo "⚠ Filtered VCF already exists, skipping."
        FILTERED_VCF_PATHS+=("$OUTPUT_VCF")
        continue
    fi

    # Raw SNP count
    SNP_COUNT=$(grep -v "^#" "$VCF" | wc -l)

    if [[ "$SNP_COUNT" -lt "$MIN_RAW_SNPS" ]]; then
        echo "Raw SNPs: $SNP_COUNT ❌ REJECTED (below min $MIN_RAW_SNPS)"
        echo "$SAMPLE,REJECTED,$SNP_COUNT,$MIN_RAW_SNPS" >> "$SNP_FAILED_LOG"
        continue
    fi

    echo "Raw SNPs: $SNP_COUNT ✅ PASS"

    # Run variant filtering
    tb_variant_filter --region_filter "$REGION_FILTER" "$VCF" "$OUTPUT_VCF"

    if [[ ! -s "$OUTPUT_VCF" ]]; then
        echo "⚠ Warning: Filtered VCF is empty."
    else
        MASKED_COUNT=$(grep -v "^#" "$OUTPUT_VCF" | wc -l)
        echo "Masking applied: $MASKED_COUNT positions"
        echo "Filtered VCF saved: $OUTPUT_VCF"
        FILTERED_VCF_PATHS+=("$OUTPUT_VCF")
    fi
done

# -------------------------
# Completion summary
# -------------------------
echo -e "\n----------------------------------------"
echo "🎯 TB Variant Filtering completed"
echo "   Total VCFs processed: ${#VCF_FILES[@]}"
echo "   Passed QC (for downstream analysis): ${#FILTERED_VCF_PATHS[@]}"
echo "   Rejected samples logged at: $SNP_FAILED_LOG"
echo "🧩 Final consensus mask: $MERGED_MASK"
echo "----------------------------------------"

# -------------------------
# Deactivate Conda
# -------------------------
conda deactivate

