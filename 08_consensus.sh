#!/bin/bash
set -euo pipefail

# =========================================
# Step 8: Single Consensus Generation per Sample (Fixed Length)
# Generates masked consensus per sample with missing/low coverage positions as N.
# Filters for SNPs only to ensure all output FASTAs match Reference length.
# =========================================
echo -e "\n🔹 Running Step 8: Single Consensus Generation per Sample for Matrix Analysis\n"

# -------------------------
# Load configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

# -------------------------
# Activate Conda environment
# -------------------------
conda_activate "$ENV_CONSENSUS"

# -------------------------
# Check reference FASTA and Mask file
# -------------------------
if [[ ! -f "$REFERENCE_GENOME" ]]; then
    echo "❌ ERROR: Reference genome file not found: $REFERENCE_GENOME"
    conda deactivate
    exit 1
fi

MERGED_MASK="$MERGED_MASK_FILE"
if [[ ! -f "$MERGED_MASK" ]]; then
    echo -e "\e[31m❌ ERROR: Masking file not found: $MERGED_MASK. Ensure Step 7 ran successfully.\e[0m"
    conda deactivate
    exit 1
fi
echo "🧩 Using mask: $MERGED_MASK"

# -------------------------
# Prepare consensus directories
# -------------------------
mkdir -p "$CONSENSUS_DIR"
MASKED_LOG="$CONSENSUS_DIR/consensus_masked_fraction.tsv"
echo -e "Sample_ID\tFraction_Masked" > "$MASKED_LOG"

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

for SAMPLE_ID in "${HQ_SAMPLES[@]}"; do
    VCF_PATH="$TB_FILTER_DIR/${SAMPLE_ID}_snps.filtered.vcf"
    if [[ -f "$VCF_PATH" ]]; then
        VCF_FILES+=("$VCF_PATH")
    else
        echo "⚠️ Warning: Filtered VCF not found for sample: $SAMPLE_ID. Skipping consensus."
    fi
done

if [[ ${#VCF_FILES[@]} -eq 0 ]]; then
    echo "❌ No filtered VCFs found for high-quality samples. Check Step 7 output."
    conda deactivate
    exit 1
fi

echo "📁 Found ${#VCF_FILES[@]} filtered VCFs for consensus generation."

# -------------------------
# Generate consensus per sample
# -------------------------
for VCF in "${VCF_FILES[@]}"; do
    SAMPLE_ID=$(basename "$VCF" "_snps.filtered.vcf")
    OUTPUT_FASTA="$CONSENSUS_DIR/${SAMPLE_ID}.fasta"

    echo -e "\n🧬 Generating consensus for \e[34m$SAMPLE_ID\e[0m"

    if [[ -f "$OUTPUT_FASTA" ]]; then
        echo -e "\e[33m⚠ Skipping $SAMPLE_ID: Consensus already exists\e[0m"
        continue
    fi

    VCF_BGZ="$VCF.gz"
    if [[ ! -f "$VCF_BGZ" ]]; then
        bgzip -c "$VCF" > "$VCF_BGZ"
        tabix -p vcf "$VCF_BGZ"
    fi

    SNP_ONLY_VCF="${VCF_BGZ%.vcf.gz}.snps_only.vcf.gz"
    bcftools view -v snps "$VCF_BGZ" -Oz -o "$SNP_ONLY_VCF"
    tabix -p vcf "$SNP_ONLY_VCF"

    bcftools consensus \
        -f "$REFERENCE_GENOME" \
        -m "$MERGED_MASK" \
        --missing N \
        -o "$OUTPUT_FASTA" \
        "$SNP_ONLY_VCF"

    rm "$SNP_ONLY_VCF" "$SNP_ONLY_VCF.tbi"

    if [[ -s "$OUTPUT_FASTA" ]]; then
        sed -i "1s/.*/>${SAMPLE_ID}/" "$OUTPUT_FASTA"
        echo -e "\e[32m✅ Consensus generated (Fixed Length): $OUTPUT_FASTA\e[0m"

        SEQ=$(grep -v "^>" "$OUTPUT_FASTA" | tr -d "\n" | tr '[:lower:]' '[:upper:]')
        TOTAL_BASES=$(echo "$SEQ" | tr -cd "ACGTN" | wc -c)
        MASKED_BASES=$(echo "$SEQ" | tr -cd "N" | wc -c)
        FRACTION=$(awk -v m="$MASKED_BASES" -v t="$TOTAL_BASES" 'BEGIN{if(t>0) printf "%.4f", m/t; else print "NA"}')
        echo -e "$SAMPLE_ID\t$FRACTION" >> "$MASKED_LOG"
    else
        echo -e "\e[31m❌ Warning: Consensus FASTA for $SAMPLE_ID is empty or failed.\e[0m"
    fi
done

# -------------------------
# Concatenate all consensus FASTAs (FINAL STEP)
# -------------------------
COMBINED_FASTA="$CONSENSUS_DIR/all_samples_consensus.fasta"

echo -e "\n🔗 Concatenating all consensus FASTAs into:"
echo "   $COMBINED_FASTA"

cat "$CONSENSUS_DIR"/*.fasta > "$COMBINED_FASTA"

echo -e "\e[32m✅ Multi-FASTA ready for transmission clustering\e[0m"

# -------------------------
# Deactivate Conda
# -------------------------
conda deactivate

echo -e "\n================================================"
echo "✅ STEP 08 COMPLETE"
echo "   All FASTAs are now aligned to reference length."
echo "   Masked fraction per sample saved in: $MASKED_LOG"
echo "   Combined FASTA: $COMBINED_FASTA"
echo "================================================"

