#!/bin/bash
set -euo pipefail

# =========================================
# Step 9: MAFFT MSA (WHOLE-GENOME SAFE MODE)
# Model: FFT-based (auto) – Stable for MTB WGS
# =========================================

echo -e "\n🔹 Running Step 9: MAFFT Multiple Sequence Alignment (Stable – MTB WGS)\n"

# -------------------------
# Load configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

INPUT_CONSENSUS_DIR="$CONSENSUS_DIR"
OUTPUT_MSA_DIR="$MSA_DIR"
OUTPUT_MSA_FILE="${OUTPUT_MSA_DIR}/mafft_aligned.fasta"
TEMP_INPUT_FILE="${OUTPUT_MSA_DIR}/all_consensus_temp.fasta"

# 🔹 High-quality sample list (AUTHORITATIVE)
HQ_SAMPLE_LIST="../results/csv_output/high_quality_samples.txt"

mkdir -p "$OUTPUT_MSA_DIR"

# -------------------------
# Activate MAFFT environment
# -------------------------
conda_activate "$ENV_MAFFT"

command -v mafft >/dev/null || {
    echo "❌ MAFFT not found in environment"
    conda deactivate
    exit 1
}

echo "✅ MAFFT found"

# -------------------------
# Load high-quality sample IDs
# -------------------------
if [[ ! -s "$HQ_SAMPLE_LIST" ]]; then
    echo "❌ ERROR: High-quality sample list not found or empty: $HQ_SAMPLE_LIST"
    conda deactivate
    exit 1
fi

# Clean IDs (remove carriage returns and sort)
HQ_IDS=$(sed 's/\r//g' "$HQ_SAMPLE_LIST" | sort -u)
HQ_COUNT=$(echo "$HQ_IDS" | wc -l)

if [[ "$HQ_COUNT" -lt 2 ]]; then
    echo "❌ ERROR: Need ≥2 high-quality samples, found $HQ_COUNT"
    conda deactivate
    exit 1
fi

echo "✅ Target: $HQ_COUNT high-quality samples"

# -------------------------
# Resume logic: check MSA completeness vs HQ list
# -------------------------
RE_RUN=false

if [[ -s "$OUTPUT_MSA_FILE" ]]; then
    echo "ℹ️ Existing MSA found. Checking sample consistency..."
    MSA_IDS=$(grep "^>" "$OUTPUT_MSA_FILE" | sed 's/^>//' | sed 's/\r//g' | sort -u)
    
    # Check if existing alignment matches our HQ list exactly
    if ! diff <(echo "$HQ_IDS") <(echo "$MSA_IDS") >/dev/null; then
        echo "⚠️ Sample mismatch (HQ list vs current alignment) — re-running MAFFT"
        rm -f "$OUTPUT_MSA_FILE"
        RE_RUN=true
    else
        echo "✅ Existing MSA is up-to-date. Skipping alignment."
    fi
else
    echo "ℹ️ No existing MSA found — proceeding to alignment"
    RE_RUN=true
fi

# -------------------------
# Run MAFFT if needed
# -------------------------
if [[ "$RE_RUN" = true ]]; then
    echo "🔗 Collecting specific consensus files (ignoring duplicates)..."
    > "$TEMP_INPUT_FILE"

    for ID in $HQ_IDS; do
        # Finds file named EXACTLY ID.fasta or ID_consensus.fasta
        FILE=$(find "$INPUT_CONSENSUS_DIR" -maxdepth 1 -type f \( -name "${ID}.fasta" -o -name "${ID}_consensus.fasta" \) | head -n 1)
        
        if [[ -f "$FILE" ]]; then
            # Clean header to be JUST the ID (IQ-TREE safe)
            echo ">$ID" >> "$TEMP_INPUT_FILE"
            grep -v "^>" "$FILE" >> "$TEMP_INPUT_FILE"
        else
            echo "⚠️ Warning: No consensus file found for sample $ID in $INPUT_CONSENSUS_DIR"
        fi
    done

    # Final check of temp file
    PREPED_COUNT=$(grep -c "^>" "$TEMP_INPUT_FILE")
    echo "📊 Prepared $PREPED_COUNT sequences for MAFFT."

    if [[ "$PREPED_COUNT" -lt 2 ]]; then
        echo "❌ ERROR: Insufficient sequences for alignment."
        rm -f "$TEMP_INPUT_FILE"
        conda deactivate
        exit 1
    fi

    echo "🚀 Running MAFFT (memory-safe, whole-genome mode)..."

    # Memory-safe MAFFT for large bacterial genomes
    # --parttree avoids building a full distance matrix in memory
    # --thread 1 ensures minimal memory usage
    mafft \
        --auto \
        --parttree \
        --maxiterate 0 \
        --thread 1 \
        "$TEMP_INPUT_FILE" \
        > "$OUTPUT_MSA_FILE"

    rm -f "$TEMP_INPUT_FILE"

    # -------------------------
    # Post-run validation
    # -------------------------
    FINAL_COUNT=$(grep "^>" "$OUTPUT_MSA_FILE" | wc -l)
    if [[ "$FINAL_COUNT" -ne "$PREPED_COUNT" ]]; then
        echo "❌ ERROR: Alignment sequence count mismatch!"
    else
        echo "✅ MAFFT alignment complete ($FINAL_COUNT samples)"
    fi
fi


# -------------------------
# Cleanup
# -------------------------
conda deactivate

echo -e "\n================================================"
echo "✅ STEP 09 COMPLETE – CLEAN MTB WGS MSA"
echo "================================================"

