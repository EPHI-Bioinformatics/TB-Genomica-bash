#!/bin/bash
set -euo pipefail

# =========================================
# Step 10: IQ-TREE3 Phylogeny (Resume-Safe, Sample-Aware)
# Optimized for MTB WGS (Stable & Reproducible)
# =========================================

echo -e "\n🌳 Running Step 10: IQ-TREE3 Maximum Likelihood Phylogeny (Smart Resume)\n"

# -------------------------
# Load configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

# -------------------------
# Activate Conda environment
# -------------------------
conda_activate "$ENV_IQTREE"

command -v iqtree3 >/dev/null || {
    echo "❌ iqtree3 not found in environment $ENV_IQTREE"
    conda deactivate
    exit 1
}

echo "✅ IQ-TREE3 found"

# -------------------------
# Directories
# -------------------------
INPUT_MSA_DIR="$MSA_DIR"
OUTPUT_IQTREE_DIR="$IQTREE_DIR"
mkdir -p "$OUTPUT_IQTREE_DIR"

# -------------------------
# Locate MSA files (UPDATED)
# -------------------------
MSA_FILES=$(find "$INPUT_MSA_DIR" -maxdepth 1 -type f -name "mafft_aligned.fasta")

if [[ -z "$MSA_FILES" ]]; then
    echo "❌ No MAFFT-aligned FASTA files found in $INPUT_MSA_DIR"
    conda deactivate
    exit 1
fi

# -------------------------
# Process each MSA
# -------------------------
for INPUT_MSA_FILE in $MSA_FILES; do
    MSA_BASENAME=$(basename "$INPUT_MSA_FILE" .fasta)
    PREFIX="$OUTPUT_IQTREE_DIR/$MSA_BASENAME"

    TREE_FILE="${PREFIX}.treefile"
    LOG_FILE="${PREFIX}.log"

    echo -e "\n📁 Processing MSA: $MSA_BASENAME"

    # -------------------------
    # Extract sample IDs from MSA
    # -------------------------
    MSA_IDS=$(grep "^>" "$INPUT_MSA_FILE" | sed 's/^>//' | sort -u)
    MSA_COUNT=$(echo "$MSA_IDS" | wc -l)

    if [[ "$MSA_COUNT" -lt 2 ]]; then
        echo "⚠️ MSA contains <2 sequences ($MSA_COUNT). Skipping."
        continue
    fi

    # -------------------------
    # Resume logic: validate existing tree
    # -------------------------
    if [[ -s "$TREE_FILE" && -s "$LOG_FILE" ]]; then
        echo "ℹ️ Existing tree found. Validating sample consistency..."

        TREE_IDS=$(grep -E "^Sequence|^Reading alignment file" "$LOG_FILE" \
                   | grep -oP "(?<=sequence )[^\s]+" \
                   | sort -u || true)

        if [[ -n "$TREE_IDS" ]] && diff <(echo "$MSA_IDS") <(echo "$TREE_IDS") >/dev/null; then
            echo "✅ Tree already matches current MSA samples ($MSA_COUNT). Reusing."
            continue
        else
            echo "⚠️ Sample set changed since last IQ-TREE run."
            echo "➡️ Re-running IQ-TREE to maintain consistency."
            rm -f "${PREFIX}".*
        fi
    fi

    # -------------------------
    # Build IQ-TREE command (MTB WGS SAFE)
    # -------------------------
    IQTREE_CMD=(
        iqtree3
        -s "$INPUT_MSA_FILE"
        -nt AUTO
        -m GTR+F+I+G4
        -bb 1000
        --alrt 1000
        -safe
        -pre "$PREFIX"
    )

    # Optional outgroup rooting
    if [[ -f "$OUTGROUP" ]]; then
        OUTGROUP_NAME=$(grep "^>" "$OUTGROUP" | head -n1 | sed 's/^>//')
        [[ -n "$OUTGROUP_NAME" ]] && IQTREE_CMD+=("-o" "$OUTGROUP_NAME")
    fi

    # -------------------------
    # Run IQ-TREE
    # -------------------------
    echo "🚀 Running IQ-TREE3 ($MSA_COUNT samples, MTB WGS model)..."
    "${IQTREE_CMD[@]}"

    # -------------------------
    # Post-run validation
    # -------------------------
    if [[ -s "$TREE_FILE" ]]; then
        echo "✅ Phylogeny complete for $MSA_BASENAME"
    else
        echo "❌ IQ-TREE failed for $MSA_BASENAME (check logs)"
    fi
done

# -------------------------
# Cleanup
# -------------------------
conda deactivate

echo -e "\n================================================"
echo "🎉 STEP 10 COMPLETE — STABLE, SAMPLE-AWARE PHYLOGENIES"
echo "================================================"

