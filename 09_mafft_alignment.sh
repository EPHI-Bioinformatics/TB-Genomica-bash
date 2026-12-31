#!/bin/bash
set -euo pipefail

# =========================================
# Step 9: multiple sequence alignment
#
# The step 8 consensus genomes are built by substituting SNPs into H37Rv, so
# they are all exactly the reference length and already match position by
# position. Re-aligning them is therefore unnecessary, and a whole-genome
# MAFFT run on bacterial genomes is slow, memory-hungry and can introduce
# gaps that shift true SNP positions.
#
# Default behaviour: verify that every sequence has the reference length and
# write the alignment directly (fast, exact).
# Set RUN_MAFFT=1 to force a real MAFFT run instead, e.g. when the input
# sequences are not reference-anchored:
#     RUN_MAFFT=1 bash 09_mafft_alignment.sh
# =========================================
echo -e "\n🔹 Running Step 9: Multiple Sequence Alignment\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

RUN_MAFFT="${RUN_MAFFT:-0}"
OUTPUT_MSA_FILE="$MSA_DIR/mafft_aligned.fasta"
INPUT_LIST="$MSA_DIR/.aligned_samples.txt"
TEMP_INPUT_FILE="$SCRATCH_DIR/all_consensus_temp.fasta"
mkdir -p "$MSA_DIR"

# -------------------------
# Which samples: high-quality AND with a consensus that passed step 8
# -------------------------
if [[ ! -s "$HIGH_QUALITY_SAMPLES" ]]; then
    echo -e "\e[31m❌ ERROR: High-quality sample list not found or empty: $HIGH_QUALITY_SAMPLES\e[0m"
    exit 1
fi

TARGETS=()
while IFS= read -r ID; do
    [[ -n "$ID" ]] || continue
    [[ -s "$CONSENSUS_DIR/${ID}.fasta" ]] && TARGETS+=("$ID")
done < <(sed 's/\r//g' "$(analysis_sample_list)" | awk 'NF' | sort -uV)

if (( ${#TARGETS[@]} < 2 )); then
    echo -e "\e[31m❌ ERROR: need at least 2 consensus genomes, found ${#TARGETS[@]}.\e[0m"
    echo "   Check step 8 output in $CONSENSUS_DIR"
    exit 1
fi
echo "✅ ${#TARGETS[@]} consensus genomes to align"

# -------------------------
# Resume: is the existing alignment built from exactly these samples?
SNP_MSA_FILE="$MSA_DIR/snp_alignment.fasta"

build_snp_alignment() {
    [[ "${MAKE_SNP_ALIGNMENT:-1}" == "1" ]] || return 0
    # rebuild when missing or older than the alignment it comes from
    if [[ -s "$SNP_MSA_FILE" && ! "$OUTPUT_MSA_FILE" -nt "$SNP_MSA_FILE" ]]; then
        echo "   SNP alignment already current: $SNP_MSA_FILE"
        return 0
    fi
    echo -e "\n🔬 Reducing the alignment to its variable sites..."
    if python3 -I "$SCRIPT_DIR/extract_snp_alignment.py" \
            "$OUTPUT_MSA_FILE" "$SNP_MSA_FILE" \
            --max-missing "${SNP_MAX_MISSING:-1.0}"; then
        echo "   SNP alignment:   $SNP_MSA_FILE"
    else
        echo -e "\e[33m   ⚠ SNP extraction failed — step 10 will use the full alignment.\e[0m"
        rm -f "$SNP_MSA_FILE"
    fi
}

# -------------------------
printf '%s\n' "${TARGETS[@]}" > "$INPUT_LIST.new"
# The outgroup is appended to the alignment further down, so the expected id
# list has to carry it here too -- otherwise this comparison is 107 unsorted
# ids against 108 sorted ones and can never match, and the alignment is
# rebuilt on every run even when nothing changed.
OG_NAME=""
if [[ -s "$OUTGROUP" ]]; then
    OG_NAME=$(awk '/^>/ {sub(/^>/,""); print $1; exit}' "$OUTGROUP")
    if [[ -n "$OG_NAME" ]] && ! printf '%s\n' "${TARGETS[@]}" | grep -qx "$OG_NAME"; then
        echo "$OG_NAME" >> "$INPUT_LIST.new"
    fi
fi
sort -uV -o "$INPUT_LIST.new" "$INPUT_LIST.new"
if [[ -s "$OUTPUT_MSA_FILE" ]]; then
    MSA_IDS=$(grep "^>" "$OUTPUT_MSA_FILE" | sed 's/^>//' | sed 's/\r//g' | sort -uV)
    if diff <(cat "$INPUT_LIST.new") <(echo "$MSA_IDS") >/dev/null 2>&1; then
        echo "✅ Existing alignment already covers exactly these samples — skipping."
        mv -f "$INPUT_LIST.new" "$INPUT_LIST"
        build_snp_alignment
        echo -e "\n✅ STEP 09 COMPLETE (unchanged): $OUTPUT_MSA_FILE"
        [[ -s "$SNP_MSA_FILE" ]] && echo "   SNP alignment: $SNP_MSA_FILE"
        exit 0
    fi
    echo "⚠️  Sample set has changed — rebuilding the alignment."
    rm -f "$OUTPUT_MSA_FILE"
fi

# -------------------------
# Collect the sequences, one clean header per sample
# -------------------------
echo "🔗 Collecting consensus sequences..."
: > "$TEMP_INPUT_FILE"
for ID in "${TARGETS[@]}"; do
    echo ">$ID" >> "$TEMP_INPUT_FILE"
    grep -v "^>" "$CONSENSUS_DIR/${ID}.fasta" >> "$TEMP_INPUT_FILE"
done

# Optional outgroup, if it is not already present
if [[ -s "$OUTGROUP" ]]; then
    if [[ -n "$OG_NAME" ]] && ! printf '%s\n' "${TARGETS[@]}" | grep -qx "$OG_NAME"; then
        echo "🌱 Adding outgroup: $OG_NAME"
        echo ">$OG_NAME" >> "$TEMP_INPUT_FILE"
        grep -v "^>" "$OUTGROUP" >> "$TEMP_INPUT_FILE"
    fi
fi

PREPED_COUNT=$(grep -c "^>" "$TEMP_INPUT_FILE")
echo "📊 $PREPED_COUNT sequences prepared."

# -------------------------
# Are all sequences already the same length?
# -------------------------
mapfile -t LENGTHS < <(awk '/^>/ {if (n != "") print n; n = 0; next} {n += length($0)} END {if (n != "") print n}' "$TEMP_INPUT_FILE")
UNIQUE_LENGTHS=$(printf '%s\n' "${LENGTHS[@]}" | sort -u | wc -l)

if (( UNIQUE_LENGTHS == 1 )) && [[ "$RUN_MAFFT" != "1" ]]; then
    echo "✅ All sequences are ${LENGTHS[0]} bp and reference-anchored — no realignment needed."
    mv -f "$TEMP_INPUT_FILE" "$OUTPUT_MSA_FILE"
else
    if (( UNIQUE_LENGTHS > 1 )); then
        echo -e "\e[33m⚠ Sequences have $UNIQUE_LENGTHS different lengths — running MAFFT.\e[0m"
    else
        echo "ℹ️  RUN_MAFFT=1 — running MAFFT even though the lengths already match."
    fi

    conda_activate "$ENV_MAFFT"
    command -v mafft >/dev/null || { echo "❌ MAFFT not found in $ENV_MAFFT"; exit 1; }

    MAFFT_THREADS="${MAFFT_THREADS:-$THREADS}"
    echo "🚀 Running MAFFT (memory-safe whole-genome mode, $MAFFT_THREADS threads)..."

    RC=0
    run_watched "$MSA_DIR/mafft.log" \
        mafft --auto --parttree --maxiterate 0 --thread "$MAFFT_THREADS" \
              --out "$OUTPUT_MSA_FILE" "$TEMP_INPUT_FILE" || RC=$?

    conda deactivate 2>/dev/null || true

    if (( RC != 0 )) || [[ ! -s "$OUTPUT_MSA_FILE" ]]; then
        echo -e "\e[31m❌ MAFFT failed (exit $RC). See $MSA_DIR/mafft.log\e[0m"
        rm -f "$OUTPUT_MSA_FILE" "$TEMP_INPUT_FILE"
        exit 1
    fi
    rm -f "$TEMP_INPUT_FILE"
fi

# -------------------------
# Validation
# -------------------------
FINAL_COUNT=$(grep -c "^>" "$OUTPUT_MSA_FILE")
if (( FINAL_COUNT != PREPED_COUNT )); then
    echo -e "\e[31m❌ ERROR: alignment has $FINAL_COUNT sequences, expected $PREPED_COUNT.\e[0m"
    exit 1
fi
mv -f "$INPUT_LIST.new" "$INPUT_LIST"

ALN_LEN=$(awk '/^>/ {if (n) {print n; exit}; next} {n += length($0)}' "$OUTPUT_MSA_FILE")

# -------------------------
# SNP-only alignment (variable sites) for a fast tree
# -------------------------
build_snp_alignment

echo -e "\n================================================"
echo "✅ STEP 09 COMPLETE"
echo "   Sequences:       $FINAL_COUNT"
echo "   Alignment length: ${ALN_LEN:-?} bp"
echo "   Alignment:       $OUTPUT_MSA_FILE"
[[ -s "$SNP_MSA_FILE" ]] && echo "   SNP alignment:   $SNP_MSA_FILE"
echo "================================================"
