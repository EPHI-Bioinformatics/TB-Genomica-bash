#!/bin/bash
set -euo pipefail

# =========================================
# Step 8: masked consensus genome per sample
#   - the combined FASTA is rebuilt from the per-sample files only, so
#     re-running no longer appends every sample to it again
#   - samples above MAX_N_RATIO_CONSENSUS are moved aside, not silently used
#   - per-sample masked fractions survive a resume
#   - every consensus is checked against the reference length
# =========================================
echo -e "\n🔹 Running Step 8: Masked Consensus Generation\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

conda_activate "$ENV_CONSENSUS"
for t in bcftools bgzip tabix; do
    command -v "$t" >/dev/null || { echo "❌ $t not found in $ENV_CONSENSUS"; exit 1; }
done
trap 'conda deactivate 2>/dev/null || true' EXIT

MERGED_MASK="$MERGED_MASK_FILE"
if [[ ! -s "$MERGED_MASK" ]]; then
    echo -e "\e[31m❌ ERROR: Masking file not found: $MERGED_MASK. Run step 7 first.\e[0m"
    exit 1
fi
MASK_BP=$(awk '{s += $3 - $2} END {print s+0}' "$MERGED_MASK")
echo "🧩 Mask: $MERGED_MASK ($(wc -l < "$MERGED_MASK") regions, $MASK_BP bp)"
if [[ -s "$DR_GENE_BED" ]]; then
    echo "   Includes the drug-resistance genes, so they are left out of the"
    echo "   alignment, the tree and the SNP distances."
fi
echo "🧬 Reference: $REFERENCE_GENOME (chromosome: $REF_CHROM)"

STATS_DIR="$CONSENSUS_DIR/.stats"
HIGH_N_DIR="$CONSENSUS_DIR/high_N_excluded"
MASKED_LOG="$CONSENSUS_DIR/consensus_masked_fraction.tsv"
COMBINED_FASTA="$CONSENSUS_DIR/all_samples_consensus.fasta"
FAILED_LOG="$CSV_DIR/consensus_failed_samples.csv"
mkdir -p "$CONSENSUS_DIR" "$STATS_DIR" "$HIGH_N_DIR" "$CSV_DIR"
[[ -f "$FAILED_LOG" ]] || echo "Sample,Status,Reason" > "$FAILED_LOG"

REF_LENGTH=$(awk '!/^>/ {n += length($0)} END {print n}' "$REFERENCE_GENOME")
echo "📏 Reference length: $REF_LENGTH bp"
echo "🚫 Dropping consensus sequences with more than $(awk -v r="$MAX_N_RATIO_CONSENSUS" 'BEGIN{printf "%.0f", r*100}')% N"

# -------------------------
# High-quality samples with a filtered VCF
# -------------------------
if [[ ! -s "$HIGH_QUALITY_SAMPLES" ]]; then
    echo -e "\e[31m❌ ERROR: High-quality sample list not found or empty: $HIGH_QUALITY_SAMPLES\e[0m"
    exit 1
fi
SAMPLE_LIST=$(analysis_sample_list)
echo "📋 Sample list: $SAMPLE_LIST"
mapfile -t HQ_SAMPLES < <(sed 's/\r//g' "$SAMPLE_LIST" | awk 'NF' | sort -uV)

TARGETS=()
for SAMPLE_ID in "${HQ_SAMPLES[@]}"; do
    if [[ -s "$TB_FILTER_DIR/${SAMPLE_ID}_snps.filtered.vcf" ]]; then
        TARGETS+=("$SAMPLE_ID")
    else
        echo -e "\e[33m⚠ No filtered VCF for $SAMPLE_ID — skipping (rejected in step 7?).\e[0m"
    fi
done

if (( ${#TARGETS[@]} == 0 )); then
    echo -e "\e[31m❌ No filtered VCFs found. Check step 7 output.\e[0m"
    exit 1
fi

TOTAL=${#TARGETS[@]}
echo "📁 $TOTAL filtered VCFs for consensus generation."

N_DONE=0; N_SKIP=0; N_FAIL=0; N_HIGHN=0; FAILED_SAMPLES=()
I=0

for SAMPLE_ID in "${TARGETS[@]}"; do
    I=$((I + 1))
    VCF="$TB_FILTER_DIR/${SAMPLE_ID}_snps.filtered.vcf"
    OUTPUT_FASTA="$CONSENSUS_DIR/${SAMPLE_ID}.fasta"
    STAT_FILE="$STATS_DIR/${SAMPLE_ID}.tsv"

    echo -e "\n🧬 [$I/$TOTAL] \e[34m$SAMPLE_ID\e[0m"

    if [[ -s "$OUTPUT_FASTA" && -s "$STAT_FILE" ]]; then
        if [[ "$MERGED_MASK" -nt "$OUTPUT_FASTA" ]]; then
            echo -e "\e[33m   ↻ Mask is newer than this consensus — rebuilding.\e[0m"
        elif [[ "$VCF" -nt "$OUTPUT_FASTA" ]]; then
            echo -e "\e[33m   ↻ Filtered VCF is newer than this consensus — rebuilding.\e[0m"
        else
            echo -e "\e[33m   ⏭  Consensus already exists — skipping.\e[0m"
            N_SKIP=$((N_SKIP + 1)); continue
        fi
    fi
    rm -f "$OUTPUT_FASTA" "$STAT_FILE" "$HIGH_N_DIR/${SAMPLE_ID}.fasta"

    # Compress and index the VCF (rebuild if older than the VCF)
    VCF_BGZ="$VCF.gz"
    if [[ ! -s "$VCF_BGZ" || "$VCF" -nt "$VCF_BGZ" ]]; then
        bgzip -c "$VCF" > "$VCF_BGZ"
        tabix -f -p vcf "$VCF_BGZ"
    fi
    [[ -s "$VCF_BGZ.tbi" ]] || tabix -f -p vcf "$VCF_BGZ"

    # SNPs only, so the consensus keeps the reference length
    SNP_ONLY_VCF="$SCRATCH_DIR/${SAMPLE_ID}.snps_only.vcf.gz"
    RC=0
    bcftools view -v snps "$VCF_BGZ" -Oz -o "$SNP_ONLY_VCF" 2>/dev/null || RC=$?
    if (( RC == 0 )); then
        tabix -f -p vcf "$SNP_ONLY_VCF" 2>/dev/null || RC=$?
    fi
    if (( RC == 0 )); then
        bcftools consensus -f "$REFERENCE_GENOME" -m "$MERGED_MASK" --missing N \
            -o "$OUTPUT_FASTA" "$SNP_ONLY_VCF" 2>/dev/null || RC=$?
    fi
    rm -f "$SNP_ONLY_VCF" "$SNP_ONLY_VCF.tbi"

    if (( RC != 0 )) || [[ ! -s "$OUTPUT_FASTA" ]]; then
        echo -e "\e[31m   ❌ bcftools failed (exit $RC) — no consensus written.\e[0m"
        rm -f "$OUTPUT_FASTA"
        append_unique "$FAILED_LOG" "$SAMPLE_ID" "$SAMPLE_ID,FAILED,bcftools consensus exit $RC"
        N_FAIL=$((N_FAIL + 1)); FAILED_SAMPLES+=("$SAMPLE_ID (bcftools failed)"); continue
    fi

    # Header must be the bare sample ID (IQ-TREE and the SNP matrix rely on it)
    sed -i "1s|.*|>${SAMPLE_ID}|" "$OUTPUT_FASTA"

    # Length and N fraction in one pass
    read -r SEQ_LEN N_COUNT < <(awk '
        !/^>/ { seq = seq toupper($0) }
        END { n = gsub(/N/, "N", seq); print length(seq), n+0 }' "$OUTPUT_FASTA")
    FRACTION=$(awk -v n="$N_COUNT" -v t="$SEQ_LEN" 'BEGIN {if (t>0) printf "%.4f", n/t; else print "NA"}')

    if [[ "$SEQ_LEN" != "$REF_LENGTH" ]]; then
        echo -e "\e[31m   ❌ Length $SEQ_LEN bp does not match the reference ($REF_LENGTH bp).\e[0m"
        mv -f "$OUTPUT_FASTA" "$HIGH_N_DIR/${SAMPLE_ID}.fasta"
        append_unique "$FAILED_LOG" "$SAMPLE_ID" "$SAMPLE_ID,FAILED,Length $SEQ_LEN != reference $REF_LENGTH"
        N_FAIL=$((N_FAIL + 1)); FAILED_SAMPLES+=("$SAMPLE_ID (wrong length)"); continue
    fi

    if awk -v f="$FRACTION" -v m="$MAX_N_RATIO_CONSENSUS" 'BEGIN {exit !(f > m)}'; then
        PCT=$(awk -v f="$FRACTION" 'BEGIN {printf "%.1f", f*100}')
        echo -e "\e[31m   ❌ ${PCT}% N — above the limit; excluded from the alignment.\e[0m"
        mv -f "$OUTPUT_FASTA" "$HIGH_N_DIR/${SAMPLE_ID}.fasta"
        printf "%s\t%s\tEXCLUDED_HIGH_N\n" "$SAMPLE_ID" "$FRACTION" > "$STAT_FILE"
        echo "$SAMPLE_ID,EXCLUDED,High N fraction ${PCT}% (limit $(awk -v m="$MAX_N_RATIO_CONSENSUS" 'BEGIN{printf "%.0f", m*100}')%)" >> "$FAILED_LOG"
        N_HIGHN=$((N_HIGHN + 1)); FAILED_SAMPLES+=("$SAMPLE_ID (${PCT}% N)"); continue
    fi

    printf "%s\t%s\tPASS\n" "$SAMPLE_ID" "$FRACTION" > "$STAT_FILE"
    PCT=$(awk -v f="$FRACTION" 'BEGIN {printf "%.2f", f*100}')
    echo -e "\e[32m   ✅ Consensus written ($SEQ_LEN bp, ${PCT}% N).\e[0m"
    N_DONE=$((N_DONE + 1))
done

# -------------------------
# Masked-fraction table (rebuilt from the per-sample stats)
# -------------------------
{
    printf "Sample_ID\tFraction_Masked\tStatus\n"
    find "$STATS_DIR" -maxdepth 1 -name "*.tsv" -exec cat {} + 2>/dev/null | sort -V
} > "$MASKED_LOG"

# -------------------------
# Combined FASTA: built from the per-sample files only
# -------------------------
echo -e "\n🔗 Building the combined FASTA..."
: > "$COMBINED_FASTA"
N_IN_COMBINED=0
while IFS= read -r f; do
    cat "$f" >> "$COMBINED_FASTA"
    N_IN_COMBINED=$((N_IN_COMBINED + 1))
done < <(find "$CONSENSUS_DIR" -maxdepth 1 -type f -name "*.fasta" \
             ! -name "all_samples_consensus.fasta" | sort -V)

# Guard against duplicate IDs, which would break the SNP matrix
DUPES=$(grep "^>" "$COMBINED_FASTA" | sort | uniq -d || true)
if [[ -n "$DUPES" ]]; then
    echo -e "\e[31m❌ Duplicate sample IDs in the combined FASTA:\e[0m"
    echo "$DUPES" | sed 's/^/     /'
    exit 1
fi

echo -e "\n================================================"
echo "✅ STEP 08 COMPLETE"
echo "   Generated now:    $N_DONE"
echo "   Already done:     $N_SKIP"
echo "   Excluded (high N):$N_HIGHN"
echo "   Failed:           $N_FAIL"
if (( N_FAIL + N_HIGHN > 0 )); then
    printf '     - %s\n' "${FAILED_SAMPLES[@]}"
    echo "   Details: $FAILED_LOG"
    echo "   Excluded sequences kept in: $HIGH_N_DIR"
fi
echo "   Sequences in the combined FASTA: $N_IN_COMBINED"
echo "   Combined FASTA:  $COMBINED_FASTA"
echo "   Masked fraction: $MASKED_LOG"
echo "================================================"
