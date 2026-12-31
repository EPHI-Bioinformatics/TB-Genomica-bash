#!/bin/bash
set -euo pipefail

# =========================================
# Step 7: TB variant filtering (farhat_rlc mask)
#   - the BED mask now uses the chromosome name found in the reference FASTA,
#     and the name is checked against the VCFs, so masking can no longer be
#     silently skipped because of an H37Rv / NC_000962.3 mismatch
#   - reports how many variants each mask removes
#   - one failed sample no longer stops the step
# =========================================
echo -e "\n📊 Running Step 7: TB Variant Filtering (farhat_rlc mask + SNP count QC)\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

REGION_FILTER="farhat_rlc"
MERGED_MASK="$MERGED_MASK_FILE"
SNP_FAILED_LOG="$CSV_DIR/rejected_by_snp_count.csv"
MASK_STATS="$CSV_DIR/variant_filter_stats.csv"

mkdir -p "$MASK_DIR" "$CSV_DIR" "$TB_FILTER_DIR"
[[ -f "$SNP_FAILED_LOG" ]] || echo "Sample,Status,Raw_SNP_Count,Threshold_Min" > "$SNP_FAILED_LOG"
[[ -f "$MASK_STATS" ]] || echo "Sample,Raw_variants,Kept_after_mask,Removed_by_mask" > "$MASK_STATS"

conda_activate "$ENV_TBVARIANTFILTER"
command -v tb_variant_filter >/dev/null      || { echo "❌ tb_variant_filter not found"; exit 1; }
command -v tb_region_list_to_bed >/dev/null  || { echo "❌ tb_region_list_to_bed not found"; exit 1; }

trap 'conda deactivate 2>/dev/null || true' EXIT

# -------------------------
# Create the BED mask with the reference's own chromosome name
# -------------------------
RLC_BED="$MASK_DIR/RLC_Marin2022.bed"
echo "📁 Creating the $REGION_FILTER BED mask (chromosome name: $REF_CHROM)"
tb_region_list_to_bed --chromosome_name "$REF_CHROM" "$REGION_FILTER" "$RLC_BED"

if [[ ! -s "$RLC_BED" ]]; then
    echo -e "\e[31m❌ ERROR: Failed to create the RLC BED file.\e[0m"
    exit 1
fi
RLC_BP=$(awk '{s += $3 - $2} END {print s+0}' "$RLC_BED")
echo "   RLC regions: $(wc -l < "$RLC_BED") ($RLC_BP bp)"

# -------------------------
# Drug-resistance genes, read from the reference GFF
# -------------------------
# Their coordinates come from $REFERENCE_GFF, so they always match the
# annotation actually in use rather than any hard-coded position list.
DR_BP=0
if [[ "$MASK_DR_GENES" == "1" ]]; then
    echo "🧬 Building the drug-resistance gene mask from $(basename "$REFERENCE_GFF")"
    echo "   Padding: ${DR_GENE_PADDING} bp each side (promoter mutations)"

    REF_LEN=$(awk '!/^>/ {n += length($0)} END {print n}' "$REFERENCE_GENOME")

    printf '%s\n' $DR_GENES | awk 'NF' | sort -u > "$MASK_DIR/.dr_gene_list.txt"

    awk -v OFS='\t' -v chrom="$REF_CHROM" -v pad="$DR_GENE_PADDING" \
        -v reflen="$REF_LEN" -v listfile="$MASK_DIR/.dr_gene_list.txt" \
        -v foundfile="$MASK_DIR/.dr_found.txt" '
        BEGIN {
            while ((getline g < listfile) > 0)
                if (g != "") { want[tolower(g)] = 1; orig[tolower(g)] = g }
        }
        /^#/ { next }
        $3 == "gene" || $3 == "CDS" || $3 == "pseudogene" || $3 == "rRNA" {
            attr = $9
            n = split(attr, kv, ";")
            hit = ""
            for (i = 1; i <= n; i++) {
                split(kv[i], p, "=")
                key = tolower(p[1]); val = p[2]
                gsub(/^[ \t"]+|[ \t"]+$/, "", key)
                gsub(/^[ \t"]+|[ \t"]+$/, "", val)
                if (key == "gene" || key == "name" || key == "locus_tag" || key == "gene_synonym") {
                    m = split(val, syn, ",")
                    for (j = 1; j <= m; j++) {
                        sv = syn[j]
                        gsub(/^[ \t]+|[ \t]+$/, "", sv)
                        if (tolower(sv) in want) { hit = tolower(sv); break }
                    }
                }
                if (hit != "") break
            }
            if (hit != "") {
                start = $4 - 1 - pad; if (start < 0) start = 0
                end = $5 + pad; if (reflen > 0 && end > reflen) end = reflen
                print chrom, start, end, orig[hit]
                found[orig[hit]] = 1
            }
        }
        END { for (g in found) print g > foundfile }
    ' "$REFERENCE_GFF" | sort -k2,2n -u > "$DR_GENE_BED"

    if [[ ! -s "$DR_GENE_BED" ]]; then
        echo -e "\e[33m   ⚠ No drug-resistance gene matched the GFF attributes.\e[0m"
        echo "     Check that $REFERENCE_GFF has gene= / Name= / locus_tag= fields."
        echo "     Continuing with the RLC mask only."
    else
        N_WANTED=$(wc -l < "$MASK_DIR/.dr_gene_list.txt")
        N_FOUND=$(sort -u "$MASK_DIR/.dr_found.txt" 2>/dev/null | wc -l)
        DR_BP=$(awk '{s += $3 - $2} END {print s+0}' "$DR_GENE_BED")
        echo "   Genes matched: $N_FOUND of $N_WANTED ($(wc -l < "$DR_GENE_BED") regions, $DR_BP bp)"
        # LC_ALL=C on both sides: a UTF-8 locale collates case-insensitively
        # ("ahpC" < "Rv0678") while comm compares bytes ("Rv0678" < "ahpC"),
        # which makes comm reject its own sorted input. || true keeps a
        # cosmetic diagnostic from aborting the whole step.
        MISSING=$(LC_ALL=C comm -23 \
                      <(LC_ALL=C sort -u "$MASK_DIR/.dr_gene_list.txt") \
                      <(LC_ALL=C sort -u "$MASK_DIR/.dr_found.txt" 2>/dev/null) \
                  2>/dev/null | tr '\n' ' ' || true)
        if [[ -n "${MISSING// /}" ]]; then
            echo "   Not found in the GFF: ${MISSING% }"
            echo "   (a gene annotated only by its Rv number is still masked;"
            echo "    it just appears here under its other name)"
        fi
        echo "   Masked genes are named in column 4 of $DR_GENE_BED"
    fi
    rm -f "$MASK_DIR/.dr_gene_list.txt" "$MASK_DIR/.dr_found.txt"
else
    echo "🧬 MASK_DR_GENES=0 — resistance genes are kept in the tree and distances."
    : > "$DR_GENE_BED"
fi

# -------------------------
# Merge the RLC and DR-gene regions into the final mask
# -------------------------
cat "$RLC_BED" ${DR_BP:+"$DR_GENE_BED"} 2>/dev/null \
  | awk 'NF >= 3' | sort -k1,1 -k2,2n \
  | awk -v OFS='\t' '
      NR == 1 { c = $1; s = $2; e = $3; next }
      $1 == c && $2 <= e { if ($3 > e) e = $3; next }
      { print c, s, e; c = $1; s = $2; e = $3 }
      END { if (NR > 0) print c, s, e }
    ' > "$MERGED_MASK"

MASK_REGIONS=$(wc -l < "$MERGED_MASK")
MASK_BP=$(awk '{s += $3 - $2} END {print s+0}' "$MERGED_MASK")
echo -e "\n✅ Final mask: $MERGED_MASK"
echo "   $MASK_REGIONS regions, $MASK_BP bp total (RLC $RLC_BP bp + DR genes $DR_BP bp, overlaps merged)"
echo "   Step 8 writes N at these positions, so they are excluded from the"
echo -e "   alignment, the tree and the SNP distances.\n"

# -------------------------
# High-quality samples
# -------------------------
if [[ ! -s "$HIGH_QUALITY_SAMPLES" ]]; then
    echo -e "\e[31m❌ ERROR: High-quality sample list not found or empty: $HIGH_QUALITY_SAMPLES\e[0m"
    echo "Run step 5b first."
    exit 1
fi
mapfile -t HQ_SAMPLES < <(sed 's/\r//g' "$HIGH_QUALITY_SAMPLES" | awk 'NF' | sort -uV)

VCF_FILES=()
for SAMPLE in "${HQ_SAMPLES[@]}"; do
    VCF_PATH="$SNIPPY_DIR/${SAMPLE}/${SAMPLE}.vcf"
    if [[ -s "$VCF_PATH" ]]; then
        VCF_FILES+=("$VCF_PATH")
    else
        echo -e "\e[33m⚠ No Snippy VCF for $SAMPLE at $VCF_PATH\e[0m"
    fi
done

if (( ${#VCF_FILES[@]} == 0 )); then
    echo -e "\e[31m❌ No VCF files found for the high-quality samples.\e[0m"
    exit 1
fi

# -------------------------
# Check the mask name matches the VCF contig name
# -------------------------
FIRST_VCF="${VCF_FILES[0]}"
VCF_CHROM=$(grep -v "^#" "$FIRST_VCF" | head -n1 | cut -f1 || true)
if [[ -n "$VCF_CHROM" && "$VCF_CHROM" != "$REF_CHROM" ]]; then
    echo -e "\e[31m❌ ERROR: chromosome name mismatch.\e[0m"
    echo "   Reference FASTA uses: $REF_CHROM"
    echo "   Snippy VCFs use:      $VCF_CHROM"
    echo "   The mask would match nothing, so no region would be excluded."
    echo "   Make the FASTA header and the VCFs agree, then re-run steps 4 and 7."
    exit 1
fi

TOTAL=${#VCF_FILES[@]}
echo "📁 $TOTAL VCF files for SNP-count QC and filtering"
echo "📉 Minimum raw variants per sample: $MIN_RAW_SNPS"
echo "----------------------------------------"

N_DONE=0; N_SKIP=0; N_REJECT=0; REJECTED=()
I=0

for VCF in "${VCF_FILES[@]}"; do
    I=$((I + 1))
    SAMPLE=$(basename "$(dirname "$VCF")")
    OUTPUT_VCF="$TB_FILTER_DIR/${SAMPLE}_snps.filtered.vcf"

    echo -e "\n🔹 [$I/$TOTAL] \e[34m$SAMPLE\e[0m"

    if [[ -s "$OUTPUT_VCF" ]]; then
        grep -q "^$SAMPLE," "$MASK_STATS" || {
            RAW=$(grep -vc "^#" "$VCF" || true); KEPT0=$(grep -vc "^#" "$OUTPUT_VCF" || true)
            echo "$SAMPLE,$RAW,$KEPT0,$(( RAW - KEPT0 ))" >> "$MASK_STATS"
        }
        echo "   ⏭  Filtered VCF already exists — skipping."
        N_SKIP=$((N_SKIP + 1)); continue
    fi

    SNP_COUNT=$(grep -vc "^#" "$VCF" || true)

    if (( SNP_COUNT < MIN_RAW_SNPS )); then
        echo -e "   Raw variants: $SNP_COUNT \e[31m❌ REJECTED (below $MIN_RAW_SNPS)\e[0m"
        append_unique "$SNP_FAILED_LOG" "$SAMPLE" "$SAMPLE,REJECTED,$SNP_COUNT,$MIN_RAW_SNPS"
        N_REJECT=$((N_REJECT + 1)); REJECTED+=("$SAMPLE ($SNP_COUNT variants)"); continue
    fi
    echo -e "   Raw variants: $SNP_COUNT \e[32m✅ PASS\e[0m"

    RC=0
    tb_variant_filter --region_filter "$REGION_FILTER" "$VCF" "$OUTPUT_VCF" >/dev/null 2>&1 || RC=$?

    if (( RC != 0 )) || [[ ! -s "$OUTPUT_VCF" ]]; then
        echo -e "\e[31m   ❌ tb_variant_filter failed (exit $RC) or produced an empty file.\e[0m"
        rm -f "$OUTPUT_VCF"
        append_unique "$SNP_FAILED_LOG" "$SAMPLE" "$SAMPLE,FAILED,$SNP_COUNT,$MIN_RAW_SNPS"
        N_REJECT=$((N_REJECT + 1)); REJECTED+=("$SAMPLE (filter failed)"); continue
    fi

    KEPT=$(grep -vc "^#" "$OUTPUT_VCF" || true)
    REMOVED=$(( SNP_COUNT - KEPT ))
    echo "$SAMPLE,$SNP_COUNT,$KEPT,$REMOVED" >> "$MASK_STATS"
    echo "   Masked out: $REMOVED | kept: $KEPT"
    N_DONE=$((N_DONE + 1))
done

# A mask that removes nothing across every sample means it is not working
if [[ -s "$MASK_STATS" ]] && (( $(wc -l < "$MASK_STATS") > 1 )); then
    TOTAL_REMOVED=$(awk -F, 'NR>1 {s += $4} END {print s+0}' "$MASK_STATS")
    if (( TOTAL_REMOVED == 0 )); then
        echo -e "\n\e[33m⚠ WARNING: the mask removed no variants in any sample.\e[0m"
        echo "   Check that $MERGED_MASK covers the same coordinates as the VCFs."
    fi
fi

echo -e "\n================================================"
echo "✅ STEP 07 COMPLETE"
echo "   Filtered now:   $N_DONE"
echo "   Already done:   $N_SKIP"
echo "   Rejected:       $N_REJECT"
if (( N_REJECT > 0 )); then
    printf '     - %s\n' "${REJECTED[@]}"
    echo "   Details: $SNP_FAILED_LOG"
fi
echo "   Mask:           $MERGED_MASK"
echo "   Per-sample stats: $MASK_STATS"
echo "================================================"
