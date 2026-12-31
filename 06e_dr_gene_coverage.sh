#!/usr/bin/env bash
# 06e_dr_gene_coverage.sh — depth and breadth over the resistance genes.
#
# Mean genome depth says nothing about whether rpoB or pncA specifically had
# reads. A "susceptible" call in a gene with no coverage is not evidence of
# susceptibility, it is absence of data. This step measures each resistance
# gene in each sample so those calls can be qualified or excluded.
#
# Reads: the Snippy BAMs from step 4 and $DR_REGIONS_BED.
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

echo -e "\n🧬 Running Step 6e: Resistance-gene coverage"

[[ -s "$DR_REGIONS_BED" ]] || {
    echo -e "\e[33m⚠ No region BED at $DR_REGIONS_BED — skipping.\e[0m"
    echo "   Set DR_REGIONS_BED to a BED of resistance genes to enable this step."
    exit 0
}
conda_activate "$ENV_SNIPPY"
require_bin samtools

mkdir -p "$DR_COV_DIR"
LONG_CSV="$DR_COV_DIR/dr_gene_coverage_long.csv"

N_REGIONS=$(awk 'NF >= 3 && $0 !~ /^(#|track|browser)/' "$DR_REGIONS_BED" | wc -l)
BED_BP=$(awk 'NF >= 3 && $0 !~ /^(#|track|browser)/ {s += $3 - $2} END {print s+0}' "$DR_REGIONS_BED")
BED_CHROM=$(awk 'NF >= 3 && $0 !~ /^(#|track|browser)/ {print $1; exit}' "$DR_REGIONS_BED")
echo "📄 Regions: $DR_REGIONS_BED ($N_REGIONS regions, $BED_BP bp, chromosome $BED_CHROM)"
echo "🔎 Adequate = >= ${DR_COV_MIN_BREADTH} of the gene at >= ${DR_COV_MIN_DEPTH}x"

if [[ "$BED_CHROM" != "$REF_CHROM" ]]; then
    echo -e "\e[31m❌ The BED uses '$BED_CHROM' but the reference chromosome is '$REF_CHROM'.\e[0m"
    echo "   Coverage would come back as zero everywhere. Fix the BED's first column."
    exit 1
fi

# Use the quality-filter list, not analysis_samples.txt: step 7b writes that
# file AFTER this step, so analysis_sample_list() would return the previous
# run's set and silently measure the wrong samples.
SAMPLE_LIST="$HIGH_QUALITY_SAMPLES"

# Defined here for the same reason as in step 6c: it was referenced in the
# failure branch but never assigned, so under `set -u` one bad sample would
# have aborted the whole step instead of being recorded and skipped.
FAILED_LOG="$CSV_DIR/dr_gene_coverage_failed_samples.csv"
mkdir -p "$CSV_DIR"
[[ -f "$FAILED_LOG" ]] || echo "Sample,Status,Reason" > "$FAILED_LOG"
mapfile -t TARGETS < <(sed 's/\r//g' "$SAMPLE_LIST" | awk 'NF' | sort -uV)
(( ${#TARGETS[@]} > 0 )) || { echo "❌ No samples in $SAMPLE_LIST"; exit 1; }
echo "📁 ${#TARGETS[@]} sample(s) to measure"

# A changed BED or sample set invalidates the table, so rebuild it.
if [[ -s "$LONG_CSV" ]]; then
    if [[ "$DR_REGIONS_BED" -nt "$LONG_CSV" ]]; then
        echo "   Region BED is newer than the table — rebuilding."
        rm -f "$LONG_CSV"
    else
        HAVE=$(tail -n +2 "$LONG_CSV" | cut -d, -f1 | sort -u | wc -l)
        if (( HAVE == ${#TARGETS[@]} )); then
            echo "   ✅ Already measured for all ${#TARGETS[@]} sample(s) — skipping to collation."
        else
            echo "   Table covers $HAVE of ${#TARGETS[@]} samples — rebuilding."
            rm -f "$LONG_CSV"
        fi
    fi
fi

N_OK=0; N_MISS=0; I=0
if [[ ! -s "$LONG_CSV" ]]; then
  for S in "${TARGETS[@]}"; do
    I=$((I + 1))
    BAM="$SNIPPY_DIR/$S/snps.bam"
    [[ -s "$BAM" ]] || BAM="$SNIPPY_DIR/$S/${S}.bam"
    printf "\n🔹 [%d/%d] %s\n" "$I" "${#TARGETS[@]}" "$S"
    if [[ ! -s "$BAM" ]]; then
        echo -e "   \e[33m⚠ No BAM found in $SNIPPY_DIR/$S — skipping.\e[0m"
        N_MISS=$((N_MISS + 1)); continue
    fi
    [[ -s "$BAM.bai" ]] || samtools index "$BAM" 2>/dev/null || true
    if samtools depth -a -b "$DR_REGIONS_BED" "$BAM" 2>/dev/null \
         | DR_COV_MIN_DEPTH="$DR_COV_MIN_DEPTH" DR_COV_MIN_BREADTH="$DR_COV_MIN_BREADTH" \
           python3 -I "$SCRIPT_DIR/dr_gene_coverage.py" "$S" "$DR_REGIONS_BED" "$LONG_CSV"; then
        N_OK=$((N_OK + 1))
    else
        echo -e "   \e[31m❌ depth calculation failed.\e[0m"
        append_unique "$FAILED_LOG" "$S" "$S,FAILED,dr gene coverage"
        N_MISS=$((N_MISS + 1))
    fi
  done
fi

echo -e "\n📋 Collating..."
python3 -I "$SCRIPT_DIR/collate_dr_coverage.py" "$LONG_CSV" "$DR_COV_DIR" \
        "$CONCORDANCE_DIR/resistance_concordance.csv"

echo -e "\n================================================"
echo "✅ STEP 06e COMPLETE"
echo "   Measured:  $N_OK | missing BAM: $N_MISS"
echo "   Per-gene:  $LONG_CSV"
echo "   Matrices:  $DR_COV_DIR/dr_gene_mean_depth_matrix.csv"
echo "              $DR_COV_DIR/dr_gene_breadth10x_matrix.csv"
echo "   By gene:   $DR_COV_DIR/dr_gene_summary_by_gene.csv"
echo "   Flagged:   $DR_COV_DIR/dr_gene_coverage_flagged.csv"
[[ -s "$DR_COV_DIR/dr_calls_on_low_coverage.csv" ]] && \
  echo "   Calls to treat with caution: $DR_COV_DIR/dr_calls_on_low_coverage.csv"
echo "================================================"
