#!/bin/bash
set -euo pipefail

# =========================================
# Step 7b: Mixed-infection screen
#   Two M. tuberculosis strains in one sample inflate its SNP distance to
#   everything else, which can break a real cluster or invent a false one.
#   Kraken2 cannot see this: both strains are still MTBC.
#
#   Runs here because this is the first point where everything it needs
#   exists — the Snippy VCFs (step 4), the mask (step 7) and the
#   TB-Profiler lineage calls (step 6) — and the last point before the
#   consensus, alignment, tree and clusters are built from them.
# =========================================
echo -e "\n🧬 Running Step 7b: Mixed-Infection Screen\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

OUT_DIR="${MIXED_DIR:-$RESULTS_DIR/mixed_infection}"
mkdir -p "$OUT_DIR"

if [[ ! -d "$SNIPPY_DIR" ]] || ! compgen -G "$SNIPPY_DIR/*/" >/dev/null; then
    echo -e "\e[31m❌ No Snippy output in $SNIPPY_DIR. Run step 4 first.\e[0m"
    exit 1
fi

TBP_RESULTS="$TBPROFILER_DIR/reports/results"
[[ -d "$TBP_RESULTS" ]] || TBP_RESULTS=""

echo "🧪 Snippy VCFs:   $SNIPPY_DIR"
[[ -s "$MERGED_MASK_FILE" ]] && echo "🧩 Mask:          $MERGED_MASK_FILE" \
                             || echo -e "\e[33m⚠ No mask found — repetitive regions will inflate the counts.\e[0m"
[[ -n "$TBP_RESULTS" ]] && echo "🏷  TB-Profiler:   $TBP_RESULTS" \
                        || echo -e "\e[33mℹ No TB-Profiler results — screening on heterozygous sites only.\e[0m"
echo "📏 Thresholds:    flag >=${MIXED_HET_WARN_PCT}% het sites | min depth ${MIXED_MIN_DP}"
echo "📂 Output:        $OUT_DIR"

# Python with no third-party requirement; matplotlib only adds the figure
if conda info --envs 2>/dev/null | awk '{print $1}' | grep -qx "$ENV_TRANSMISSION"; then
    conda_activate "$ENV_TRANSMISSION"
    trap 'conda deactivate 2>/dev/null || true' EXIT
fi

SAMPLE_LIST_ARG=()
[[ -s "$HIGH_QUALITY_SAMPLES" ]] && SAMPLE_LIST_ARG=(--samples "$HIGH_QUALITY_SAMPLES")
MASK_ARG=()
[[ -s "$MERGED_MASK_FILE" ]] && MASK_ARG=(--mask-bed "$MERGED_MASK_FILE")
TBP_ARG=()
[[ -n "$TBP_RESULTS" ]] && TBP_ARG=(--tbprofiler-dir "$TBP_RESULTS")
DR_ARG=()
[[ -s "$DR_GENE_BED" ]] && DR_ARG=(--dr-bed "$DR_GENE_BED")

# A heterozygous outlier that carries a non-MTBC mycobacterium is most
# likely reading those reads, not a second TB strain. Pass the species
# screen so the verdict says which.
SPECIES_SUMMARY="${KRAKEN_DIR:-$RESULTS_DIR/kraken2_screen}/kraken2_summary.csv"
SP_ARG=()
[[ -s "$SPECIES_SUMMARY" ]] && SP_ARG=(--species-summary "$SPECIES_SUMMARY")

python3 "$SCRIPT_DIR/detect_mixed_infection.py" \
    --snippy-dir "$SNIPPY_DIR" \
    --output-dir "$OUT_DIR" \
    --min-dp "$MIXED_MIN_DP" \
    --het-warn "$(awk -v p="$MIXED_HET_WARN_PCT" 'BEGIN{print p/100}')" \
    --het-fail "$(awk -v p="$MIXED_HET_FAIL_PCT" 'BEGIN{print p/100}')" \
    "${MASK_ARG[@]}" "${TBP_ARG[@]}" "${SAMPLE_LIST_ARG[@]}" "${DR_ARG[@]}" \
    "${SP_ARG[@]}"

# -------------------------
# Sample list for steps 8–14
# -------------------------
# Always written, so the list downstream steps use matches the current
# setting. EXCLUDE_MIXED=0 (default) keeps every high-quality sample.
SUMMARY="$OUT_DIR/mixed_infection_summary.csv"
if [[ -s "$HIGH_QUALITY_SAMPLES" && -s "$SUMMARY" ]]; then
    case "${EXCLUDE_MIXED:-0}" in
        1|2) DROP="yes"; WHAT="flagged" ;;
        *)   DROP="";    WHAT="" ;;
    esac

    if [[ -n "$DROP" ]]; then
        # Read the Status column by name with a real CSV parser. This used
        # awk -F, on $(NF-1), which stopped being Status once more columns
        # were appended, so EXCLUDE_MIXED dropped nothing and said nothing;
        # and a field now contains a comma, which splitting on commas
        # cannot handle.
        python3 -c '
import csv, sys
with open(sys.argv[1], newline="") as fh:
    for r in csv.DictReader(fh):
        if (r.get("Status") or "").strip() not in ("", "PASS"):
            print(r["Sample"])
' "$SUMMARY" | sort -u > "$OUT_DIR/.drop.txt"
        N_DROP=$(wc -l < "$OUT_DIR/.drop.txt")
        if (( N_DROP > 0 )); then
            grep -vxF -f "$OUT_DIR/.drop.txt" "$HIGH_QUALITY_SAMPLES" \
                > "$OUT_DIR/.keep.txt" || true
        else
            cp "$HIGH_QUALITY_SAMPLES" "$OUT_DIR/.keep.txt"
        fi
        N_KEEP=$(wc -l < "$OUT_DIR/.keep.txt")

        if (( N_KEEP < 2 )); then
            # Never leave the downstream steps with nothing to work on
            echo -e "\n\e[31m❌ Excluding $WHAT samples would leave only $N_KEEP sample(s).\e[0m"
            echo "   Keeping the full list instead. Review $OUT_DIR/mixed_infection_flagged.csv"
            echo "   and the figure: the thresholds probably need calibrating for this run."
            cp "$HIGH_QUALITY_SAMPLES" "$ANALYSIS_SAMPLES"
        else
            mv "$OUT_DIR/.keep.txt" "$ANALYSIS_SAMPLES"
            echo -e "\n\e[33m✂ EXCLUDE_MIXED=${EXCLUDE_MIXED} — $N_DROP $WHAT sample(s) removed from steps 8-14.\e[0m"
        fi
        rm -f "$OUT_DIR/.drop.txt" "$OUT_DIR/.keep.txt"
    else
        cp "$HIGH_QUALITY_SAMPLES" "$ANALYSIS_SAMPLES"
        echo -e "\nℹ Flagged samples are reported only; all $(wc -l < "$ANALYSIS_SAMPLES") remain in the analysis."
        echo "  EXCLUDE_MIXED=1 drops the flagged samples from steps 8-14."
    fi
    echo "  Downstream sample list: $ANALYSIS_SAMPLES ($(wc -l < "$ANALYSIS_SAMPLES") samples)"
fi

echo -e "\n================================================"
echo "✅ STEP 07b COMPLETE"
echo "   Summary:  $OUT_DIR/mixed_infection_summary.csv"
echo "   Flagged:  $OUT_DIR/mixed_infection_flagged.csv"
echo "   Report:   $OUT_DIR/mixed_infection_report.txt"
echo "   Figure:   $OUT_DIR/mixed_infection_het_distribution.png"
echo "   Page:     $OUT_DIR/mixed_infection.html  (click a sample for its own evidence)"
echo "   Heteroresistance sites:      $OUT_DIR/heteroresistance_sites.csv"
echo "   Catalogued heteroresistance: $OUT_DIR/heteroresistance_catalogued.csv"
echo "================================================"
