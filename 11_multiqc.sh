#!/bin/bash
set -euo pipefail

# =========================================
# Step 11: MultiQC report
#   - rebuilds the report when newer QC files exist, instead of skipping
#     forever once a report has been written (set MULTIQC_FORCE=0 to keep
#     the old behaviour)
# =========================================
echo -e "\n🔹 Running Step 11: MultiQC Report Generation\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

FINAL_OUTPUT_DIR="$MULTIQC_DIR/final_combined_report"
REPORT="$FINAL_OUTPUT_DIR/multiqc_report.html"
MULTIQC_FORCE="${MULTIQC_FORCE:-1}"
mkdir -p "$FINAL_OUTPUT_DIR"

if [[ -s "$REPORT" && "$MULTIQC_FORCE" != "1" ]]; then
    echo "⚠ Report already exists and MULTIQC_FORCE=0 — skipping."
    echo "   $REPORT"
    exit 0
fi

conda_activate "$ENV_MULTIQC"
command -v multiqc >/dev/null || { echo "❌ multiqc not found in $ENV_MULTIQC"; exit 1; }
trap 'conda deactivate 2>/dev/null || true' EXIT

# -------------------------
# Only the samples that passed the coverage filter (step 5b), and the
# mixed-infection screen (7b) when it has removed any. Set MULTIQC_ALL=1 to
# include the rejected samples as well, which is sometimes what you want when
# reviewing why a run went badly.
# -------------------------
SAMPLE_LIST=$(analysis_sample_list)
IGNORE_ARGS=()
if [[ "${MULTIQC_ALL:-0}" != "1" && -s "$SAMPLE_LIST" ]]; then
    discover_samples "$FASTP_DIR"
    if (( ${#SAMPLES[@]} > 0 )); then
        # LC_ALL=C throughout: comm compares bytes, so both inputs must be
        # byte-sorted. A UTF-8 locale collates "_" and digits differently.
        mapfile -t EXCLUDED < <(LC_ALL=C comm -23 \
            <(printf '%s\n' "${SAMPLES[@]}" | LC_ALL=C sort -u) \
            <(sed 's/\r//g' "$SAMPLE_LIST" | awk 'NF' | LC_ALL=C sort -u) \
            2>/dev/null || true)
        for EX in ${EXCLUDED[@]+"${EXCLUDED[@]}"}; do
            [[ -n "$EX" ]] && IGNORE_ARGS+=(--ignore-samples "$EX")
        done
    fi
    echo "📋 Sample list: $SAMPLE_LIST ($(sed 's/\r//g' "$SAMPLE_LIST" | awk 'NF' | wc -l) samples)"
    (( ${#IGNORE_ARGS[@]} > 0 )) && \
        echo "   Leaving out $(( ${#IGNORE_ARGS[@]} / 2 )) sample(s) that did not pass QC (MULTIQC_ALL=1 to include them)"
else
    echo "📋 Including every sample found (MULTIQC_ALL=1)"
fi

REPORT_INPUTS=(
    "$FASTP_DIR"      # fastp JSON reports
    "$QUALIMAP_DIR"   # Qualimap reports
    "$SNIPPY_DIR"     # Snippy outputs
    "$TBPROFILER_DIR" # TB-Profiler results
    "$IQTREE_DIR"     # IQ-TREE logs
    "$CONCORDANCE_DIR" # tb_tool_comparison_mqc.csv (three-tool comparison table)
    "$DR_COV_DIR"      # tb_dr_coverage_mqc.csv (resistance-gene coverage)
    "$MYKROBE_DIR"     # Mykrobe master CSV
    "$TBTAMR_DIR"      # tbtAMR master CSVs
)

VALID_INPUTS=()
echo "📁 Scanning directories..."
for DIR in "${REPORT_INPUTS[@]}"; do
    if [[ -d "$DIR" ]] && find "$DIR" -mindepth 1 -print -quit | grep -q .; then
        VALID_INPUTS+=("$DIR")
        echo "   [✓] $(basename "$DIR")"
    else
        echo "   [✗] $(basename "$DIR") (missing or empty)"
    fi
done

if (( ${#VALID_INPUTS[@]} == 0 )); then
    echo -e "\e[31m❌ ERROR: no valid input directories for MultiQC.\e[0m"
    exit 1
fi

# Build the overview tables first: the coverage gate, the species screen and
# the mixed-infection verdict live in the pipeline's own CSVs, which MultiQC
# cannot auto-detect, so without this the report omits exactly the screens
# that decide whether a sample is usable.
# The custom tables have to honour the same restriction as the report
# itself, or they list samples that appear in no other module.
MQC_SAMPLE_ARG=""
[[ "${MULTIQC_ALL:-0}" != "1" && -s "$SAMPLE_LIST" ]] && MQC_SAMPLE_ARG="$SAMPLE_LIST"
MQC_EXTRA="$FINAL_OUTPUT_DIR/custom_tables"
mkdir -p "$MQC_EXTRA"
python3 "$SCRIPT_DIR/make_mqc_tables.py" "$MQC_EXTRA" \
    "qc=$CSV_DIR/sample_qc_metrics.csv" \
    "kraken=$KRAKEN_DIR/kraken2_summary.csv" \
    "mixed=$MIXED_DIR/mixed_infection_summary.csv" \
    "tbprofiler=$TBPROFILER_DIR/tbprofiler_summary_final.csv" \
    "clusters=$SNP_CLUSTER_DIR/TB_Cluster_Assignments.csv" \
    "virulence=$VIRULENCE_DIR/tb_virulence_mqc.csv" \
    "samples=$MQC_SAMPLE_ARG" || \
    echo -e "\e[33m   ⚠ overview tables could not be built; continuing.\e[0m"
[[ -d "$MQC_EXTRA" ]] && VALID_INPUTS+=("$MQC_EXTRA")
for _d in "$MIXED_DIR" "$KRAKEN_DIR" "$VIRULENCE_DIR" "$SNP_CLUSTER_DIR"; do
    [[ -d "$_d" ]] && VALID_INPUTS+=("$_d")
done

echo -e "\n🚀 Generating the report from ${#VALID_INPUTS[@]} sources..."
MQC_LOG="$FINAL_OUTPUT_DIR/multiqc_run.log"
mkdir -p "$FINAL_OUTPUT_DIR"
RC=0
# --filename pins the output name. Without it MultiQC derives the file name
# from --title, so the report lands as "TB-Genomica_QC_..._multiqc_report.html"
# and a check for multiqc_report.html fails even though MultiQC succeeded.
# The config collapses the per-file rows ("105_S2", "105_S2.kreport",
# "105_S2_stats") into one row per sample and replaces Kraken's own General
# Statistics columns with the MTBC share and the next most abundant taxon.
MQC_CONFIG_ARG=()
if [[ -s "$SCRIPT_DIR/multiqc_config.yaml" ]]; then
    MQC_CONFIG_ARG=(--config "$SCRIPT_DIR/multiqc_config.yaml")
    echo "   Config: $SCRIPT_DIR/multiqc_config.yaml"
else
    echo -e "\e[33m   \u26a0 multiqc_config.yaml not found beside the scripts;\e[0m"
    echo -e "\e[33m     samples will appear as one row per file again.\e[0m"
fi

multiqc "${VALID_INPUTS[@]}" -o "$FINAL_OUTPUT_DIR" --force \
        ${IGNORE_ARGS[@]+"${IGNORE_ARGS[@]}"} \
        ${MQC_CONFIG_ARG[@]+"${MQC_CONFIG_ARG[@]}"} \
        --filename multiqc_report \
        --title "TB-Genomica QC ($INSTITUTION)" > "$MQC_LOG" 2>&1 || RC=$?

# Accept a report under any name, in case a MultiQC version ignores --filename.
if [[ ! -s "$REPORT" ]]; then
    FOUND=$(find "$FINAL_OUTPUT_DIR" -maxdepth 1 -name "*multiqc_report*.html" \
                 -size +0 2>/dev/null | head -1)
    [[ -n "$FOUND" ]] && REPORT="$FOUND"
fi

if (( RC != 0 )); then
    echo -e "\e[31m❌ MultiQC exited $RC. Last lines of $MQC_LOG:\e[0m"
    tail -n 15 "$MQC_LOG" 2>/dev/null | sed 's/^/   /'
    exit 1
fi
if [[ ! -s "$REPORT" ]]; then
    echo -e "\e[31m❌ MultiQC exited 0 but wrote no report into $FINAL_OUTPUT_DIR.\e[0m"
    echo "   Files it did write:"
    ls -1 "$FINAL_OUTPUT_DIR" 2>/dev/null | sed 's/^/     /' | head -10
    tail -n 15 "$MQC_LOG" 2>/dev/null | sed 's/^/   /'
    exit 1
fi

echo -e "\n================================================"
echo "✅ STEP 11 COMPLETE"
echo "   Report: $REPORT"
echo "================================================"
