#!/bin/bash
set -euo pipefail

# =========================================
# Step 11: MultiQC Report Generation
# Aggregates Fastp, Qualimap, Snippy, TBProfiler, IQ-TREE
# =========================================
echo -e "\n🔹 Running Step 11: MultiQC Report Generation (Final Report)\n"

# -------------------------
# Load configuration
# -------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

# -------------------------
# Define output directories
# -------------------------
mkdir -p "$MULTIQC_DIR"
FINAL_OUTPUT_DIR="$MULTIQC_DIR/final_combined_report"
mkdir -p "$FINAL_OUTPUT_DIR"

# -------------------------
# Skip if final MultiQC report already exists
# -------------------------
if [[ -f "$FINAL_OUTPUT_DIR/multiqc_report.html" ]]; then
    echo "⚠ Skipping MultiQC run — report already exists at $FINAL_OUTPUT_DIR/multiqc_report.html"
    echo "If you want to regenerate, please remove the existing report."
    exit 0
fi

# -------------------------
# Activate Conda environment
# -------------------------
conda_activate "$ENV_MULTIQC"

# -------------------------
# Input directories for MultiQC
# -------------------------
REPORT_INPUTS=(
    "$FASTP_DIR"      # Fastp HTML/JSON
    "$QUALIMAP_DIR"   # Qualimap reports
    "$SNIPPY_DIR"     # Snippy outputs
    "$TBPROFILER_DIR" # TBProfiler results
    "$IQTREE_DIR"     # IQ-TREE logs/statistics
)

# -------------------------
# Validate input directories
# -------------------------
VALID_INPUTS=()
echo "📁 Scanning directories for MultiQC integration..."
for DIR in "${REPORT_INPUTS[@]}"; do
    if [[ -d "$DIR" && $(find "$DIR" -mindepth 1 | wc -l) -gt 0 ]]; then
        VALID_INPUTS+=("$DIR")
        echo "   [✓] Including: $(basename "$DIR")"
    else
        echo "   [✗] Skipping: $(basename "$DIR") (Directory not found or empty)"
    fi
done

if [[ ${#VALID_INPUTS[@]} -eq 0 ]]; then
    echo -e "\e[31m❌ ERROR: No valid input directories found for MultiQC. Exiting.\e[0m"
    conda deactivate
    exit 1
fi

# -------------------------
# Run MultiQC
# -------------------------
echo -e "\n🚀 Generating MultiQC report from ${#VALID_INPUTS[@]} sources..."
if multiqc "${VALID_INPUTS[@]}" -o "$FINAL_OUTPUT_DIR" ${MULTIQC_FORCE:-}; then
    FINAL_REPORT_PATH=$(find "$FINAL_OUTPUT_DIR" -maxdepth 1 -name "multiqc_report.html" | head -n1)
    echo -e "\e[32m✅ MultiQC report generated successfully!\e[0m"
    echo "📄 Report location: $FINAL_REPORT_PATH"
else
    echo -e "\e[31m❌ MultiQC report generation failed.\e[0m"
    conda deactivate
    exit 1
fi

# -------------------------
# Deactivate environment
# -------------------------
conda deactivate

echo -e "\n================================================"
echo "✅ STEP 11 COMPLETE"
echo "================================================"

