#!/bin/bash
set -euo pipefail

# =========================================
# Step 12: Transmission clustering from the FASTA alignment
#   - works straight from one FASTA (no per-sample files needed)
#   - uses the TB-Profiler summary as the annotation source
#   - outputs the SNP distance matrix, cluster tables and a heatmap
#     with hierarchical clustering
# =========================================
echo -e "\n🔬 Running Step 12: SNP Distance Clustering\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

OUT_DIR="${SNP_CLUSTER_DIR:-$RESULTS_DIR/snp_clustering}"
mkdir -p "$OUT_DIR"

# -------------------------
# Input: the alignment, else the combined consensus, else the consensus folder
# -------------------------
INPUT_FASTA="${CLUSTER_INPUT_FASTA:-}"
if [[ -z "$INPUT_FASTA" ]]; then
    for CAND in "$MSA_DIR/mafft_aligned.fasta" \
                "$CONSENSUS_DIR/all_samples_consensus.fasta" \
                "$CONSENSUS_DIR"; do
        if [[ -s "$CAND" || -d "$CAND" ]]; then INPUT_FASTA="$CAND"; break; fi
    done
fi

if [[ -z "$INPUT_FASTA" ]]; then
    echo -e "\e[31m❌ No alignment or consensus genomes found.\e[0m"
    echo "   Looked for: $MSA_DIR/mafft_aligned.fasta"
    echo "               $CONSENSUS_DIR/all_samples_consensus.fasta"
    echo "   Run steps 8 and 9 first, or set CLUSTER_INPUT_FASTA."
    exit 1
fi
echo "🧬 Input:      $INPUT_FASTA"

# -------------------------
# Annotation: the TB-Profiler summary (optional)
# -------------------------
ANNOTATION="${CLUSTER_ANNOTATION:-}"
if [[ -z "$ANNOTATION" ]]; then
    for CAND in "$TBPROFILER_DIR/tbprofiler_summary_final.csv" \
                "$TBPROFILER_DIR/transmission_dynamics_metadata.csv"; do
        if [[ -s "$CAND" ]]; then ANNOTATION="$CAND"; break; fi
    done
fi
if [[ -n "$ANNOTATION" ]]; then
    echo "🏷  Annotation: $ANNOTATION"
else
    echo -e "\e[33m⚠ No TB-Profiler summary found — figures will have no lineage/resistance rows.\e[0m"
fi

echo "📏 Thresholds: recent <=${SNP_RECENT} SNPs | probable <=${SNP_PROBABLE} SNPs"
echo "📂 Output:     $OUT_DIR"

# -------------------------
# Environment
# -------------------------
if conda_activate_soft "$ENV_TRANSMISSION"; then
    trap 'conda deactivate 2>/dev/null || true' EXIT
else
    echo -e "\e[33mℹ $ENV_TRANSMISSION not found — using the current Python.\e[0m"
fi

python3 - <<'PY' || { echo -e "\e[31m❌ Missing Python packages. Create the environment from README section 3.3.\e[0m"; exit 1; }
import importlib.util, sys
missing = [m for m in ("numpy", "pandas", "scipy", "matplotlib")
           if importlib.util.find_spec(m) is None]
if missing:
    print("   missing: " + ", ".join(missing)); sys.exit(1)
PY

# -------------------------
# Run
# -------------------------
CMD=(python3 "$SCRIPT_DIR/snp_clustering.py"
     --fasta "$INPUT_FASTA"
     --output-dir "$OUT_DIR"
     --threshold "$SNP_RECENT"
     --probable "$SNP_PROBABLE")
[[ -n "$ANNOTATION" ]] && CMD+=(--annotation "$ANNOTATION")
[[ -n "${LABEL_PREFIX:-}" ]] && CMD+=(--label-prefix "$LABEL_PREFIX")
SAMPLE_LIST=$(analysis_sample_list)
[[ -s "$SAMPLE_LIST" ]] && CMD+=(--samples "$SAMPLE_LIST")

"${CMD[@]}"

echo -e "\n================================================"
echo "✅ STEP 12 COMPLETE"
echo "   Distance matrix : $OUT_DIR/TB_SNP_Distance_Matrix.csv"
echo "   Cluster table   : $OUT_DIR/TB_Cluster_Assignments.csv"
echo "   Cluster summary : $OUT_DIR/TB_Cluster_Summary.csv"
echo "   Close pairs     : $OUT_DIR/TB_Close_Pairs.csv"
echo "   Report          : $OUT_DIR/TB_Clustering_Report.txt"
echo "   Heatmap         : $OUT_DIR/TB_SNP_Heatmap_Clustering.pdf"
echo "   Dendrogram      : $OUT_DIR/TB_Clustering_Dendrogram.pdf"
echo "================================================"
