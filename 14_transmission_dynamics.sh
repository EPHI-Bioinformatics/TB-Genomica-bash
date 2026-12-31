#!/bin/bash
set -euo pipefail

# =========================================
# Step 14: Transmission network figures
#   - builds the network from the per-sample consensus genomes
#   - annotates nodes from the TB-Profiler summary
#   - outputs the network figure plus cluster tables
#
# Step 12 answers "who clusters with whom" as a matrix and heatmap.
# This step draws the same relationships as a graph, which is what you
# want for a transmission figure in a paper or a report.
# =========================================
echo -e "\n🕸  Running Step 14: Transmission network figures\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

OUT_DIR="${TRANSMISSION_DIR:-$RESULTS_DIR/transmission_dynamics}"
mkdir -p "$OUT_DIR"

# -------------------------
# Input: the per-sample consensus genomes
# -------------------------
CONS_DIR="${TRANSMISSION_CONSENSUS:-$CONSENSUS_DIR}"
if [[ ! -d "$CONS_DIR" ]]; then
    echo -e "\e[31m❌ Consensus directory not found: $CONS_DIR\e[0m"
    echo "   Run step 8 first."
    exit 1
fi
# -o binds loosely: without the parentheses the -maxdepth on the first
# branch would not constrain the second.
N_CONS=$(find "$CONS_DIR" -maxdepth 1 -type f \
              \( -name "*.fasta" -o -name "*.fa" -o -name "*.fna" \) \
              ! -name "all_samples_consensus.*" 2>/dev/null | wc -l)
if (( N_CONS == 0 )); then
    echo -e "\e[31m❌ No consensus genomes in $CONS_DIR\e[0m"
    echo "   Run step 8 first."
    exit 1
fi
echo "🧬 Consensus:  $CONS_DIR ($N_CONS genome(s))"

# -------------------------
# Annotation: the TB-Profiler summary (optional)
# -------------------------
METADATA="${TRANSMISSION_METADATA:-}"
if [[ -z "$METADATA" ]]; then
    for CAND in "$TBPROFILER_DIR/tbprofiler_summary_final.csv" \
                "$TBPROFILER_DIR/transmission_dynamics_metadata.csv"; do
        if [[ -s "$CAND" ]]; then METADATA="$CAND"; break; fi
    done
fi
if [[ -n "$METADATA" ]]; then
    echo "🏷  Annotation: $METADATA"
else
    echo -e "\e[33m⚠ No TB-Profiler summary found — nodes will carry no lineage or resistance colouring.\e[0m"
fi

echo "📏 Thresholds: recent <=${SNP_RECENT} SNPs | probable <=${SNP_PROBABLE} SNPs"
echo "📂 Output:     $OUT_DIR"

# -------------------------
# Environment. have_env also matches an env by path or directory, so an
# environment that conda lists without a name column is still found.
# -------------------------
if conda_activate_soft "$ENV_TRANSMISSION"; then
    trap 'conda deactivate 2>/dev/null || true' EXIT
    echo "🐍 Python environment: $ENV_TRANSMISSION"
else
    echo -e "\e[33mℹ $ENV_TRANSMISSION not usable — using the current Python.\e[0m"
fi

# networkx is the one dependency step 12 does not also need, so name it
# explicitly rather than letting the import fail inside the analysis.
if ! python3 - <<'PY'
import importlib.util, sys
missing = [m for m in ("numpy", "pandas", "scipy", "matplotlib", "networkx")
           if importlib.util.find_spec(m) is None]
if missing:
    print("   missing: " + ", ".join(missing)); sys.exit(1)
PY
then
    echo -e "\e[31m❌ Missing Python package(s) for the transmission network.\e[0m"
    echo "   Install into the current environment with:"
    echo "     conda install -c conda-forge networkx matplotlib pandas numpy scipy"
    echo "   or create a dedicated one and set ENV_TRANSMISSION in 00_config.sh:"
    echo "     conda create -n transmission_env -c conda-forge python networkx matplotlib pandas numpy scipy"
    exit 1
fi

# -------------------------
# Run
# -------------------------
CMD=(python3 "$SCRIPT_DIR/transmission_dynamics.py"
     --output-dir "$OUT_DIR"
     --consensus-dir "$CONS_DIR"
     --recent "$SNP_RECENT"
     --probable "$SNP_PROBABLE")
[[ -n "$METADATA" ]] && CMD+=(--metadata "$METADATA")
[[ -n "${LABEL_PREFIX:-}" ]] && CMD+=(--label-prefix "$LABEL_PREFIX")

# Same sample set as every other post-filter step: high-quality only.
SAMPLE_LIST=$(analysis_sample_list)
if [[ -s "$SAMPLE_LIST" ]]; then
    CMD+=(--samples "$SAMPLE_LIST")
    echo "📋 Restricted to $(wc -l < "$SAMPLE_LIST") sample(s) from $SAMPLE_LIST"
fi

"${CMD[@]}"

# ---------------------------------------------------------------------------
# The full clustering output set, in this same directory.
# transmission_dynamics.py draws the network; snp_clustering.py adds the
# assignments, close pairs, report, heatmap and dendrogram. Both are run on
# the very same all_samples_consensus.fasta that the step just wrote, so the
# two cannot disagree about distances -- running the clustering on a
# different input is exactly how two contradictory distance matrices appear
# in one project.
# ---------------------------------------------------------------------------
COMBINED="$OUT_DIR/all_samples_consensus.fasta"
CLUSTER_SRC="${SNP_CLUSTER_DIR:-$RESULTS_DIR/snp_clustering}"
if [[ "$OUT_DIR" == "$CLUSTER_SRC" && -s "$OUT_DIR/TB_Cluster_Assignments.csv" ]]; then
    # Step 12 writes these to this very directory now, from the same distances.
    # Recomputing them here would spend another O(n^2) pass to overwrite
    # identical files -- and if they ever differed, the project would hold two
    # answers with no way to tell which step produced the one on disk.
    echo -e "\nℹ Clustering tables already in $OUT_DIR from step 12 — not recomputed."
    echo "   Run step 12 to refresh them; set SNP_CLUSTER_DIR to separate the two again."
elif [[ -s "$COMBINED" && -f "$SCRIPT_DIR/snp_clustering.py" ]]; then
    echo -e "\n🔗 Adding the SNP-clustering outputs to $OUT_DIR"
    CCMD=(python3 "$SCRIPT_DIR/snp_clustering.py"
          --fasta "$COMBINED"
          --output-dir "$OUT_DIR"
          --threshold "$SNP_RECENT"
          --probable "$SNP_PROBABLE")
    [[ -n "$METADATA" ]] && CCMD+=(--annotation "$METADATA")
    [[ -n "${LABEL_PREFIX:-}" ]] && CCMD+=(--label-prefix "$LABEL_PREFIX")
    if "${CCMD[@]}"; then
        echo "   ✅ clustering outputs written alongside the network figures"
    else
        echo -e "\e[33m   ⚠ clustering step failed; the network figures above are unaffected.\e[0m"
    fi
else
    echo -e "\e[33mℹ No combined FASTA or snp_clustering.py — clustering outputs skipped.\e[0m"
fi

echo -e "\n================================================"
echo "✅ STEP 14 COMPLETE"
echo "   Network figure  : $OUT_DIR/TB_Transmission_Network_Final.pdf"
echo "   Distance matrix : $OUT_DIR/TB_SNP_Distance_Matrix.csv"
echo "   Clustered only  : $OUT_DIR/TB_Clustered_Isolates_Only.csv"
echo "   Cluster summary : $OUT_DIR/TB_Cluster_Summary.csv"
echo "   Cluster calls   : $OUT_DIR/TB_Cluster_Assignments.csv"
echo "   Close pairs     : $OUT_DIR/TB_Close_Pairs.csv"
echo "   Clustering report: $OUT_DIR/TB_Clustering_Report.txt"
echo "   Heatmap         : $OUT_DIR/TB_SNP_Heatmap_Clustering.pdf"
echo "   Dendrogram      : $OUT_DIR/TB_Clustering_Dendrogram.pdf"
echo "================================================"
