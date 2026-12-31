#!/bin/bash
set -euo pipefail

# =========================================
# Step 13: Annotated phylogeny figures (R / ggtree)
#   Draws the step 10 tree with the TB-Profiler annotation, in three
#   layouts: rectangular phylogram, circular fan, rectangular cladogram.
#   Every annotation is optional — the tree is still drawn without
#   metadata, clusters, an outgroup or branch-support labels.
# =========================================
echo -e "\n🌳 Running Step 13: Phylogeny Visualization\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

OUT_DIR="${TREE_VIZ_DIR:-$RESULTS_DIR/phylogeny_visualization}"
mkdir -p "$OUT_DIR"

# -------------------------
# Tree (required)
# -------------------------
TREE_FILE="${TREE_FILE:-}"
if [[ -z "$TREE_FILE" ]]; then
    TREE_FILE=$(find "$IQTREE_DIR" -maxdepth 1 -name "*.treefile" -size +0 | sort | head -n1 || true)
fi
if [[ -z "$TREE_FILE" || ! -s "$TREE_FILE" ]]; then
    echo -e "\e[31m❌ No tree file found in $IQTREE_DIR. Run step 10 first.\e[0m"
    exit 1
fi
echo "🌲 Tree:       $TREE_FILE"

# -------------------------
# Annotation sources (all optional)
# -------------------------
META_FILE="${META_FILE:-}"
if [[ -z "$META_FILE" ]]; then
    for CAND in "$TBPROFILER_DIR/tbprofiler_summary_final.csv" \
                "$TBPROFILER_DIR/transmission_dynamics_metadata.csv"; do
        [[ -s "$CAND" ]] && { META_FILE="$CAND"; break; }
    done
fi
[[ -n "$META_FILE" ]] && echo "🏷  Metadata:   $META_FILE" \
                      || echo -e "\e[33m⚠ No TB-Profiler summary — the tree will be drawn unannotated.\e[0m"

CLUSTER_FILE="${CLUSTER_FILE:-}"
if [[ -z "$CLUSTER_FILE" ]]; then
    for CAND in "${SNP_CLUSTER_DIR:-$RESULTS_DIR/snp_clustering}/TB_Cluster_Assignments.csv" \
                "$TRANSMISSION_DIR/TB_Clustered_Isolates_Only.csv"; do
        [[ -s "$CAND" ]] && { CLUSTER_FILE="$CAND"; break; }
    done
fi
[[ -n "$CLUSTER_FILE" ]] && echo "🔗 Clusters:   $CLUSTER_FILE" \
                         || echo "ℹ  No cluster table (run step 12 to add a cluster ring)."

# Outgroup name, only if the file exists
OUTGROUP_NAME="${OUTGROUP_NAME:-}"
if [[ -z "$OUTGROUP_NAME" && -s "$OUTGROUP" ]]; then
    OUTGROUP_NAME=$(awk '/^>/ {sub(/^>/,""); print $1; exit}' "$OUTGROUP")
fi
[[ -n "$OUTGROUP_NAME" ]] && echo "🌱 Outgroup:   $OUTGROUP_NAME (used only if it is a tip in the tree)"

echo "📂 Output:     $OUT_DIR"

# -------------------------
# R environment
# -------------------------
export ENV_PHYLOVIZ   # the R script names it in its install hint
if [[ -n "${ENV_PHYLOVIZ:-}" ]]; then
    if conda_activate_soft "$ENV_PHYLOVIZ"; then
        trap 'conda deactivate 2>/dev/null || true' EXIT
        echo "📦 R environment: $ENV_PHYLOVIZ"
    else
        echo -e "\e[33m⚠ ENV_PHYLOVIZ='$ENV_PHYLOVIZ' could not be activated — using the system R.\e[0m"
    fi
fi

if ! command -v Rscript >/dev/null; then
    echo -e "\e[31m❌ Rscript not found.\e[0m"
    echo "   Either activate the R environment that has ggtree before running this step,"
    echo "   or set ENV_PHYLOVIZ in 00_config.sh to its conda environment name."
    exit 1
fi
echo "📦 R:          $(Rscript --version 2>&1 | head -n1)"

# -------------------------
# Run
# -------------------------
export TREE_FILE META_FILE CLUSTER_FILE OUTGROUP_NAME SNP_RECENT LABEL_PREFIX
export SNP_DIST_FILE="${SNP_DIST_FILE:-$SNP_CLUSTER_DIR/TB_SNP_Distance_Matrix.csv}"
export TREE_VIZ_DIR="$OUT_DIR"

RC=0
Rscript "$SCRIPT_DIR/phylogeny_visualization.R" \
    --tree "$TREE_FILE" \
    --metadata "${META_FILE:-/nonexistent}" \
    --clusters "${CLUSTER_FILE:-/nonexistent}" \
    --distances "${SNP_DIST_FILE:-$SNP_CLUSTER_DIR/TB_SNP_Distance_Matrix.csv}" \
    --outdir "$OUT_DIR" \
    --snp-recent "$SNP_RECENT" \
    --label-prefix "${LABEL_PREFIX:-}" \
    --outgroup "${OUTGROUP_NAME:-}" || RC=$?

# Exit 3 means some figures were written and some were not.  Say so instead of
# reporting COMPLETE: a partial figure set looks identical to a full one in the
# output directory if an earlier run left the missing files behind.
if (( RC == 3 )); then
    echo -e "\n\e[33m⚠ Some figures were not written (see 'not written:' above).\e[0m"
    echo "   Any file of that name already in $OUT_DIR is from an earlier run."
elif (( RC != 0 )); then
    echo -e "\n\e[31m❌ Phylogeny visualization failed (exit $RC).\e[0m"
    echo "   If R reports missing packages, install them into the R environment"
    echo "   and set ENV_PHYLOVIZ in 00_config.sh, for example:"
    echo "     conda create -n phyloviz_env -c conda-forge -c bioconda \\"
    echo "       r-base r-ggplot2 r-dplyr r-ggnewscale r-ape r-phangorn r-svglite \\"
    echo "       bioconductor-ggtree bioconductor-treeio"
    exit $RC
fi

echo -e "\n================================================"
if (( RC == 3 )); then
    echo "⚠ STEP 13 INCOMPLETE — some figures are missing"
else
    echo "✅ STEP 13 COMPLETE"
fi
# List what is actually on disk, dated, rather than a fixed set of names.
echo "   Figures:"
shopt -s nullglob
FOUND=0
for f in "$OUT_DIR"/tb_phylogeny_*.pdf; do
    printf '     %-58s %s\n' "$(basename "$f")" "$(date -r "$f" +'%Y-%m-%d %H:%M')"
    FOUND=$((FOUND+1))
done
shopt -u nullglob
(( FOUND == 0 )) && echo "     (none)"
echo "   Tip table:  $OUT_DIR/tree_tip_annotation.csv"
echo "================================================"
