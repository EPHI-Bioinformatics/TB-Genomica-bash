#!/bin/bash
set -euo pipefail

# =========================================
# Step 16: Workflow figures
#   How many libraries were sequenced, how many reached the analysis, and
#   where every one that dropped out was lost.  A reviewer asks this of any
#   genomic surveillance paper, and the answer has to agree with the numbers
#   in every other table.
#
#   Runs last, so every gate it reads has already written its own record:
#   the trimmed reads (step 2), the Qualimap reports (step 5), the coverage
#   filter's rejection list (step 5b) and the mixed-infection screen (7b).
#   Nothing is recorded specially for this figure, so the diagram cannot
#   disagree with the run it describes.  A sample that disappears with no
#   reason on file is counted as such rather than given a plausible one.
# =========================================
echo -e "\n📊 Running Step 16: Workflow Figures\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

OUT_DIR="${SAMPLE_FLOW_DIR:-$RESULTS_DIR/sample_flow}"
mkdir -p "$OUT_DIR"

MIXED_SUMMARY="${MIXED_DIR:-$RESULTS_DIR/mixed_infection}/mixed_infection_summary.csv"
SPECIES_SUMMARY="${KRAKEN_DIR:-$RESULTS_DIR/kraken2_screen}/kraken2_summary.csv"

# Find a Python that has matplotlib.  The pipeline is usually launched from
# whatever conda environment the shell happens to be in, and that one need
# not have it: the figures are the only step that draws.  Probe, rather than
# assume, so the step does not fail on a working machine.
pick_python() {
    local cand p e d base
    cand=("${TBG_PYTHON:-}" "$(command -v python3 || true)")
    base="$(conda info --base 2>/dev/null || true)"

    # An environment is NOT always at $(conda info --base)/envs/<name>:
    # envs_dirs is configurable and on a shared system it normally points at
    # the user's own storage, with conda itself installed read-only elsewhere.
    # Looking only under the base therefore finds nothing on such a machine,
    # even when every environment is present. Ask conda where they are --
    # have_env in 00_config.sh reads the same setting.
    local -a env_roots=()
    while IFS= read -r d; do
        [[ -n "$d" && -d "$d" ]] && env_roots+=("$d")
    done < <(conda config --show envs_dirs 2>/dev/null | sed -n 's/^ *- *//p')
    [[ -n "$base" && -d "$base/envs" ]] && env_roots+=("$base/envs")

    # Named environments first, so the choice is reproducible across runs...
    for e in "$ENV_MULTIQC" "$ENV_TBPROFILER" "$ENV_TRANSMISSION" \
             "$ENV_CONSENSUS" "$ENV_KRAKEN2"; do
        [[ -n "$e" ]] || continue
        for d in ${env_roots[@]+"${env_roots[@]}"}; do
            cand+=("$d/$e/bin/python3")
        done
    done
    [[ -n "$base" ]] && cand+=("$base/bin/python3")
    # ...then any other environment, so an unnamed one still rescues the step.
    for d in ${env_roots[@]+"${env_roots[@]}"}; do
        for p in "$d"/*/bin/python3; do
            [[ -x "$p" ]] && cand+=("$p")
        done
    done

    for p in "${cand[@]}"; do
        [[ -n "$p" && -x "$p" ]] || continue
        "$p" -c 'import matplotlib' >/dev/null 2>&1 && { echo "$p"; return 0; }
    done
    return 1
}

if ! PY="$(pick_python)"; then
    echo "⚠ Step 16 needs matplotlib and no Python on this machine has it."
    echo "  Install it into any one environment, then rerun step 16:"
    echo "     conda install -n ${ENV_MULTIQC} -c conda-forge matplotlib"
    echo "  Or point the step at a Python that already has it:"
    echo "     TBG_PYTHON=/path/to/python3 bash scripts/TB-Genomica_pipeline.sh --steps 16"
    exit 1
fi

echo "📂 Raw reads:   $RAW_DIR"
echo "📂 Output:      $OUT_DIR"
echo "🐍 Python:      $PY"

"$PY" "$SCRIPT_DIR/sample_flow.py" \
    --raw-dir          "$RAW_DIR" \
    --fastp-dir        "$FASTP_DIR" \
    --qualimap-dir     "$QUALIMAP_DIR" \
    --snippy-dir       "$SNIPPY_DIR" \
    --csv-dir          "$CSV_DIR" \
    --high-quality     "$HIGH_QUALITY_SAMPLES" \
    --analysis-samples "$ANALYSIS_SAMPLES" \
    --mixed-summary    "$MIXED_SUMMARY" \
    --species-summary  "$SPECIES_SUMMARY" \
    --exclude-mixed    "${EXCLUDE_MIXED:-0}" \
    --min-depth        "${MIN_MEAN_COVERAGE:-10}" \
    --min-breadth      "${MIN_10X_BREADTH:-0.80}" \
    --title            "${SAMPLE_FLOW_TITLE:-$PIPELINE_NAME: samples through the pipeline}" \
    --out-dir          "$OUT_DIR"

# The pipeline's own workflow, for a paper's methods section.  Optional
# callers that were not installed are left off, so the figure describes
# this run rather than the pipeline in the abstract.
# Go by what is on disk: a results directory with something in it is the
# only honest evidence that an optional caller ran for this cohort.
SKIP=""
has_output() { [[ -d "$1" ]] && [[ -n "$(ls -A "$1" 2>/dev/null)" ]]; }
has_output "${MYKROBE_DIR:-$RESULTS_DIR/mykrobe}" || SKIP="$SKIP,mykrobe"
has_output "${TBTAMR_DIR:-$RESULTS_DIR/tbtamr}"   || SKIP="$SKIP,tbtamr"
LATEST_LOG="$(ls -1t "$LOG_DIR"/tb_genomica_*.log 2>/dev/null | head -1 || true)"
ANALYSED="$(wc -l < "$ANALYSIS_SAMPLES" 2>/dev/null || echo 0)"
SEQUENCED="$(awk 'END{print NR-1}' "$OUT_DIR/sample_flow.csv" 2>/dev/null || echo 0)"

# sample_flow.py ran above and wrote sample_flow.csv, so both figures take
# their counts from the same file and cannot disagree.
"$PY" "$SCRIPT_DIR/pipeline_diagram.py" \
    --out-dir     "$OUT_DIR" \
    --sample-flow "$OUT_DIR/sample_flow.csv" \
    --log         "${LATEST_LOG:-/nonexistent}" \
    --skip        "${SKIP#,}" \
    --title       "${WORKFLOW_TITLE:-$PIPELINE_NAME: analysis workflow}" \
    --subtitle    "${WORKFLOW_SUBTITLE:-$ANALYSED of $SEQUENCED libraries analysed — $INSTITUTION}"

echo
echo "================================================"
echo "✅ STEP 16 COMPLETE"
echo "   Workflow: $OUT_DIR/pipeline_workflow.pdf"
echo "             $OUT_DIR/pipeline_workflow.svg"
echo "   Diagram: $OUT_DIR/sample_flow.pdf"
echo "            $OUT_DIR/sample_flow.svg"
echo "   Per-sample fate: $OUT_DIR/sample_flow.csv"
echo "   Text version:    $OUT_DIR/sample_flow.txt"
echo "================================================"
