#!/bin/bash
# Strict mode: exit on error, unset variables, or pipe failures
set -euo pipefail

###############################################################################
# 🧬 TB-GENOMICA – MTB WGS: QC → variants → lineage/DR → consensus → phylogeny
# Version: v2.1
# Author: Betselot Z. Ayano
###############################################################################

# ============================== ROOT DETECTION ===============================
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SCRIPT_DIR

# ============================== LOGGING & COLORS =============================
RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
CYAN='\033[0;36m'; BLUE='\033[0;34m'
BOLD='\033[1m'; NC='\033[0m'

# ============================== ARGUMENTS ====================================
ONLY_STEPS=""; LIST_STEPS=0; FORCE_OPTIONAL=0; RUN_SELFTEST=0
usage() {
    cat <<'USAGE'
Usage: TB-Genomica_pipeline.sh [options]

  --steps a,b,c   Run only these steps, in the order given.
                  Example: --steps 6c,6d,7b,6e,11,15
  --list-steps    Print every step key with its name, then exit.
  --force         Run a requested step even when its tool was not detected.
  --selftest      Check the reporting layer against built-in fixtures and
                  exit. Needs no data, no reference and no conda env beyond
                  a Python with matplotlib. Exit status 0 when all pass.
  -h, --help      Show this message.

With no options the whole pipeline runs; a step that already has a .done
marker is skipped.
USAGE
}
while [[ $# -gt 0 ]]; do
    case "$1" in
        --steps)      ONLY_STEPS="${2:-}"; shift 2 ;;
        --steps=*)    ONLY_STEPS="${1#*=}"; shift ;;
        --list-steps) LIST_STEPS=1; shift ;;
        --force)      FORCE_OPTIONAL=1; shift ;;
        --selftest)   RUN_SELFTEST=1; shift ;;
        -h|--help)    usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; echo >&2; usage >&2; exit 2 ;;
    esac
done

# The self-test needs no project, no reference and no environments, so it
# runs before any of them are looked for: a broken reporting layer should be
# reportable on a machine that cannot run the pipeline at all.
if [[ "$RUN_SELFTEST" == "1" ]]; then
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    # This runs before 00_config.sh is sourced, so it cannot use pick_python:
    # it finds a matplotlib-capable Python on its own.  envs_dirs is
    # configurable, so $(conda info --base)/envs is not where environments
    # necessarily live -- ask conda instead of assuming.
    _CANDS=("${TBG_PYTHON:-}" "$(command -v python3 || true)")
    if command -v conda >/dev/null 2>&1; then
        while IFS= read -r _d; do
            [[ -n "$_d" && -d "$_d" ]] || continue
            for _p in "$_d"/*/bin/python3; do
                [[ -x "$_p" ]] && _CANDS+=("$_p")
            done
        done < <( { conda config --show envs_dirs 2>/dev/null | sed -n 's/^ *- *//p'; \
                    _b="$(conda info --base 2>/dev/null || true)"; \
                    [[ -n "$_b" ]] && echo "$_b/envs"; } )
        _b="$(conda info --base 2>/dev/null || true)"
        [[ -n "$_b" && -x "$_b/bin/python3" ]] && _CANDS+=("$_b/bin/python3")
    fi
    for PY in "${_CANDS[@]}"; do
        [[ -n "$PY" && -x "$PY" ]] || continue
        "$PY" -c 'import matplotlib' >/dev/null 2>&1 || continue
        exec "$PY" "$SCRIPT_DIR/selftest.py" "$@"
    done
    echo "⚠ the self-test needs a Python with matplotlib, and none was found." >&2
    echo "  Point it at one you already have:" >&2
    echo "     TBG_PYTHON=/path/to/python3 bash scripts/TB-Genomica_pipeline.sh --selftest" >&2
    echo "  or add matplotlib to any one environment:" >&2
    echo "     conda install -n <env> -c conda-forge matplotlib" >&2
    exit 1
fi

# ============================== LOAD CONFIG ==================================
if [[ ! -f "$SCRIPT_DIR/00_config.sh" ]]; then
    echo -e "${RED}Error: 00_config.sh not found in $SCRIPT_DIR${NC}"
    exit 1
fi
# shellcheck disable=SC1091
source "$SCRIPT_DIR/00_config.sh"

LOG_FILE="$LOG_DIR/tb_genomica_$(date +%Y%m%d_%H%M%S).log"
mkdir -p "$LOG_DIR"
exec > >(tee -a "$LOG_FILE") 2>&1

# ============================== BANNER =======================================
echo -e "${CYAN}${BOLD}"
echo " ████████╗██████╗      ██████╗ ███████╗███╗   ██╗ ██████╗ ███╗   ███╗██╗ ██████╗ █████╗ "
echo " ╚══██╔══╝██╔══██╗     ██╔════╝ ██╔════╝████╗  ██║██╔═══██╗████╗ ████║██║██╔════╝██╔══██╗"
echo "    ██║   ██████╔╝     ██║  ███╗█████╗  ██╔██╗ ██║██║   ██║██╔████╔██║██║██║     ███████║"
echo "    ██║   ██╔══██╗     ██║   ██║██╔══╝  ██║╚██╗██║██║   ██║██║╚██╔╝██║██║██║     ██╔══██║"
echo "    ██║   ██████╔╝     ╚██████╔╝███████╗██║ ╚████║╚██████╔╝██║ ╚═╝ ██║██║╚██████╗██║  ██║"
echo "    ╚═╝   ╚═════╝      ╚═════╝ ╚══════╝╚═╝  ╚═══╝ ╚═════╝ ╚═╝     ╚═╝╚═╝ ╚═════╝╚═╝  ╚═╝"
echo -e "${BLUE}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"
echo -e "  🧬 Pipeline : $PIPELINE_NAME (MTB WGS)"
echo -e "  📝 Author   : Betselot Z. Ayano"
echo -e "  🏷 Version  : $PIPELINE_VERSION"
echo -e "  📂 Project  : $PROJECT_DIR"
echo -e "  🧬 Reference: $(basename "$REFERENCE_GENOME") (chromosome: $REF_CHROM)"
echo -e "  💾 Scratch  : $SCRATCH_DIR"
echo -e "  📄 Log file : ${YELLOW}$LOG_FILE${NC}"
echo -e "${BLUE}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"

# ============================== 1. DATA VALIDATION ===========================
echo -e "${YELLOW}${BOLD}🔍 STAGE 1: Data Validation${NC}"

if [[ ! -d "$RAW_DIR" ]] || ! compgen -G "$RAW_DIR/*.fastq.gz" > /dev/null; then
    echo -e "  ${RED}❌ ERROR: No .fastq.gz files found in $RAW_DIR${NC}"
    exit 1
fi
N_FASTQ=$(find "$RAW_DIR" -maxdepth 1 -name "*.fastq.gz" | wc -l)
echo -e "  ${GREEN}✅ $N_FASTQ FASTQ files found.${NC}"

# Warn when the project sits on a slow fuse/NTFS mount
FS_TYPE=$(df -T "$PROJECT_DIR" 2>/dev/null | awk 'NR==2 {print $2}')
if [[ "$FS_TYPE" == "fuseblk" || "$FS_TYPE" == ntfs* ]]; then
    echo -e "  ${YELLOW}⚠ $PROJECT_DIR is on an NTFS/fuse mount ($FS_TYPE); writes will be slow."
    echo -e "    Consider: SCRATCH_DIR=\$HOME/tbg_scratch bash $(basename "$0")${NC}"
fi

# Warn when the project path contains a space. These scripts quote their paths,
# but some third-party tools (tbtAMR/mutAMR among them) build shell command
# strings internally and fail on spaces, usually with a confusing error about a
# None path rather than anything mentioning the filename.
case "$PROJECT_DIR" in
    *\ *)
        echo -e "  ${YELLOW}⚠ The project path contains a space:"
        echo -e "      $PROJECT_DIR"
        echo -e "    Some external tools break on this. If step 6c (tbtAMR) fails with"
        echo -e "    a TypeError about a 'NoneType' path, remount the drive somewhere"
        echo -e "    without a space, e.g. /mnt/passport, and re-run.${NC}"
        ;;
esac

# ============================== 2. HEALTH CHECK ==============================
echo -e "\n${YELLOW}${BOLD}🔍 STAGE 2: Environment Health Check${NC}"
check_env() {
    local env_name="$1"
    printf "  Checking environment: ${CYAN}%-24s${NC} " "$env_name..."
    if have_env "$env_name"; then
        echo -e "${GREEN}✅ OK${NC}"; return 0
    fi
    echo -e "${RED}❌ MISSING${NC}"; return 1
}

# Optional tools, reported in the same shape as the required ones. An optional
# env is never fatal: it only decides whether its step runs, so the note says
# which step is affected rather than failing the run.
check_env_optional() {
    local env_name="$1" bin="$2" note_ok="$3" note_missing="$4" probe="${5:-}"
    printf "  Checking environment: ${CYAN}%-24s${NC} " "${env_name:-$bin}..."
    # A probe, where given, decides it: a binary on PATH does not prove the
    # step will work -- Rscript exists on this machine but step 13 still dies
    # for want of ggtree/treeio. Report what the step will actually do.
    if [[ -n "$probe" ]]; then
        if [[ -n "$env_name" ]] && have_env "$env_name"; then
            if ( conda_activate "$env_name" >/dev/null 2>&1; eval "$probe" ) >/dev/null 2>&1; then
                echo -e "${GREEN}✅ OK${NC}          ${note_ok}"; return 0
            fi
        elif eval "$probe" >/dev/null 2>&1; then
            # Name what actually satisfied the probe: saying "transmission_env
            # ✅ OK" when that env does not exist is simply untrue.
            if [[ -n "$env_name" ]]; then
                echo -e "${GREEN}✅ via current env${NC} ${note_ok}"
            else
                echo -e "${GREEN}✅ OK${NC}          ${note_ok}"
            fi
            return 0
        fi
        echo -e "${YELLOW}⚠ not usable${NC}  ${note_missing}"; return 1
    fi
    if [[ -n "$env_name" ]] && have_env "$env_name"; then
        echo -e "${GREEN}✅ OK${NC}          ${note_ok}"; return 0
    fi
    if [[ -n "$bin" ]] && command -v "$bin" >/dev/null 2>&1; then
        echo -e "${GREEN}✅ on PATH${NC}     ${note_ok}"; return 0
    fi
    echo -e "${YELLOW}⚠ not found${NC}   ${note_missing}"; return 1
}

ENV_ERRORS=0
for e in "$ENV_FASTP" "$ENV_SNIPPY" "$ENV_QUALIMAP" "$ENV_CONSENSUS" "$ENV_SEQKIT" \
         "$ENV_TBPROFILER" "$ENV_TBVARIANTFILTER" "$ENV_MAFFT" "$ENV_IQTREE" "$ENV_MULTIQC"; do
    check_env "$e" || ENV_ERRORS=$((ENV_ERRORS + 1))
done

if (( ENV_ERRORS > 0 )); then
    echo -e "\n${RED}❌ FATAL: $ENV_ERRORS environment(s) missing. See README section 3.3.${NC}"
    exit 1
fi
echo -e "  ${GREEN}✅ All required environments verified.${NC}"
echo -e "\n  ${BOLD}Optional tools${NC} (each decides one step; none is fatal)"

log_tool_versions "$LOG_FILE" || true

# ============================== PIPELINE STEPS ===============================
STEPS=(1 2 2b 3 4 5 5b 6a 6a2 6b 6c 6d 6e 6f 7 7b 8 8b 9 10 11)

declare -A STEP_NAMES=(
    [1]="Raw reads QC"
    [2]="Fastp trimming"
    [2b]="Kraken2 species screen"
    [3]="Trimmed reads QC"
    [4]="Snippy variant calling"
    [5]="Qualimap BAM QC"
    [5b]="Coverage filtering"
    [6a]="TB-Profiler"
    [6a2]="iTOL annotation files"
    [6b]="Mykrobe"
    [6c]="tbtAMR"
    [6d]="Resistance concordance"
    [7]="Variant filtering"
    [7b]="Mixed-infection screen"
    [6e]="Resistance-gene coverage"
    [6f]="Virulence gene variants"
    [8b]="Outgroup consensus"
    [8]="Consensus generation"
    [9]="Sequence alignment"
    [10]="IQ-TREE phylogeny"
    [11]="MultiQC"
    [12]="SNP clustering (heatmap)"
    [13]="Phylogeny visualization"
    [14]="Transmission network figures"
    [15]="Sample reports"
    [16]="Workflow figures"
)

declare -A STEP_FUNCS=(
    [1]="01_analyze_reads_counts_length.sh"
    [2]="02_fastp.sh"
    [2b]="02b_kraken2.sh"
    [3]="03_analyze_trimmed_reads.sh"
    [4]="04_snippy.sh"
    [5]="05_qualimap.sh"
    [5b]="05b_quality_filter.sh"
    [6a]="06a_tbprofiler.sh"
    [6a2]="06a2_generate_itol_files.sh"
    [6b]="06b_mykrobe.sh"
    [6c]="06c_tbtamr.sh"
    [6d]="06d_resistance_concordance.sh"
    [7]="07_tb_variant_filter.sh"
    [7b]="07b_mixed_infection.sh"
    [6e]="06e_dr_gene_coverage.sh"
    [6f]="06f_virulence.sh"
    [8b]="08b_outgroup_consensus.sh"
    [8]="08_consensus.sh"
    [9]="09_mafft_alignment.sh"
    [10]="10_iqtree_phylogeny.sh"
    [11]="11_multiqc.sh"
    [12]="12_snp_clustering.sh"
    [13]="13_phylogeny_visualization.sh"
    [14]="14_transmission_dynamics.sh"
    [15]="15_sample_report.sh"
    [16]="16_sample_flow.sh"
)

# Steps 6b and 6c need their own callers; both are skipped when absent, so a
# lab without Mykrobe or tbtAMR still gets TB-Profiler plus everything after.
for _opt in "6b:$ENV_MYKROBE:mykrobe" "6c:$ENV_TBTAMR:tbtamr"; do
    _key="${_opt%%:*}"; _rest="${_opt#*:}"; _env="${_rest%%:*}"; _bin="${_rest##*:}"
    if check_env_optional "$_env" "$_bin" \
         "→ step $_key ($_bin) will run" \
         "→ step $_key ($_bin) skipped: conda create -n $_env -c bioconda $_bin"; then
        :
    else
        _keep=(); for _s in "${STEPS[@]}"; do
            [[ "$_s" == "$_key" ]] || _keep+=("$_s")
        done
        STEPS=("${_keep[@]}")
    fi
done

# Step 12 (SNP clustering + heatmap) runs whenever Python is available.
STEPS+=(12)

# Step 13 (annotated tree figures) needs R with ggtree.
RUN_TREE_VIZ="${RUN_TREE_VIZ:-auto}"
if [[ "$RUN_TREE_VIZ" == "auto" ]]; then
    if check_env_optional "${ENV_PHYLOVIZ:-}" "Rscript" \
         "→ step 13 (annotated tree figures) will run" \
         "→ step 13 skipped: needs R with ggtree + treeio. conda create -n phyloviz_env -c conda-forge -c bioconda r-base bioconductor-ggtree bioconductor-treeio r-ggplot2 r-dplyr, then set ENV_PHYLOVIZ" \
         'Rscript -e "library(ggtree); library(treeio)"'; then
        RUN_TREE_VIZ=1
    else
        RUN_TREE_VIZ=0
    fi
fi
[[ "$RUN_TREE_VIZ" == "1" ]] && STEPS+=(13)

# Step 14: the original transmission network figures, when their env exists.
RUN_TRANSMISSION="${RUN_TRANSMISSION:-auto}"
if [[ "$RUN_TRANSMISSION" == "auto" ]]; then
    if check_env_optional "$ENV_TRANSMISSION" "" \
         "→ step 14 (transmission network figures) will run" \
         "→ step 14 will use the current Python if networkx is present" \
         'python3 -c "import networkx, pandas, numpy, scipy, matplotlib"'; then
        RUN_TRANSMISSION=1
    else
        # Step 14 falls back to the current Python, so run it when networkx
        # is importable rather than skipping outright.
        if python3 -c "import networkx" >/dev/null 2>&1; then
            printf "  Checking environment: ${CYAN}%-24s${NC} " "networkx (fallback)..."
            echo -e "${GREEN}✅ OK${NC}          → step 14 will run on the current Python"
            RUN_TRANSMISSION=1
        else
            printf "  Checking environment: ${CYAN}%-24s${NC} " "networkx (fallback)..."
            echo -e "${YELLOW}⚠ not found${NC}   → step 14 skipped: conda install -c conda-forge networkx"
            RUN_TRANSMISSION=0
        fi
    fi
fi
[[ "$RUN_TRANSMISSION" == "1" ]] && STEPS+=(14)

STEPS+=(15)

# Last: it reads what every gate above has written.
STEPS+=(16)

# ---------------------- --list-steps / --steps selection ---------------------
if (( LIST_STEPS )); then
    echo; echo "Steps this run would carry out:"
    for _k in "${STEPS[@]}"; do
        printf "  %-4s %s\n" "$_k" "${STEP_NAMES[$_k]:-?}"
    done
    exit 0
fi

if [[ -n "$ONLY_STEPS" ]]; then
    IFS=',' read -r -a _req <<< "$ONLY_STEPS"
    _sel=(); _bad=()
    for _k in "${_req[@]}"; do
        _k="${_k//[[:space:]]/}"
        [[ -z "$_k" ]] && continue
        if [[ -z "${STEP_NAMES[$_k]:-}" ]]; then _bad+=("$_k"); continue; fi
        _present=0
        for _s in "${STEPS[@]}"; do [[ "$_s" == "$_k" ]] && { _present=1; break; }; done
        if (( ! _present )); then
            # Asked for by name: honour it. The step's own script reports a
            # missing tool far more precisely than the stage-2 probe does.
            if (( FORCE_OPTIONAL )); then
                echo -e "  ${YELLOW}⚠ Step $_k: tool not detected in stage 2 — running anyway (--force).${NC}"
            else
                echo -e "  ${YELLOW}⚠ Step $_k: tool not detected in stage 2, but you asked for it — running it."
                echo -e "    If it fails, its own error will say why.${NC}"
            fi
        fi
        _sel+=("$_k")
    done
    if (( ${#_bad[@]} > 0 )); then
        echo -e "${RED}❌ Unknown step(s): ${_bad[*]}${NC}" >&2
        echo "   Valid keys: $(echo "${!STEP_NAMES[@]}" | tr ' ' '\n' | sort -V | tr '\n' ' ')" >&2
        exit 2
    fi
    if (( ${#_sel[@]} == 0 )); then
        echo -e "${RED}❌ --steps selected nothing.${NC}" >&2; exit 2
    fi
    STEPS=("${_sel[@]}")
    echo -e "  ${CYAN}▶ Running only: ${STEPS[*]}${NC}"
fi

TOTAL_STEPS=${#STEPS[@]}

print_progress() {
    local STEP_KEY="$1" PCT="$2" BAR_LEN=40
    local FILLED=$(( PCT * BAR_LEN / 100 ))
    local EMPTY=$(( BAR_LEN - FILLED ))
    printf "${CYAN}Progress: [${GREEN}"
    for ((i=0; i<FILLED; i++)); do printf "#"; done
    for ((i=0; i<EMPTY; i++)); do printf " "; done
    printf "${CYAN}] %3d%% Step %s: %s${NC}\n" "$PCT" "$STEP_KEY" "${STEP_NAMES[$STEP_KEY]}"
}

# ============================== EXECUTION ====================================
# Per-step lock. Two pipeline copies competing for the same step corrupt each
# other's scratch and .done markers; this happened earlier in this project.
# flock is advisory and released when the shell holding the fd exits, so a
# killed run never leaves a stale lock behind.
LOCK_DIR="${LOCK_DIR:-$RESULTS_DIR/.locks}"
mkdir -p "$LOCK_DIR"
HAVE_FLOCK=0; command -v flock >/dev/null 2>&1 && HAVE_FLOCK=1
(( HAVE_FLOCK )) || echo -e "  ${YELLOW}ℹ flock not available — concurrent runs are not guarded.${NC}"

step_lock_acquire() {   # $1 = step key; sets LOCK_FD, returns 1 if busy
    (( HAVE_FLOCK )) || return 0
    local f="$LOCK_DIR/step_$1.lock"
    exec {LOCK_FD}>"$f" || return 0
    if ! flock -n "$LOCK_FD"; then
        local who; who=$(cat "$f" 2>/dev/null)
        echo -e "  ${RED}⏭ Step $1 is already running elsewhere (${who:-another process}) — skipping.${NC}"
        exec {LOCK_FD}>&- ; LOCK_FD=""
        return 1
    fi
    printf 'pid %s on %s since %s\n' "$$" "$(hostname)" "$(date '+%F %T')" >&"$LOCK_FD"
    return 0
}
step_lock_release() {
    [[ -n "${LOCK_FD:-}" ]] && { exec {LOCK_FD}>&- ; LOCK_FD=""; }
    return 0
}

RUN_START=$SECONDS
FAILED_STEPS=()
SKIPPED_STEPS=()
CURRENT_INDEX=0

for STEP in "${STEPS[@]}"; do
    CURRENT_INDEX=$((CURRENT_INDEX + 1))
    print_progress "$STEP" $(( (CURRENT_INDEX - 1) * 100 / TOTAL_STEPS ))

    STEP_START=$SECONDS
    echo -e "\n${BLUE}>>> Step $STEP: ${STEP_NAMES[$STEP]}${NC}"

    LOCK_FD=""
    if ! step_lock_acquire "$STEP"; then
        SKIPPED_STEPS+=("$STEP")
        continue
    fi

    RC=0
    SCRIPT="$SCRIPT_DIR/${STEP_FUNCS[$STEP]}"
    if [[ ! -f "$SCRIPT" ]]; then
        echo -e "${RED}Script $SCRIPT not found${NC}"
        FAILED_STEPS+=("$STEP (${STEP_NAMES[$STEP]}): script missing")
        continue
    fi
    # Every step is dispatched the same way: each script activates its own
    # conda env, so run it directly.  ('conda run' buffers output and does not
    # pass Ctrl+C to the tools.)  No step gets a special case here -- step 14
    # used to, and the special case silently shadowed its whole script.
    bash "$SCRIPT" || RC=$?

    STEP_TIME=$(fmt_time $(( SECONDS - STEP_START )))
    if (( RC != 0 )); then
        echo -e "\n${YELLOW}⚠ Step $STEP failed (exit $RC) after $STEP_TIME; the pipeline continues.${NC}"
        FAILED_STEPS+=("$STEP (${STEP_NAMES[$STEP]}): exit $RC")
    else
        echo -e "${GREEN}✔ Step $STEP finished in $STEP_TIME${NC}"
    fi

    print_progress "$STEP" $(( CURRENT_INDEX * 100 / TOTAL_STEPS ))
    step_lock_release
done

# ============================== SUMMARY ======================================
TOTAL_TIME=$(fmt_time $(( SECONDS - RUN_START )))
echo -e "\n${BLUE}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"
if (( ${#FAILED_STEPS[@]} == 0 )); then
    echo -e "${GREEN}${BOLD}🎉 TB-GENOMICA pipeline completed in $TOTAL_TIME — all steps OK.${NC}"
else
    echo -e "${YELLOW}${BOLD}⚠ TB-GENOMICA pipeline finished in $TOTAL_TIME with ${#FAILED_STEPS[@]} failed step(s):${NC}"
    printf '   - %s\n' "${FAILED_STEPS[@]}"
fi
echo -e "  📄 Full log: $LOG_FILE"
echo -e "  📊 Start here:"
echo -e "     Species screen  : ${KRAKEN_DIR}/kraken2_summary.csv"
echo -e "     Mixed infection : ${MIXED_DIR}/mixed_infection_summary.csv"
echo -e "     Resistance x3   : ${CONCORDANCE_DIR}/resistance_concordance.csv"
echo -e "     iTOL datasets   : ${ITOL_DIR}/"
echo -e "     Sample reports  : ${REPORT_DIR}/sample_reports_${REPORT_DATE}/index.html"
echo -e "     QC per sample   : $CSV_DIR/sample_qc_metrics.csv"
echo -e "     Lineage & DR    : $TBPROFILER_DIR/tbprofiler_summary_final.csv"
echo -e "     Combined QC     : $MULTIQC_DIR/final_combined_report/multiqc_report.html"
echo -e "     Phylogeny       : $IQTREE_DIR/mafft_aligned.treefile"
echo -e "     SNP clusters    : ${SNP_CLUSTER_DIR}/TB_Cluster_Summary.csv"
echo -e "     SNP heatmap     : ${SNP_CLUSTER_DIR}/TB_SNP_Heatmap_Clustering.pdf"
[[ -s "$VIRULENCE_DIR/virulence_gene_summary.csv" ]] && \
echo -e "     Virulence       : $VIRULENCE_DIR/virulence_gene_summary.csv"
[[ -s "$VIRULENCE_DIR/virulence_sublineage_association.csv" ]] && \
echo -e "     Virulence x lin : $VIRULENCE_DIR/virulence_lineage_association.csv"
[[ -s "$VIRULENCE_DIR/virulence_MASTER.csv" ]] && \
echo -e "     Virulence TABLE : $VIRULENCE_DIR/virulence_MASTER.csv (one row per gene \u2014 start here)"
[[ -s "$VIRULENCE_DIR/virulence_report.md" ]] && \
echo -e "     Virulence report: $VIRULENCE_DIR/virulence_report.md"
[[ -s "$VIRULENCE_DIR/virulence_gene_confidence.csv" ]] && \
echo -e "     Virulence tier  : $VIRULENCE_DIR/virulence_gene_confidence.csv (report only the High rows)"
[[ -s "$VIRULENCE_DIR/virulence_burden_per_isolate.csv" ]] && \
echo -e "     Virulence burden: $VIRULENCE_DIR/virulence_burden_per_isolate.csv (quote Observed_over_expected; the per-1000 column still tracks the variant total)"
[[ -s "$VIRULENCE_DIR/virulence_figure1_confounders.pdf" ]] && \
echo -e "     Virulence figs  : $VIRULENCE_DIR/virulence_figure{1_confounders,2_findings}.pdf"
[[ "$RUN_TREE_VIZ" == "1" ]] && \
echo -e "     Tree figures    : ${TREE_VIZ_DIR}/tb_phylogeny_rectangular.pdf"
# Point at the network figure itself, not at a cluster table that now lives in
# the same directory as the step-12 one -- naming the same file twice under two
# headings is what made the two directories look like two results.
[[ "$RUN_TRANSMISSION" == "1" && -s "$TRANSMISSION_DIR/TB_Transmission_Network_Final.pdf" ]] && \
echo -e "     Network figures : $TRANSMISSION_DIR/TB_Transmission_Network_Final.pdf"
echo -e "${BLUE}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"

(( ${#FAILED_STEPS[@]} == 0 )) || exit 1
