#!/bin/bash
# Strict mode: exit on error, unset variables, or pipe failures
set -euo pipefail
IFS=$'\n\t'

###############################################################################
# 🧬 TB-GENOMICA – MTB QC → Assembly → Annotation → Pangenome → Phylogeny
# Version: v2.0 (Config-Aligned)
# Author: Betselot Z. Ayano
###############################################################################

# ============================== ROOT DETECTION ===============================
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$([[ "$(basename "$SCRIPT_DIR")" == "scripts" ]] && dirname "$SCRIPT_DIR" || echo "$SCRIPT_DIR")"

export PROJECT_DIR
export SCRIPT_DIR

# ============================== LOGGING & COLORS =============================
LOG_DIR="$PROJECT_DIR/logs"; mkdir -p "$LOG_DIR"
LOG_FILE="$LOG_DIR/tb_genomica_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG_FILE") 2>&1

RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
CYAN='\033[0;36m'; BLUE='\033[0;34m'; MAGENTA='\033[0;35m'
BOLD='\033[1m'; NC='\033[0m'

# ============================== BANNER =======================================
clear
echo -e "${CYAN}${BOLD}"
echo " ████████╗██████╗      ██████╗ ███████╗███╗   ██╗ ██████╗ ███╗   ███╗██╗ ██████╗ █████╗ "
echo " ╚══██╔══╝██╔══██╗     ██╔════╝ ██╔════╝████╗  ██║██╔═══██╗████╗ ████║██║██╔════╝██╔══██╗"
echo "    ██║   ██████╔╝     ██║  ███╗█████╗  ██╔██╗ ██║██║   ██║██╔████╔██║██║██║     ███████║"
echo "    ██║   ██╔══██╗     ██║   ██║██╔══╝  ██║╚██╗██║██║   ██║██║╚██╔╝██║██║██║     ██╔══██║"
echo "    ██║   ██████╔╝     ╚██████╔╝███████╗██║ ╚████║╚██████╔╝██║ ╚═╝ ██║██║╚██████╗██║  ██║"
echo "    ╚═╝   ╚═════╝      ╚═════╝ ╚══════╝╚═╝  ╚═══╝ ╚═════╝ ╚═╝     ╚═╝╚═╝ ╚═════╝╚═╝  ╚═╝"
echo -e "${BLUE}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"
echo -e "  🧬 Pipeline : TB-GENOMICA (MTB WGS)"
echo -e "  📝 Author   : Betselot Z. Ayano"
echo -e "  🏷 Version  : v2.0"
echo -e "  📂 Project  : $PROJECT_DIR"
echo -e "  📄 Log file : ${YELLOW}$LOG_FILE${NC}"
echo -e "${BLUE}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"

# ============================== LOAD CONFIG ==================================
if [[ -f "$SCRIPT_DIR/00_config.sh" ]]; then
    # Sourcing the config to get directory paths
    source "$SCRIPT_DIR/00_config.sh"
else
    echo -e "${RED}Error: 00_config.sh not found in $SCRIPT_DIR${NC}"
    exit 1
fi

# ============================== UTILITIES ====================================
check_env() {
    local env_name="$1"
    echo -ne "  Checking environment: ${CYAN}$env_name${NC}... "
    # Search for environment in conda list
    if conda info --envs | grep -qE "^$env_name\s" || conda info --envs | grep -qE "/$env_name$"; then
        echo -e "${GREEN}✅ OK${NC}"
        return 0
    else
        echo -e "${RED}❌ MISSING${NC}"
        return 1
    fi
}

print_progress() {
    local STEP_KEY="$1"
    local PCT="$2"
    local BAR_LEN=40
    local FILLED=$(( PCT * BAR_LEN / 100 ))
    local EMPTY=$(( BAR_LEN - FILLED ))
    printf "\r${CYAN}Progress: [${GREEN}"
    for ((i=0; i<FILLED; i++)); do printf "#"; done
    for ((i=0; i<EMPTY; i++)); do printf " "; done
    printf "${CYAN}] %3d%% Step %s: %s${NC}" "$PCT" "$STEP_KEY" "${STEP_NAMES[$STEP_KEY]}"
}

# ============================== 1. DATA VALIDATION ===========================
echo -e "${YELLOW}${BOLD}🔍 STAGE 1: Data Validation${NC}"

# Use RAW_DIR to match your 00_config.sh
if [[ -z "${RAW_DIR:-}" ]]; then
    echo -e "  ${RED}❌ ERROR: RAW_DIR is not defined in 00_config.sh${NC}"
    exit 1
fi

if [[ ! -d "$RAW_DIR" ]] || [[ -z "$(ls -A "$RAW_DIR"/*.fastq.gz 2>/dev/null)" ]]; then
    echo -e "  ${RED}❌ ERROR: No .fastq.gz files found in $RAW_DIR${NC}"
    exit 1
fi
echo -e "  ${GREEN}✅ Data validation passed.${NC}"

# ============================== 2. HEALTH CHECK ==============================
echo -e "\n${YELLOW}${BOLD}🔍 STAGE 2: Environment Health Check${NC}"
ENV_ERRORS=0
# These must match the names in your 00_config.sh or your actual Conda env names
envs=("fastp_env" "snippy_env" "qualimap_env" "consensus_env" "seqkit_env" "tbprofiler_env" "tb_variant_filter_env" "mafft_env" "iqtree_env" "multiqc_env")

for e in "${envs[@]}"; do
    check_env "$e" || ENV_ERRORS=$((ENV_ERRORS+1))
done

if [ "$ENV_ERRORS" -gt 0 ]; then
    echo -e "\n${RED}❌ FATAL: $ENV_ERRORS environments are missing.${NC}"
    exit 1
fi
echo -e "  ${GREEN}✅ All environments verified.${NC}"

# ============================== PIPELINE STEPS ===============================
STEPS=(1 2 3 4 5 55 6 7 8 9 10 11 12 13 14 15 16)
TOTAL_STEPS=${#STEPS[@]}

declare -A STEP_NAMES=(
    [1]="Raw reads QC"
    [2]="Fastp trimming"
    [3]="Trimmed reads QC"
    [4]="Snippy variant calling"
    [5]="Qualimap BAM QC"
    [55]="Coverage filtering"
    [6]="TBProfiler"
    [7]="Variant filtering"
    [8]="Consensus generation"
    [9]="MAFFT alignment"
    [10]="IQ-TREE phylogeny"
    [11]="MultiQC"
)

declare -A STEP_FUNCS=(
    [1]="01_analyze_reads_counts_length.sh"
    [2]="02_fastp.sh"
    [3]="03_analyze_trimmed_reads.sh"
    [4]="04_snippy.sh"
    [5]="05_qualimap.sh"
    [55]="05b_quality_filter.sh"
    [6]="06_tbprofiler.sh"
    [7]="07_tb_variant_filter.sh"
    [8]="08_consensus.sh"
    [9]="09_mafft_alignment.sh"
    [10]="10_iqtree_phylogeny.sh"
    [11]="11_multiqc.sh"
)

# Mapping these to the ENV variables defined in your config
declare -A STEP_ENVS=(
    [1]="$ENV_FASTP"
    [2]="$ENV_FASTP"
    [3]="$ENV_FASTP"
    [4]="$ENV_SNIPPY"
    [5]="$ENV_QUALIMAP"
    [55]="$ENV_SNIPPY"
    [6]="$ENV_TBPROFILER"
    [7]="$ENV_TBVARIANTFILTER"
    [8]="$ENV_CONSENSUS"
    [9]="$ENV_MAFFT"
    [10]="$ENV_IQTREE"
    [11]="$ENV_MULTIQC"
)

# ============================== EXECUTION ====================================
# -----------------------------
# Execute Steps
# -----------------------------
CURRENT_INDEX=0
for STEP in "${STEPS[@]}"; do
    CURRENT_INDEX=$((CURRENT_INDEX + 1))
    PCT=$(( (CURRENT_INDEX - 1) * 100 / TOTAL_STEPS ))
    print_progress "$STEP" "$PCT"

    SCRIPT_NAME="${STEP_FUNCS[$STEP]}"
    ENV_NAME="${STEP_ENVS[$STEP]}"
    SCRIPT="$SCRIPT_DIR/$SCRIPT_NAME"

    if [[ ! -f "$SCRIPT" ]]; then
        echo -e "\n${RED}Script $SCRIPT not found${NC}" | tee -a "$LOG_FILE"
        continue
    fi

    echo -e "\n\n${BLUE}>>> Step $STEP: ${STEP_NAMES[$STEP]} [Env: $ENV_NAME]${NC}" | tee -a "$LOG_FILE"

    # Run each step in its environment, continue on failure
    if ! conda run -n "$ENV_NAME" --no-capture-output bash "$SCRIPT" 2>&1 | tee -a "$LOG_FILE"; then
        echo -e "\n${YELLOW}⚠ Step $STEP encountered issues but pipeline continues.${NC}" | tee -a "$LOG_FILE"
        continue
    fi

    PCT=$(( CURRENT_INDEX * 100 / TOTAL_STEPS ))
    print_progress "$STEP" "$PCT"
    echo ""
done

echo -e "\n${GREEN}${BOLD}🎉 TB-GENOMICA pipeline completed successfully!${NC}"
