#!/usr/bin/env bash
# 06d_resistance_concordance.sh — compare the resistance calls of
# TB-Profiler (6a), Mykrobe (6b) and tbtAMR (6c) into one combined table.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

log "╔════════════════════════════════════════════════════════════════╗"
log "║  STEP 06d: RESISTANCE CONCORDANCE (TB-Profiler/Mykrobe/tbtAMR) ║"
log "╚════════════════════════════════════════════════════════════════╝"

require_bin python3
mkdir -p "$CONCORDANCE_DIR"

export TBPROFILER_CSV="${TBPROFILER_CSV:-$TBPROFILER_DIR/tbprofiler_summary_final.csv}"
export MYKROBE_CSV="${MYKROBE_CSV:-$MYKROBE_DIR/master_mykrobe_results.csv}"
export TBTAMR_CSV="${TBTAMR_CSV:-$TBTAMR_DIR/master_tbtamr_results.csv}"
export OUT_CSV="${OUT_CSV:-$CONCORDANCE_DIR/resistance_concordance.csv}"
export OUT_SUMMARY="${OUT_SUMMARY:-$CONCORDANCE_DIR/discordance_by_drug.csv}"
export MQC_DIR="${MQC_DIR:-$CONCORDANCE_DIR}"   # *_mqc.csv picked up by step 11
export DRUGS_ALL="${DRUGS_ALL:-1}"   # 1 = every drug, NA where a tool does not test it

N_FOUND=0
for F in "$TBPROFILER_CSV" "$MYKROBE_CSV" "$TBTAMR_CSV"; do
    if [[ -s "$F" ]]; then
        log "  ✓ $(basename "$(dirname "$F")")/$(basename "$F")"
        N_FOUND=$((N_FOUND + 1))
    else
        warn "  ✗ missing: $F"
    fi
done

if (( N_FOUND < 2 )); then
    log ""
    log "ℹ Only $N_FOUND caller table available — a concordance comparison needs two."
    log "  Install Mykrobe (step 6b) and/or tbtAMR (step 6c) to enable it:"
    log "    conda create -n $ENV_MYKROBE -c bioconda -c conda-forge mykrobe"
    log "    conda create -n $ENV_TBTAMR  -c bioconda -c conda-forge tbtamr"
    log "✅ Step 06d skipped (nothing to compare)."
    exit 0
fi

python3 "$SCRIPT_DIR/06d_resistance_concordance.py"

log "✅ Step 06d complete"
log "   Combined calls : $OUT_CSV"
log "   Per-drug table : $OUT_SUMMARY"
log "   Master compare : $CONCORDANCE_DIR/tool_comparison_master.csv"
