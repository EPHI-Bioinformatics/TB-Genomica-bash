#!/usr/bin/env bash
# 06a2_generate_itol_files.sh — iTOL annotation datasets from the TB-Profiler
# summary: main lineage, sub-lineage, spoligotype family, SIT, drug-resistance
# type, and the 43-spacer binary dataset. Upload them next to the step 10 tree
# at https://itol.embl.de
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

log "╔════════════════════════════════════════════════════════════════╗"
log "║  STEP 06a2: iTOL ANNOTATION DATASETS                          ║"
log "╚════════════════════════════════════════════════════════════════╝"

require_bin python3
export TBPROFILER_SUMMARY="${TBPROFILER_SUMMARY:-$TBPROFILER_DIR/tbprofiler_summary_final.csv}"
export ITOL_DIR
[[ -s "$TBPROFILER_SUMMARY" ]] || die "TB-Profiler summary not found: $TBPROFILER_SUMMARY (run step 6a first)"
mkdir -p "$ITOL_DIR"

log "📄 Summary: $TBPROFILER_SUMMARY"
log "📂 Output:  $ITOL_DIR"

python3 "$SCRIPT_DIR/06a2_generate_more_itol_files.py" \
    --input "$TBPROFILER_SUMMARY" --itol-dir "$ITOL_DIR"

log "✅ Step 06a2 complete"
log "   Upload these next to $IQTREE_DIR/mafft_aligned.treefile at https://itol.embl.de"
