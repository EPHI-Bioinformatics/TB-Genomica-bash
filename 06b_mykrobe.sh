#!/usr/bin/env bash
# 06b_mykrobe.sh — resistance + lineage via Mykrobe (env: mykrobe_env)
# Per-sample output: $OUTDIR/<sample>/<sample>.json
# Then collates a master CSV across all samples.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

OUTDIR="$MYKROBE_DIR"

log "╔════════════════════════════════════════════════════════════════╗"
log "║  STEP 06b: MYKROBE RESISTANCE / LINEAGE                       ║"
log "╚════════════════════════════════════════════════════════════════╝"

if have_env "$ENV_MYKROBE"; then
    conda_activate "$ENV_MYKROBE"
    trap 'conda deactivate 2>/dev/null || true' EXIT
fi
require_bin mykrobe
mkdir -p "$OUTDIR"

# Shared mykrobe skeleton dir under the results tree (reused across samples).
: "${SKELETON_DIR:=$OUTDIR/.skeletons}"
mkdir -p "$SKELETON_DIR"

# ---------------------------------------------------------------------------
# Keep ALL of Mykrobe's stray writes out of scripts/. Mykrobe can create a
# 'mykrobe/data' panel dir, 'tmp/', mccortex graphs, and temp files in the
# CURRENT working directory. The orchestrator runs this script from scripts/,
# so we move the working directory into the results tree for the whole run.
# Every path used below is absolute (derived from RESULTS_DIR), so this is safe.
# ---------------------------------------------------------------------------
MYKROBE_WORKDIR="$SCRATCH_DIR/mykrobe"
mkdir -p "$MYKROBE_WORKDIR"
export TMPDIR="$MYKROBE_WORKDIR"        # temp files land here, not in scripts/
cd "$MYKROBE_WORKDIR"
log "Working directory (scratch): $MYKROBE_WORKDIR"

# -------------------------
# High-quality sample gate (from step 05b coverage QC)
# -------------------------
[[ -s "$HIGH_QUALITY_SAMPLES" ]] || die "High-quality sample list not found or empty: $HIGH_QUALITY_SAMPLES (run step 5b first)"
declare -A HQ=()
while IFS= read -r _s; do
    _s="${_s%%[[:space:]]*}"
    [[ -n "$_s" ]] && HQ["$_s"]=1
done < "$HIGH_QUALITY_SAMPLES"
[[ ${#HQ[@]} -gt 0 ]] || die "High-quality list is empty: $HIGH_QUALITY_SAMPLES"
is_hq() { [[ -n "${HQ[$1]:-}" ]]; }
log "📁 Loaded ${#HQ[@]} high-quality sample(s) from $HIGH_QUALITY_SAMPLES"

# Read source: MYKROBE_READS (raw | trimmed); falls back to raw if no trimmed reads
if [[ "$MYKROBE_READS" == "raw" ]]; then
    discover_samples "$RAW_DIR";   READ_SOURCE="raw reads ($RAW_DIR)"
else
    discover_samples "$FASTP_DIR"; READ_SOURCE="fastp-trimmed reads ($FASTP_DIR)"
    if (( ${#SAMPLES[@]} == 0 )); then
        discover_samples "$RAW_DIR"; READ_SOURCE="raw reads ($RAW_DIR)"
        MYKROBE_READS="raw"
    fi
fi
(( ${#SAMPLES[@]} > 0 )) || die "No FASTQ reads found in $FASTP_DIR or $RAW_DIR"
log "Reads: $READ_SOURCE"
if [[ "$MYKROBE_READS" == "raw" ]]; then
    if mykrobe predict --help 2>&1 | grep -qi -- '--trim\|--no[_-]trim'; then
        warn "This Mykrobe build exposes a trim option — check 'mykrobe predict --help'."
    else
        log "Mykrobe has no trimming step; reads go in untrimmed (k-mer calling, by design)."
    fi
fi

# Run exactly the high-quality set, in the same order as step 6a, and index
# against it. Iterating all discovered samples and skipping made the log read
# as though the three callers were working on different sample sets.
RUNLIST=(); NOREADS=()
while IFS= read -r _s; do
    if [[ -n "${R1_OF[$_s]:-}" ]]; then RUNLIST+=("$_s"); else NOREADS+=("$_s"); fi
done < <(printf '%s\n' "${!HQ[@]}" | sort -uV)
if (( ${#NOREADS[@]} > 0 )); then
    warn "No reads found for ${#NOREADS[@]} high-quality sample(s): ${NOREADS[*]}"
fi

PROCESSED=0; FAILED=0; GATED=$(( ${#HQ[@]} - ${#RUNLIST[@]} )); I=0
TOTAL=${#RUNLIST[@]}
for SAMPLE_ID in "${RUNLIST[@]}"; do
    I=$((I + 1))
    # Per-sample subdir so the collation can derive the sample from the dir name
    S_DIR="$OUTDIR/$SAMPLE_ID"
    OUT_JSON="$S_DIR/${SAMPLE_ID}.json"
    if [[ -s "$OUT_JSON" ]]; then
        log "  ✓ [$I/$TOTAL] $SAMPLE_ID (already done)"; PROCESSED=$((PROCESSED+1)); continue
    fi
    mkdir -p "$S_DIR"

    R1="${R1_OF[$SAMPLE_ID]:-}"
    R2="${R2_OF[$SAMPLE_ID]:-}"
    if   [[ -s "$R1" && -s "$R2" ]]; then SEQ=("$R1" "$R2")
    elif [[ -s "$R1" ]];             then SEQ=("$R1")
    else warn "  ✗ $SAMPLE_ID: no reads"; FAILED=$((FAILED+1)); continue; fi

    # We cd into $S_DIR below, so every path passed to mykrobe must be absolute.
    ABS_SEQ=(); for _p in "${SEQ[@]}"; do case "$_p" in /*) ABS_SEQ+=("$_p");; *) ABS_SEQ+=("$PROJECT_DIR/$_p");; esac; done
    SEQ=("${ABS_SEQ[@]}")

    # Keep ALL mykrobe scratch under the results tree (never in scripts/):
    #   --tmp            : per-sample temp graphs
    #   --skeleton_dir   : shared, reusable skeleton binaries
    # Also cd into the sample dir so any undocumented CWD writes stay contained.
    S_TMP="$S_DIR/tmp"; mkdir -p "$S_TMP" "$SKELETON_DIR"
    EXTRA=()
    mykrobe predict --help 2>&1 | grep -q -- '--tmp'          && EXTRA+=(--tmp "$S_TMP")
    mykrobe predict --help 2>&1 | grep -q -- '--skeleton_dir' && EXTRA+=(--skeleton_dir "$SKELETON_DIR")

    log "  🔹 [$I/$TOTAL] $SAMPLE_ID"
    if ( cd "$S_DIR" && mykrobe predict --sample "$SAMPLE_ID" --species tb \
             --format json --output "$OUT_JSON" \
             --threads "$THREADS" "${EXTRA[@]}" --seq "${SEQ[@]}" </dev/null ) 2>&1 | tail -3; then
        if [[ -s "$OUT_JSON" ]]; then
            log "  ✓ $SAMPLE_ID"
            echo "     $(python3 "$SCRIPT_DIR/tool_sample_summary.py" mykrobe "$OUT_JSON" "$SAMPLE_ID")"
            PROCESSED=$((PROCESSED+1))
        else
            warn "  ✗ $SAMPLE_ID: empty output"; FAILED=$((FAILED+1))
        fi
    else
        warn "  ✗ $SAMPLE_ID: mykrobe error"; FAILED=$((FAILED+1))
    fi
    # tidy per-sample temp unless asked to keep it
    [[ "${MYKROBE_KEEP_TMP:-0}" == "1" ]] || rm -rf "$S_TMP"
done
log "Mykrobe: $PROCESSED ok of ${#HQ[@]} high-quality sample(s), $FAILED failed, $GATED without reads"

# --- CSV Collation (comprehensive, ordered header) ---
if command -v python3 >/dev/null 2>&1; then
    log "🧬 Aggregating comprehensive results to master CSV..."
    RESULTS_DIR_MYKROBE="$OUTDIR" HQ_LIST="$HIGH_QUALITY_SAMPLES" python3 -c "
import json, csv, glob, os
results_dir = os.environ['RESULTS_DIR_MYKROBE']
json_files = glob.glob(os.path.join(results_dir, '*/*.json'))
hq = set()
try:
    with open(os.environ['HQ_LIST']) as hf:
        hq = {l.split()[0] for l in hf if l.strip()}
except Exception:
    pass
output_csv = os.path.join(results_dir, 'master_mykrobe_results.csv')
data_rows = []
for file in json_files:
    sample_name = os.path.basename(os.path.dirname(file))
    if hq and sample_name not in hq:   # high-quality samples only
        continue
    try:
        with open(file) as f:
            full_json = json.load(f)
    except Exception:
        continue
    if sample_name in full_json:
        s_data = full_json[sample_name]
        row = {
            'sample': sample_name,
            'lineage': ', '.join(s_data.get('phylogenetics', {}).get('lineage', {}).get('lineage', ['N/A'])),
            'mykrobe_version': s_data.get('version', {}).get('mykrobe-predictor', 'N/A'),
        }
        for drug, info in s_data.get('susceptibility', {}).items():
            row[f'{drug}_prediction'] = info.get('predict', 'N/A')
            muts = list(info.get('called_by', {}).keys())
            row[f'{drug}_mutations'] = '; '.join(muts) if muts else 'None'
        data_rows.append(row)
if data_rows:
    all_keys = set()
    for r in data_rows: all_keys.update(r.keys())
    meta = ['sample', 'lineage', 'mykrobe_version']
    drugs = sorted(k for k in all_keys if k not in meta)
    fieldnames = meta + drugs
    with open(output_csv, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fieldnames); w.writeheader(); w.writerows(data_rows)
    print(f'  wrote {len(data_rows)} rows -> {output_csv}')
else:
    print('  no mykrobe JSON rows found to collate')
"
    log "✅ Master CSV: $OUTDIR/master_mykrobe_results.csv"
else
    warn "python3 not found — skipping master CSV collation"
fi

log "✅ Step 06b complete"
