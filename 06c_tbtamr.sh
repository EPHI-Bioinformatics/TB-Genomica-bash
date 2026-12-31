#!/usr/bin/env bash
# 06c_tbtamr.sh — resistance + lineage via tbtAMR (env: tbtamr_env)
# tbtamr 'full' is PER-ISOLATE: run one sample at a time with either
#   --vcf <snippy H37Rv VCF>   (fast, reuses step 4 output), or
#   --read1/--read2 <reads>    (default: tbtAMR's validated pipeline)
# Each isolate is run inside its own subfolder so per-sample CSVs can be collated.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

# INPUT MODE: "reads" (default, tbtAMR's validated pipeline) or "vcf".
# NOTE: feeding a snippy VCF often yields ALL-SUSCEPTIBLE calls, because snippy
# reports only variant sites (no depth/ref context at catalogue positions) and
# its contig naming/filters may not match what tbtAMR's catalogue expects.
# Use reads unless you have verified vcf mode against a known-resistant control.
OUTDIR="$TBTAMR_DIR"

# Same convention as step 6a. This was referenced below but never defined:
# under `set -u` the first tbtAMR error then aborted the whole step instead
# of recording the sample and moving on, losing every sample after it.
# mutAMR sorts into /tmp and leaves temp files behind when it dies, so sweep
# the orphans before starting rather than letting them accumulate run on run.
clean_stale_samtools_tmp /tmp

FAILED_LOG="$CSV_DIR/tbtamr_failed_samples.csv"
mkdir -p "$CSV_DIR"
[[ -f "$FAILED_LOG" ]] || echo "Sample,Status,Reason" > "$FAILED_LOG"

log "╔════════════════════════════════════════════════════════════════╗"
log "║  STEP 06c: tbtAMR RESISTANCE / LINEAGE                        ║"
log "╚════════════════════════════════════════════════════════════════╝"

if have_env "$ENV_TBTAMR"; then
    conda_activate "$ENV_TBTAMR"
    trap 'conda deactivate 2>/dev/null || true' EXIT
fi
require_bin tbtamr
mkdir -p "$OUTDIR"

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

# Optional lineage flag (only if this tbtamr build supports it)
LIN_ARG=()
if [[ "$TBTAMR_CALL_LINEAGE" == "1" ]] && tbtamr full --help 2>&1 | grep -q -- '--call_lineage'; then
    LIN_ARG=(--call_lineage)
fi

log "Input mode: $TBTAMR_INPUT_MODE  (set TBTAMR_INPUT_MODE=vcf in 00_config.sh to reuse snippy VCFs)"

if [[ "$TBTAMR_READS" == "raw" ]]; then
    discover_samples "$RAW_DIR";   READ_SOURCE="raw reads ($RAW_DIR)"
else
    discover_samples "$FASTP_DIR"; READ_SOURCE="fastp-trimmed reads ($FASTP_DIR)"
    if (( ${#SAMPLES[@]} == 0 )); then
        discover_samples "$RAW_DIR"; READ_SOURCE="raw reads ($RAW_DIR)"
        TBTAMR_READS="raw"
    fi
fi
(( ${#SAMPLES[@]} > 0 )) || die "No FASTQ reads found in $FASTP_DIR or $RAW_DIR"
log "Reads: $READ_SOURCE"
if [[ "$TBTAMR_READS" == "raw" && "$TBTAMR_INPUT_MODE" != "vcf" ]]; then
    log "tbtAMR (mutAMR: bwa-mem + freebayes) has no trimming step; reads go in untrimmed."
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
LOG_DIR_TBT="$OUTDIR/logs"; mkdir -p "$LOG_DIR_TBT"

PROCESSED=0; FAILED=0; GATED=$(( ${#HQ[@]} - ${#RUNLIST[@]} )); I=0
TOTAL=${#RUNLIST[@]}
for SAMPLE_ID in "${RUNLIST[@]}"; do
    I=$((I + 1))

    S_DIR="$OUTDIR/$SAMPLE_ID"
    # Resume: skip if this isolate already has a tbtamr results CSV
    if compgen -G "$S_DIR/**/tbtamr_results.csv" >/dev/null 2>&1 || [[ -s "$S_DIR/tbtamr_results.csv" ]]; then
        log "  ↩ [$I/$TOTAL] $SAMPLE_ID (already done)"; PROCESSED=$((PROCESSED+1)); continue
    fi
    mkdir -p "$S_DIR"

    # Prefer the snippy VCF (generated against H37Rv in step 4) when asked.
    VCF="$SNIPPY_DIR/$SAMPLE_ID/${SAMPLE_ID}.vcf"
    [[ -s "$VCF" ]] || VCF="$SNIPPY_DIR/$SAMPLE_ID/snps.vcf"
    T1="${R1_OF[$SAMPLE_ID]:-}"
    T2="${R2_OF[$SAMPLE_ID]:-}"

    INPUT_ARGS=(); mode=""
    if [[ "$TBTAMR_INPUT_MODE" == "vcf" && -s "$VCF" ]]; then
        # tbtamr --vcf needs a BGZF-compressed, tabix-indexed VCF.
        VCF_GZ="$S_DIR/${SAMPLE_ID}.snps.vcf.gz"
        if command -v bgzip >/dev/null 2>&1; then
            bgzip -c "$VCF" > "$VCF_GZ" 2>/dev/null
            command -v tabix >/dev/null 2>&1 && tabix -f -p vcf "$VCF_GZ" 2>/dev/null || true
        else
            warn "  ⚠ $SAMPLE_ID: bgzip not found — vcf mode needs BGZF; falling back to reads"
        fi
        [[ -s "$VCF_GZ" ]] && { INPUT_ARGS=(--vcf "$VCF_GZ"); mode="vcf.gz"; }
    fi
    if [[ ${#INPUT_ARGS[@]} -eq 0 ]]; then
        if [[ -s "$T1" && -s "$T2" ]]; then
            INPUT_ARGS=(--read1 "$T1" --read2 "$T2" --ram "$MEM_GB"); mode="reads(PE,$TBTAMR_READS)"
        elif [[ -s "$T1" ]]; then
            INPUT_ARGS=(--read1 "$T1" --ram "$MEM_GB"); mode="reads(SE,$TBTAMR_READS)"
        else
            warn "  ✗ $SAMPLE_ID: no usable reads"; FAILED=$((FAILED+1)); continue
        fi
    fi

    log "  🔹 [$I/$TOTAL] $SAMPLE_ID ($mode)"
    # tbtamr writes its output folder in the CWD, named by --seq_id.
    SLOG="$LOG_DIR_TBT/${SAMPLE_ID}.tbtamr.log"
    # mutAMR builds "samtools sort -@ <threads> -m 571M -T /tmp" twice in one
    # pipe, so the temp space it needs is 2 x threads x 571 MB -- about 15.6 GB
    # at 14 threads. On a large sample that overruns /tmp and samtools dies
    # with "failed writing to /tmp/samtools.*.bam"; mutAMR then hands tbtAMR a
    # None VCF path and the visible error is an unrelated TypeError.
    # /tmp is hardcoded by mutAMR, so TMPDIR cannot redirect it -- the only
    # lever is the thread count. Try at full speed, then retry once smaller so
    # the samples that already work are not slowed down for the few that fail.
    run_tbtamr() {   # $1 = threads
        ( cd "$S_DIR" && tbtamr full --seq_id "$SAMPLE_ID" "${INPUT_ARGS[@]}" \
              --threads "$1" --force "${LIN_ARG[@]}" </dev/null ) > "$SLOG" 2>&1
    }
    TBT_OK=0
    if run_tbtamr "$TBTAMR_THREADS"; then
        TBT_OK=1
    elif (( TBTAMR_RETRY_THREADS > 0 && TBTAMR_RETRY_THREADS < TBTAMR_THREADS )) \
         && grep -qE "samtools sort: failed writing|No space left on device|Couldn.t read header" "$SLOG" 2>/dev/null; then
        warn "     ↻ $SAMPLE_ID: samtools ran out of temp space at $TBTAMR_THREADS threads — retrying with $TBTAMR_RETRY_THREADS"
        rm -rf "${S_DIR:?}/${SAMPLE_ID}" 2>/dev/null || true
        run_tbtamr "$TBTAMR_RETRY_THREADS" && TBT_OK=1
    fi
    if (( TBT_OK )); then
        if compgen -G "$S_DIR/**/tbtamr_results.csv" >/dev/null 2>&1 || [[ -s "$S_DIR/tbtamr_results.csv" ]]; then
            log "  ✓ $SAMPLE_ID ($mode)"
            RES_CSV=$(compgen -G "$S_DIR/**/tbtamr_results.csv" 2>/dev/null | head -1)
            [[ -z "$RES_CSV" ]] && RES_CSV="$S_DIR/tbtamr_results.csv"
            [[ -s "$RES_CSV" ]] && \
                echo "     $(python3 "$SCRIPT_DIR/tool_sample_summary.py" tbtamr "$RES_CSV" "$SAMPLE_ID")"
            PROCESSED=$((PROCESSED+1))
        else
            warn "  ✗ $SAMPLE_ID: no tbtamr_results.csv produced"; FAILED=$((FAILED+1))
        fi
    else
        warn "  ✗ $SAMPLE_ID: tbtamr error ($mode) — see $SLOG"
        tail -n 15 "$SLOG" 2>/dev/null | sed 's/^/      /' || true
        append_unique "$FAILED_LOG" "$SAMPLE_ID" "$SAMPLE_ID,FAILED,tbtamr error"
        FAILED=$((FAILED+1))
    fi
done

log "tbtamr: $PROCESSED ok of ${#HQ[@]} high-quality sample(s), $FAILED failed, $GATED without reads"

# --- Collate per-sample CSVs into master tables (header once, then bodies) ---
log "🧬 Aggregating master CSVs..."
collate_files() {
    local pattern="$1" output="$2" first sdirs=()
    # only look inside high-quality sample directories
    for _s in "${!HQ[@]}"; do [[ -d "$OUTDIR/$_s" ]] && sdirs+=("$OUTDIR/$_s"); done
    if [[ ${#sdirs[@]} -eq 0 ]]; then
        warn "  no high-quality sample directories under $OUTDIR — skipping $(basename "$output")"
        return 0
    fi
    first="$(find "${sdirs[@]}" -name "$pattern" -print -quit 2>/dev/null)"
    if [[ -z "$first" ]]; then
        warn "  no files matching '$pattern' in high-quality samples — skipping $(basename "$output")"
        return 0
    fi
    log "  collating '$pattern' (high-quality only) -> $(basename "$output")"
    # By column name, not position: tbtAMR emits a different column count for
    # samples where a drug was not tested, so head+tail silently files values
    # under the wrong drug.
    mapfile -t _files < <(find "${sdirs[@]}" -name "$pattern" | sort)
    if ! python3 "$SCRIPT_DIR/collate_csv.py" "$output" "${_files[@]}"; then
        warn "  header-aware collation failed — falling back to head+tail"
        head -n 1 "$first" > "$output"
        find "${sdirs[@]}" -name "$pattern" -print0 | xargs -0 -r tail -q -n +2 >> "$output"
    fi
}
collate_files "tbtamr_results.csv"          "$OUTDIR/master_tbtamr_results.csv"
collate_files "tbtamr_linelist_report.csv"  "$OUTDIR/master_tbtamr_linelist_report.csv"

# --- Sanity check: warn loudly if EVERY sample came back fully susceptible ---
MASTER="$OUTDIR/master_tbtamr_results.csv"
if [[ -s "$MASTER" ]]; then
    TOTAL_ROWS=$(( $(grep -c . "$MASTER") - 1 ))
    RES_ROWS=$(tail -n +2 "$MASTER" | grep -icE 'resistant|MDR|XDR|RR-TB|HR-TB' || true)
    log "Resistance sanity check: $RES_ROWS/$TOTAL_ROWS row(s) contain a non-susceptible call"
    if [[ "$TOTAL_ROWS" -gt 0 && "$RES_ROWS" -eq 0 ]]; then
        warn "⚠⚠ ALL $TOTAL_ROWS samples came back SUSCEPTIBLE — this is almost certainly a technical artefact."
        warn "   Most likely causes:"
        warn "     1) TBTAMR_INPUT_MODE=vcf with a snippy VCF (variant-sites-only / contig-name mismatch)."
        warn "        -> set TBTAMR_INPUT_MODE=reads in 00_config.sh, delete $OUTDIR/<sample>/ and re-run step 6c."
        warn "     2) tbtAMR catalogue/db not properly installed in this env."
        warn "   Cross-check against step 6a (TB-Profiler) and 6b (Mykrobe) resistance calls."
    fi
fi

log "✅ Step 06c complete"
