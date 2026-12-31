#!/bin/bash
set -euo pipefail

# =========================================
# Step 2: fastp - Read Trimming and Filtering
# Hang-safe and resume-safe:
#   - checks .gz integrity of the raw reads before trimming
#   - writes to SCRATCH_DIR and moves files into place only on success,
#     so an interrupted run never leaves "finished-looking" partial files
#   - prints a progress line every minute while fastp runs
#   - stops fastp if it does no disk I/O for FASTP_STALL_MIN minutes
#   - retries once with 4 threads if a sample fails or stalls
#   - Ctrl+C stops fastp too (no orphan processes left behind)
# =========================================
echo -e "\n✂️  Running Step 2: fastp - Read Trimming and Filtering\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

INPUT_DIR="$RAW_DIR"
OUTPUT_DIR="$FASTP_DIR"
TMP_DIR="$SCRATCH_DIR/fastp"
SAMPLE_LOG_DIR="$OUTPUT_DIR/logs"
FAILED_LOG="$CSV_DIR/fastp_zero_reads_dropped.csv"   # name kept for compatibility

mkdir -p "$OUTPUT_DIR" "$TMP_DIR" "$SAMPLE_LOG_DIR" "$CSV_DIR"
[[ -f "$FAILED_LOG" ]] || echo "Sample,Status,Reason" > "$FAILED_LOG"

POOL=$(( POOL_FASTP ))
(( POOL < 1 )) && POOL=1
# fastp caps itself at 16 threads, so a bigger share per sample buys nothing.
FASTP_CPUS=$(pool_threads "$POOL")
(( FASTP_CPUS > FASTP_THREADS )) && FASTP_CPUS="$FASTP_THREADS"

echo "🧠 fastp threads: $FASTP_CPUS per sample x $POOL concurrent | timeout: $FASTP_TIMEOUT | stall limit: ${FASTP_STALL_MIN} min"
echo "🔬 fastp parameters: Min Len $MIN_LEN, Min Qual $MIN_QUAL"
echo "📂 Temporary output: $TMP_DIR"
echo "📝 Per-sample fastp logs: $SAMPLE_LOG_DIR"

conda_activate "$ENV_FASTP"
command -v fastp >/dev/null   || { echo "❌ fastp not found in $ENV_FASTP"; exit 1; }
command -v timeout >/dev/null || { echo "❌ 'timeout' (coreutils) not found"; exit 1; }

# -------------------------
# Clean-up on Ctrl+C / kill
# -------------------------
WATCH_PID=""
CURRENT_TMP=()
on_interrupt() {
    echo -e "\n⛔ Interrupted — stopping fastp and removing partial files."
    pool_stop
    stop_pid_tree "$WATCH_PID"
    rm -rf "$TMP_DIR" 2>/dev/null || true
    exit 130
}
trap on_interrupt INT TERM
trap 'conda deactivate 2>/dev/null || true' EXIT

log_fail() { append_unique "$FAILED_LOG" "$1" "$1,$2,$3"; }

# -------------------------
# Find samples
# -------------------------
discover_samples "$INPUT_DIR"
if (( ${#SAMPLES[@]} == 0 )); then
    echo "❌ No R1 FASTQ files found in $INPUT_DIR"
    exit 1
fi
TOTAL=${#SAMPLES[@]}
echo "📁 Found $TOTAL samples."

STATUS_DIR="$SCRATCH_DIR/.status/fastp"
rm -rf "$STATUS_DIR"; mkdir -p "$STATUS_DIR"

# One sample, start to finish.  Under run_pool this runs in a background
# subshell, so nothing it assigns survives: it reports with pool_record and
# cleans up its own temporary files.
fastp_one() {
    local SAMPLE="$1"
    local R1="${R1_OF[$SAMPLE]}" R2="${R2_OF[$SAMPLE]}"
    # A single-end library keeps the bare name on the way out, so that every
    # later step reading this directory sees it as single-end rather than as a
    # pair whose mate has gone missing -- the two are different things and
    # <sample>_R1 with no <sample>_R2 cannot tell them apart.
    local OUT_R1 OUT_R2
    if [[ -n "$R2" ]]; then
        OUT_R1="$OUTPUT_DIR/${SAMPLE}_R1.fastq.gz"
        OUT_R2="$OUTPUT_DIR/${SAMPLE}_R2.fastq.gz"
    else
        OUT_R1="$OUTPUT_DIR/${SAMPLE}.fastq.gz"
        OUT_R2=""
    fi
    local OUT_JSON="$OUTPUT_DIR/${SAMPLE}.fastp.json"
    local OUT_HTML="$OUTPUT_DIR/${SAMPLE}.fastp.html"
    local DONE="$OUTPUT_DIR/${SAMPLE}.fastp.done"
    local SLOG="$SAMPLE_LOG_DIR/${SAMPLE}.fastp.log"
    local BAD="" OK=0 REASON="" RC=0 ELAPSED PASSED NTHREADS ATTEMPT n
    # Each sample gets its own temp folder, so concurrent samples cannot
    # collide and a failed one is removed without touching the others.
    local MYTMP="$TMP_DIR/$SAMPLE"
    local TMP_R1 TMP_R2
    if [[ -n "$R2" ]]; then
        TMP_R1="$MYTMP/${SAMPLE}_R1.fastq.gz"
        TMP_R2="$MYTMP/${SAMPLE}_R2.fastq.gz"
    else
        TMP_R1="$MYTMP/${SAMPLE}.fastq.gz"
        TMP_R2=""
    fi
    local TMP_JSON="$MYTMP/${SAMPLE}.fastp.json"
    local TMP_HTML="$MYTMP/${SAMPLE}.fastp.html"
    local -a CMD

    # Versions before v3.5.1 wrote single-end output as <sample>_R1.fastq.gz.
    # Rename it rather than redo the work; the file itself is the same reads.
    if [[ -z "$R2" && ! -s "$OUT_R1" && -s "$OUTPUT_DIR/${SAMPLE}_R1.fastq.gz" ]]; then
        mv -f "$OUTPUT_DIR/${SAMPLE}_R1.fastq.gz" "$OUT_R1" 2>/dev/null \
            && pool_say "   ↻ $SAMPLE — renamed single-end output to $(basename "$OUT_R1")"
    fi

    # ---- Resume: finished before? ----
    if [[ -f "$DONE" ]]; then
        pool_record "$STATUS_DIR" "$SAMPLE" SKIP "already trimmed"
        pool_say "\e[33m   ⏭  $SAMPLE — already trimmed.\e[0m"
        return 0
    fi

    # Output from older pipeline versions (no .done marker): accept only if
    # the JSON report exists (fastp writes it last) and the .gz files are intact.
    if [[ -s "$OUT_R1" ]]; then
        if [[ -s "$OUT_JSON" ]] && gzip -t "$OUT_R1" 2>/dev/null \
           && { [[ -z "$R2" ]] || { [[ -s "$OUT_R2" ]] && gzip -t "$OUT_R2" 2>/dev/null; }; }; then
            touch "$DONE"
            pool_record "$STATUS_DIR" "$SAMPLE" SKIP "existing output verified"
            pool_say "\e[33m   ⏭  $SAMPLE — existing output verified.\e[0m"
            return 0
        else
            pool_say "\e[33m   ⚠ $SAMPLE — incomplete output from an interrupted run; redoing.\e[0m"
            rm -f "$OUT_R1" ${OUT_R2:+"$OUT_R2"} "$OUT_JSON" "$OUT_HTML"
        fi
    fi

    # ---- Check raw input integrity ----
    if [[ "$CHECK_GZIP" == "1" ]]; then
        gzip -t "$R1" 2>/dev/null || BAD+="$(basename "$R1") "
        if [[ -n "$R2" ]]; then gzip -t "$R2" 2>/dev/null || BAD+="$(basename "$R2") "; fi
        if [[ -n "$BAD" ]]; then
            log_fail "$SAMPLE" "DROPPED" "Corrupt or truncated input gz: ${BAD% }"
            pool_record "$STATUS_DIR" "$SAMPLE" FAIL "corrupt input"
            pool_say "\e[31m   ❌ $SAMPLE — corrupt or truncated input: ${BAD% }\e[0m"
            return 0
        fi
    fi

    mkdir -p "$MYTMP"

    # ---- Run fastp (second attempt uses fewer threads) ----
    for ATTEMPT in 1 2; do
        if (( ATTEMPT == 1 )); then
            NTHREADS="$FASTP_CPUS"
        else
            NTHREADS=4
            pool_say "\e[33m   ↻ $SAMPLE — retrying with $NTHREADS threads.\e[0m"
        fi

        rm -f "$TMP_R1" ${TMP_R2:+"$TMP_R2"} "$TMP_JSON" "$TMP_HTML"
        CMD=(timeout --kill-after=60 "$FASTP_TIMEOUT"
             fastp -i "$R1" -o "$TMP_R1"
             -j "$TMP_JSON" -h "$TMP_HTML"
             -q "$MIN_QUAL" -l "$MIN_LEN" -w "$NTHREADS")
        [[ -n "$R2" ]] && CMD+=(-I "$R2" -O "$TMP_R2")

        RC=0
        if (( POOL > 1 )); then
            run_watched "$SLOG" "${CMD[@]}" >>"${SLOG}.progress" 2>&1 || RC=$?
        else
            echo -e "\n🔹 \e[34m$SAMPLE\e[0m"
            [[ -n "$R2" ]] && echo "   Running fastp (paired-end)..." \
                           || echo -e "\e[33m   Running fastp (single-end, R2 missing — Snippy will skip this sample)...\e[0m"
            run_watched "$SLOG" "${CMD[@]}" || RC=$?
        fi
        ELAPSED=$(fmt_time "${WATCH_SECONDS:-0}")

        if (( RC != 0 )); then
            if   (( ${WATCH_STALLED:-0} == 1 ));  then REASON="Stalled (no disk activity for ${FASTP_STALL_MIN} min)"
            elif (( RC == 124 || RC == 137 ));    then REASON="Timed out after $FASTP_TIMEOUT"
            else                                       REASON="fastp exit code $RC"
            fi
            continue
        fi

        # ---- Zero reads left? (read from fastp's own report) ----
        PASSED=$(awk -F': *' '/reads passed filter/ {print $2; exit}' "$SLOG")
        if [[ -z "$PASSED" || "$PASSED" == "0" ]]; then
            REASON="Zero reads remaining after fastp filtering"
            break   # a retry would not change this
        fi

        OK=1; break
    done

    if (( OK == 0 )); then
        rm -rf "$MYTMP"
        case "$REASON" in
            Zero*|Corrupt*) log_fail "$SAMPLE" "DROPPED" "$REASON" ;;
            *)              log_fail "$SAMPLE" "FAILED"  "$REASON" ;;
        esac
        pool_record "$STATUS_DIR" "$SAMPLE" FAIL "$REASON"
        pool_say "\e[31m   ❌ $SAMPLE — $REASON (log: $SLOG)\e[0m"
        return 0
    fi

    # ---- Move results into place ----
    mv -f "$TMP_R1" "$OUT_R1"
    [[ -n "$R2" ]] && mv -f "$TMP_R2" "$OUT_R2"
    mv -f "$TMP_JSON" "$OUT_JSON"
    mv -f "$TMP_HTML" "$OUT_HTML"
    touch "$DONE"
    rm -rf "$MYTMP"

    pool_record "$STATUS_DIR" "$SAMPLE" OK ""
    n=$(find "$STATUS_DIR" -name '*.status' 2>/dev/null | wc -l)
    pool_say "\e[32m   ✅ [$n/$TOTAL] $SAMPLE — $ELAPSED, $PASSED reads passed filter.\e[0m"
    return 0
}

run_pool "$POOL" fastp_one "${SAMPLES[@]}"
pool_tally "$STATUS_DIR"

echo -e "\n================================================"
echo "✅ STEP 02 COMPLETE"
echo "   Trimmed now:      $POOL_OK"
echo "   Already done:     $POOL_SKIP"
echo "   Failed/dropped:   $POOL_FAIL"
if (( POOL_FAIL > 0 )); then
    printf '     - %s\n' "${POOL_FAILED_LIST[@]}"
    echo "   Details: $FAILED_LOG"
fi
echo "================================================"
