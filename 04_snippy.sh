#!/bin/bash
set -euo pipefail

# =========================================
# Step 4: Snippy mapping and variant calling
#   - one failed sample no longer stops the whole step
#   - .done marker per sample, so resume never trusts a partial folder
#   - POOL_SNIPPY samples at a time (default 1 = the old sequential run)
#   - final check works with any sample naming, not only SRR*
# =========================================
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

POOL=$(( POOL_SNIPPY ))
(( POOL < 1 )) && POOL=1
SNIPPY_CPUS=$(pool_threads "$POOL")

if (( POOL > 1 )); then
    echo -e "\n🧬 Running Step 4: Snippy Variant Calling ($POOL samples at a time)\n"
else
    echo -e "\n🧬 Running Step 4: Snippy Variant Calling (sequential)\n"
fi

OUTDIR="$SNIPPY_DIR"
SAMPLE_LOG_DIR="$OUTDIR/logs"
FAILED_LOG="$CSV_DIR/snippy_failed_samples.csv"
SNIPPY_TMP="$SCRATCH_DIR/snippy"
STATUS_DIR="$SCRATCH_DIR/.status/snippy"
mkdir -p "$OUTDIR" "$SAMPLE_LOG_DIR" "$FAILED_DIR" "$CSV_DIR" "$SNIPPY_TMP"
rm -rf "$STATUS_DIR"; mkdir -p "$STATUS_DIR"
[[ -f "$FAILED_LOG" ]] || echo "Sample,Status,Reason" > "$FAILED_LOG"

echo "🧠 Threads: $SNIPPY_CPUS per sample x $POOL concurrent (of $THREADS) | min depth: $SNIPPY_MINCOV | min quality: $SNIPPY_MINQUAL"
echo "🧬 Reference: $REFERENCE_GENOME (chromosome: $REF_CHROM)"
echo "📝 Per-sample Snippy logs: $SAMPLE_LOG_DIR"

conda_activate "$ENV_SNIPPY"
command -v snippy >/dev/null || { echo "❌ snippy not found in $ENV_SNIPPY"; exit 1; }

# Single-end libraries (SAMPLE.fastq.gz, no mate) are mapped with --se.  Ask
# this build whether it has the flag rather than assuming: an unknown option
# would fail every single-end sample with an opaque error.
SNIPPY_HAS_SE=0
if snippy --help 2>&1 | grep -q -- '--se'; then SNIPPY_HAS_SE=1; fi

WATCH_PID=""
on_interrupt() {
    echo -e "\n⛔ Interrupted — stopping Snippy."
    pool_stop
    stop_pid_tree "$WATCH_PID"
    exit 130
}
trap on_interrupt INT TERM
trap 'conda deactivate 2>/dev/null || true' EXIT

discover_samples "$FASTP_DIR"
if (( ${#SAMPLES[@]} == 0 )); then
    echo -e "\e[31m❌ No trimmed FASTQ files found in $FASTP_DIR. Ensure step 2 completed.\e[0m"
    exit 1
fi

TOTAL=${#SAMPLES[@]}
echo "📁 Found $TOTAL trimmed samples."

# One sample, start to finish.  Runs in a background subshell under run_pool,
# so it must report through pool_record: a variable it sets here is lost.
snippy_one() {
    local SAMPLE="$1"
    local R1="${R1_OF[$SAMPLE]}" R2="${R2_OF[$SAMPLE]}"
    local SAMPLE_OUTDIR="$OUTDIR/$SAMPLE"
    local OUTPUT_VCF="$SAMPLE_OUTDIR/${SAMPLE}.vcf"
    local DONE="$SAMPLE_OUTDIR/.snippy.done"
    local SLOG="$SAMPLE_LOG_DIR/${SAMPLE}.snippy.log"
    local RC=0 REASON="" ELAPSED SNP_COUNT n

    local -a READ_ARGS
    if [[ -n "$R2" ]]; then
        READ_ARGS=(--R1 "$R1" --R2 "$R2")
    elif (( SNIPPY_HAS_SE == 1 )); then
        READ_ARGS=(--se "$R1")
    else
        append_unique "$FAILED_LOG" "$SAMPLE" "$SAMPLE,SKIPPED,Single-end reads and this snippy build has no --se"
        pool_record "$STATUS_DIR" "$SAMPLE" FAIL "single-end, no --se in this snippy"
        pool_say "\e[33m   ⚠ $SAMPLE — single-end, and this snippy build has no --se flag.\e[0m"
        return 0
    fi

    if [[ -f "$DONE" && -s "$OUTPUT_VCF" ]]; then
        pool_record "$STATUS_DIR" "$SAMPLE" SKIP "already called"
        pool_say "\e[33m   ⏭  $SAMPLE — already called.\e[0m"
        return 0
    fi

    # Output from an older run or an interrupted one: accept a complete VCF
    # plus BAM, otherwise start the sample again from scratch.
    if [[ -s "$OUTPUT_VCF" && -s "$SAMPLE_OUTDIR/${SAMPLE}.bam" ]]; then
        touch "$DONE"
        pool_record "$STATUS_DIR" "$SAMPLE" SKIP "existing VCF and BAM"
        pool_say "\e[33m   ⏭  $SAMPLE — existing VCF and BAM.\e[0m"
        return 0
    fi
    [[ -d "$SAMPLE_OUTDIR" ]] && rm -rf "$SAMPLE_OUTDIR"

    # With several samples in flight their heartbeats would interleave into
    # noise, so they go to the sample's own log and only the verdict is
    # printed.  Sequentially, the heartbeat stays on the terminal as before.
    if (( POOL > 1 )); then
        run_watched "$SLOG" \
            snippy --cpus "$SNIPPY_CPUS" \
                   --outdir "$SAMPLE_OUTDIR" \
                   --tmpdir "$SNIPPY_TMP/$SAMPLE" \
                   --ref "$REFERENCE_GENOME" \
                   "${READ_ARGS[@]}" \
                   --mincov "$SNIPPY_MINCOV" \
                   --minqual "$SNIPPY_MINQUAL" \
                   --prefix "$SAMPLE" \
                   --force >>"${SLOG}.progress" 2>&1 || RC=$?
    else
        echo -e "\n🔹 \e[34m$SAMPLE\e[0m"
        echo "   Running Snippy..."
        run_watched "$SLOG" \
            snippy --cpus "$SNIPPY_CPUS" \
                   --outdir "$SAMPLE_OUTDIR" \
                   --tmpdir "$SNIPPY_TMP/$SAMPLE" \
                   --ref "$REFERENCE_GENOME" \
                   "${READ_ARGS[@]}" \
                   --mincov "$SNIPPY_MINCOV" \
                   --minqual "$SNIPPY_MINQUAL" \
                   --prefix "$SAMPLE" \
                   --force || RC=$?
    fi
    ELAPSED=$(fmt_time "${WATCH_SECONDS:-0}")

    if (( RC != 0 )) || [[ ! -s "$OUTPUT_VCF" ]]; then
        if   (( ${WATCH_STALLED:-0} == 1 )); then REASON="Stalled (no disk activity for ${FASTP_STALL_MIN} min)"
        elif (( RC != 0 ));                  then REASON="Snippy exit code $RC"
        else                                      REASON="Snippy finished but produced no VCF"
        fi
        append_unique "$FAILED_LOG" "$SAMPLE" "$SAMPLE,FAILED,$REASON"
        # Keep the failed folder for inspection, out of the way of later steps
        if [[ -d "$SAMPLE_OUTDIR" ]]; then
            rm -rf "$FAILED_DIR/${SAMPLE}_snippy_fail"
            mv "$SAMPLE_OUTDIR" "$FAILED_DIR/${SAMPLE}_snippy_fail" 2>/dev/null || true
        fi
        pool_record "$STATUS_DIR" "$SAMPLE" FAIL "$REASON"
        pool_say "\e[31m   ❌ $SAMPLE — $REASON after $ELAPSED (log: $SLOG)\e[0m"
        return 0
    fi

    touch "$DONE"
    SNP_COUNT=$(grep -vc "^#" "$OUTPUT_VCF" || true)
    pool_record "$STATUS_DIR" "$SAMPLE" OK ""
    n=$(find "$STATUS_DIR" -name '*.status' 2>/dev/null | wc -l)
    pool_say "\e[32m   ✅ [$n/$TOTAL] $SAMPLE — $ELAPSED, $SNP_COUNT variants.\e[0m"
    return 0
}

run_pool "$POOL" snippy_one "${SAMPLES[@]}"
pool_tally "$STATUS_DIR"

# -------------------------
# Final verification (works with any sample naming)
# -------------------------
echo -e "\n================================================"
echo "✅ STEP 04 COMPLETE"
echo "   Called now:     $POOL_OK"
echo "   Already done:   $POOL_SKIP"
echo "   Failed/skipped: $POOL_FAIL"
if (( POOL_FAIL > 0 )); then
    printf '     - %s\n' "${POOL_FAILED_LIST[@]}"
    echo "   Details: $FAILED_LOG"
    echo "   Failed output kept in: $FAILED_DIR"
fi
echo "   Samples with a VCF: ${#POOL_PROCESSED[@]} of $TOTAL"
echo "================================================"
