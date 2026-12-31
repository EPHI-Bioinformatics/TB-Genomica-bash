#!/bin/bash
set -euo pipefail

# =========================================
# Step 5: Qualimap BAM QC
#   - one failed sample no longer stops the step
#   - explicit Java heap size (Qualimap's default is often too small)
#   - .done marker per sample
# =========================================
echo -e "\n📊 Running Step 5: Qualimap BAM QC\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

QUALIMAP_MEM="${QUALIMAP_MEM:-$(( TOTAL_MEM_GB > 8 ? 8 : (TOTAL_MEM_GB > 2 ? TOTAL_MEM_GB - 1 : 2) ))G}"
FAILED_LOG="$CSV_DIR/qualimap_failed_samples.csv"
SAMPLE_LOG_DIR="$QUALIMAP_DIR/logs"
mkdir -p "$QUALIMAP_DIR" "$SAMPLE_LOG_DIR" "$CSV_DIR"
[[ -f "$FAILED_LOG" ]] || echo "Sample,Status,Reason" > "$FAILED_LOG"

echo "🧠 Threads: $THREADS | Java heap: $QUALIMAP_MEM"
echo "📁 Output: $QUALIMAP_DIR"

conda_activate "$ENV_QUALIMAP"
command -v qualimap >/dev/null || { echo "❌ qualimap not found in $ENV_QUALIMAP"; exit 1; }

WATCH_PID=""
on_interrupt() { echo -e "\n⛔ Interrupted — stopping Qualimap."; stop_pid_tree "$WATCH_PID"; exit 130; }
trap on_interrupt INT TERM
trap 'conda deactivate 2>/dev/null || true' EXIT

# -------------------------
# Annotation file (mandatory)
# -------------------------
if [[ ! -f "$REFERENCE_GFF" ]]; then
    echo -e "\e[31m❌ ERROR: GFF annotation file not found at: $REFERENCE_GFF\e[0m"
    echo "Place the H37Rv GFF file in $REFERENCE_DIR."
    exit 1
fi
echo "📄 Annotation: $REFERENCE_GFF"

# -------------------------
# Collect BAM files written by step 4 (SNIPPY_DIR/SAMPLE/SAMPLE.bam)
# -------------------------
mapfile -t BAM_FILES < <(find "$SNIPPY_DIR" -mindepth 2 -maxdepth 2 -type f -name "*.bam" | sort -V)

if (( ${#BAM_FILES[@]} == 0 )); then
    echo -e "\e[31m❌ No BAM files found in $SNIPPY_DIR. Ensure step 4 completed.\e[0m"
    exit 1
fi
TOTAL=${#BAM_FILES[@]}
echo "📁 Found $TOTAL BAM files."

N_DONE=0; N_SKIP=0; N_FAIL=0; FAILED_SAMPLES=()
I=0

for BAM in "${BAM_FILES[@]}"; do
    I=$((I + 1))
    SAMPLE=$(basename "$(dirname "$BAM")")
    SAMPLE_OUT="$QUALIMAP_DIR/$SAMPLE"
    SLOG="$SAMPLE_LOG_DIR/${SAMPLE}.qualimap.log"

    echo -e "\n🔹 [$I/$TOTAL] \e[34m$SAMPLE\e[0m"

    # genome_results.txt is what step 5b reads, so require it, not just the HTML
    if [[ -s "$SAMPLE_OUT/genome_results.txt" ]]; then
        echo -e "\e[33m   ⏭  Report already exists — skipping.\e[0m"
        N_SKIP=$((N_SKIP + 1)); continue
    fi

    rm -rf "$SAMPLE_OUT"; mkdir -p "$SAMPLE_OUT"

    RC=0
    run_watched "$SLOG" \
        qualimap bamqc -bam "$BAM" -outdir "$SAMPLE_OUT" -nt "$THREADS" \
                 -gff "$REFERENCE_GFF" --java-mem-size="$QUALIMAP_MEM" || RC=$?
    ELAPSED=$(fmt_time "$WATCH_SECONDS")

    if (( RC != 0 )) || [[ ! -s "$SAMPLE_OUT/genome_results.txt" ]]; then
        if   (( WATCH_STALLED == 1 )); then REASON="Stalled (no disk activity for ${FASTP_STALL_MIN} min)"
        elif (( RC != 0 ));            then REASON="Qualimap exit code $RC"
        else                                REASON="Qualimap produced no genome_results.txt"
        fi
        echo -e "\e[31m   ❌ $REASON after $ELAPSED. Last lines of the Qualimap log:\e[0m"
        tail -n 6 "$SLOG" 2>/dev/null | sed 's/^/      /' || true
        append_unique "$FAILED_LOG" "$SAMPLE" "$SAMPLE,FAILED,$REASON"
        N_FAIL=$((N_FAIL + 1)); FAILED_SAMPLES+=("$SAMPLE ($REASON)"); continue
    fi

    DEPTH=$(awk -F'=' '/mean coverageData/ {gsub(/[X[:space:]]/,"",$2); print $2; exit}' "$SAMPLE_OUT/genome_results.txt")
    echo -e "\e[32m   ✅ Done in $ELAPSED — mean depth ${DEPTH:-?}x.\e[0m"
    N_DONE=$((N_DONE + 1))
done

PROCESSED=$(find "$QUALIMAP_DIR" -mindepth 2 -maxdepth 2 -name "genome_results.txt" | wc -l)

echo -e "\n================================================"
echo "✅ STEP 05 COMPLETE"
echo "   QC'd now:       $N_DONE"
echo "   Already done:   $N_SKIP"
echo "   Failed:         $N_FAIL"
if (( N_FAIL > 0 )); then
    printf '     - %s\n' "${FAILED_SAMPLES[@]}"
    echo "   Details: $FAILED_LOG"
fi
echo "   Samples with a report: $PROCESSED of $TOTAL"
echo "================================================"
