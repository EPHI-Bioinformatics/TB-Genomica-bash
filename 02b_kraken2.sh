#!/bin/bash
set -euo pipefail

# =========================================
# Step 2b: Kraken2 species screen on the trimmed reads
#   Confirms the sample really is M. tuberculosis complex and shows what
#   else is in the library. Results are collated into one combined CSV
#   plus a per-sample summary with PASS / FLAG.
#
#   Nothing is excluded automatically: flagged samples are reported so you
#   decide. The database is set by KRAKEN2_DB in 00_config.sh.
# =========================================
echo -e "\n🦠 Running Step 2b: Kraken2 Species Screen\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

REPORT_DIR="$KRAKEN_DIR/reports"
SAMPLE_LOG_DIR="$KRAKEN_DIR/logs"
mkdir -p "$KRAKEN_DIR" "$REPORT_DIR" "$SAMPLE_LOG_DIR"

# -------------------------
# Database
# -------------------------
if [[ ! -d "$KRAKEN2_DB" ]]; then
    echo -e "\e[31m❌ Kraken2 database not found: $KRAKEN2_DB\e[0m"
    echo "   Set KRAKEN2_DB in 00_config.sh, or run with:"
    echo "     KRAKEN2_DB=/path/to/db bash 02b_kraken2.sh"
    exit 1
fi
for F in hash.k2d taxo.k2d opts.k2d; do
    if [[ ! -s "$KRAKEN2_DB/$F" ]]; then
        echo -e "\e[31m❌ $KRAKEN2_DB does not look like a Kraken2 database (missing $F)\e[0m"
        ls -1 "$KRAKEN2_DB" | head -10
        exit 1
    fi
done
DB_GB=$(du -sb "$KRAKEN2_DB" 2>/dev/null | awk '{printf "%.1f", $1/1073741824}')
AVAIL_GB=$(free -g 2>/dev/null | awk '/Mem:/ {print $7}')
AVAIL_GB=${AVAIL_GB:-0}
echo "📚 Database: $KRAKEN2_DB (${DB_GB} GB)"

# Load the database from disk instead of RAM when it would not fit
MEM_FLAG=()
if [[ "${KRAKEN2_MEMORY_MAPPING:-auto}" == "1" ]]; then
    MEM_FLAG=(--memory-mapping)
elif [[ "${KRAKEN2_MEMORY_MAPPING:-auto}" == "auto" ]]; then
    if awk -v d="$DB_GB" -v a="$AVAIL_GB" 'BEGIN{exit !(d > a - 2)}'; then
        MEM_FLAG=(--memory-mapping)
        echo -e "\e[33m⚠ Database (${DB_GB} GB) is close to or above free RAM (${AVAIL_GB} GB)."
        echo -e "  Using --memory-mapping: slower, but it will not run out of memory.\e[0m"
    fi
fi

# -------------------------
# Environment
# -------------------------
if [[ -n "${ENV_KRAKEN2:-}" ]] && conda info --envs 2>/dev/null | awk '{print $1}' | grep -qx "$ENV_KRAKEN2"; then
    conda_activate "$ENV_KRAKEN2"
    trap 'conda deactivate 2>/dev/null || true' EXIT
fi
if ! command -v kraken2 >/dev/null; then
    echo -e "\e[31m❌ kraken2 not found.\e[0m"
    echo "   conda create -n kraken2_env -c bioconda -c conda-forge kraken2"
    echo "   then set ENV_KRAKEN2=\"kraken2_env\" in 00_config.sh"
    exit 1
fi
echo "🧠 Threads: $THREADS | kraken2: $(kraken2 --version 2>&1 | head -n1)"

WATCH_PID=""
on_interrupt() { echo -e "\n⛔ Interrupted — stopping Kraken2."; stop_pid_tree "$WATCH_PID"; exit 130; }
trap on_interrupt INT TERM

# -------------------------
# Samples: the trimmed reads from step 2
# -------------------------
discover_samples "$FASTP_DIR"
if (( ${#SAMPLES[@]} == 0 )); then
    echo -e "\e[31m❌ No trimmed FASTQ files in $FASTP_DIR. Run step 2 first.\e[0m"
    exit 1
fi
TOTAL=${#SAMPLES[@]}
echo "📁 Found $TOTAL samples."

N_DONE=0; N_SKIP=0; N_FAIL=0; FAILED_SAMPLES=()
I=0

for SAMPLE in "${SAMPLES[@]}"; do
    I=$((I + 1))
    R1="${R1_OF[$SAMPLE]}"
    R2="${R2_OF[$SAMPLE]}"
    REPORT="$REPORT_DIR/${SAMPLE}.kreport"
    DONE="$REPORT_DIR/.${SAMPLE}.done"
    SLOG="$SAMPLE_LOG_DIR/${SAMPLE}.kraken2.log"

    echo -e "\n🔹 [$I/$TOTAL] \e[34m$SAMPLE\e[0m"

    if [[ -f "$DONE" && -s "$REPORT" ]]; then
        echo -e "\e[33m   ⏭  Already screened — skipping.\e[0m"
        N_SKIP=$((N_SKIP + 1)); continue
    fi
    rm -f "$REPORT" "$DONE"

    CMD=(kraken2 --db "$KRAKEN2_DB" --threads "$THREADS"
         --report "$REPORT" --output /dev/null --gzip-compressed
         "${MEM_FLAG[@]}")
    if [[ -n "$R2" ]]; then
        CMD+=(--paired "$R1" "$R2")
    else
        CMD+=("$R1")
    fi

    RC=0
    run_watched "$SLOG" "${CMD[@]}" || RC=$?
    ELAPSED=$(fmt_time "$WATCH_SECONDS")

    if (( RC != 0 )) || [[ ! -s "$REPORT" ]]; then
        if   (( WATCH_STALLED == 1 )); then REASON="Stalled (no disk activity for ${FASTP_STALL_MIN} min)"
        elif (( RC != 0 ));            then REASON="kraken2 exit code $RC"
        else                                REASON="kraken2 produced an empty report"
        fi
        echo -e "\e[31m   ❌ $REASON after $ELAPSED. Last lines of the log:\e[0m"
        tail -n 5 "$SLOG" 2>/dev/null | sed 's/^/      /' || true
        rm -f "$REPORT"
        N_FAIL=$((N_FAIL + 1)); FAILED_SAMPLES+=("$SAMPLE ($REASON)"); continue
    fi

    touch "$DONE"
    MTBC=$(awk -F'\t' '$(NF-1)=="77643" {print $1; exit}' "$REPORT")
    echo -e "\e[32m   ✅ Done in $ELAPSED — MTBC ${MTBC:-0}% of reads.\e[0m"
    N_DONE=$((N_DONE + 1))
done

# -------------------------
# Collate every report into one CSV
# -------------------------
echo -e "\n📋 Collating Kraken2 reports..."
python3 "$SCRIPT_DIR/collate_kraken.py" \
    --reports-dir "$REPORT_DIR" \
    --output-dir "$KRAKEN_DIR" \
    --fail-mtbc-pct "$KRAKEN_FAIL_MTBC_PCT" \
    --warn-mtbc-pct "$KRAKEN_WARN_MTBC_PCT" \
    --min-percent "$KRAKEN_MIN_PERCENT" \
    --min-reads "$KRAKEN_MIN_READS" \
    --max-other-pct "$KRAKEN_MAX_OTHER_PCT" \
    --max-human-pct "$KRAKEN_MAX_HUMAN_PCT" \
    --max-unclassified-pct "$KRAKEN_MAX_UNCLASSIFIED_PCT"

echo -e "\n================================================"
echo "✅ STEP 02b COMPLETE"
echo "   Screened now:   $N_DONE"
echo "   Already done:   $N_SKIP"
echo "   Failed:         $N_FAIL"
if (( N_FAIL > 0 )); then
    printf '     - %s\n' "${FAILED_SAMPLES[@]}"
fi
echo "   Combined CSV:   $KRAKEN_DIR/kraken2_combined_report.csv"
echo "   Summary CSV:    $KRAKEN_DIR/kraken2_summary.csv"
echo "   Flagged:        $KRAKEN_DIR/kraken2_flagged_samples.csv"
echo "   Per-sample reports: $REPORT_DIR"
echo ""
echo "   Flagged samples are reported, not removed. Review them before"
echo "   trusting their place in the tree and the clusters."
echo "================================================"
