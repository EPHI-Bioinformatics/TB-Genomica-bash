#!/bin/bash
set -euo pipefail

# =========================================
# Step 6a: TB-Profiler (lineage, drug resistance, spoligotype)
#   - one failed sample no longer stops the step
#   - summary columns are selected by header name, not by position
#   - progress line per sample; stalled samples are stopped
# =========================================
echo -e "\n🦠 Running Step 6a: TB-Profiler\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

FINAL_DIR="$TBPROFILER_DIR"
WORK_DIR="$SCRATCH_DIR/tbprofiler"
REPORTS_DIR="$FINAL_DIR/reports"
RESULTS_SUBDIR="$REPORTS_DIR/results"
SAMPLE_LOG_DIR="$FINAL_DIR/logs"
FAILED_LOG="$CSV_DIR/tbprofiler_failed_samples.csv"

mkdir -p "$FINAL_DIR" "$WORK_DIR" "$REPORTS_DIR" "$RESULTS_SUBDIR" "$SAMPLE_LOG_DIR" "$CSV_DIR"
[[ -f "$FAILED_LOG" ]] || echo "Sample,Status,Reason" > "$FAILED_LOG"

conda_activate "$ENV_TBPROFILER"
command -v tb-profiler >/dev/null || { echo "❌ tb-profiler not found in $ENV_TBPROFILER"; exit 1; }
command -v jq >/dev/null || { echo "❌ 'jq' not found in $ENV_TBPROFILER (conda install -n $ENV_TBPROFILER jq)"; exit 1; }
env -C / true 2>/dev/null || { echo "❌ 'env -C' not supported (needs coreutils 8.28+)"; exit 1; }

WATCH_PID=""
on_interrupt() { echo -e "\n⛔ Interrupted — stopping TB-Profiler."; pool_stop; stop_pid_tree "$WATCH_PID"; exit 130; }
trap on_interrupt INT TERM
trap 'conda deactivate 2>/dev/null || true' EXIT

# -------------------------
# High-quality sample list
# -------------------------
if [[ ! -s "$HIGH_QUALITY_SAMPLES" ]]; then
    echo -e "\e[31m❌ ERROR: High-quality sample list not found or empty: $HIGH_QUALITY_SAMPLES\e[0m"
    echo "Run step 5b first."
    exit 1
fi
mapfile -t HQ_SAMPLES < <(sed 's/\r//g' "$HIGH_QUALITY_SAMPLES" | awk 'NF' | sort -uV)
echo "📁 ${#HQ_SAMPLES[@]} high-quality samples to profile."

# -------------------------
# Trimmed reads (fall back to raw reads)
# -------------------------
READ_SOURCE=""
if [[ "$TBPROFILER_READS" == "raw" ]]; then
    discover_samples "$RAW_DIR";   READ_SOURCE="raw reads ($RAW_DIR)"
else
    discover_samples "$FASTP_DIR"; READ_SOURCE="fastp-trimmed reads ($FASTP_DIR)"
    if (( ${#SAMPLES[@]} == 0 )); then
        echo "ℹ️  No trimmed reads found; falling back to raw reads."
        discover_samples "$RAW_DIR"; READ_SOURCE="raw reads ($RAW_DIR)"
        TBPROFILER_READS="raw"
    fi
fi
if (( ${#SAMPLES[@]} == 0 )); then
    echo -e "\e[31m❌ No FASTQ reads found in $FASTP_DIR or $RAW_DIR\e[0m"
    exit 1
fi

# TB-Profiler trims with Trimmomatic by default. Trim exactly once.
NO_TRIM_OPT=()
WANT_NO_TRIM="$TBPROFILER_NO_TRIM"
if [[ "$WANT_NO_TRIM" == "auto" ]]; then
    if [[ "$TBPROFILER_READS" == "raw" ]]; then WANT_NO_TRIM=0; else WANT_NO_TRIM=1; fi
fi
if (( WANT_NO_TRIM == 1 )); then
    if tb-profiler profile --help 2>&1 | grep -q -- "--no[_-]trim"; then
        NO_TRIM_OPT=(--no_trim)
    else
        warn "This TB-Profiler build has no --no_trim flag; reads will be trimmed again by Trimmomatic."
        WANT_NO_TRIM=0
    fi
fi

echo "📥 Reads:   $READ_SOURCE"
if (( WANT_NO_TRIM == 1 )); then
    echo "✂️  Trimming: fastp only (--no_trim passed to TB-Profiler)"
else
    echo "✂️  Trimming: TB-Profiler's own Trimmomatic"
fi

TOTAL=${#HQ_SAMPLES[@]}

POOL=$(( POOL_TBPROFILER ))
(( POOL < 1 )) && POOL=1
TBP_CPUS=$(pool_threads "$POOL")
STATUS_DIR="$SCRATCH_DIR/.status/tbprofiler"
rm -rf "$STATUS_DIR"; mkdir -p "$STATUS_DIR"
echo "🧠 Threads: $TBP_CPUS per sample x $POOL concurrent (of $THREADS)"

# One sample, start to finish.  Under run_pool this is a background subshell,
# so it reports with pool_record rather than by setting counters.
tbprofiler_one() {
    local SAMPLE="$1"
    local R1="${R1_OF[$SAMPLE]:-}" R2="${R2_OF[$SAMPLE]:-}"
    local SLOG="$SAMPLE_LOG_DIR/${SAMPLE}.tbprofiler.log"
    local RC=0 REASON="" ELAPSED LIN DRT SUB D F n
    # tb-profiler writes bam/, vcf/ and results/ beneath its working directory
    # and uses fixed temp names inside it, so concurrent samples must not
    # share one: each gets its own, emptied again once its output is moved.
    local MYWORK="$WORK_DIR/$SAMPLE"

    if [[ -z "$R1" ]]; then
        append_unique "$FAILED_LOG" "$SAMPLE" "$SAMPLE,SKIPPED,No FASTQ reads found"
        pool_record "$STATUS_DIR" "$SAMPLE" FAIL "no reads"
        pool_say "\e[33m   ⚠ $SAMPLE — no reads found.\e[0m"
        return 0
    fi

    if [[ -s "$RESULTS_SUBDIR/${SAMPLE}.results.json" ]]; then
        pool_record "$STATUS_DIR" "$SAMPLE" SKIP "already profiled"
        pool_say "\e[33m   ⏭  $SAMPLE — already profiled.\e[0m"
        return 0
    fi

    mkdir -p "$MYWORK"

    if (( POOL == 1 )); then
        echo -e "\n🔹 \e[34m$SAMPLE\e[0m"
        [[ -n "$R2" ]] && echo "   Running TB-Profiler (paired-end)..." \
                       || echo -e "\e[33m   Running TB-Profiler (single-end)...\e[0m"
    fi

    if [[ -n "$R2" ]]; then
        if (( POOL > 1 )); then
            run_watched "$SLOG" env -C "$MYWORK" \
                tb-profiler profile --read1 "$R1" --read2 "$R2" \
                    "${NO_TRIM_OPT[@]}" \
                    --threads "$TBP_CPUS" --spoligotype --csv --txt \
                    --prefix "$SAMPLE" >>"${SLOG}.progress" 2>&1 || RC=$?
        else
            run_watched "$SLOG" env -C "$MYWORK" \
                tb-profiler profile --read1 "$R1" --read2 "$R2" \
                    "${NO_TRIM_OPT[@]}" \
                    --threads "$TBP_CPUS" --spoligotype --csv --txt \
                    --prefix "$SAMPLE" || RC=$?
        fi
    else
        if (( POOL > 1 )); then
            run_watched "$SLOG" env -C "$MYWORK" \
                tb-profiler profile --read1 "$R1" \
                    "${NO_TRIM_OPT[@]}" \
                    --threads "$TBP_CPUS" --spoligotype --csv --txt \
                    --prefix "$SAMPLE" >>"${SLOG}.progress" 2>&1 || RC=$?
        else
            run_watched "$SLOG" env -C "$MYWORK" \
                tb-profiler profile --read1 "$R1" \
                    "${NO_TRIM_OPT[@]}" \
                    --threads "$TBP_CPUS" --spoligotype --csv --txt \
                    --prefix "$SAMPLE" || RC=$?
        fi
    fi
    ELAPSED=$(fmt_time "${WATCH_SECONDS:-0}")

    # tb-profiler appends ".results" to --prefix itself. Earlier versions of
    # this script passed "<sample>.results", yielding "<sample>.results.results.*".
    # Normalise either spelling so a successful run is never counted as a failure.
    for SUB in . bam vcf results; do
        D="$MYWORK/$SUB"; [[ -d "$D" ]] || continue
        for F in "$D/${SAMPLE}.results.results."*; do
            [[ -e "$F" ]] || continue
            mv -f "$F" "${F/${SAMPLE}.results.results./${SAMPLE}.results.}" 2>/dev/null || true
        done
    done

    # TB-Profiler writes into results/ bam/ vcf/ under its working directory
    if [[ -s "$MYWORK/results/${SAMPLE}.results.json" ]]; then
        for SUB in bam vcf results; do
            if [[ -d "$MYWORK/$SUB" ]]; then
                mkdir -p "$REPORTS_DIR/$SUB"
                find "$MYWORK/$SUB" -maxdepth 1 -type f -name "${SAMPLE}.*" \
                    -exec mv -f {} "$REPORTS_DIR/$SUB/" \; 2>/dev/null || true
            fi
        done
        find "$MYWORK" -maxdepth 1 -type f -name "${SAMPLE}.results.*" \
            -exec mv -f {} "$REPORTS_DIR/" \; 2>/dev/null || true
    fi

    if [[ ! -s "$RESULTS_SUBDIR/${SAMPLE}.results.json" ]]; then
        if   (( ${WATCH_STALLED:-0} == 1 )); then REASON="Stalled (no disk activity for ${FASTP_STALL_MIN} min)"
        elif (( RC != 0 ));                  then REASON="tb-profiler exit code $RC"
        else                                      REASON="tb-profiler produced no results JSON"
        fi
        append_unique "$FAILED_LOG" "$SAMPLE" "$SAMPLE,FAILED,$REASON"
        pool_record "$STATUS_DIR" "$SAMPLE" FAIL "$REASON"
        pool_say "\e[31m   ❌ $SAMPLE — $REASON after $ELAPSED (log: $SLOG)\e[0m"
        return 0
    fi

    rm -rf "$MYWORK"
    LIN=$(jq -r '.main_lineage // .sublineage // "NA"' "$RESULTS_SUBDIR/${SAMPLE}.results.json" 2>/dev/null || echo NA)
    DRT=$(jq -r '.drtype // "NA"' "$RESULTS_SUBDIR/${SAMPLE}.results.json" 2>/dev/null || echo NA)
    pool_record "$STATUS_DIR" "$SAMPLE" OK ""
    n=$(find "$STATUS_DIR" -name '*.status' 2>/dev/null | wc -l)
    pool_say "\e[32m   ✅ [$n/$TOTAL] $SAMPLE — $ELAPSED, lineage ${LIN}, ${DRT}.\e[0m"
    return 0
}

run_pool "$POOL" tbprofiler_one "${HQ_SAMPLES[@]}"
pool_tally "$STATUS_DIR"
N_DONE="$POOL_OK"; N_SKIP="$POOL_SKIP"; N_FAIL="$POOL_FAIL"
FAILED_SAMPLES=( ${POOL_FAILED_LIST[@]+"${POOL_FAILED_LIST[@]}"} )

# -------------------------
# Collate
# -------------------------
N_JSON=$(find "$RESULTS_SUBDIR" -maxdepth 1 -name "*.results.json" | wc -l)
if (( N_JSON == 0 )); then
    echo -e "\n\e[31m❌ No TB-Profiler results to collate.\e[0m"
    exit 1
fi

echo -e "\n📋 Collating $N_JSON results..."
( cd "$REPORTS_DIR" && tb-profiler collate >/dev/null 2>&1 ) || {
    echo -e "\e[31m❌ tb-profiler collate failed.\e[0m"; exit 1; }

MASTER_CSV="$FINAL_DIR/tbprofiler_collated_summary.csv"
if [[ -s "$REPORTS_DIR/tbprofiler.txt" ]]; then
    # collate writes a tab-separated file; convert to CSV
    awk 'BEGIN{FS="\t"; OFS=","} {for(i=1;i<=NF;i++){gsub(/,/,";",$i)}; $1=$1; print}' \
        "$REPORTS_DIR/tbprofiler.txt" > "$MASTER_CSV"
elif [[ -s "$REPORTS_DIR/tbprofiler.csv" ]]; then
    cp "$REPORTS_DIR/tbprofiler.csv" "$MASTER_CSV"
else
    echo -e "\e[31m❌ collate produced no output file.\e[0m"; exit 1
fi
sed -i '1s/^sample/Sample/' "$MASTER_CSV"
# Strip the ".results" suffix TB-Profiler adds to sample IDs
awk -F, 'BEGIN{OFS=","} NR==1{print; next} {sub(/\.results$/,"",$1); print}' \
    "$MASTER_CSV" > "$MASTER_CSV.tmp" && mv "$MASTER_CSV.tmp" "$MASTER_CSV"

# tb-profiler collate takes every JSON in reports/results/, including any left
# by an earlier run whose sample has since failed QC. Keep only the current
# high-quality samples, so nothing downstream ever sees a rejected isolate.
HQ_TMP="$SCRATCH_DIR/.hq_samples.$$"
sed 's/\r//g' "$HIGH_QUALITY_SAMPLES" | awk 'NF' | sort -u > "$HQ_TMP"
BEFORE=$(( $(wc -l < "$MASTER_CSV") - 1 ))
awk -F, -v listfile="$HQ_TMP" 'BEGIN{while ((getline s < listfile) > 0) keep[s]=1}
     NR==1 {print; next} ($1 in keep) {print}' "$MASTER_CSV" > "$MASTER_CSV.tmp" \
    && mv "$MASTER_CSV.tmp" "$MASTER_CSV"
AFTER=$(( $(wc -l < "$MASTER_CSV") - 1 ))
if (( BEFORE > AFTER )); then
    echo -e "\e[33m   Left out $(( BEFORE - AFTER )) result(s) from samples that are not in the current high-quality list.\e[0m"
fi
echo "   Collated rows: $AFTER (high-quality samples only)"

# -------------------------
# Spoligotype summary
# -------------------------
echo "🧬 Generating spoligotype summary..."
SPOLO_CSV="$FINAL_DIR/spoligotype_summary.csv"
echo "Sample,Binary,Octal,Family,SIT" > "$SPOLO_CSV"

while IFS= read -r json; do
    sample=$(basename "$json" .results.json)
    txt="$RESULTS_SUBDIR/${sample}.results.txt"
    binary=$(jq -r '.spoligotype.binary // "NA"' "$json" 2>/dev/null || echo NA)
    octal=$(jq -r '.spoligotype.octal  // "NA"' "$json" 2>/dev/null || echo NA)
    family=$(jq -r '.spoligotype.family // "NA"' "$json" 2>/dev/null || echo NA)
    sit="NA"
    if [[ -s "$txt" ]]; then
        sit=$(awk -F':' '/^[[:space:]]*SIT[[:space:]]*:/ {gsub(/^[[:space:]]+|[[:space:]]+$/,"",$2); print $2; exit}' "$txt")
    fi
    echo "$sample,${binary:-NA},${octal:-NA},${family:-NA},${sit:-NA}" >> "$SPOLO_CSV"
done < <(while IFS= read -r hq; do
             [[ -s "$RESULTS_SUBDIR/${hq}.results.json" ]] && echo "$RESULTS_SUBDIR/${hq}.results.json"
         done < "$HQ_TMP" | sort -V)
rm -f "$HQ_TMP"

# -------------------------
# Per-variant detail: nucleotide change, genome position and WHO confidence
# are in the JSONs already; nothing downstream was reading them.
# -------------------------
echo "\U0001F9EC Extracting per-variant detail..."
python3 "$SCRIPT_DIR/tbprofiler_variants.py" \
    --json-dir "$RESULTS_SUBDIR" \
    --out "$FINAL_DIR/tbprofiler_variants.csv" \
    || echo -e "\e[33m   \u26a0 per-variant detail not extracted\e[0m"

# -------------------------
# Merge collated summary with spoligotypes
# -------------------------
MERGED_CSV="$FINAL_DIR/tbprofiler_summary_final.csv"
{
    echo "Sample,Binary,Octal,Family,SIT,$(head -n1 "$MASTER_CSV" | cut -d, -f2-)"
    join -t, -1 1 -2 1 \
        <(tail -n +2 "$SPOLO_CSV"  | sort -t, -k1,1) \
        <(tail -n +2 "$MASTER_CSV" | sort -t, -k1,1)
} > "$MERGED_CSV"

# -------------------------
# Metadata for the transmission analysis
# Columns are found by NAME, so a change in TB-Profiler's column order
# can no longer silently put the wrong data in this file.
# -------------------------
METADATA_CSV="$FINAL_DIR/transmission_dynamics_metadata.csv"
awk -F, -v OFS=, '
NR==1 {
    for (i = 1; i <= NF; i++) {
        h = tolower($i); gsub(/^[ \t"]+|[ \t"]+$/, "", h)
        col[h] = i
    }
    s = col["sample"]; f = col["family"]
    l = col["main_lineage"]; if (!l) l = col["lineage"]; if (!l) l = col["sublineage"]
    d = col["drtype"];       if (!d) d = col["dr_type"]
    if (!s) { print "ERROR: no Sample column in the summary" > "/dev/stderr"; exit 1 }
    print "Sample", "Family", "main_lineage", "drtype"
    next
}
{
    print $s, (f ? $f : "NA"), (l ? $l : "NA"), (d ? $d : "NA")
}' "$MERGED_CSV" > "$METADATA_CSV"

MISSING=$(awk -F, 'NR>1 && ($3=="NA" || $3=="") {n++} END{print n+0}' "$METADATA_CSV")
if (( MISSING > 0 )); then
    echo -e "\e[33m⚠ $MISSING sample(s) have no lineage in the metadata file — check $MERGED_CSV column names.\e[0m"
fi

echo -e "\n================================================"
echo "✅ STEP 06a COMPLETE"
echo "   Profiled now:   $N_DONE"
echo "   Already done:   $N_SKIP"
echo "   Failed/skipped: $N_FAIL"
if (( N_FAIL > 0 )); then
    printf '     - %s\n' "${FAILED_SAMPLES[@]}"
    echo "   Details: $FAILED_LOG"
fi
echo "   Summary:  $MERGED_CSV"
echo "   Spoligo:  $SPOLO_CSV"
echo "   Metadata: $METADATA_CSV"
echo "================================================"
