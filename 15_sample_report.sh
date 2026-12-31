#!/usr/bin/env bash
# 15_sample_report.sh — one self-contained HTML (+ PDF) report per sample,
# synthesizing the coverage-gate verdict, lineage/resistance calls with
# cross-caller concordance, and every QC screen's result (species screen,
# mixed-infection, heteroresistance) into one page per sample.
# See generate_sample_report.py.
#
# Published under a date-stamped subfolder (REPORT_DATE) so later runs don't
# overwrite earlier ones. PDF rendering via weasyprint is a soft,
# allowed-to-fail bootstrap (conda/pip install attempted at runtime, logged to
# pdf_bootstrap.log) rather than a hard dependency, so a failed install only
# skips the PDF, never the HTML.
#
# Reporting convenience: this step must never block the run, so it always
# exits 0.
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

OUTDIR="$REPORT_DIR/sample_reports_${REPORT_DATE}"
mkdir -p "$OUTDIR"

log "╔════════════════════════════════════════════════════════════════╗"
log "║  STEP 15: SAMPLE REPORTS                                      ║"
log "╚════════════════════════════════════════════════════════════════╝"
log "📅 Report date: $REPORT_DATE"
log "📂 Output:      $OUTDIR"

# Every path below may legitimately be absent; the generator marks that
# section "not available" rather than failing.
COVERAGE_QC="${COVERAGE_QC:-$CSV_DIR/sample_qc_metrics.csv}"
CONCORDANCE="${CONCORDANCE:-$CONCORDANCE_DIR/resistance_concordance.csv}"
DR_GENE_COV="${DR_GENE_COV:-$DR_COV_DIR/dr_gene_coverage_long.csv}"
TBPROFILER_SUMMARY="${TBPROFILER_SUMMARY:-$TBPROFILER_DIR/tbprofiler_summary_final.csv}"
MYKROBE_SUMMARY="${MYKROBE_SUMMARY:-$MYKROBE_DIR/master_mykrobe_results.csv}"
TBTAMR_SUMMARY="${TBTAMR_SUMMARY:-$TBTAMR_DIR/master_tbtamr_results.csv}"
SPECIES_FLAGS="${SPECIES_FLAGS:-$KRAKEN_DIR/kraken2_summary.csv}"
MIXED_INFECTION="${MIXED_INFECTION:-$MIXED_DIR/mixed_infection_summary.csv}"
HETERORESISTANCE="${HETERORESISTANCE:-$MIXED_DIR/heteroresistance_sites.csv}"
HETERORESISTANCE_CAT="${HETERORESISTANCE_CAT:-$MIXED_DIR/heteroresistance_catalogued.csv}"

# ---------------------------------------------------------------------------
# Best-effort PDF support: soft, allowed-to-fail bootstrap; every step logged
# to pdf_bootstrap.log alongside the reports.
# ---------------------------------------------------------------------------
if [[ "${REPORT_PDF:-1}" == "1" ]]; then
{
    echo "[sample_report] python3: $(command -v python3 2>&1) ($(python3 --version 2>&1))"
    echo "[sample_report] pip:     $(command -v pip 2>&1 || command -v pip3 2>&1)"
    if python3 -c "import weasyprint" 2>&1; then
        echo "[sample_report] weasyprint already importable -- no install needed."
    else
        echo "[sample_report] weasyprint not importable -- attempting to install it."
        INSTALLED=0
        # conda/mamba tried first: installs weasyprint plus the Pango/HarfBuzz/fontconfig
        # system libs into the active env, guaranteed to match this script's own python3
        # (a bare `pip install` can silently target a different interpreter).
        if command -v mamba >/dev/null 2>&1 || command -v conda >/dev/null 2>&1; then
            CONDA_BIN=$(command -v mamba 2>/dev/null || command -v conda)
            echo "[sample_report] conda/mamba detected ($CONDA_BIN) -- attempting"
            echo "[sample_report] '$CONDA_BIN install -y -c conda-forge weasyprint pango harfbuzz fontconfig'"
            echo "[sample_report] into the active environment (matches this task's python3 exactly, no root needed)..."
            if "$CONDA_BIN" install -y -q -c conda-forge weasyprint pango harfbuzz fontconfig 2>&1; then
                echo "[sample_report] conda/mamba install: OK"
                INSTALLED=1
            else
                echo "[sample_report] conda/mamba install FAILED (no network, channel not"
                echo "[sample_report] configured, or a permissions issue in this env)."
            fi
        fi
        if [ "$INSTALLED" = "0" ] && ! python3 -c "import weasyprint" >/dev/null 2>&1; then
            echo "[sample_report] falling back to 'python3 -m pip install weasyprint'"
            echo "[sample_report] (using -m pip, not a bare 'pip' command, so the install always"
            echo "[sample_report] targets THIS SAME python3 -- a bare 'pip' can silently resolve to"
            echo "[sample_report] a totally different Python and install into the wrong place)."
            if python3 -m pip install --quiet --no-cache-dir --disable-pip-version-check weasyprint 2>&1; then
                echo "[sample_report] python3 -m pip install weasyprint: OK"
            else
                echo "[sample_report] plain install failed -- retrying with --break-system-packages"
                echo "[sample_report] (expected/needed on PEP 668 'externally managed' Python installs)"
                if python3 -m pip install --quiet --no-cache-dir --disable-pip-version-check --break-system-packages weasyprint 2>&1; then
                    echo "[sample_report] python3 -m pip install --break-system-packages weasyprint: OK"
                else
                    echo "[sample_report] python3 -m pip install FAILED both ways."
                    echo "[sample_report] (no 'pip' module in this python3 at all, no network access,"
                    echo "[sample_report] or a read-only environment -- see the error above for which.)"
                fi
            fi
        fi
        # pip can't install the Pango/HarfBuzz/fontconfig system libs weasyprint
        # needs; try apt-get as root if available.
        if ! python3 -c "import weasyprint" >/dev/null 2>&1 && command -v apt-get >/dev/null 2>&1 && [ "$(id -u)" = "0" ]; then
            echo "[sample_report] weasyprint still not importable -- this usually means the"
            echo "[sample_report] Pango/HarfBuzz/fontconfig system libraries it needs are missing."
            echo "[sample_report] attempting 'apt-get install' for the usual Debian/Ubuntu package names..."
            if apt-get update -qq 2>&1 && apt-get install -y -qq --no-install-recommends \
                libpango-1.0-0 libpangocairo-1.0-0 libharfbuzz0b libfribidi0 \
                fonts-dejavu-core 2>&1; then
                echo "[sample_report] apt-get install of Pango/HarfBuzz libs: OK"
            else
                echo "[sample_report] apt-get install FAILED (no network/apt access, or package"
                echo "[sample_report] names differ on this distro) -- PDF output will be skipped."
            fi
        fi
        python3 -c "import weasyprint; print('[sample_report] weasyprint now importable, version', weasyprint.__version__)" 2>&1 \
            || echo "[sample_report] weasyprint STILL not importable after every install attempt above -- see the real error printed above this line for the actual cause. If it mentions a missing shared library, run: conda install -c conda-forge weasyprint pango harfbuzz fontconfig (in the SAME environment this pipeline runs in), then re-run."
    fi
} > "$OUTDIR/pdf_bootstrap.log" 2>&1
    log "📝 PDF bootstrap log: $OUTDIR/pdf_bootstrap.log"
else
    log "ℹ REPORT_PDF=0 — HTML only."
fi

# Only the samples that passed QC. REPORT_ALL=1 also writes a page for every
# rejected sample, which documents why each one was dropped.
SAMPLE_ARG=()
SAMPLE_LIST=$(analysis_sample_list)
if [[ "${REPORT_ALL:-0}" != "1" && -s "$SAMPLE_LIST" ]]; then
    SAMPLE_ARG=(--samples "$SAMPLE_LIST")
    log "📋 Sample list: $SAMPLE_LIST ($(sed 's/\r//g' "$SAMPLE_LIST" | awk 'NF' | wc -l) samples)"
else
    log "📋 Reporting on every sample found (REPORT_ALL=1)"
fi

PIPELINE_VERSION="$PIPELINE_VERSION" python3 "$SCRIPT_DIR/generate_sample_report.py" \
    --coverage-qc "$COVERAGE_QC" \
    --concordance "$CONCORDANCE" \
    --dr-gene-coverage "$DR_GENE_COV" \
    --tbprofiler-summary "$TBPROFILER_SUMMARY" \
    --mykrobe-summary "$MYKROBE_SUMMARY" \
    --tbtamr-summary "$TBTAMR_SUMMARY" \
    --mash-flags "$SPECIES_FLAGS" \
    --mixed-infection "$MIXED_INFECTION" \
    --heteroresistance "$HETERORESISTANCE" \
    --heteroresistance-catalogued "$HETERORESISTANCE_CAT" \
    --gff "$REFERENCE_GFF" \
    --tbprofiler-variants "$TBPROFILER_DIR/tbprofiler_variants.csv" \
    --report-date "$REPORT_DATE" \
    --outdir "$OUTDIR" \
    --outdir-name "$RESULTS_DIR" \
    --version "$PIPELINE_VERSION" \
    --pdf "${REPORT_PDF:-1}" \
    ${SAMPLE_ARG[@]+"${SAMPLE_ARG[@]}"}
RC=$?

if (( RC != 0 )); then
    warn "⚠ Sample reports could not be generated (exit $RC) — the run is unaffected."
    exit 0
fi

log ""
log "================================================"
log "✅ STEP 15 COMPLETE"
log "   Index:   $OUTDIR/index.html"
log "   Reports: $OUTDIR/<sample>/<sample>_report.html"
log "================================================"
exit 0
