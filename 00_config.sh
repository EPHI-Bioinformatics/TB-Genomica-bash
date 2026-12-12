#!/bin/bash
set -euo pipefail

# =========================================
# MTB-QC-to-phylogeny: Configuration File (v1.4.1)
# SPAdes → QUAST → CheckM → Prokka → Panaroo
# Production-grade, resume-safe, reproducible
# =========================================

# -------------------------
# Pipeline identity
# -------------------------
PIPELINE_NAME="TBGenomica"
PIPELINE_VERSION="v1.4.1"
INSTITUTION="EPHI"
COUNTRY="Ethiopia"
PIPELINE_MODE="public_health"   # public_health | research

# -------------------------
# Project directories
# -------------------------
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SCRIPTS_DIR="$PROJECT_DIR/scripts"
RESULTS_DIR="$PROJECT_DIR/results"

RAW_DIR="$PROJECT_DIR/raw_reads"

# Result subdirectories
FASTP_DIR="$RESULTS_DIR/fastp_trimmed"
SNIPPY_DIR="$RESULTS_DIR/snippy_variants"
QUALIMAP_DIR="$RESULTS_DIR/qualimap_qc"
TBPROFILER_DIR="$RESULTS_DIR/tbprofiler_results"
TB_FILTER_DIR="$RESULTS_DIR/tb_filtered_vcf"
CONSENSUS_DIR="$RESULTS_DIR/consensus_fasta"
MSA_DIR="$RESULTS_DIR/mafft_alignment"
IQTREE_DIR="$RESULTS_DIR/iqtree_phylogeny"
MULTIQC_DIR="$RESULTS_DIR/multiqc_report"
CSV_DIR="$RESULTS_DIR/csv_output"

# Auxiliary
MASK_DIR="$RESULTS_DIR/masking_regions"
MERGED_MASK_FILE="$MASK_DIR/Merged_farhat_rlc.bed"
FAILED_DIR="$MSA_DIR/failed_samples"

# -------------------------
# Reference genomes
# -------------------------
REFERENCE_DIR="$PROJECT_DIR/reference_genomes"
H37RV_FASTA="$REFERENCE_DIR/H37Rv.fasta"
REFERENCE_GFF="$REFERENCE_DIR/H37Rv.gff"
REFERENCE_GBK="$REFERENCE_DIR/H37Rv.gbk"
REFERENCE_GENOME="$H37RV_FASTA"

# Optional outgroup (can be empty)
OUTGROUP="${REFERENCE_DIR}/outgroup.fasta"

# Validate reference files
for ref in "$H37RV_FASTA" "$REFERENCE_GFF" "$REFERENCE_GBK"; do
    [[ -f "$ref" ]] || { echo "❌ Missing reference file: $ref"; exit 1; }
done

# -------------------------
# Conda environments
# -------------------------
ENV_FASTP="fastp_env"
ENV_SNIPPY="snippy_env"
ENV_QUALIMAP="qualimap_env"
ENV_TBPROFILER="tbprofiler_env"
ENV_TBVARIANTFILTER="tb_variant_filter_env"
ENV_CONSENSUS="consensus_env"
ENV_MAFFT="mafft_env"
ENV_IQTREE="iqtree_env"
ENV_MULTIQC="multiqc_env"
ENV_SEQKIT="seqkit_env"
ENV_SHOVILL="shovill_env"
# -------------------------
# Conda activation utility
# -------------------------
conda_activate() {
    local ENV_NAME="$1"

    command -v conda >/dev/null 2>&1 || {
        echo "❌ Conda not found"; exit 1;
    }

    CONDA_BASE="${CONDA_BASE:-$(conda info --base)}"
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$ENV_NAME" || {
        echo "❌ Conda env not found: $ENV_NAME"; exit 1;
    }
}

# -------------------------
# CPU & memory detection
# -------------------------
if command -v nproc >/dev/null 2>&1; then
    THREADS=$(nproc)
else
    THREADS=2
fi

TOTAL_MEM_GB=$(free -g | awk '/Mem:/ {print $2}')
SHOVILL_RAM=$(( TOTAL_MEM_GB > 16 ? 16 : TOTAL_MEM_GB - 2 ))

# -------------------------
# QC thresholds (WHO-aligned)
# -------------------------
HIGH_QUALITY_SAMPLES="$CSV_DIR/high_quality_samples.txt"

MIN_MEAN_COVERAGE=30
MIN_1X_BREADTH=0.95
MAX_N_RATIO_CONSENSUS=0.10

# -------------------------
# Tool parameters
# -------------------------
# Snippy
SNIPPY_MINCOV=10
SNIPPY_MINQUAL=30
SNIPPY_THREADS="$THREADS"

# Consensus
MIN_SEQ_LENGTH_RATIO=0.90
MAX_N_RATIO="$MAX_N_RATIO_CONSENSUS"

# Fastp
MIN_LEN=50
MIN_QUAL=20


# -------------------------
# Version logging utility
# -------------------------
log_tool_versions() {
    local LOG_FILE="$1"

    echo "Pipeline: $PIPELINE_NAME $PIPELINE_VERSION" >> "$LOG_FILE"
    echo "Institution: $INSTITUTION ($COUNTRY)" >> "$LOG_FILE"
    echo "Run date: $(date)" >> "$LOG_FILE"

    conda info --envs >> "$LOG_FILE" 2>&1
    conda list >> "$LOG_FILE" 2>&1

    local tools=(fastp snippy qualimap tb-profiler mafft iqtree multiqc \
                 seqkit shovill spades quast prokka panaroo checkm)

    for tool in "${tools[@]}"; do
        if command -v "$tool" >/dev/null 2>&1; then
            "$tool" --version 2>&1 | head -n1 >> "$LOG_FILE"
        else
            echo "$tool: NOT FOUND" >> "$LOG_FILE"
        fi
    done
}

# -------------------------
# Create required directories
# -------------------------
for DIR in \
    "$RAW_DIR" "$CSV_DIR" "$FASTP_DIR" "$SNIPPY_DIR" "$QUALIMAP_DIR" \
    "$TBPROFILER_DIR" "$TB_FILTER_DIR" "$CONSENSUS_DIR" "$MSA_DIR" \
    "$IQTREE_DIR" "$MULTIQC_DIR" \
     "$MASK_DIR" "$FAILED_DIR"
do
    mkdir -p "$DIR"
done

