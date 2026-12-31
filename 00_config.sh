#!/bin/bash
set -euo pipefail

# =========================================
# TB-Genomica: Configuration File
# fastp -> Snippy -> Qualimap -> TB-Profiler -> consensus -> MAFFT -> IQ-TREE
# Production-grade, resume-safe, reproducible
# =========================================

# -------------------------
# Pipeline identity
# -------------------------
PIPELINE_NAME="TBGenomica"
# Read the version from README.md so the banner, the logs and the sample
# reports can never disagree with the code that is actually installed.
PIPELINE_VERSION="$( { sed -n 's/^\*\*Version:\*\* *//p' "${SCRIPT_DIR:-.}/README.md" 2>/dev/null || true; } | head -1 )"
PIPELINE_VERSION="${PIPELINE_VERSION:-unknown}"
INSTITUTION="EPHI"
COUNTRY="Ethiopia"
PIPELINE_MODE="public_health"   # public_health | research

# -------------------------
# Project directories
# -------------------------
# The scripts normally live in $PROJECT_DIR/scripts, so the project is their
# parent directory.  Unpacked at the project root instead, that parent is one
# level too high and every path -- reference, data, results -- silently points
# outside the project; the first sign is a missing reference file named with a
# path the user has never used.  Decide by looking for the project's own
# directories rather than by assuming the layout.  TBG_PROJECT_DIR overrides.
_TBG_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
_TBG_PARENT="$(cd "$_TBG_SCRIPT_DIR/.." && pwd)"
PROJECT_DIR=""
if [[ -z "${TBG_PROJECT_DIR:-}" ]]; then
    # parent first, so an existing scripts/ install resolves exactly as before
    for _cand in "$_TBG_PARENT" "$_TBG_SCRIPT_DIR"; do
        for _marker in reference_genomes data results; do
            if [[ -d "$_cand/$_marker" ]]; then PROJECT_DIR="$_cand"; break 2; fi
        done
    done
fi
PROJECT_DIR="${TBG_PROJECT_DIR:-${PROJECT_DIR:-$_TBG_PARENT}}"
unset _cand _marker
SCRIPTS_DIR="$PROJECT_DIR/scripts"
RESULTS_DIR="$PROJECT_DIR/results"
LOG_DIR="$PROJECT_DIR/logs"

RAW_DIR="$PROJECT_DIR/raw_reads"

# Scratch space for tools that write large temporary files.
# On a slow or NTFS-formatted disk, point this at a fast local disk, e.g.
#   SCRATCH_DIR=/home/$USER/tbg_scratch bash 02_fastp.sh
# Files are moved to RESULTS_DIR when each sample finishes.
SCRATCH_DIR="${SCRATCH_DIR:-$RESULTS_DIR/.scratch}"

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
TRANSMISSION_DIR="${TRANSMISSION_DIR:-$RESULTS_DIR/transmission_dynamics}"
KRAKEN_DIR="$RESULTS_DIR/kraken2_screen"
MIXED_DIR="$RESULTS_DIR/mixed_infection"
SAMPLE_FLOW_DIR="$RESULTS_DIR/sample_flow"
MYKROBE_DIR="$RESULTS_DIR/mykrobe"
TBTAMR_DIR="$RESULTS_DIR/tbtamr"
CONCORDANCE_DIR="$RESULTS_DIR/resistance_concordance"
ITOL_DIR="$TBPROFILER_DIR/itol"
REPORT_DIR="$RESULTS_DIR/sample_reports"
# Step 12 (clustering tables, heatmap, dendrogram) and step 14 (network
# figures) describe the same isolates from the same pairwise distances, and
# step 14 used to write its own copy of every step-12 table alongside its
# figures -- two directories holding two copies of the same numbers, which is
# how a project ends up with two answers to one question.  They now share one
# directory.  To separate them again, set SNP_CLUSTER_DIR before running, e.g.
#   SNP_CLUSTER_DIR=$RESULTS_DIR/snp_clustering bash TB-Genomica_pipeline.sh
SNP_CLUSTER_DIR="${SNP_CLUSTER_DIR:-$TRANSMISSION_DIR}"
TREE_VIZ_DIR="$RESULTS_DIR/phylogeny_visualization"

# Auxiliary
MASK_DIR="$RESULTS_DIR/masking_regions"
MERGED_MASK_FILE="$MASK_DIR/Merged_farhat_rlc.bed"
DR_GENE_BED="$MASK_DIR/drug_resistance_genes.bed"
FAILED_DIR="$RESULTS_DIR/failed_samples"

# -------------------------
# Reference genomes
# -------------------------
REFERENCE_DIR="$PROJECT_DIR/reference_genomes"
H37RV_FASTA="$REFERENCE_DIR/H37Rv.fasta"
REFERENCE_GFF="$REFERENCE_DIR/H37Rv.gff"
REFERENCE_GBK="$REFERENCE_DIR/H37Rv.gbk"
REFERENCE_GENOME="$H37RV_FASTA"

# Optional outgroup (file may be absent)
# -------------------------
# Phylogeny: SNP-only alignment and outgroup rooting
# -------------------------
# Step 9 reduces the whole-genome alignment to its variable sites and records
# the constant-site counts, so step 10 can run on a few thousand columns
# instead of 4.4 Mb without biasing branch lengths.
MAKE_SNP_ALIGNMENT="${MAKE_SNP_ALIGNMENT:-1}"
SNP_MAX_MISSING="${SNP_MAX_MISSING:-1.0}"  # drop columns with more than this fraction of N/- (1.0 = keep all)
IQTREE_SNP_ONLY="${IQTREE_SNP_ONLY:-1}"    # build the tree from the SNP alignment

# Outgroup for rooting. H37Rv is lineage 4 and sits INSIDE an L3/L4 dataset, so
# it is a reference, not an outgroup. The usual MTBC outgroup is M. canettii.
#   OUTGROUP_CONTIGS = an assembly (e.g. M. canettii GCF_000253375 / CIPT 140010059);
#                      step 8b maps it to H37Rv and makes a matching consensus.
#   OUTGROUP         = a ready consensus in H37Rv coordinates, same length as the samples.
OUTGROUP="${OUTGROUP:-${REFERENCE_DIR}/outgroup.fasta}"
OUTGROUP_CONTIGS="${OUTGROUP_CONTIGS:-}"
OUTGROUP_LABEL="${OUTGROUP_LABEL:-OUTGROUP_M_canettii}"
# With no outgroup the tree is midpoint-rooted and labelled as such.
ROOT_METHOD="${ROOT_METHOD:-auto}"         # auto | outgroup | midpoint | none

# Validate reference files
for ref in "$H37RV_FASTA" "$REFERENCE_GFF" "$REFERENCE_GBK"; do
    [[ -f "$ref" ]] || { echo "❌ Missing reference file: $ref"; exit 1; }
done

# Chromosome name as written in the reference FASTA header.
# The masking BED (step 7) must use this exact name or no position is masked.
REF_CHROM="$(awk '/^>/ {sub(/^>/,""); print $1; exit}' "$H37RV_FASTA")"
[[ -n "$REF_CHROM" ]] || { echo "❌ Could not read the chromosome name from $H37RV_FASTA"; exit 1; }

# -------------------------
# Conda environments
# -------------------------
ENV_FASTP="fastp_env"
ENV_SNIPPY="snippy_env"
ENV_QUALIMAP="qualimap_env"
ENV_TBPROFILER="tbprofiler_env"

# --- Step 6a: which reads TB-Profiler gets, and who trims them -------------
# TB-Profiler runs Trimmomatic on its input BY DEFAULT. Feeding it fastp
# output without --no_trim therefore trims the reads twice.
#   TBPROFILER_READS=trimmed  -> fastp output + --no_trim  (fastp does the trimming)
#   TBPROFILER_READS=raw      -> raw_reads, TB-Profiler's own Trimmomatic trims
# Default read source for the resistance callers: trimmed | raw
CALLER_READS="${CALLER_READS:-raw}"

TBPROFILER_READS="${TBPROFILER_READS:-$CALLER_READS}"
# auto = derive from TBPROFILER_READS; or force 1 / 0 yourself
TBPROFILER_NO_TRIM="${TBPROFILER_NO_TRIM:-auto}"

# Mykrobe and tbtAMR have NO trimming step of their own, so "raw" here means
# the reads are never adapter- or quality-trimmed at all.
MYKROBE_READS="${MYKROBE_READS:-$CALLER_READS}"
TBTAMR_READS="${TBTAMR_READS:-$CALLER_READS}"
ENV_TBVARIANTFILTER="tb_variant_filter_env"
ENV_CONSENSUS="consensus_env"
ENV_MAFFT="mafft_env"
ENV_IQTREE="iqtree_env"
ENV_MULTIQC="multiqc_env"
ENV_SEQKIT="seqkit_env"
ENV_KRAKEN2="${ENV_KRAKEN2:-kraken2_env}"
ENV_MYKROBE="${ENV_MYKROBE:-mykrobe_env}"
ENV_TBTAMR="${ENV_TBTAMR:-tbtamr_env}"
ENV_TRANSMISSION="transmission_env"
ENV_PHYLOVIZ="${ENV_PHYLOVIZ:-phyloviz_env}"   # R + ggtree/treeio. Stage 2 probes it
                                              # and falls back to the system R if absent.

# -------------------------
# Conda activation utility
# -------------------------
# Activate ENV_NAME, or return 1.  For a step that can carry on in the
# current environment: conda_activate exits the whole run on failure,
# which throws away a usable fallback.  Never let the caller abort.
conda_activate_soft() {
    local ENV_NAME="$1"
    [[ -z "$ENV_NAME" ]] && return 1
    command -v conda >/dev/null 2>&1 || return 1
    have_env "$ENV_NAME" || return 1
    CONDA_BASE="${CONDA_BASE:-$(conda info --base 2>/dev/null)}"
    [[ -r "$CONDA_BASE/etc/profile.d/conda.sh" ]] || return 1
    # shellcheck disable=SC1091
    source "$CONDA_BASE/etc/profile.d/conda.sh" || return 1
    conda activate "$ENV_NAME" 2>/dev/null || return 1
    return 0
}

conda_activate() {
    local ENV_NAME="$1"

    command -v conda >/dev/null 2>&1 || {
        echo "❌ Conda not found"; exit 1;
    }

    CONDA_BASE="${CONDA_BASE:-$(conda info --base)}"
    # shellcheck disable=SC1091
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

TOTAL_MEM_GB=$(free -g 2>/dev/null | awk '/Mem:/ {print $2}')
TOTAL_MEM_GB=${TOTAL_MEM_GB:-8}

# -------------------------
# QC thresholds (WHO-aligned)
# -------------------------
HIGH_QUALITY_SAMPLES="$CSV_DIR/high_quality_samples.txt"

# Written by step 7b: the samples steps 8-14 should use. Falls back to the
# high-quality list when step 7b has not run.
ANALYSIS_SAMPLES="$CSV_DIR/analysis_samples.txt"
analysis_sample_list() {
    if [[ -s "$ANALYSIS_SAMPLES" ]]; then echo "$ANALYSIS_SAMPLES"
    else echo "$HIGH_QUALITY_SAMPLES"; fi
}

# Applied in 05b_quality_filter.sh
# -------------------------
# Step 5c: resistance-gene coverage
# -------------------------
# Mean genome depth hides per-gene gaps. This measures each resistance gene so
# a susceptible call in an uncovered gene can be told apart from real evidence.
DR_REGIONS_BED="${DR_REGIONS_BED:-$REFERENCE_DIR/tb_dr_regions.bed}"
DR_COV_DIR="$RESULTS_DIR/dr_gene_coverage"
DR_COV_MIN_DEPTH="${DR_COV_MIN_DEPTH:-10}"
DR_COV_MIN_BREADTH="${DR_COV_MIN_BREADTH:-0.95}"

# --- Step 6f: virulence gene variants -------------------------------------
VIRULENCE_DIR="${VIRULENCE_DIR:-$RESULTS_DIR/virulence}"
VIRULENCE_GENES="${VIRULENCE_GENES:-${SCRIPT_DIR:-$_TBG_SCRIPT_DIR}/virulence_genes.tsv}"
VIR_MIN_QUAL="${VIR_MIN_QUAL:-30}"
VIR_MIN_DEPTH="${VIR_MIN_DEPTH:-10}"
VIR_MIN_AF="${VIR_MIN_AF:-0.90}"      # clonal calls only; sub-clonal ones are step 7b's job
VIR_UPSTREAM="${VIR_UPSTREAM:-100}"   # promoter window: eis and ahpC matter here
RESISTANCE_GENES_TSV="${RESISTANCE_GENES_TSV:-${SCRIPT_DIR:-$_TBG_SCRIPT_DIR}/resistance_genes.tsv}"
VIRULENCE_PATTERNS="${VIRULENCE_PATTERNS:-${SCRIPT_DIR:-$_TBG_SCRIPT_DIR}/virulence_patterns.tsv}"
RD_REGIONS_TSV="${RD_REGIONS_TSV:-${SCRIPT_DIR:-$_TBG_SCRIPT_DIR}/rd_regions.tsv}"
# expanded = curated list + every family match in the annotation; curated = list only
VIRULENCE_MODE="${VIRULENCE_MODE:-expanded}"
# minimum isolates carrying a gene variant before it is association-tested
VIR_MIN_CARRIERS="${VIR_MIN_CARRIERS:-3}"

MIN_MEAN_COVERAGE="${MIN_MEAN_COVERAGE:-10}"
MIN_10X_BREADTH="${MIN_10X_BREADTH:-0.80}"

# Applied in 07_tb_variant_filter.sh
MIN_RAW_SNPS="${MIN_RAW_SNPS:-50}"

# Mixed-infection screen (step 7b)
MIXED_MIN_DP="${MIXED_MIN_DP:-10}"            # minimum depth for a site to count
MIXED_HET_WARN_PCT="${MIXED_HET_WARN_PCT:-1.0}"   # % heterozygous sites -> WARN
MIXED_HET_FAIL_PCT="${MIXED_HET_FAIL_PCT:-2.5}"   # % heterozygous sites -> FAIL
EXCLUDE_MIXED="${EXCLUDE_MIXED:-0}"   # 0 = report only (default); 1 or 2 = drop every FLAG from steps 8-14.
#   Both 1 and 2 now do the same: WARN and FAIL were collapsed into one FLAG,
#   so there is no milder level left to pick. Set it only if you mean to drop
#   them all, and read results/mixed_infection/mixed_infection.html first --
#   a flag can be contamination rather than a mixed infection.

# Drug-resistance genes are masked out of the consensus (step 8), so they are
# excluded from the alignment, the tree and the SNP distances. Resistance
# calling itself is unaffected: TB-Profiler (step 6) works from the reads.
# Convergent resistance mutations arise independently in unrelated isolates,
# so leaving them in adds homoplasy and can create false transmission links.
MASK_DR_GENES="${MASK_DR_GENES:-1}"           # 1 = mask them, 0 = keep them
DR_GENE_PADDING="${DR_GENE_PADDING:-100}"     # bp added each side, for promoters

# Gene names and Rv locus tags; coordinates are read from $REFERENCE_GFF, so
# they always match your own reference annotation. Names not found are listed.
DR_GENES="${DR_GENES:-rpoA rpoB rpoC katG inhA fabG1 ahpC kasA ndh \
pncA rpsA panD embA embB embC embR aftB ubiA \
gyrA gyrB rrs rrl rpsL gid eis tlyA whiB7 \
ethA ethR mshA fbiA fbiB fbiC fgd1 ddn fbiD \
alr ald ddlA cycA folC thyA thyX ribD dfrA \
atpE pepQ mmpL5 mmpS5 mmpR5 Rv0678 Rv1979c Rv2477c Rv3236c Rv1258c \
rplC rrl clpC1 Rv0565c Rv1183 Rv2535c Rv3083}"

# Applied in 08_consensus.sh (consensus is dropped above this fraction of N)
MAX_N_RATIO_CONSENSUS="${MAX_N_RATIO_CONSENSUS:-0.10}"

# -------------------------
# Tool parameters
# -------------------------
# Snippy
SNIPPY_MINCOV="${SNIPPY_MINCOV:-10}"
SNIPPY_MINQUAL="${SNIPPY_MINQUAL:-30}"

# Kraken2 species screen (step 2b)
KRAKEN2_DB="${KRAKEN2_DB:-/home/betselotz/databases/kraken2}"
KRAKEN2_MEMORY_MAPPING="${KRAKEN2_MEMORY_MAPPING:-auto}"  # auto | 1 | 0
KRAKEN_FAIL_MTBC_PCT="${KRAKEN_FAIL_MTBC_PCT:-80}"   # below this: FAIL
KRAKEN_WARN_MTBC_PCT="${KRAKEN_WARN_MTBC_PCT:-90}"   # below this: WARN
KRAKEN_MIN_PERCENT="${KRAKEN_MIN_PERCENT:-0}"        # taxa below this % left out of the big CSV
KRAKEN_MIN_READS="${KRAKEN_MIN_READS:-10000}"        # below this, the species % is not meaningful: flag
# MTBC share is judged against CLASSIFIED reads, so a large unclassified
# fraction does not by itself lower it. These three were hardcoded in
# collate_kraken.py and could not be reached from here.
KRAKEN_MAX_OTHER_PCT="${KRAKEN_MAX_OTHER_PCT:-10}"        # a named non-MTBC species above this
KRAKEN_MAX_HUMAN_PCT="${KRAKEN_MAX_HUMAN_PCT:-10}"        # human reads above this
KRAKEN_MAX_UNCLASSIFIED_PCT="${KRAKEN_MAX_UNCLASSIFIED_PCT:-20}"  # unplaced reads above this

# Fastp
MIN_LEN="${MIN_LEN:-50}"
MIN_QUAL="${MIN_QUAL:-20}"
FASTP_THREADS="${FASTP_THREADS:-$(( THREADS > 16 ? 16 : THREADS ))}"  # fastp uses at most 16

# tbtAMR/mutAMR: each sample runs two piped "samtools sort -@ N -m 571M -T /tmp",
# so /tmp must hold roughly 2 x N x 571 MB. At 14 threads that is ~15.6 GB and
# large samples overrun it. TBTAMR_THREADS is the first attempt; on a samtools
# temp-space failure the step retries once at TBTAMR_RETRY_THREADS.
# Set TBTAMR_RETRY_THREADS=0 to disable the retry.
TBTAMR_THREADS="${TBTAMR_THREADS:-$THREADS}"
TBTAMR_RETRY_THREADS="${TBTAMR_RETRY_THREADS:-$(( TBTAMR_THREADS >= 8 ? 4 : (TBTAMR_THREADS > 2 ? 2 : 0) ))}"
FASTP_TIMEOUT="${FASTP_TIMEOUT:-6h}"    # hard limit per sample
FASTP_STALL_MIN="${FASTP_STALL_MIN:-20}" # stop a tool that does no I/O for this many minutes (0 = off)
CHECK_GZIP="${CHECK_GZIP:-1}"           # test raw .fastq.gz integrity before trimming
HEARTBEAT_SEC="${HEARTBEAT_SEC:-60}"    # progress line interval

# Resistance callers (steps 6b, 6c)
MYKROBE_KEEP_TMP="${MYKROBE_KEEP_TMP:-0}"
TBTAMR_INPUT_MODE="${TBTAMR_INPUT_MODE:-reads}"   # reads (validated) | vcf
TBTAMR_CALL_LINEAGE="${TBTAMR_CALL_LINEAGE:-1}"
MEM_GB="${MEM_GB:-$(( TOTAL_MEM_GB > 8 ? 8 : (TOTAL_MEM_GB > 2 ? TOTAL_MEM_GB - 1 : 2) ))}"
DRUGS_ALL="${DRUGS_ALL:-1}"                       # 1 = every drug, NA where a caller does not test it; 0 = only drugs all callers test

# Sample reports (final step)
REPORT_DATE="${REPORT_DATE:-$(date +%Y%m%d)}"
REPORT_PDF="${REPORT_PDF:-1}"                     # 1 = try weasyprint, never fatal

# Transmission analysis (transmission_dynamics.py)
SNP_RECENT="${SNP_RECENT:-12}"
SNP_PROBABLE="${SNP_PROBABLE:-50}"
LABEL_PREFIX="${LABEL_PREFIX:-}"   # text stripped from sample names in figures, e.g. "SRR"

# -------------------------
# Shared helpers
# -------------------------

# Watch a long-running command: progress lines, and stop it if the process
# does no disk I/O for FASTP_STALL_MIN minutes.
# Output-file size is NOT used, because on fuse/NTFS mounts the reported
# size lags far behind the data actually written.
#   run_watched <logfile> <command...>
# Sets WATCH_STALLED=1 when it stopped the command for inactivity.
WATCH_STALLED=0
run_watched() {
    local log="$1"; shift
    local start=$SECONDS next="$HEARTBEAT_SEC"
    local io_last=0 io_now last_active=$SECONDS pid child
    local cpu_last=0 cpu_now
    WATCH_STALLED=0

    "$@" > "$log" 2>&1 &
    pid=$!
    WATCH_PID=$pid

    while kill -0 "$pid" 2>/dev/null; do
        sleep 2
        # Total bytes read+written by the command and its children
        io_now=0
        for p in $pid $(pgrep -P "$pid" 2>/dev/null || true); do
            if [[ -r "/proc/$p/io" ]]; then
                io_now=$(( io_now + $(awk '/^(read_bytes|write_bytes):/ {s+=$2} END{print s+0}' "/proc/$p/io" 2>/dev/null || echo 0) ))
            fi
        done
        # CPU time of the tree, in jiffies: a tool crunching data already in
        # RAM does no disk I/O, so I/O alone must not decide it is dead.
        cpu_now=0
        for p in $pid $(pgrep -P "$pid" 2>/dev/null || true); do
            if [[ -r "/proc/$p/stat" ]]; then
                # Drop "pid (comm) " first: a command name may contain spaces
                # or parentheses, which would shift every later field.
                cpu_now=$(( cpu_now + $(awk '{sub(/^.*\) /,""); print $12+$13}' "/proc/$p/stat" 2>/dev/null || echo 0) ))
            fi
        done
        if (( io_now > io_last )); then
            io_last=$io_now; last_active=$SECONDS
        fi
        if (( cpu_now > cpu_last )); then
            cpu_last=$cpu_now; last_active=$SECONDS
        fi
        if (( SECONDS - start >= next )); then
            printf "   … running %dm%02ds, I/O so far: %s\n" \
                $(( (SECONDS-start)/60 )) $(( (SECONDS-start)%60 )) \
                "$(numfmt --to=iec --suffix=B "$io_last" 2>/dev/null || echo "${io_last}B")"
            next=$(( next + HEARTBEAT_SEC ))
        fi
        if (( FASTP_STALL_MIN > 0 && SECONDS - last_active >= FASTP_STALL_MIN * 60 )); then
            echo -e "\e[31m   ⛔ No disk activity and no CPU time for ${FASTP_STALL_MIN} min — stopping.\e[0m"
            WATCH_STALLED=1
            stop_pid_tree "$pid"
            break
        fi
    done

    local rc=0
    wait "$pid" 2>/dev/null || rc=$?
    WATCH_PID=""
    WATCH_SECONDS=$(( SECONDS - start ))
    return $rc
}

stop_pid_tree() {
    local pid="$1"
    [[ -n "$pid" ]] || return 0
    kill -0 "$pid" 2>/dev/null || return 0
    pkill -TERM -P "$pid" 2>/dev/null || true
    kill -TERM "$pid" 2>/dev/null || true
    sleep 3
    pkill -KILL -P "$pid" 2>/dev/null || true
    kill -KILL "$pid" 2>/dev/null || true
}

fmt_time() { printf "%dm%02ds" $(( $1 / 60 )) $(( $1 % 60 )); }

# -------------------------
# Running several samples at once
# -------------------------
# Every per-sample tool here stops scaling well short of a large node's core
# count -- snippy's bwa/samtools stages flatten out around 8 threads, fastp
# caps itself at 16 -- so one sample on 48 cores leaves most of them idle.
# These pools run N samples side by side instead, each on THREADS/N threads.
#
# DEFAULT IS 1, i.e. exactly the old sequential behaviour.  Raise a pool only
# for a machine that has the cores and the memory for it, e.g.
#   POOL_SNIPPY=12 POOL_TBPROFILER=8 bash TB-Genomica_pipeline.sh --steps 4,6a
#
# Memory is the limit that bites, not cores: budget each pool against the
# memory the job actually has (a cluster cgroup, not what `free` reports for
# the whole node) -- roughly 4 GB per snippy, 8 GB per TB-Profiler or mykrobe.
POOL_FASTP="${POOL_FASTP:-1}"
POOL_KRAKEN="${POOL_KRAKEN:-1}"
POOL_SNIPPY="${POOL_SNIPPY:-1}"
POOL_TBPROFILER="${POOL_TBPROFILER:-1}"
POOL_MYKROBE="${POOL_MYKROBE:-1}"
POOL_TBTAMR="${POOL_TBTAMR:-1}"

# Threads for one sample when $1 of them run at once; never less than 1.
pool_threads() {
    local pool="${1:-1}" t
    (( pool < 1 )) && pool=1
    t=$(( THREADS / pool ))
    (( t < 1 )) && t=1
    echo "$t"
}

# run_pool <max> <worker_fn> <item...>
# Calls worker_fn for each item, at most <max> at a time.  Each call runs in a
# background subshell, so anything it assigns to a variable is LOST when it
# ends -- a worker reports what happened with pool_record, and the caller
# tallies the records with pool_tally once the pool has drained.
# Needs `wait -n` (bash 4.3+); on anything older it runs the items in order.
POOL_PIDS=()
run_pool() {
    local max="$1" fn="$2"; shift 2
    local item running=0
    (( max < 1 )) && max=1

    if (( BASH_VERSINFO[0] < 4 || (BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] < 3) )); then
        (( max > 1 )) && warn "   ⚠ bash ${BASH_VERSION} has no 'wait -n'; running one sample at a time."
        for item in "$@"; do "$fn" "$item"; done
        return 0
    fi

    POOL_PIDS=()
    for item in "$@"; do
        while (( running >= max )); do
            wait -n 2>/dev/null || true
            running=$(( running - 1 ))
        done
        "$fn" "$item" &
        POOL_PIDS+=("$!")
        running=$(( running + 1 ))
    done
    while (( running > 0 )); do
        wait -n 2>/dev/null || true
        running=$(( running - 1 ))
    done
    POOL_PIDS=()
    return 0
}

# Stop every worker a pool still has running: for an INT/TERM trap.
pool_stop() {
    local p
    for p in "${POOL_PIDS[@]:-}"; do
        [[ -n "$p" ]] && stop_pid_tree "$p"
    done
    POOL_PIDS=()
}

# pool_record <dir> <sample> <OK|SKIP|FAIL> [reason]
pool_record() {
    local dir="$1" sample="$2" verdict="$3" reason="${4:-}"
    mkdir -p "$dir" 2>/dev/null || true
    printf '%s\t%s\t%s\n' "$sample" "$verdict" "$reason" > "$dir/${sample}.status"
}

# pool_tally <dir>
# Sets POOL_OK, POOL_SKIP, POOL_FAIL, POOL_FAILED_LIST and POOL_PROCESSED
# (the samples that have usable output: OK plus SKIP).
POOL_OK=0; POOL_SKIP=0; POOL_FAIL=0; POOL_FAILED_LIST=(); POOL_PROCESSED=()
pool_tally() {
    local dir="$1" f sample verdict reason
    POOL_OK=0; POOL_SKIP=0; POOL_FAIL=0; POOL_FAILED_LIST=(); POOL_PROCESSED=()
    shopt -s nullglob
    for f in "$dir"/*.status; do
        IFS=$'\t' read -r sample verdict reason < "$f" || continue
        case "$verdict" in
            OK)   POOL_OK=$((   POOL_OK   + 1 )); POOL_PROCESSED+=("$sample") ;;
            SKIP) POOL_SKIP=$(( POOL_SKIP + 1 )); POOL_PROCESSED+=("$sample") ;;
            *)    POOL_FAIL=$(( POOL_FAIL + 1 )); POOL_FAILED_LIST+=("$sample ($reason)") ;;
        esac
    done
    shopt -u nullglob
}

# One line, written in one printf so concurrent workers cannot split it:
# under 4 KB a write to a pipe is atomic, which keeps the terminal readable
# while several samples report at once.
pool_say() { printf '%b\n' "$*"; }

# -------------------------
# Logging helpers
# -------------------------
log()  { echo -e "$*"; }
warn() { echo -e "\e[33m$*\e[0m" >&2; }
die()  { echo -e "\e[31m❌ $*\e[0m" >&2; exit 1; }
require_bin() {
    local b
    for b in "$@"; do
        command -v "$b" >/dev/null 2>&1 || die "Required command not found: $b"
    done
}
# Append a CSV row only if that sample is not already recorded, so a log
# does not collect one copy of every failure per run.
# The read-then-append is not atomic: with several samples in flight (see
# run_pool) two workers can both find the sample absent and both append, or
# interleave their writes mid-line.  flock serialises them on the file itself,
# so no lock file is left behind.  Without flock the old behaviour stands,
# which is correct as long as POOL_* are all 1.
append_unique() {
    local file="$1" sample="$2" line="$3"
    [[ -f "$file" ]] || return 1
    if command -v flock >/dev/null 2>&1; then
        {
            flock -w 30 9 2>/dev/null || true
            grep -q "^${sample}," "$file" 2>/dev/null || echo "$line" >> "$file"
        } 9>>"$file"
    else
        grep -q "^${sample}," "$file" 2>/dev/null || echo "$line" >> "$file"
    fi
}

# Remove samtools sort temp files left behind by crashed runs. samtools does
# not clean up when it is killed, and on this layout /tmp is a tmpfs, so each
# orphan holds RAM as well as temp space -- 12 GB of a 16 GB /tmp had silently
# accumulated before this was added, which is what made large tbtAMR samples
# fail. Only files whose owning PID is gone are touched; a running sort is
# left strictly alone.
clean_stale_samtools_tmp() {
    local dir="${1:-/tmp}" f pid stale=0 bytes=0
    shopt -s nullglob
    for f in "$dir"/samtools.*.tmp.*.bam; do
        [[ -f "$f" && -O "$f" ]] || continue          # only our own files
        pid="$(basename "$f" | cut -d. -f2)"
        [[ "$pid" =~ ^[0-9]+$ ]] || continue
        kill -0 "$pid" 2>/dev/null && continue        # still in use
        bytes=$(( bytes + $(stat -c%s "$f" 2>/dev/null || echo 0) ))
        rm -f "$f" && stale=$((stale + 1))
    done
    shopt -u nullglob
    (( stale > 0 )) && echo "   🧹 Removed $stale orphaned samtools temp file(s) from $dir ($(( bytes / 1024 / 1024 )) MB)"
    return 0
}

have_env() {
    # conda lists a named env as "name  path", but an env created with
    # --prefix, or one outside the configured envs dirs, is listed with an
    # EMPTY name column -- only its path. Match the name, any listed path's
    # basename, or the env directory on disk.
    #
    # Deliberately NO pipeline into grep -q here: grep -q exits on its first
    # match, the upstream writer takes SIGPIPE (141), and under `set -o
    # pipefail` a successful match is reported as a failure -- nondeterministic,
    # because it depends on whether the writer finished first.
    local want="$1" out a b
    [[ -z "$want" ]] && return 1
    out=$(conda info --envs 2>/dev/null | sed 's/\*//') || out=""
    while read -r a b; do
        [[ -z "$a" || "$a" == \#* ]] && continue
        [[ "$a" == "$want" || "${a##*/}" == "$want" ]] && return 0
        [[ -n "$b" && "${b##*/}" == "$want" ]] && return 0
    done <<< "$out"

    local d
    for d in $(conda config --show envs_dirs 2>/dev/null | sed -n 's/^ *- *//p') \
             "${CONDA_PREFIX:-}/envs" "$HOME/miniconda3/envs" \
             "$HOME/anaconda3/envs" "$HOME/.conda/envs"; do
        # conda-meta is what makes a directory an environment.  A bare
        # directory left behind by an interrupted `conda create` is not
        # one, and claiming it exists makes conda_activate fail hard
        # inside a step that had a perfectly good fallback.
        [[ -n "$d" && -d "$d/$want/conda-meta" ]] && return 0
    done
    return 1
}


# Find paired FASTQ files in a directory, whatever the naming style
# (SAMPLE_R1_001, SAMPLE_R1, SAMPLE_1_001, SAMPLE_1).
# Fills the associative arrays R1_OF / R2_OF and the sorted array SAMPLES.
#   discover_samples <dir>
declare -A R1_OF=()
declare -A R2_OF=()
SAMPLES=()
discover_samples() {
    local dir="$1" f s r2
    R1_OF=(); R2_OF=(); SAMPLES=()

    shopt -s nullglob
    for f in "$dir"/*_R1_001.fastq.gz "$dir"/*_R1.fastq.gz \
             "$dir"/*_1_001.fastq.gz  "$dir"/*_1.fastq.gz; do
        s=$(basename "$f" | sed -E 's/_(R1_001|R1|1_001|1)\.fastq\.gz$//')
        [[ -n "${R1_OF[$s]:-}" ]] && continue
        R1_OF[$s]="$f"
        case "$f" in
            *_R1_001.fastq.gz) r2="${f%_R1_001.fastq.gz}_R2_001.fastq.gz" ;;
            *_R1.fastq.gz)     r2="${f%_R1.fastq.gz}_R2.fastq.gz" ;;
            *_1_001.fastq.gz)  r2="${f%_1_001.fastq.gz}_2_001.fastq.gz" ;;
            *_1.fastq.gz)      r2="${f%_1.fastq.gz}_2.fastq.gz" ;;
        esac
        [[ -f "$r2" ]] && R2_OF[$s]="$r2" || R2_OF[$s]=""
    done

    # Single-end runs are commonly published with no mate suffix at all --
    # ENA and SRA write SAMPLE.fastq.gz for a single-end library.  Those files
    # match none of the patterns above, so without this they are invisible and
    # the step reports fewer samples than the directory holds, with nothing to
    # say which were left out.  A bare file is only taken when no paired file
    # has already claimed that sample, so SAMPLE.fastq.gz sitting beside
    # SAMPLE_1/_2.fastq.gz never shadows the pair.
    # INCLUDE_SINGLE_END=0 restores the paired-only behaviour.
    if [[ "${INCLUDE_SINGLE_END:-1}" == "1" ]]; then
        for f in "$dir"/*.fastq.gz; do
            case "$f" in
                *_R1_001.fastq.gz|*_R2_001.fastq.gz|*_R1.fastq.gz|*_R2.fastq.gz|\
                *_1_001.fastq.gz|*_2_001.fastq.gz|*_1.fastq.gz|*_2.fastq.gz) continue ;;
            esac
            s=$(basename "$f" .fastq.gz)
            [[ -n "${R1_OF[$s]:-}" ]] && continue
            R1_OF[$s]="$f"
            R2_OF[$s]=""
        done
    fi
    shopt -u nullglob

    if (( ${#R1_OF[@]} > 0 )); then
        mapfile -t SAMPLES < <(printf '%s\n' "${!R1_OF[@]}" | sort -V)
    fi
}

# -------------------------
# Version logging utility
# -------------------------
log_tool_versions() {
    local LOG_FILE="$1"

    echo "Pipeline: $PIPELINE_NAME $PIPELINE_VERSION" >> "$LOG_FILE"
    echo "Institution: $INSTITUTION ($COUNTRY)" >> "$LOG_FILE"
    echo "Run date: $(date)" >> "$LOG_FILE"

    local tools=(fastp snippy qualimap tb-profiler tb_variant_filter bcftools \
                 mafft iqtree3 multiqc seqkit)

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
    "$RAW_DIR" "$CSV_DIR" "$LOG_DIR" "$FASTP_DIR" "$SNIPPY_DIR" "$QUALIMAP_DIR" \
    "$DR_COV_DIR" "$TBPROFILER_DIR" "$TB_FILTER_DIR" "$CONSENSUS_DIR" "$MSA_DIR" \
    "$IQTREE_DIR" "$MULTIQC_DIR" "$MASK_DIR" "$FAILED_DIR" "$SCRATCH_DIR" \
    "$KRAKEN_DIR" "$MIXED_DIR" "$MYKROBE_DIR" "$TBTAMR_DIR" \
    "$CONCORDANCE_DIR" "$ITOL_DIR" "$REPORT_DIR"
do
    mkdir -p "$DIR"
done
