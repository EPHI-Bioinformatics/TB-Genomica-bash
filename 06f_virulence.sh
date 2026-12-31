#!/bin/bash
set -euo pipefail

# =========================================
# Step 6f: virulence gene variant analysis
#
# Works only from the Snippy VCFs, plus a coverage pass. Snippy was run with a
# plain FASTA reference, so the VCFs carry no SnpEff ANN field; effects are
# computed directly from H37Rv.fasta + H37Rv.gff, which needs no SnpEff
# database and no network. If the VCFs ever do carry ANN, it is used instead.
#
# A VCF cannot show a deleted or duplicated gene -- absence of variants is not
# evidence the locus is intact -- so the same gene set is also measured for
# depth and breadth from the BAMs.
# =========================================
echo -e "\n🦠 Running Step 6f: Virulence gene variants\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

OUT_DIR="${VIRULENCE_DIR:-$RESULTS_DIR/virulence}"
mkdir -p "$OUT_DIR"
VIR_GENES="${VIRULENCE_GENES:-$SCRIPT_DIR/virulence_genes.tsv}"
RES_GENES="${RESISTANCE_GENES_TSV:-$SCRIPT_DIR/resistance_genes.tsv}"
VIR_PATTERNS="${VIRULENCE_PATTERNS:-$SCRIPT_DIR/virulence_patterns.tsv}"
RD_REGIONS="${RD_REGIONS_TSV:-$SCRIPT_DIR/rd_regions.tsv}"
VIR_BED="$OUT_DIR/virulence_regions.bed"
DONE="$OUT_DIR/.done"

[[ -s "$VIR_GENES" ]]       || { echo -e "\e[31m❌ Gene list not found: $VIR_GENES\e[0m"; exit 1; }
[[ -s "$REFERENCE_GENOME" ]]|| { echo -e "\e[31m❌ Reference not found: $REFERENCE_GENOME\e[0m"; exit 1; }
[[ -s "$REFERENCE_GFF" ]]   || { echo -e "\e[31m❌ GFF not found: $REFERENCE_GFF\e[0m"; exit 1; }

ANNOT=""
for CAND in "$TBPROFILER_DIR/tbprofiler_summary_final.csv" \
            "$TBPROFILER_DIR/transmission_dynamics_metadata.csv"; do
    [[ -s "$CAND" ]] && { ANNOT="$CAND"; break; }
done

SAMPLE_LIST=$(analysis_sample_list)
[[ -s "$SAMPLE_LIST" ]] || SAMPLE_LIST="$HIGH_QUALITY_SAMPLES"

echo "🧬 Reference:  $REFERENCE_GENOME"
echo "📄 Gene list:  $VIR_GENES"
[[ -s "$RES_GENES" ]] && echo "💊 DR/compensatory: $RES_GENES"
[[ -s "$VIR_PATTERNS" ]] && echo "🔍 Family rules: $VIR_PATTERNS (mode: $VIRULENCE_MODE)"
echo "🧪 VCFs:       $SNIPPY_DIR"
[[ -n "$ANNOT" ]] && echo "🏷  Metadata:   $ANNOT"
echo "📂 Output:     $OUT_DIR"
echo "📏 Filters:    QUAL >= ${VIR_MIN_QUAL} | depth >= ${VIR_MIN_DEPTH} | AF >= ${VIR_MIN_AF} | promoter ${VIR_UPSTREAM} bp"

CMD=(python3 "$SCRIPT_DIR/virulence.py" run
     --vcf-dir "$SNIPPY_DIR"
     --reference "$REFERENCE_GENOME"
     --gff "$REFERENCE_GFF"
     --genes "$VIR_GENES"
     --output-dir "$OUT_DIR"
     --min-qual "$VIR_MIN_QUAL"
     --min-depth "$VIR_MIN_DEPTH"
     --min-af "$VIR_MIN_AF"
     --upstream "$VIR_UPSTREAM"
     --min-carriers "$VIR_MIN_CARRIERS")
# Resistance targets and compensatory loci are scanned in the same pass so the
# coexistence question can be answered without re-reading 107 VCFs.
[[ -s "$RES_GENES" ]] && CMD+=(--resistance-genes "$RES_GENES")
# Family rules expanded against the annotation: a curated shortlist cannot
# cover the ~168 PE/PPE genes, the esx paralogues or the toxin-antitoxin
# systems. VIRULENCE_MODE=curated restricts it to the literature list.
[[ -s "$VIR_PATTERNS" ]] && CMD+=(--patterns "$VIR_PATTERNS")
CMD+=(--virulence-mode "$VIRULENCE_MODE")
# The ML tree, when step 10 has built one: it turns a carrier count into a
# count of independent acquisitions, which is what separates a clonally
# inherited variant from a recurrent one.  Absent, the step runs as before.
VIR_TREE="${VIR_TREE:-$IQTREE_DIR/mafft_aligned.treefile}"
if [[ -s "$VIR_TREE" ]]; then
    CMD+=(--tree "$VIR_TREE")
else
    echo "   ℹ no tree at $VIR_TREE — run step 10 for independent-acquisition counts"
fi
[[ -s "$RD_REGIONS" ]] && CMD+=(--rd-regions "$RD_REGIONS")
[[ -n "$ANNOT" ]] && CMD+=(--metadata "$ANNOT")
[[ -s "$SAMPLE_LIST" ]] && CMD+=(--samples "$SAMPLE_LIST")
# PE/PPE are themselves virulence genes, so repetitive-region variants are
# flagged rather than dropped; the mask supplies that flag.
[[ -s "$MERGED_MASK_FILE" ]] && CMD+=(--mask "$MERGED_MASK_FILE")

# The analysis itself now runs AFTER the coverage pass below, so that its
# figures can mark a gene that is simply not sequenced.  Measuring coverage
# first costs nothing: the BED comes from its own quick invocation.

# ---------------------------------------------------------------------------
# Coverage over the same loci: a VCF is silent about deletions.
# ---------------------------------------------------------------------------
# The BED must cover the same loci the tables report.  This call used to omit
# the family rules, so coverage was measured over the 145 curated genes while
# the tables described 479 -- three quarters of the reported genes had no depth
# or breadth, and a zero in them could not be told from an unsequenced locus.
BED_CMD=(python3 "$SCRIPT_DIR/virulence.py" run
    --vcf-dir "$SNIPPY_DIR" --reference "$REFERENCE_GENOME"
    --gff "$REFERENCE_GFF" --genes "$VIR_GENES"
    --output-dir "$OUT_DIR" --emit-bed "$VIR_BED")
[[ -s "$VIR_PATTERNS" ]] && BED_CMD+=(--patterns "$VIR_PATTERNS")
BED_CMD+=(--virulence-mode "$VIRULENCE_MODE")
[[ -s "$RD_REGIONS" ]] && BED_CMD+=(--rd-regions "$RD_REGIONS")
"${BED_CMD[@]}"

if [[ -s "$VIR_BED" ]] && command -v samtools >/dev/null 2>&1; then
    echo -e "\n🔎 Measuring coverage over the virulence loci (deletions are invisible to a VCF)"
    COV_DIR="$OUT_DIR/coverage"; mkdir -p "$COV_DIR/per_sample"
    LONG="$COV_DIR/virulence_coverage_long.csv"; : > "$LONG"
    mapfile -t TARGETS < <(sed 's/\r//g' "$SAMPLE_LIST" | awk 'NF' | sort -uV)
    N=0; MISS=0; HDR=0; MISSING_SAMPLES=()
    for S in "${TARGETS[@]}"; do
        BAM="$SNIPPY_DIR/$S/snps.bam"
        [[ -s "$BAM" ]] || BAM="$SNIPPY_DIR/$S/${S}.bam"
        if [[ ! -s "$BAM" ]]; then
            MISS=$((MISS+1)); MISSING_SAMPLES+=("$S"); continue
        fi
        OUT_CSV="$COV_DIR/per_sample/${S}.csv"
        # dr_gene_coverage.py appends, because step 6e writes every sample
        # into one file and needs that.  Here each sample has its own file,
        # so without this the rows double on every --force re-run and the
        # totals climb silently: 605 regions become 1210, then 1815.
        rm -f "$OUT_CSV"
        if samtools depth -a -b "$VIR_BED" "$BAM" 2>/dev/null \
             | python3 "$SCRIPT_DIR/dr_gene_coverage.py" "$S" "$VIR_BED" "$OUT_CSV" --quiet; then
            if (( HDR == 0 )); then cat "$OUT_CSV" >> "$LONG"; HDR=1
            else tail -n +2 "$OUT_CSV" >> "$LONG"; fi
            N=$((N+1))
        else
            MISS=$((MISS+1))
        fi
        (( N % 25 == 0 && N > 0 )) && echo "   [$N/${#TARGETS[@]}]"
    done
    # Catch the same class of error if it ever returns: the long file must
    # hold one row per region per measured sample, and nothing else.
    if [[ -s "$VIR_BED" && -s "$LONG" ]]; then
        REGIONS=$(grep -cve '^[[:space:]]*$' "$VIR_BED" || echo 0)
        GOT=$(( $(wc -l < "$LONG") - 1 ))
        WANT=$(( REGIONS * N ))
        if (( WANT > 0 && GOT != WANT )); then
            echo -e "\e[33m   \xe2\x9a\xa0 coverage rows: $GOT, expected $WANT"\
                    "($REGIONS regions x $N sample(s)) \xe2\x80\x94 the per-sample"\
                    "files may be stale; delete $COV_DIR and re-run\e[0m"
        fi
    fi
    echo "   Measured: $N | missing BAM: $MISS"
    if (( ${#MISSING_SAMPLES[@]} > 0 )); then
        # a sample with no BAM has no coverage row, so a gene that is deleted
        # in it is indistinguishable from one that is simply not variant
        echo -e "\e[33m   ⚠ no BAM under $SNIPPY_DIR for: ${MISSING_SAMPLES[*]}\e[0m"
        echo "     These are absent from the coverage tables; re-run step 4 for them"
        echo "     if they should be included."
    fi
    [[ -s "$LONG" ]] && python3 "$SCRIPT_DIR/collate_dr_coverage.py" "$LONG" "$COV_DIR" || true
    # Join depth and breadth onto the gene summary.  Without it a gene with no
    # variants reads as "invariant across the cohort" when it may simply not
    # have been sequenced -- PPE38 and several PE_PGRS loci sit near 0% breadth
    # in parts of this cohort, so the two cases genuinely occur side by side.
    # (the merge now runs after the analysis, below: the gene summary
    #  does not exist until then)
else
    echo -e "\e[33mℹ samtools not available — skipping the coverage pass.\e[0m"
    echo "  Without it, a gene with no variants cannot be distinguished from a deleted one."
fi

# --- the analysis and its figures -----------------------------------------
# Coverage is now in hand, so a gene with no variant can be shown as deleted
# rather than as invariant.
[[ -n "${LONG:-}" && -s "${LONG:-/dev/null}" ]] && CMD+=(--coverage "$LONG")
"${CMD[@]}"

if [[ -n "${LONG:-}" && -s "${LONG:-/dev/null}" \
      && -s "$OUT_DIR/virulence_gene_summary.csv" ]]; then
    python3 "$SCRIPT_DIR/merge_virulence_coverage.py" \
        --summary "$OUT_DIR/virulence_gene_summary.csv" \
        --coverage "$LONG" || \
        echo -e "\e[33m   \xe2\x9a\xa0 coverage merge failed; the gene summary has no depth columns\e[0m"
fi

# --- the written report ----------------------------------------------------
# The tables above are complete but flat; this turns them into something a
# manuscript can be written from, with the confounders stated beside the
# findings rather than left for the reader to rediscover.
# One row per gene, joined from every per-gene table: the file to work from.
if [[ -s "$OUT_DIR/virulence_gene_confidence.csv" ]]; then
    python3 "$SCRIPT_DIR/virulence.py" master --indir "$OUT_DIR" || \
        echo -e "\e[33m   \xe2\x9a\xa0 master table not written\e[0m"
fi

# Five figures, one per stated objective of the study.  These run after the
# master table because they read the per-gene confidence tier from it: the
# Confidence column in virulence_variants.tsv is a per-variant mappability
# flag, which is a different screen.
if [[ -s "$OUT_DIR/virulence_MASTER.csv" ]]; then
    python3 "$SCRIPT_DIR/virulence.py" objectives --indir "$OUT_DIR" || \
        echo -e "\e[33m   \xe2\x9a\xa0 objective figures not generated\e[0m"
fi

if [[ -s "$OUT_DIR/virulence_gene_confidence.csv" ]]; then
    python3 "$SCRIPT_DIR/virulence.py" report \
        --indir "$OUT_DIR" \
        --cohort "${INSTITUTION:-} ${PROJECT_NAME:-}" \
        --reference "${REF_NAME:-H37Rv} (${REF_CHROM:-NC_000962.3})" || \
        echo -e "\e[33m   \xe2\x9a\xa0 report not generated\e[0m"
fi

# --- tidy the output folder ------------------------------------------------
# Twenty-odd tables at one level is not a reference anyone can use.  The five
# that answer most questions stay here; the rest move down one level, still
# written and still complete.  The report runs before this and names them by
# their supplementary path.
SUPP="$OUT_DIR/supplementary"
mkdir -p "$SUPP"
MOVED=0
for f in virulence_gene_summary.csv virulence_gene_confidence.csv \
         virulence_by_lineage.csv virulence_lineage_association.csv \
         virulence_by_sublineage.csv virulence_sublineage_association.csv \
         virulence_by_drtype.csv virulence_drtype_association.csv \
         virulence_vs_tbprofiler_mutation.csv \
         virulence_vs_resistance_association.csv \
         virulence_recurrent_variants.csv resistance_recurrent_variants.csv \
         coexistence_summary.csv coexistence_long.csv \
         priority_gene_profile.csv virulence_selection.csv; do
    if [[ -f "$OUT_DIR/$f" ]]; then
        mv -f "$OUT_DIR/$f" "$SUPP/$f" && MOVED=$((MOVED + 1))
    fi
done
# counted, not hardcoded: the old line claimed 16 even when a table was
# missing, which would have hidden a step that failed to write one.
echo -e "   \xe2\x9c\x85 $SUPP/  ($MOVED of 16 supporting table(s) moved out of the way)"
(( MOVED == 16 )) || echo -e "\e[33m   \xe2\x9a\xa0 $((16 - MOVED)) expected table(s) were not there to move\e[0m"
echo "   Work from: virulence_report.md, virulence_MASTER.csv,"
echo "              virulence_burden_per_isolate.csv, virulence_variants.tsv"

date -u +"%Y-%m-%dT%H:%M:%SZ" > "$DONE"

echo -e "\n================================================"
echo "✅ STEP 06f COMPLETE"
echo "   Variants (tidy) : $OUT_DIR/virulence_variants.tsv"
echo "   Per gene        : $OUT_DIR/virulence_gene_summary.csv"
echo "   By lineage      : $OUT_DIR/virulence_by_lineage.csv"
echo "   Association     : $OUT_DIR/virulence_lineage_association.csv"
echo "   By sub-lineage  : $OUT_DIR/virulence_by_sublineage.csv"
echo "   Association     : $OUT_DIR/virulence_sublineage_association.csv"
echo "   Priority genes  : $OUT_DIR/priority_gene_profile.csv"
echo "   Coexistence     : $OUT_DIR/coexistence_summary.csv"
echo "   vs resistance   : $OUT_DIR/virulence_vs_resistance_association.csv"
echo "   By DR type      : $OUT_DIR/virulence_by_drtype.csv"
echo "   Figures         : $OUT_DIR/virulence_figure1_confounders.pdf (what to trust)"
echo "                     virulence_figure2_findings.pdf (what was found)"
echo "                     virulence_figure3_priority_genes.pdf (objective 1)"
echo "                     virulence_figure4_lineage_distribution.pdf (objective 2)"
echo "                     virulence_figure5_resistance_relationship.pdf (objective 3)"
echo "                     virulence_figure6_coexistence.pdf (objective 4)"
echo "                     virulence_figure7_functional_effects.pdf (objective 5)"
echo "                     each also in eps, svg and png"
echo "   Confidence      : $OUT_DIR/virulence_gene_confidence.csv (report the High rows)"
echo "   Report          : $OUT_DIR/virulence_report.md"
echo "   Coverage        : $OUT_DIR/coverage/"
echo "   Recurrent (vir) : $OUT_DIR/virulence_recurrent_variants.csv"
[[ -s "$OUT_DIR/resistance_recurrent_variants.csv" ]] && \
echo "   Recurrent (DR)  : $OUT_DIR/resistance_recurrent_variants.csv"
echo "================================================"
