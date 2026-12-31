# TB-Genomica (bash)

**Whole-genome sequencing analysis pipeline for *Mycobacterium tuberculosis***

Takes Illumina reads, paired-end or single-end, and produces read QC, variant
calls against H37Rv, coverage QC, lineage and drug-resistance predictions from
three callers, masked consensus genomes, a maximum-likelihood phylogeny, SNP
distances and transmission clusters, virulence-gene analysis, per-sample
reports and one combined MultiQC report.

Plain Bash and Python, one conda environment per tool, stoppable and resumable
at any step.

**Version:** v3.7.0
**Author:** Betselot Zerihun
**Institution:** Ethiopian Public Health Institute (EPHI), Addis Ababa, Ethiopia

---

## Contents

1. [Workflow overview](#1-workflow-overview)
2. [Requirements](#2-requirements)
3. [Installation](#3-installation)
4. [Preparing your project](#4-preparing-your-project)
5. [Running the pipeline](#5-running-the-pipeline)
6. [Steps](#6-steps)
7. [Outputs](#7-outputs)
8. [Configuration](#8-configuration)
9. [Things worth knowing](#9-things-worth-knowing)
10. [Troubleshooting](#10-troubleshooting)
11. [Tools and citations](#11-tools-and-citations)
12. [Contact](#12-contact)

---

## 1. Workflow overview

```mermaid
flowchart TD
    A["Raw FASTQ reads"] --> B["01 Raw read stats"]
    A --> C["02 fastp trimming"]
    C --> C2["02b Kraken2 species screen"]
    C --> D["03 Trimmed read stats"]
    C --> E["04 Snippy mapping and variant calling"]
    E --> F["05 Qualimap BAM QC"]
    F --> G["05b Coverage filter"]

    G --> H["06a TB-Profiler: lineage, resistance, spoligotype"]
    G --> H2["06b Mykrobe"]
    G --> H3["06c tbtAMR"]
    H --> H4["06d Resistance concordance"]
    H2 --> H4
    H3 --> H4
    H --> H5["06a2 iTOL annotation files"]
    G --> H6["06e Resistance-gene coverage"]
    H4 --> H6
    G --> H7["06f Virulence gene variants"]

    G --> I["07 Variant filtering: RLC + DR mask"]
    I --> I2["07b Mixed-infection screen"]
    H --> I2
    C2 --> I2
    I2 --> J["08 Masked consensus"]
    J --> K["09 Alignment + SNP alignment"]
    R["08b Outgroup consensus (optional)"] --> K
    K --> L["10 IQ-TREE phylogeny"]
    J --> M["12 SNP clustering + heatmap"]
    L --> P["13 Tree visualization"]
    M --> P
    H --> P
    J --> Q["14 Transmission network"]
    H --> Q
    H --> M

    C --> N["11 MultiQC report"]
    F --> N
    H --> N
    L --> N
    H7 --> N

    H4 --> S["15 Per-sample reports"]
    H6 --> S
    I2 --> S
    M --> S
    S --> T["16 Sample flow + workflow figures"]
```

Step 16 also draws this graph from the run that produced it, with the tool
versions and the sample count at each stage, as
`results/sample_flow/pipeline_workflow.pdf` — that is the figure to use in a
methods section, not the one above.

## 2. Requirements

- Linux, or WSL2 on Windows
- [Conda](https://docs.conda.io/) (Miniconda, Miniforge or Mamba)
- 8+ cores and 16+ GB RAM; about 1-2 GB disk per sample
- Internet access on first install, for the tools and the TB-Profiler database
- `bash`, `awk`, `sed`, `grep`, `bc`, `jq`, `zcat`, `find`, and `flock` where
  pools are used

## 3. Installation

```bash
mkdir -p ~/TB_project && cd ~/TB_project
git clone https://github.com/EPHI-Bioinformatics/TB-Genomica-bash.git scripts
```

The repository must sit in a folder called `scripts/` inside the project
folder.

Set up channels once:

```bash
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```

Each tool gets its own environment, and the names must match `00_config.sh`
(`mamba create` is much faster if you have it):

```bash
conda create -y -n seqkit_env            seqkit
conda create -y -n fastp_env             fastp
conda create -y -n snippy_env            snippy
conda create -y -n qualimap_env          qualimap
conda create -y -n tbprofiler_env        tb-profiler jq
conda create -y -n tb_variant_filter_env tb_variant_filter
conda create -y -n consensus_env         bcftools htslib
conda create -y -n mafft_env             mafft
conda create -y -n iqtree_env            "iqtree>=3"
conda create -y -n multiqc_env           multiqc
conda create -y -n kraken2_env           kraken2
conda create -y -n mykrobe_env           mykrobe
conda create -y -n tbtamr_env            tbtamr

conda create -y -n transmission_env python=3.11 \
  numpy pandas scipy networkx matplotlib biopython graphviz

conda create -y -n phyloviz_env -c conda-forge -c bioconda \
  r-base r-ggplot2 r-dplyr r-ggnewscale r-ape r-phangorn r-svglite \
  bioconductor-ggtree bioconductor-treeio
```

`mykrobe_env` and `tbtamr_env` are optional: without them steps 6b, 6c and 6d
are skipped. Check with `conda env list`, or let the runner check for you:

```bash
bash scripts/TB-Genomica_pipeline.sh --selftest    # 53 checks, needs only matplotlib
```

## 4. Preparing your project

```
TB_project/
├── scripts/              ← this repository
├── raw_reads/            ← FASTQ files
├── reference_genomes/    ← H37Rv files
└── results/              ← created automatically
```

### Reference genome

Three files in `reference_genomes/`, named exactly: `H37Rv.fasta`, `H37Rv.gff`
and `H37Rv.gbk`, from NCBI accession **NC_000962.3**. The pipeline stops at
once if any is missing.

> **The FASTA header must be `>H37Rv`.** If yours reads `>NC_000962.3 ...`,
> change it, or the step 7 mask will match nothing. The chromosome name is read
> from the FASTA and checked against the VCFs, so a mismatch is an error rather
> than a silently unapplied mask.

### Read files

Samples are found by their R1 file, in any of these spellings:

```
SAMPLE_R1_001.fastq.gz  +  SAMPLE_R2_001.fastq.gz
SAMPLE_R1.fastq.gz      +  SAMPLE_R2.fastq.gz
SAMPLE_1_001.fastq.gz   +  SAMPLE_2_001.fastq.gz
SAMPLE_1.fastq.gz       +  SAMPLE_2.fastq.gz
SAMPLE.fastq.gz                                   ← single-end
```

`SAMPLE` becomes the sample ID everywhere: letters, digits, `-` and `_` only.
Files that are not `.fastq.gz` are ignored, so a stray `index.html` is
harmless. A bare file is taken as a sample only when no pair has claimed that
name, so `SAMPLE.fastq.gz` beside `SAMPLE_1/_2.fastq.gz` never shadows the
pair. `INCLUDE_SINGLE_END=0` restores paired-only discovery.

Single-end libraries run through every step: fastp trims them and writes the
output back as a bare `SAMPLE.fastq.gz`, so later steps rediscover them as
single-end; Kraken2 classifies them unpaired, Snippy maps them with `--se`, and
each resistance caller takes one read file.

> **Think before mixing single-end and paired-end data in one analysis.**
> Single-end reads map less confidently in repetitive regions, so a sample has
> lower effective breadth at the same raw depth. For resistance and lineage
> calling this rarely matters. For SNP distances it can: a systematically
> different callable fraction between two groups shifts the distances between
> them, and at a 12-SNP threshold a few SNPs changes who is called a link.
> Either keep the groups separate in the transmission analysis, or check that
> the single-end samples' 10x breadth is comparable first.

## 5. Running the pipeline

```bash
cd ~/TB_project/scripts
bash TB-Genomica_pipeline.sh
```

The runner checks the reads and the conda environments, warns if the project
sits on a slow NTFS/fuse disk, writes a log to
`logs/tb_genomica_<date>_<time>.log`, and runs:

```
1 2 2b 3 4 5 5b 6a 6a2 6b 6c 6d 6e 6f 7 7b 8 8b 9 10 11 12 [13] [14] 15 16
```

Step 13 runs when an R with ggtree is available and step 14 when networkx can
be imported; the rest always run. A failed step is reported and the run
continues; at the end every failure is listed and the exit status is non-zero.

```bash
bash TB-Genomica_pipeline.sh --list-steps        # the step keys
bash TB-Genomica_pipeline.sh --steps 4,5,5b      # selected steps, in that order
bash TB-Genomica_pipeline.sh --force             # ignore .done markers
bash 04_snippy.sh                                # one step on its own
```

Each script activates its own environment, so `base` is fine to run from.

### Several samples at once

Every per-sample tool stops scaling well short of a large machine's core count,
so one sample given 48 cores leaves most of them idle, and on a few thousand
samples the sequential loop is what costs weeks. Steps 2, 4 and 6a can run N
samples side by side, each on `THREADS / N` threads:

| Variable          | Step           | Memory guide     |
|-------------------|----------------|------------------|
| `POOL_FASTP`      | 2  fastp       | ~2 GB per sample |
| `POOL_SNIPPY`     | 4  Snippy      | ~4 GB per sample |
| `POOL_TBPROFILER` | 6a TB-Profiler | ~8 GB per sample |

```bash
POOL_FASTP=12 POOL_SNIPPY=12 POOL_TBPROFILER=8 \
  bash TB-Genomica_pipeline.sh --steps 2,4,6a
```

**Every pool defaults to 1, which is the old sequential behaviour exactly.**
Memory, not cores, is the limit that bites: budget against the memory the job
actually has, which on a cluster is the cgroup limit from your allocation, not
what `free` reports for the node. A 48-core, 256 GB allocation comfortably runs
12 Snippy or 8 TB-Profiler samples at a time.

Above 1, per-sample heartbeats go to that sample's own log instead of the
terminal, TB-Profiler and fastp each get a working directory per sample, and
failure CSVs are appended under `flock`. Resume is unchanged: a sample with a
`.done` marker and complete output is skipped whatever the pool size.

Steps 5, 6b and 6c still run one sample at a time and become the limit once the
others are pooled. `00_config.sh` also defines `POOL_KRAKEN`, `POOL_MYKROBE`
and `POOL_TBTAMR`, but **no step reads them yet** — they are placeholders, and
setting one has no effect.

## 6. Steps

| Step | Script | What it does | Tool |
|------|--------|--------------|------|
| 0  | `00_config.sh` | Paths, environment names, thresholds (sourced by every step) | – |
| 1  | `01_analyze_reads_counts_length.sh` | Raw read counts and lengths | awk |
| 2  | `02_fastp.sh` | Quality and length trimming | fastp |
| 2b | `02b_kraken2.sh` | Species screen: is it really MTBC | Kraken2 |
| 3  | `03_analyze_trimmed_reads.sh` | Read counts and lengths after trimming | awk |
| 4  | `04_snippy.sh` | Maps to H37Rv, calls variants | Snippy |
| 5  | `05_qualimap.sh` | Coverage and mapping QC per BAM | Qualimap |
| 5b | `05b_quality_filter.sh` | Keeps samples with enough depth and breadth | – |
| 6a | `06a_tbprofiler.sh` | Lineage, drug resistance, spoligotype | TB-Profiler |
| 6a2 | `06a2_generate_itol_files.sh` | iTOL annotation datasets for the tree | Python |
| 6b | `06b_mykrobe.sh` | Second resistance/lineage caller | Mykrobe |
| 6c | `06c_tbtamr.sh` | Third resistance/lineage caller | tbtAMR |
| 6d | `06d_resistance_concordance.sh` | Agreement between the three callers | Python |
| 6e | `06e_dr_gene_coverage.sh` | Depth and breadth of each resistance gene | samtools |
| 6f | `06f_virulence.sh` → `virulence.py` | Virulence variants, selection, figures, report | Python |
| 7  | `07_tb_variant_filter.sh` | Masks repetitive, PE/PPE and resistance regions | tb_variant_filter |
| 7b | `07b_mixed_infection.sh` | Flags samples that look like two strains | Python |
| 8  | `08_consensus.sh` | Masked, reference-length consensus per sample | bcftools |
| 8b | `08b_outgroup_consensus.sh` | Outgroup (*M. canettii*) consensus for rooting | Snippy |
| 9  | `09_mafft_alignment.sh` | Whole-genome and SNP-only alignments | MAFFT (optional) |
| 10 | `10_iqtree_phylogeny.sh` | Maximum-likelihood tree with support values | IQ-TREE 3 |
| 11 | `11_multiqc.sh` | One combined HTML QC report | MultiQC |
| 12 | `12_snp_clustering.sh` | SNP matrix, clusters, heatmap, dendrogram | Python |
| 13 | `13_phylogeny_visualization.sh` | Annotated tree figures, several layouts | R / ggtree |
| 14 | `14_transmission_dynamics.sh` | Transmission network and MST figures | Python / networkx |
| 15 | `15_sample_report.sh` | One HTML (+PDF) report per sample, plus an index | Python |
| 16 | `16_sample_flow.sh` | CONSORT sample-flow funnel and workflow graph | Python |
| –  | `selftest.py` | 53 checks over the reporting layer (`--selftest`) | Python |

Step 16 draws the pipeline's own dependency graph from the run that produced
it, so `results/sample_flow/pipeline_workflow.pdf` is the methods figure rather
than anything in this file.

## 7. Outputs

```
results/
├── csv_output/               # read stats, QC tables, sample lists
├── fastp_trimmed/            # trimmed reads + fastp reports
├── kraken2_screen/           # species screen
├── snippy_variants/          # per-sample BAM, VCF
├── qualimap_qc/              # per-sample coverage reports
├── tbprofiler_results/       # resistance, lineage, spoligotype, iTOL files
├── mykrobe/ tbtamr/          # second and third callers (steps 6b, 6c)
├── resistance_concordance/   # three-caller agreement (step 6d)
├── dr_gene_coverage/         # per-gene depth and breadth (step 6e)
├── virulence/                # virulence variants, figures, report (step 6f)
├── masking_regions/          # BED mask
├── tb_filtered_vcf/          # masked VCFs
├── mixed_infection/          # mixed-strain screen (step 7b)
├── consensus_fasta/          # consensus genomes (+ high_N_excluded/)
├── mafft_alignment/          # whole-genome and SNP-only alignments
├── iqtree_phylogeny/         # ML tree
├── multiqc_report/           # combined HTML report
├── transmission_dynamics/    # SNP matrix, clusters, heatmap, network figures
├── phylogeny_visualization/  # annotated tree figures (step 13)
├── sample_reports/           # per-sample HTML/PDF reports (step 15)
├── sample_flow/              # CONSORT funnel + workflow graph (step 16)
└── failed_samples/           # output kept from failed samples
logs/                         # one log per run, plus per-step logs
```

**Start with these:**

| Question | File |
|----------|------|
| Is each sample really MTBC? | `kraken2_screen/kraken2_summary.csv` |
| Is any sample a mixture of two strains? | `mixed_infection/mixed_infection.html` |
| Which samples passed QC? | `csv_output/sample_qc_metrics.csv` |
| Resistance and lineage per sample | `tbprofiler_results/tbprofiler_summary_final.csv` |
| Do the three callers agree? | `resistance_concordance/discordance_by_drug.csv` |
| Does a resistance call rest on covered sequence? | `dr_gene_coverage/dr_calls_on_low_coverage.csv` |
| Overall quality at a glance | `multiqc_report/final_combined_report/multiqc_report.html` |
| Phylogenetic tree | `iqtree_phylogeny/mafft_aligned.treefile` |
| Transmission clusters | `transmission_dynamics/TB_Cluster_Summary.csv` |
| Do clusters match the tree? | `phylogeny_visualization/cluster_monophyly.csv` |
| One page per sample | `sample_reports/sample_reports_<date>/index.html` |
| Where the cohort narrowed | `sample_flow/sample_flow.pdf` |

## 8. Configuration

Everything is in `00_config.sh`, and the value there is the value applied. Any
of it can be overridden for a single run:

```bash
SCRATCH_DIR=$HOME/tbg_scratch MIN_MEAN_COVERAGE=30 bash TB-Genomica_pipeline.sh
```

| Setting | Variable | Default |
|---------|----------|---------|
| CPU threads | `THREADS` | all cores |
| fastp minimum base quality / read length | `MIN_QUAL` / `MIN_LEN` | 20 / 50 |
| Snippy minimum depth / quality | `SNIPPY_MINCOV` / `SNIPPY_MINQUAL` | 10 / 30 |
| Minimum mean depth | `MIN_MEAN_COVERAGE` | 19X |
| Minimum breadth at ≥ 10X | `MIN_10X_BREADTH` | 0.90 |
| Minimum raw variants per sample | `MIN_RAW_SNPS` | 50 |
| Mask resistance genes from tree/distances | `MASK_DR_GENES` | 1 |
| Padding each side of a resistance gene | `DR_GENE_PADDING` | 100 bp |
| Maximum N fraction in a consensus | `MAX_N_RATIO_CONSENSUS` | 0.10 |
| Recent / probable transmission | `SNP_RECENT` / `SNP_PROBABLE` | 12 / 50 SNPs |
| Kraken2 database | `KRAKEN2_DB` | a local path — **change this** |
| MTBC % below which a sample flags | `KRAKEN_WARN_MTBC_PCT` | 90 |
| Reads below which composition is not judged | `KRAKEN_MIN_READS` | 10000 |
| Max non-MTBC / human / unclassified % | `KRAKEN_MAX_OTHER_PCT` / `_HUMAN_PCT` / `_UNCLASSIFIED_PCT` | 10 / 10 / 20 |
| Heterozygous % warn / fail | `MIXED_HET_WARN_PCT` / `_FAIL_PCT` | 1.0 / 2.5 |
| Minimum depth for a site to count | `MIXED_MIN_DP` | 10 |
| Drop flagged mixed samples from steps 8-14 | `EXCLUDE_MIXED` | 0 (report only) |
| Which reads the resistance callers get | `CALLER_READS` | raw |
| tbtAMR input | `TBTAMR_INPUT_MODE` | reads |
| Compare drugs not covered by all callers | `DRUGS_ALL` | 1 |
| Virulence min quality / depth / allele fraction | `VIR_MIN_QUAL` / `VIR_MIN_DEPTH` / `VIR_MIN_AF` | 30 / 10 / 0.90 |
| Virulence promoter window / minimum carriers | `VIR_UPSTREAM` / `VIR_MIN_CARRIERS` | 100 bp / 3 |
| IQ-TREE on variable sites only | `IQTREE_SNP_ONLY` | 1 |
| Write the SNP-only alignment | `MAKE_SNP_ALIGNMENT` | 1 |
| Accept bare `SAMPLE.fastq.gz` as single-end | `INCLUDE_SINGLE_END` | 1 |
| Scratch space | `SCRATCH_DIR` | `results/.scratch` |
| Conda env holding R + ggtree | `ENV_PHYLOVIZ` | `phyloviz_env` |
| Per-sample fastp time limit / stall limit | `FASTP_TIMEOUT` / `FASTP_STALL_MIN` | 6h / 20 min |
| Report folder stamp / try PDFs | `REPORT_DATE` / `REPORT_PDF` | today / 1 |

`RUN_MAFFT` (0), `IQTREE_BOOTSTRAP` (1000), `MULTIQC_ALL` (0) and `REPORT_ALL`
(0) are read by their own step scripts rather than declared in the config, so
set them on the command line.

## 9. Things worth knowing

**Which samples each step uses.** Steps 1-5 use everything in `raw_reads/`.
Step 5b writes `csv_output/high_quality_samples.txt`, and steps 6a-7b use only
that. Step 7b writes `csv_output/analysis_samples.txt`, which steps 8, 9, 11,
12, 14 and 15 use. `high_quality_samples.txt` is never modified, so the
original QC decision stays auditable. Steps 10 and 13 use whatever is in the
alignment and the tree.

**How a cluster is defined.** A cluster is a set of isolates joined by ≤ 12
SNPs directly or through other isolates: the connected components of the
≤ 12-SNP graph. Every dendrogram is therefore built with **single linkage**,
because cutting a single-linkage tree at height h gives exactly those
components. That is an identity, not an approximation — under average linkage
the figure disagrees with the cluster tables. Node labels give the largest
pairwise distance among the isolates below the node, as `max N SNPs`, which can
be checked against `TB_Close_Pairs.csv`. If you prefer another linkage for a
figure of your own, say so in the caption and do not draw the threshold line on
it: the line implies that cutting there yields the clusters, which is true only
for single linkage.

**One colour per cluster.** Clusters are drawn by two different programs,
Python for steps 12 and 14 and R for step 13. Both read one palette, identical
entry for entry, and `--selftest` fails if they drift apart.

**Why resistance genes are masked.** Resistance mutations arise independently
in unrelated isolates, so leaving them in the alignment adds homoplasy that can
pull unrelated MDR isolates together and create false transmission links. They
are excluded from the consensus, and therefore from the alignment, tree and SNP
distances. Resistance *calling* is unaffected: it works from the reads.
`MASK_DR_GENES=0` keeps them.

**Nothing is removed automatically by the screens.** The species and
mixed-infection screens flag samples for review; a flagged sample still goes
through the pipeline unless `EXCLUDE_MIXED` is set. Calibrate
`MIXED_HET_*_PCT` on your own data — the defaults are literature heuristics,
and `mixed_infection.html` is there so you can see where your cohort breaks.

**Step 9 does not realign by default.** The consensus genomes are substituted
into H37Rv, so they are already the reference length and match position by
position. Step 9 verifies that and writes the alignment directly, which is
exact and avoids MAFFT's memory use on whole bacterial genomes. `RUN_MAFFT=1`
forces a real run.

**Resuming.** Every step skips samples already done, marked with a `.done`
file, and output left by an interrupted run is detected and redone rather than
trusted. Re-run the same command to continue. To redo one sample, delete its
output (`rm -rf ../results/snippy_variants/SAMPLE`) and run that step. To add
samples, drop the FASTQs in `raw_reads/` and run again: steps 9 and 10 compare
their recorded sample list against the current one and rebuild only when it has
changed.

**Stuck tools are stopped, not waited on.** A progress line prints every
minute; a process doing no disk I/O for `FASTP_STALL_MIN` minutes is stopped,
logged and skipped. `FASTP_STALL_MIN=0` switches this off.

## 10. Troubleshooting

| Problem | Likely cause | Fix |
|---------|--------------|-----|
| `Missing reference file` | H37Rv files missing or misnamed | See [section 4](#4-preparing-your-project) |
| `Conda env not found: X` | Environment missing or renamed | Create it, or edit `ENV_*` in `00_config.sh` |
| `No fastq files found` | Not in `raw_reads/`, or not `.fastq.gz` | Check location and names |
| Sample missing after step 4 | Single-end library and an old snippy | Needs a snippy with `--se`; the log names it |
| Few samples pass step 5b | Low depth or contamination | Check `sample_qc_metrics.csv` |
| Sample rejected in step 7 | Fewer than 50 variants vs H37Rv | Contamination, failed library, or not MTB |
| High `N` fraction in step 8 | Low coverage, or mask not matching | Check `consensus_masked_fraction.tsv` and the FASTA header |
| `chromosome name mismatch` | FASTA header and VCFs disagree | Make them agree, re-run steps 4 and 7 |
| `Corrupt or truncated input` | Incomplete `.fastq.gz` | Copy that file again from the source |
| TB-Profiler fails on first run | Database not downloaded | `conda activate tbprofiler_env && tb-profiler update_tbdb` |
| Step 2b: `database not found` | `KRAKEN2_DB` wrong | Point it at the folder holding `hash.k2d` |
| Step 2b: killed, or machine freezes | Database larger than free RAM | `KRAKEN2_MEMORY_MAPPING=1` |
| Step 6c: every sample susceptible | `TBTAMR_INPUT_MODE=vcf` | Set it back to `reads`, delete `results/tbtamr/<sample>/`, re-run |
| Step 13: `missing R package(s)` | ggtree not in the active R | Create `phyloviz_env` |
| Step 13: tree drawn with no colours | Sample IDs don't match the tree tips | Check `tree_tip_annotation.csv` |
| Step 15: no PDFs | weasyprint or its Pango libs missing | See `pdf_bootstrap.log`; the HTML is unaffected |
| Step 16: `needs a Python with matplotlib` | No probed environment has it | `TBG_PYTHON=/path/to/python3`, or install matplotlib |
| A step appears to hang | Project on a slow NTFS/USB disk | Set `SCRATCH_DIR` to a local disk |

Every run writes a full log to `logs/`. Include the relevant part when
reporting a problem.

## 11. Tools and citations

| Tool | Reference |
|------|-----------|
| fastp | Chen S. *et al.* (2018) *Bioinformatics* 34:i884–i890 |
| Kraken 2 | Wood D.E. *et al.* (2019) *Genome Biology* 20:257 |
| Snippy | Seemann T. https://github.com/tseemann/snippy |
| Qualimap 2 | Okonechnikov K. *et al.* (2016) *Bioinformatics* 32:292–294 |
| TB-Profiler | Phelan J.E. *et al.* (2019) *Genome Medicine* 11:41 |
| Mykrobe | Hunt M. *et al.* (2019) *Wellcome Open Res.* 4:191 |
| tbtAMR / mutAMR | Sherry N.L. *et al.* https://github.com/MDU-PHL/tbtamr |
| tb_variant_filter / RLC regions | van Heusden P. https://github.com/COMBAT-TB/tb_variant_filter; Marin M. *et al.* (2022) *Bioinformatics* 38:1781–1787 |
| BCFtools | Danecek P. *et al.* (2021) *GigaScience* 10:giab008 |
| MAFFT | Katoh K. & Standley D.M. (2013) *Mol. Biol. Evol.* 30:772–780 |
| IQ-TREE | Minh B.Q. *et al.* (2020) *Mol. Biol. Evol.* 37:1530–1534 |
| MultiQC | Ewels P. *et al.* (2016) *Bioinformatics* 32:3047–3048 |
| SeqKit | Shen W. *et al.* (2016) *PLoS ONE* 11:e0163962 |
| ggtree | Yu G. *et al.* (2017) *Methods Ecol. Evol.* 8:28–36 |

## 12. Contact

**Betselot Zerihun**
Ethiopian Public Health Institute (EPHI), Addis Ababa, Ethiopia

Questions, bugs and suggestions: please open an issue at
https://github.com/EPHI-Bioinformatics/TB-Genomica-bash/issues
