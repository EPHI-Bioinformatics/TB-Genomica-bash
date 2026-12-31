# TB-Genomica (bash)

**Whole-genome sequencing analysis pipeline for *Mycobacterium tuberculosis***

TB-Genomica takes Illumina reads from *M. tuberculosis* isolates, paired-end or
single-end, and produces:

- read quality reports before and after trimming
- variant calls against the H37Rv reference
- per-sample coverage QC and a list of samples that pass
- lineage, drug-resistance and spoligotype predictions (TB-Profiler)
- masked whole-genome consensus sequences
- a maximum-likelihood phylogeny (IQ-TREE)
- pairwise SNP distances, transmission clusters and publication-ready figures
- one combined MultiQC report

It is written in plain Bash and Python, uses one conda environment per tool, and can be stopped and resumed at any step.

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
6. [Step-by-step description](#6-step-by-step-description)
7. [Transmission and visualization steps](#7-transmission-and-visualization-steps)
8. [Output files](#8-output-files)
9. [Configuration and thresholds](#9-configuration-and-thresholds)
10. [Resuming and re-running](#10-resuming-and-re-running)
11. [Troubleshooting](#11-troubleshooting)
12. [Notes on behaviour](#12-notes-on-behaviour)
13. [Tools and citations](#13-tools-and-citations)
14. [Contact](#14-contact)
15. [Version history](#version-history)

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

| Step | Script | What it does | Main tool |
|------|--------|--------------|-----------|
| 0  | `00_config.sh` | Paths, conda environment names, thresholds (sourced by every step) | – |
| 1  | `01_analyze_reads_counts_length.sh` | Counts reads and read lengths in raw FASTQ | awk |
| 2  | `02_fastp.sh` | Quality and length trimming | fastp |
| 2b | `02b_kraken2.sh` → `collate_kraken.py` | Species screen: is it really MTBC, and what else is in there | Kraken2 |
| 3  | `03_analyze_trimmed_reads.sh` | Counts reads and read lengths after trimming | awk |
| 4  | `04_snippy.sh` | Maps reads to H37Rv and calls variants | Snippy |
| 5  | `05_qualimap.sh` | Coverage and mapping QC of each BAM | Qualimap |
| 5b | `05b_quality_filter.sh` | Keeps samples with enough depth and breadth | – |
| 6a | `06a_tbprofiler.sh` | Lineage, drug resistance, spoligotype | TB-Profiler |
| 6a2 | `06a2_generate_itol_files.sh` → `06a2_generate_more_itol_files.py` | iTOL annotation datasets for the tree | Python |
| 6b | `06b_mykrobe.sh` | Second resistance/lineage caller | Mykrobe |
| 6c | `06c_tbtamr.sh` | Third resistance/lineage caller | tbtAMR |
| 6d | `06d_resistance_concordance.sh` → `06d_resistance_concordance.py` | Agreement between the three callers | Python |
| 6e | `06e_dr_gene_coverage.sh` → `dr_gene_coverage.py` | Depth and breadth of every drug-resistance gene | samtools |
| 6f | `06f_virulence.sh` → `virulence.py` | Virulence-gene variants, selection, burden, figures, report | Python |
| 7  | `07_tb_variant_filter.sh` | Removes variants in repetitive / low-confidence regions | tb_variant_filter |
| 7b | `07b_mixed_infection.sh` → `detect_mixed_infection.py` | Flags samples that look like two strains | Python |
| 8  | `08_consensus.sh` | Builds a masked, reference-length consensus per sample | bcftools |
| 8b | `08b_outgroup_consensus.sh` | Maps an outgroup assembly (*M. canettii*) to H37Rv for rooting | Snippy |
| 9  | `09_mafft_alignment.sh` | Verifies reference-anchored alignment (MAFFT optional) | MAFFT |
| 10 | `10_iqtree_phylogeny.sh` | Maximum-likelihood tree with branch support | IQ-TREE 3 |
| 11 | `11_multiqc.sh` | Combines QC from all steps into one HTML report | MultiQC |
| 12 | `12_snp_clustering.sh` → `snp_clustering.py` | SNP matrix, clusters and a heatmap, straight from the alignment | Python |
| 13 | `13_phylogeny_visualization.sh` → `phylogeny_visualization.R` | Annotated tree figures (3 layouts) | R / ggtree |
| 14 | `14_transmission_dynamics.sh` → `transmission_dynamics.py` | Transmission network and MST figures | Python / networkx |
| 15 | `15_sample_report.sh` → `generate_sample_report.py` | One HTML (+PDF) report per sample, plus an index | Python |
| 16 | `16_sample_flow.sh` → `sample_flow.py`, `pipeline_diagram.py` | CONSORT sample-flow funnel and the workflow dependency graph | Python |
| –  | `tb_figures.py` | Plotting functions used by `transmission_dynamics.py` | matplotlib / networkx |
| –  | `selftest.py` | 53 checks over the reporting layer (`--selftest`) | Python |
| –  | `TB-Genomica_pipeline.sh` | Runs every step; see [section 5.1](#51-run-everything) for the order | – |

---

## 2. Requirements

- Linux (tested on Ubuntu/Fedora-type systems) or WSL2 on Windows
- [Conda](https://docs.conda.io/) (Miniconda, Miniforge or Mamba)
- 8+ CPU cores and 16+ GB RAM recommended
- Disk space: about 1–2 GB per sample for intermediate files
- Internet access the first time, to install tools and the TB-Profiler database

Standard command-line utilities used by the scripts: `bash`, `awk`, `sed`, `grep`, `bc`, `jq`, `zcat`, `find`.

---

## 3. Installation

### 3.1 Get the code

```bash
mkdir -p ~/TB_project && cd ~/TB_project
git clone https://github.com/EPHI-Bioinformatics/TB-Genomica-bash.git scripts
```

The repository must sit in a folder called `scripts/` inside your project folder (see [section 4](#4-preparing-your-project)).

### 3.2 Set up conda channels (once)

```bash
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```

### 3.3 Create the conda environments

Each tool lives in its own environment. The names must match those in `00_config.sh`.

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
```

> **Tip:** `mamba create ...` is much faster than `conda create ...` if you have mamba.

Python environment for steps 12 and 14:

```bash
conda create -y -n transmission_env python=3.11 numpy pandas scipy networkx matplotlib biopython graphviz
```

`graphviz` is optional; it gives a cleaner layout for the MST figure.
Step 12 needs only numpy, pandas, scipy and matplotlib from this environment.

R environment for step 13 (skip it if your R already has ggtree):

```bash
conda create -n phyloviz_env -c conda-forge -c bioconda \
  r-base r-ggplot2 r-dplyr r-ggnewscale r-ape r-phangorn r-svglite \
  bioconductor-ggtree bioconductor-treeio
```

Then set `ENV_PHYLOVIZ="phyloviz_env"` in `00_config.sh`.

### 3.4 Check the installation

```bash
conda env list
```

The tool environments should be listed. `mykrobe_env` and `tbtamr_env` are optional: without them steps 6b, 6c and 6d are skipped. `TB-Genomica_pipeline.sh` also checks this before it starts.

---

## 4. Preparing your project

### 4.1 Folder layout

```
TB_project/
├── scripts/              ← this repository
├── raw_reads/            ← your FASTQ files go here
├── reference_genomes/    ← H37Rv files go here
└── results/              ← created automatically
```

### 4.2 Reference genome

Put these three files in `reference_genomes/`, with exactly these names:

| File | Contents |
|------|----------|
| `H37Rv.fasta` | H37Rv genome sequence (NC_000962.3) |
| `H37Rv.gff`   | H37Rv annotation in GFF3 |
| `H37Rv.gbk`   | H37Rv annotation in GenBank format |

They can be downloaded from NCBI (accession **NC_000962.3**). The pipeline stops at once if any of the three is missing.

> The chromosome name inside `H37Rv.fasta` should match the masking BED file created in step 7 (`H37Rv`). If your FASTA header is `>NC_000962.3 ...`, change it to `>H37Rv`, or the mask will not be applied.

### 4.3 Read files

Put paired-end, gzipped FASTQ files in `raw_reads/`. Accepted names:

| Style | Read 1 | Read 2 |
|-------|--------|--------|
| Illumina | `SAMPLE_R1.fastq.gz` | `SAMPLE_R2.fastq.gz` |
| SRA | `SAMPLE_1.fastq.gz` | `SAMPLE_2.fastq.gz` |

- `SAMPLE` becomes the sample ID in every output. Use letters, digits, `-` and `_` only, with no spaces.
- Single-end libraries are supported throughout; see [section 4b](#4b-read-file-naming-and-single-end-libraries).

---

## 4b. Read file naming, and single-end libraries

Samples are found by their R1 file, in any of these spellings:

```
SAMPLE_R1_001.fastq.gz  +  SAMPLE_R2_001.fastq.gz
SAMPLE_R1.fastq.gz      +  SAMPLE_R2.fastq.gz
SAMPLE_1_001.fastq.gz   +  SAMPLE_2_001.fastq.gz
SAMPLE_1.fastq.gz       +  SAMPLE_2.fastq.gz
SAMPLE.fastq.gz                                   <- single-end
```

The last form has no mate suffix at all, which is how ENA and SRA publish a
single-end run. A bare file is taken as a sample only when no paired file has
already claimed that name, so `SAMPLE.fastq.gz` sitting beside
`SAMPLE_1/_2.fastq.gz` never shadows the pair -- the pair wins. Files that are
not `.fastq.gz` are ignored, so a stray `index.html` in the read directory is
harmless.

Set `INCLUDE_SINGLE_END=0` to go back to paired-only discovery.

fastp preserves the distinction on the way out: a paired sample is written as
`SAMPLE_R1.fastq.gz` + `SAMPLE_R2.fastq.gz`, a single-end one as
`SAMPLE.fastq.gz`. Every later step reads that directory with the same
discovery, so single-end samples stay single-end all the way through instead of
arriving at Snippy looking like a pair with a missing mate.

Single-end samples run through every step: fastp trims them single-end,
Kraken2 classifies them unpaired, Snippy maps them with `--se`, and
TB-Profiler, mykrobe and tbtAMR each take one read file. Step 3 reports blank
R2 columns for them.

**Think before mixing them with paired-end data in one analysis.** Single-end
reads map less confidently, particularly short ones in repetitive regions, so
such a sample has lower effective breadth at the same raw depth and a
different error profile. For resistance calling and lineage assignment this
rarely matters. For SNP distances it can: a systematically different callable
fraction between two groups shifts the distances between them, and at a
12-SNP transmission threshold a shift of a few SNPs changes who is called a
link. Either keep the groups separate in the transmission analysis, or check
that the single-end samples' 10x breadth is comparable before pooling them.

## 5. Running the pipeline

### 5.1 Run everything

```bash
cd ~/TB_project/scripts
bash TB-Genomica_pipeline.sh
```

The runner:

1. checks that `raw_reads/` contains FASTQ files
2. checks that all conda environments exist
3. warns if the project sits on a slow NTFS/fuse disk
4. runs the steps in this order, showing a progress bar and the time each
   step took:

       1 2 2b 3 4 5 5b 6a 6a2 6b 6c 6d 6e 6f 7 7b 8 8b 9 10 11 12 [13] [14] 15 16

   Step 13 is included when an R with ggtree is available and step 14 when
   `transmission_env` (or the current environment) can import networkx; the
   rest always run.
5. writes a full log to `logs/tb_genomica_<date>_<time>.log`

If a step fails, the runner prints a warning and continues with the next one.
At the end it lists every step that failed and exits non-zero, so a run can be
checked without reading the whole log.

### 5.2 Run one step

Each script can be run alone. Run them from the `scripts/` folder:

```bash
cd ~/TB_project/scripts
bash 04_snippy.sh
```

Each script activates its own conda environment, so you can run it from the `base` environment.

### 5.3 Run on a server without staying logged in

```bash
nohup bash TB-Genomica_pipeline.sh > run.out 2>&1 &
tail -f run.out
```

---

## 5b. Running several samples at once

Every per-sample tool stops scaling well short of a large machine's core count:
snippy's bwa and samtools stages flatten out around 8 threads and fastp caps
itself at 16. One sample given 48 cores therefore leaves most of them idle, and
on a few thousand samples the sequential loop, not the work, is what costs
weeks.

Steps 2, 4 and 6a can run N samples side by side instead, each on
`THREADS / N` threads. **Every pool defaults to 1, which is exactly the old
sequential behaviour** -- nothing changes until you raise one.

| Variable          | Step           | Guide                          |
|-------------------|----------------|--------------------------------|
| `POOL_FASTP`      | 2  fastp       | ~2 GB per sample               |
| `POOL_SNIPPY`     | 4  Snippy      | ~4 GB per sample               |
| `POOL_TBPROFILER` | 6a TB-Profiler | ~8 GB per sample               |

```bash
POOL_FASTP=12 POOL_SNIPPY=12 POOL_TBPROFILER=8 \
  bash scripts/TB-Genomica_pipeline.sh --steps 2,4,6a
```

Memory, not cores, is the limit that bites. Budget each pool against the memory
the job actually has: on a cluster that is the cgroup limit from your
allocation, **not** what `free` reports for the whole node. A 48-core, 256 GB
allocation comfortably runs 12 snippy or 8 TB-Profiler samples at a time.

What changes with a pool above 1:

- Per-sample progress heartbeats go to that sample's own log rather than the
  terminal, which would otherwise interleave into noise. Each sample still
  prints one line when it finishes, with a running count.
- TB-Profiler is given its own working directory per sample. It uses fixed
  temporary names beneath its working directory, so concurrent samples sharing
  one would overwrite each other.
- fastp likewise gets a per-sample temporary directory.
- Failure CSVs are appended under `flock`. Without it, concurrent writers lose
  rows or interleave them mid-line.

Resume behaviour is unchanged: a sample with a `.done` marker and complete
output is skipped whatever the pool size, so an interrupted run picks up where
it stopped. Setting every pool to 1 restores the sequential path exactly, which
is also the way to check that a parallel run and a sequential one agree.

### Which steps are not pooled

Steps 5 (Qualimap), 6b (Mykrobe) and 6c (tbtAMR) still run one sample at a
time. On a few thousand samples they become the limit once steps 2, 4 and 6a
are pooled, so budget for that before starting a large cohort.

`00_config.sh` also defines `POOL_KRAKEN`, `POOL_MYKROBE` and `POOL_TBTAMR`,
but **no step reads them yet**: they are placeholders for steps 2b, 6b and 6c,
and setting one has no effect today. Only the three variables in the table
above change anything.

## 6. Step-by-step description

### Step 1: Raw read statistics
`01_analyze_reads_counts_length.sh`

Counts reads and calculates minimum, maximum and mean read length for R1 and R2 of every sample. All four naming styles (`_R1_001`, `_R1`, `_1_001`, `_1`) are recognised. A missing or unreadable R2 is recorded as `NA`, and a mismatch between R1 and R2 read counts is reported.

**Output:** `results/csv_output/combined_raw_fastq_summary.csv`

### Step 2: Trimming with fastp
`02_fastp.sh`

Removes low-quality bases and short reads (defaults: quality < Q20, length < 50 bp). Adapters are detected automatically.

Before trimming, each input `.fastq.gz` is tested for truncation. fastp writes
into `SCRATCH_DIR` and its output is moved into place only when the sample
finishes, so an interrupted run leaves nothing that looks complete. A sample
that stalls or times out is retried once with 4 threads, then logged and
skipped. Samples with no reads left after trimming are dropped and logged.

**Output:**
- `results/fastp_trimmed/SAMPLE_R1.fastq.gz`, `SAMPLE_R2.fastq.gz`
- `results/fastp_trimmed/SAMPLE.fastp.html` / `.json` (per-sample report)
- `results/fastp_trimmed/logs/SAMPLE.fastp.log` (fastp's own output)
- `results/csv_output/fastp_zero_reads_dropped.csv` (dropped and failed samples)

### Step 2b: Species screen with Kraken2
`02b_kraken2.sh`

Classifies the trimmed reads against a Kraken2 database and reports what
fraction of each library is *M. tuberculosis* complex. This catches
non-tuberculous mycobacteria, bacterial contamination and human carry-over
that coverage QC alone lets through.

Set the database in `00_config.sh`:

```bash
KRAKEN2_DB="/home/betselotz/databases/kraken2"
```

If the database is close to or larger than free RAM, the step switches to
`--memory-mapping` by itself (slower, but it cannot run out of memory); force
it either way with `KRAKEN2_MEMORY_MAPPING=1` or `=0`.

**Output (in `results/kraken2_screen/`):**
- `kraken2_combined_report.csv`: every line of every per-sample report, with a
  Sample column — the one big table for filtering or pivoting
- `kraken2_summary.csv`: one row per sample — total reads, MTBC %,
  *M. tuberculosis* %, non-MTBC *Mycobacterium* %, human %, unclassified %,
  the top two non-MTBC species, and PASS / WARN / FAIL with the reason
- `kraken2_flagged_samples.csv`: the WARN and FAIL rows only
- `reports/SAMPLE.kreport`: the original Kraken2 reports

**Flags** (thresholds in `00_config.sh`): FAIL below `KRAKEN_FAIL_MTBC_PCT`
(80%) MTBC; WARN below `KRAKEN_WARN_MTBC_PCT` (90%), or when one non-MTBC
species, human reads or unclassified reads exceed their limits.

A sample with fewer than `KRAKEN_MIN_READS` (10,000) reads FAILs with "too few
reads to judge", whatever its percentages: a library of twenty reads that are
all TB still scores 100% MTBC, and that number means nothing. The report
hierarchy is parsed by indentation, so MTBC members that a database places
outside the complex node (*M. canettii* is the usual one) are counted toward
MTBC rather than against it, and never counted twice.

Nothing is removed automatically — a flagged sample still goes through the
pipeline. Review `kraken2_flagged_samples.csv` and decide; to drop a sample,
delete its trimmed FASTQ from `results/fastp_trimmed/` and re-run from step 4.

### Step 3: Trimmed read statistics
`03_analyze_trimmed_reads.sh`

Same as step 1, on the trimmed reads. Compare with step 1 to see how much was removed.

**Output:** `results/csv_output/combined_trimmed_fastq_summary.csv`

### Step 4: Mapping and variant calling with Snippy
`04_snippy.sh`

Maps trimmed reads to H37Rv and calls SNPs and small indels (minimum depth 10,
minimum quality 30). By default one sample runs at a time using all CPU threads;
set `POOL_SNIPPY` to run several side by side (see
[section 5b](#5b-running-several-samples-at-once)). A single-end library is
mapped with `snippy --se`; if the installed snippy build has no `--se` flag the
sample is skipped and logged with that reason. Output from a failed sample is
moved to `results/failed_samples/` for inspection. The final count works with
any sample naming.

**Output:** `results/snippy_variants/SAMPLE/` containing `SAMPLE.vcf`, `SAMPLE.bam` and the other Snippy files.

### Step 5: BAM quality control with Qualimap
`05_qualimap.sh`

Measures mapping rate, mean depth and genome coverage for every BAM, using the H37Rv GFF.

**Output:** `results/qualimap_qc/SAMPLE/genome_results.txt` and `qualimapReport.html`

### Step 5b: Coverage filter
`05b_quality_filter.sh`

Reads each Qualimap report and keeps a sample only if it has **both**:
- mean depth **≥ 19X**
- **≥ 90%** of the genome covered at ≥ 10X

The passing samples are written to `high_quality_samples.txt`. **Steps 6–10 only use samples in this list.**

**Output:**
- `results/csv_output/high_quality_samples.txt`
- `results/csv_output/sample_qc_metrics.csv` (depth and breadth of every sample, PASS/FAIL)
- `results/csv_output/low_quality_samples_rejected.csv` (with the reason)

### Step 6a: Lineage and drug resistance with TB-Profiler
`06a_tbprofiler.sh`

Runs TB-Profiler on each high-quality sample, with spoligotyping. Results are collated into summary tables, including the metadata file used by the transmission analysis. Columns in that metadata file are selected by header name, so a change in TB-Profiler's column order cannot put the wrong values in it.

**Output (in `results/tbprofiler_results/`):**
- `reports/results/SAMPLE.results.json` / `.txt` / `.csv`
- `tbprofiler_summary_final.csv`: lineage, drug-resistance type and resistance mutations per sample
- `spoligotype_summary.csv`: binary, octal, family and SIT
- `transmission_dynamics_metadata.csv`: sample, family, main lineage, DR type

### Step 6a2: iTOL annotation datasets
`06a2_generate_itol_files.sh`

Builds annotation files to drop onto the step 10 tree at
[iTOL](https://itol.embl.de): main lineage, sub-lineage, spoligotype family,
SIT, drug-resistance type, and the 43-spacer binary dataset. Sub-lineage,
family and SIT colours are derived from their parent's colour, so related
categories stay visually related. The main-lineage file is created on the
first run if it does not exist, and reused afterwards, so your colours stay
stable between runs.

**Output:** `results/tbprofiler_results/itol/tbprofiler.*.itol.txt`

### Steps 6b and 6c: Mykrobe and tbtAMR
`06b_mykrobe.sh`, `06c_tbtamr.sh`

Two further resistance/lineage callers, run on the high-quality samples, each
collated into a master CSV. Both are optional: if the tool or its environment
is missing, the runner skips the step and says so.

```bash
conda create -y -n mykrobe_env -c bioconda -c conda-forge mykrobe
conda create -y -n tbtamr_env  -c bioconda -c conda-forge tbtamr
```

All of Mykrobe's scratch (temp graphs, skeletons, panel data) is kept under
`results/.scratch/mykrobe`, never in `scripts/`.

tbtAMR runs from reads by default. `TBTAMR_INPUT_MODE=vcf` reuses the step 4
Snippy VCFs, which is faster but often returns everything as susceptible,
because Snippy reports only variant sites and its contig naming may not match
the tbtAMR catalogue; the step warns loudly if every sample comes back
susceptible.

**Output:** `results/mykrobe/master_mykrobe_results.csv`,
`results/tbtamr/master_tbtamr_results.csv`

### Step 6d: Resistance concordance
`06d_resistance_concordance.sh`

Puts the three callers side by side, one row per sample × drug, normalising
their very different formats to R / S / U (with `R(low)` for a Mykrobe
low-confidence call and `S(nr)` for a tbtAMR "not reportable"), and
normalising the mutation notations to `gene:AAposAA` so they can be compared.
It needs at least two callers; with only TB-Profiler it skips.

**Output (in `results/resistance_concordance/`):**
- `resistance_concordance.csv`: sample × drug, every caller's call and
  mutation, the agreement verdict and the consensus
- `discordance_by_drug.csv`: per-drug discordance rate, with the reason split
  into tbtAMR-not-reportable, detection difference, or true conflict

### Step 7: Variant filtering
`07_tb_variant_filter.sh`

1. Creates a BED mask of regions where variant calls are unreliable in *M. tuberculosis* (repetitive, PE/PPE and low-confidence regions; the `farhat_rlc` list from Marin *et al.* 2022), using the chromosome name read from the reference FASTA. If that name does not match the Snippy VCFs, the step stops with an error instead of applying a mask that would match nothing.

1b. Adds the **drug-resistance genes** to that mask (`MASK_DR_GENES=1`, the default). Their coordinates are read from your own `H37Rv.gff` by gene name and `Rv` locus tag, with `DR_GENE_PADDING` (100 bp) added each side for promoter mutations, so they always match the annotation in use rather than a hard-coded position list. The genes masked are listed in `results/masking_regions/drug_resistance_genes.bed`, and any name not found in the GFF is reported.

   Resistance mutations arise independently in unrelated isolates, so leaving them in the alignment adds homoplasy that can pull unrelated MDR isolates together and create false transmission links. Masking them means they are excluded from the consensus (step 8), and therefore from the alignment, the tree and the SNP distances. **Resistance calling is unaffected**: TB-Profiler (step 6) works from the reads, not from the consensus. Set `MASK_DR_GENES=0` to keep them.
2. Rejects samples with fewer than **50** raw variants. Very low counts usually mean a failed sample or a non-MTB sample.
3. Removes variants that fall in the masked regions.

**Output:**
- `results/tb_filtered_vcf/SAMPLE_snps.filtered.vcf`
- `results/masking_regions/Merged_farhat_rlc.bed` (RLC + resistance genes, merged)
- `results/masking_regions/drug_resistance_genes.bed` (what was masked, named)
- `results/csv_output/rejected_by_snp_count.csv`
- `results/csv_output/variant_filter_stats.csv` (variants removed by the mask, per sample)

### Step 7b: Mixed-infection screen
`07b_mixed_infection.sh`

Two *M. tuberculosis* strains in one sample inflate its SNP distance to every
other isolate, which can break a real cluster or create a false one. Kraken2
(step 2b) cannot see this, because both strains are still MTBC.

Runs here because this is the first point where all three inputs exist — the
Snippy VCFs (step 4), the mask (step 7) and the TB-Profiler lineage calls
(step 6) — and the last point before the consensus, alignment, tree and
clusters are built from them.

Two independent signals are combined:

1. **Heterozygous-site fraction.** *M. tuberculosis* is haploid and clonal, so
   a pure sample should have almost no sites where reads carry both alleles.
   Sites are counted from `SAMPLE.raw.vcf`, outside the masked repetitive
   regions (where mapping artefacts pile up), at depth ≥ `MIXED_MIN_DP`, and
   SNVs only. A site is heterozygous when the alternate allele fraction is
   between 0.10 and 0.90.
2. **TB-Profiler lineage calls.** Two different main lineages (`lineage3` plus
   `lineage4`) is the clearest evidence of a mixture; two sub-lineages within
   one main lineage is weaker, so it warns rather than fails.

**Output (in `results/mixed_infection/`):**
- `mixed_infection_summary.csv`: one row per sample — sites used, sites
  excluded by the mask or by depth, heterozygous count and percentage, median
  depth, lineage calls, and PASS / WARN / FAIL with the reason
- `mixed_infection_flagged.csv`: the WARN and FAIL rows only
- `mixed_infection_report.txt`: thresholds used, the distribution across the
  run with percentiles, and the flagged samples in detail
- `mixed_infection_het_distribution.png` / `.pdf`: a histogram of the
  heterozygous fraction with the thresholds marked, and every sample ranked

**Calibrate the thresholds on your own data.** The defaults (WARN at 1%, FAIL
at 2.5%) are literature heuristics, and the right value depends on your depth
and mapping. In a real run the pure samples form one tight low cluster and a
mixed sample sits clearly away from it; the figure is there so you can see
that break and set `MIXED_HET_WARN_PCT` / `MIXED_HET_FAIL_PCT` accordingly.

**What happens to a flagged sample** is controlled by `EXCLUDE_MIXED`:

| Value | Effect |
|-------|--------|
| `0` (default) | Report only. Every high-quality sample continues into steps 8–14. |
| `1` | FAIL samples are dropped from steps 8–14. |
| `2` | FAIL and WARN samples are dropped. |

The step writes `results/csv_output/analysis_samples.txt`, which steps 8, 9
and 12 use; `high_quality_samples.txt` is never modified, so the original QC
decision stays auditable. If an exclusion would leave fewer than two samples,
it is refused and the full list is kept, with a message — this usually means
the thresholds need calibrating, not that every sample is mixed.

A sample whose VCF has no `AO`/`DP` fields cannot be screened, and is warned
about explicitly rather than reported as clean.

### Step 8: Masked consensus genomes
`08_consensus.sh`

Applies each sample's filtered SNPs to the H37Rv sequence and replaces masked regions with `N`. Only SNPs are used, so every consensus is exactly the length of H37Rv (4,411,532 bp) and the genomes line up position by position.

If the mask or a filtered VCF is newer than an existing consensus, that
consensus is rebuilt rather than reused, so a change to the mask takes effect
without deleting anything by hand.

Each consensus is checked against the reference length, and a sample whose
sequence is more than `MAX_N_RATIO_CONSENSUS` (10%) N is moved to
`consensus_fasta/high_N_excluded/` and left out of the alignment. The combined
FASTA is rebuilt from the per-sample files on every run, so re-running does
not append the same samples again.

**Output:**
- `results/consensus_fasta/SAMPLE.fasta`
- `results/consensus_fasta/all_samples_consensus.fasta` (all samples together)
- `results/consensus_fasta/consensus_masked_fraction.tsv` (fraction of `N` per sample)

### Step 9: Multiple sequence alignment
`09_mafft_alignment.sh`

Checks that every consensus genome has the reference length and writes the
alignment. Because step 8 substitutes SNPs into H37Rv, the genomes already
line up position by position, so no realignment is performed by default; this
is exact and avoids MAFFT's memory use on whole bacterial genomes. If the
sequences do differ in length, or `RUN_MAFFT=1` is set, MAFFT runs instead. An
existing alignment covering exactly the same samples is reused.

**Output:** `results/mafft_alignment/mafft_aligned.fasta`

### Step 10: Phylogeny with IQ-TREE
`10_iqtree_phylogeny.sh`

Builds a maximum-likelihood tree with the GTR+F+I+G4 model, 1,000 ultrafast bootstraps and 1,000 SH-aLRT replicates. If `reference_genomes/outgroup.fasta` exists, the tree is rooted on the sequence named in that file. That sequence must also be in the alignment.

**Output:** `results/iqtree_phylogeny/mafft_aligned.treefile` (Newick tree; open in FigTree, iTOL or ggtree), plus `.iqtree` (model and statistics) and `.log`.

### Step 11: MultiQC report
`11_multiqc.sh`

Collects fastp, Qualimap, Snippy, TB-Profiler and IQ-TREE outputs into one interactive HTML report. The report is rebuilt on every run so that it reflects the newest QC files; set `MULTIQC_FORCE=0` to keep an existing report instead.

**Output:** `results/multiqc_report/final_combined_report/multiqc_report.html`

---

## 6b. How a cluster is defined, and what the figures draw

A cluster is a set of isolates joined by <=12 SNPs **directly or through other
isolates** -- the connected components of the <=12-SNP graph:

```python
adj = (dist <= threshold)
_, labels = connected_components(adj, directed=False)
```

Every dendrogram in the pipeline is therefore built with **single linkage**,
because cutting a single-linkage tree at height h gives exactly those
components. This is an identity, not an approximation.

It matters. Under average linkage -- used until v3.6.0 -- an isolate attached
to its cluster through one close link falls outside the average-linkage group,
because average linkage needs the *mean* distance between groups to be under
the threshold. In a 107-isolate Ethiopian cohort that put three isolates
(203_S17, 802_S131, 806_S135) inside the reported clusters but outside the
coloured branches of the figure drawn beside them: the tables said 28 isolates
clustered, the dendrogram coloured 25, and the cluster count was 10 either way,
so a count check did not reveal it.

If you prefer average or complete linkage for a figure of your own, say so in
the caption and do not draw the threshold line on it -- the line implies that
cutting there yields the clusters, which is true only for single linkage.

**Node labels on the tree give the largest pairwise distance among the
isolates below that node**, as `max N SNPs`. Earlier versions printed the
linkage merge height instead, which produced impossible values such as
"4.7 SNPs" -- two genomes differ by a whole number of SNPs -- and understated
a cluster's spread: a trio spanning 16 SNPs was labelled "12.0 SNPs". Every
`max N SNPs` can be checked against `TB_Close_Pairs.csv`.

## 6c. One colour per cluster, in every figure

Clusters are drawn twice by different code: steps 12 and 14 in Python
(`tb_figures.py`), step 13 in R (`phylogeny_visualization.R`). Until v3.6.1
each had its own palette, so seven of ten clusters changed colour between the
transmission figures and the tree figures -- C1 was red in one and blue in the
other. Anyone comparing two figures of the same paper was following a
different colour for the same isolates.

Both now use one list: `CLUSTER_PALETTE` in `tb_figures.py` and `CLUSTER_PAL`
in `phylogeny_visualization.R`, identical entry for entry, with C1 taking the
first colour in both. `--selftest` compares them and fails if they drift.

The R legend is also ordered C1, C2 ... C10 rather than C1, C10, C2: the
script sorted the levels numerically but never made `meta$cluster` a factor,
so ggplot re-sorted them as text.

## 6d. The virulence analysis is one file

`virulence.py` holds what used to be seven modules: the engine, the selection
analysis, both figure sets, the master table, the report and the VFDB
catalogue builder. Step 6f calls it, and nothing else needs to change.

Each of the old modules had its own command line, and those are kept as
sub-commands, because the reason for them has not gone away: redrawing a
figure reads tables already on disk and takes seconds, where re-running the
analysis takes about seventeen minutes, almost all of it the coverage pass.

```
virulence.py run        the full analysis (what step 6f calls)
virulence.py figures    redraw figures 1-2 from the tables
virulence.py objectives redraw figures 3-7 from the tables
virulence.py master     rebuild virulence_MASTER.csv
virulence.py report     rebuild the markdown report
virulence.py vfdb       rebuild the gene catalogue from a local VFDB copy
```

Called with no sub-command it runs the analysis, so anything that invoked the
old `virulence_variants.py` directly still works.

**Two functions collided and both had to survive.** Each module carried its
own Benjamini-Hochberg correction, and they are not interchangeable:

| name | behaviour |
|---|---|
| `bh_fdr` | tolerates `None` p-values and returns `None` for those entries |
| `bh_fdr_no_none` | raises `TypeError` on a `None`, caps explicitly at 1.0 |

Both are correct BH and they agree exactly when no p-value is `None`. Letting
either replace the other would have changed q-values across the virulence
tables without failing anything, so each call site keeps the one it was
written against. `--selftest` checks that they still differ in the right way.

Every other duplicate was identical, or a strict superset that reproduces the
others exactly, and one copy is kept: the colour constants, the codon table,
the complement table (two spellings of the same mapping), `median`, `num` and
`read_csv`.

## 7. Transmission and visualization steps

Three steps turn the variants into transmission results and figures. All of
them take the TB-Profiler output (step 6) as their annotation source, and all
of them skip any annotation that is not in your data rather than failing.

| Step | Script | Needs | Gives |
|------|--------|-------|-------|
| 12 | `12_snp_clustering.sh` | a FASTA alignment + Python | SNP matrix, cluster tables, heatmap, dendrogram |
| 13 | `13_phylogeny_visualization.sh` | the IQ-TREE tree + R/ggtree | annotated tree figures, 3 layouts |
| 14 | `transmission_dynamics.py` | per-isolate consensus FASTAs + Python | transmission network, MST, SNP-distance tree |

### 7.1 Step 12 — SNP clustering and heatmap

Works straight from one FASTA file, so it needs neither the per-sample
consensus files nor `networkx`. It takes, in order of preference:
`mafft_alignment/mafft_aligned.fasta`, then
`consensus_fasta/all_samples_consensus.fasta`, then the `consensus_fasta/`
folder.

```bash
cd ~/TB_project/scripts
bash 12_snp_clustering.sh

# or directly, on any alignment:
python3 snp_clustering.py \
  --fasta ../results/mafft_alignment/mafft_aligned.fasta \
  --annotation ../results/tbprofiler_results/tbprofiler_summary_final.csv \
  --output-dir ../results/snp_clustering --threshold 12
```

| Option | Default | Meaning |
|--------|---------|---------|
| `--fasta`, `-f` | — | Alignment file, or a directory of per-isolate FASTAs |
| `--annotation`, `-a` | step 6 summary | CSV with a Sample column; other columns are matched by name |
| `--threshold`, `-t` | 12 | SNP cut-off that defines a cluster |
| `--probable`, `-p` | 50 | Wider cut-off, used for the close-pairs table |
| `--heatmap-max` | 4 × threshold | Where the colour scale is capped |
| `--samples`, `-s` | none | File listing the sample IDs to include |
| `--label-prefix`, `-l` | none | Text stripped from sample names in figures |

Outputs, in `results/transmission_dynamics/` (shared with step 14 — see
`SNP_CLUSTER_DIR` in `00_config.sh` to separate them again):

| File | Contents |
|------|----------|
| `TB_SNP_Distance_Matrix.csv` | Full pairwise SNP distance matrix |
| `TB_Cluster_Assignments.csv` | One row per isolate: cluster, lineage, DR type |
| `TB_Cluster_Summary.csv` | One row per cluster: size, min/max/median SNPs, composition, members |
| `TB_Close_Pairs.csv` | Every pair within the probable cut-off, with both isolates' annotation |
| `TB_Clustering_Report.txt` | Clustering rate, cluster sizes, isolates with too little comparable sequence |
| `TB_SNP_Heatmap_Clustering.*` | Heatmap of the distance matrix, ordered by hierarchical clustering, with annotation rows and cluster blocks outlined |
| `TB_Clustering_Dendrogram.*` | Single-linkage dendrogram with the threshold marked (see [section 6b](#6b-how-a-cluster-is-defined-and-what-the-figures-draw)) |

The annotation rows are built from whichever of lineage, sub-lineage,
DR type and spoligotype family the summary actually contains. The colour
scale is capped (default 48 SNPs) so that transmission-relevant distances
stay visible instead of being flattened by between-lineage distances.

### 7.2 Step 13 — annotated tree figures

Draws the step 10 tree with ggtree in three layouts: rectangular phylogram,
circular fan, and rectangular cladogram. Cluster rings come from step 12 when
it has been run.

```bash
cd ~/TB_project/scripts
bash 13_phylogeny_visualization.sh
```

If your R with ggtree lives in a conda environment, set `ENV_PHYLOVIZ` in
`00_config.sh` to its name; otherwise the system `Rscript` is used. To create
one:

```bash
conda create -n phyloviz_env -c conda-forge -c bioconda \
  r-base r-ggplot2 r-dplyr r-ggnewscale r-ape r-phangorn r-svglite \
  bioconductor-ggtree bioconductor-treeio
```

Nothing in the figure is required. The tree is drawn even with no metadata,
no clusters, no outgroup and no branch-support values; each annotation is
added only when the data for it is present, and each of the three figures is
built independently, so one failing cannot stop the others. Rooting uses the
outgroup if it is a tip in the tree, otherwise midpoint rooting, otherwise
the tree as IQ-TREE wrote it. Branch-support dots handle both IQ-TREE's
`SH-aLRT/UFboot` labels and a single support value per node.

Outputs, in `results/phylogeny_visualization/`:
`tb_phylogeny_rectangular.*`, `tb_phylogeny_circular.*`,
`tb_phylogeny_rectangular_cladogram.*`, and `tree_tip_annotation.csv`, which
lists what each tip was annotated with so you can check the join.

### 7.3 Step 14 — transmission network figures

`transmission_dynamics.py` runs after the main pipeline. It uses the consensus genomes (step 8) and the TB-Profiler metadata (step 6).

#### What it does

1. Combines all per-sample consensus FASTAs.
2. Calculates the pairwise SNP distance between every pair of isolates. Positions that are `N` in either genome are ignored.
3. Groups isolates into **clusters**: isolates linked by ≤ `--recent` SNPs, directly or through other isolates, form one cluster.
4. Draws three figures, each saved as PDF, PNG, SVG and EPS.

#### Running it

The runner executes it as step 12 when `transmission_env` exists. To run it
on its own:

```bash
conda activate transmission_env
cd ~/TB_project/scripts
python3 transmission_dynamics.py --recent 12 --probable 50
```

Distances are computed with numpy over the variable sites only, which gives
the same numbers as a full genome-by-genome comparison in a fraction of the
time.

| Option | Default | Meaning |
|--------|---------|---------|
| `--recent`, `-r` | 12 | SNP cut-off for recent transmission (defines clusters) |
| `--probable`, `-p` | 50 | SNP cut-off for probable / older links (drawn dashed) |
| `--label-prefix`, `-l` | none | Text removed from the start of sample names on figures (e.g. `SRR`) |
| `--output-dir`, `-o` | `results/transmission_dynamics` | Where results are written |
| `--consensus-dir`, `-c` | `results/consensus_fasta` | Per-isolate consensus genomes |
| `--metadata`, `-m` | step 6's metadata CSV | Lineage and resistance per isolate |
| `--samples`, `-s` | none | Restrict the analysis to the IDs in a file |

Commonly used cut-offs in the literature are ≤ 5 SNPs and ≤ 12 SNPs for recent transmission. Choose the one that fits your study design and state it in your methods.

The default paths match what the pipeline writes, so no editing is needed.

#### Outputs

| File | Contents |
|------|----------|
| `TB_SNP_Distance_Matrix.csv` | Full pairwise SNP distance matrix |
| `TB_Cluster_Summary.csv` | One row per cluster: size, min/max/median SNP distance, members |
| `TB_Clustered_Isolates_Only.csv` | Each clustered isolate and its cluster ID |
| `TB_Transmission_Network_Final.*` | Figure 1: one panel per cluster, edges labelled with SNP distance, nodes coloured by drug-resistance type |
| `TB_All_<N>_Isolates_Overview.*` | Figure 2: minimum spanning tree of all isolates, with clusters highlighted |
| `TB_Phylogenetic_Tree_Overview.*` | Figure 3: SNP-distance tree (UPGMA) with resistance, lineage and cluster beside each isolate |

Figure 3 is a distance-based tree for display. Use the IQ-TREE tree from step 10 for phylogenetic inference.

---

### Step 15: Sample reports
`15_sample_report.sh`

The final step. One self-contained HTML page per sample, bringing together the
coverage-gate verdict, the species screen, the mixed-infection screen, the
lineage and resistance calls with cross-caller concordance, and any
heteroresistance — plus an `index.html` listing every sample with its status.

Reports are published under a date-stamped folder, so a later run never
overwrites an earlier one:

```
results/sample_reports/sample_reports_<YYYYMMDD>/
├── index.html
├── pdf_bootstrap.log
└── <sample>/<sample>_report.html   (+ _report.pdf when weasyprint works)
```

Every input is optional: a missing table leaves its section marked "not
available" rather than failing. PDF rendering is a soft bootstrap — conda,
then pip, then apt for the Pango/HarfBuzz libraries — with every attempt
logged to `pdf_bootstrap.log`; a failed install only skips the PDF. The step
always exits 0, so reporting can never block a run.

Set `REPORT_DATE` to override the folder stamp, `REPORT_PDF=0` for HTML only.

## 8. Output files

```
results/
├── kraken2_screen/           # species screen: combined CSV, summary, reports
├── mixed_infection/          # mixed-strain screen: summary, report, figure
├── csv_output/               # read statistics, QC tables, sample lists
├── fastp_trimmed/            # trimmed reads + fastp reports
├── snippy_variants/          # per-sample BAM, VCF
├── qualimap_qc/              # per-sample coverage reports
├── tbprofiler_results/       # drug resistance, lineage, spoligotype
├── masking_regions/          # BED mask
├── tb_filtered_vcf/          # masked VCFs
├── consensus_fasta/          # per-sample consensus genomes (+ high_N_excluded/)
├── mafft_alignment/          # alignment
├── iqtree_phylogeny/         # ML tree
├── multiqc_report/           # combined HTML report
├── mykrobe/                  # Mykrobe calls + master CSV (step 6b)
├── tbtamr/                   # tbtAMR calls + master CSV (step 6c)
├── resistance_concordance/   # three-caller agreement (step 6d)
├── sample_reports/           # per-sample HTML/PDF reports (step 15)
├── dr_gene_coverage/         # per-gene depth and breadth (step 6e)
├── virulence/                # virulence variants, figures, report (step 6f)
├── sample_flow/              # CONSORT funnel + workflow graph (step 16)
├── phylogeny_visualization/  # annotated tree figures (step 13)
├── failed_samples/           # output kept from failed samples
└── transmission_dynamics/    # SNP matrix, cluster tables, heatmap,
                              #   dendrogram (step 12) and network
                              #   figures (step 14) — one directory
logs/                         # one log file per run, plus per-step logs
```

**Start with these:**

| Question | File |
|----------|------|
| Is each sample really MTBC? | `kraken2_screen/kraken2_summary.csv` |
| Is any sample a mixture of two strains? | `mixed_infection/mixed_infection_summary.csv` |
| Which samples passed QC? | `csv_output/sample_qc_metrics.csv` |
| Drug resistance and lineage per sample | `tbprofiler_results/tbprofiler_summary_final.csv` |
| Overall quality at a glance | `multiqc_report/final_combined_report/multiqc_report.html` |
| Phylogenetic tree | `iqtree_phylogeny/mafft_aligned.treefile` |
| Transmission clusters | `transmission_dynamics/TB_Cluster_Summary.csv` |
| SNP heatmap | `transmission_dynamics/TB_SNP_Heatmap_Clustering.pdf` |
| Is the threshold well chosen? | `transmission_dynamics/TB_Cluster_Threshold_Sensitivity.csv` |
| Do clusters match the tree? | `phylogeny_visualization/cluster_monophyly.csv` |
| Annotated tree figures | `phylogeny_visualization/tb_phylogeny_circular.pdf` |
| One page per sample | `sample_reports/sample_reports_<date>/index.html` |
| Do the three callers agree? | `resistance_concordance/discordance_by_drug.csv` |

---

## 9. Configuration and thresholds

Most settings are in `00_config.sh`:

| Setting | Variable | Default |
|---------|----------|---------|
| fastp minimum base quality | `MIN_QUAL` | 20 |
| fastp minimum read length | `MIN_LEN` | 50 |
| Snippy minimum depth | `SNIPPY_MINCOV` | 10 |
| Snippy minimum variant quality | `SNIPPY_MINQUAL` | 30 |
| CPU threads | `THREADS` | all available cores |
| Conda environment names | `ENV_*` | see file |

All thresholds now live in `00_config.sh`, and the value there is the value
applied:

| Setting | Variable | Default |
|---------|----------|---------|
| Minimum mean depth | `MIN_MEAN_COVERAGE` | 19X |
| Minimum breadth at ≥ 10X | `MIN_10X_BREADTH` | 0.90 |
| Minimum raw variants per sample | `MIN_RAW_SNPS` | 50 |
| Mask resistance genes from tree/distances | `MASK_DR_GENES` | 1 |
| Heterozygous % that warns of a mixture | `MIXED_HET_WARN_PCT` | 1.0 |
| Heterozygous % that fails a sample | `MIXED_HET_FAIL_PCT` | 2.5 |
| Minimum depth for a site to be counted | `MIXED_MIN_DP` | 10 |
| Drop mixed samples from steps 8–14 | `EXCLUDE_MIXED` | 0 (report only) |
| tbtAMR input | `TBTAMR_INPUT_MODE` | reads |
| Compare drugs not covered by all callers | `DRUGS_ALL` | 0 |
| Report folder stamp | `REPORT_DATE` | today, YYYYMMDD |
| Try to render PDFs | `REPORT_PDF` | 1 |
| Include rejected samples in MultiQC | `MULTIQC_ALL` | 0 |
| Include rejected samples in the reports | `REPORT_ALL` | 0 |
| Padding each side of a resistance gene | `DR_GENE_PADDING` | 100 bp |
| Kraken2 database | `KRAKEN2_DB` | `/home/betselotz/databases/kraken2` |
| MTBC % below which a sample FAILs | `KRAKEN_FAIL_MTBC_PCT` | 80 |
| Reads below which the species % is not judged | `KRAKEN_MIN_READS` | 10000 |
| MTBC % below which a sample WARNs | `KRAKEN_WARN_MTBC_PCT` | 90 |
| Maximum N fraction in a consensus | `MAX_N_RATIO_CONSENSUS` | 0.10 |
| Recent / probable transmission | `SNP_RECENT` / `SNP_PROBABLE` | 12 / 50 SNPs |

Run-time behaviour:

| Setting | Variable | Default |
|---------|----------|---------|
| Scratch space for temporary files | `SCRATCH_DIR` | `results/.scratch` |
| Conda env holding R + ggtree | `ENV_PHYLOVIZ` | `phyloviz_env` |
| Prefix stripped from names in figures | `LABEL_PREFIX` | (none) |
| Per-sample fastp time limit | `FASTP_TIMEOUT` | 6h |
| Stop a tool idle for this long | `FASTP_STALL_MIN` | 20 (minutes; 0 = off) |
| Progress line interval | `HEARTBEAT_SEC` | 60 (seconds) |
| Check raw `.gz` integrity | `CHECK_GZIP` | 1 |
| Force a real MAFFT run | `RUN_MAFFT` | 0 |
| IQ-TREE on variable sites only | `IQTREE_SNP_ONLY` | 1 |
| Write the SNP-only alignment | `MAKE_SNP_ALIGNMENT` | 1 |
| Accept bare `SAMPLE.fastq.gz` as single-end | `INCLUDE_SINGLE_END` | 1 |
| IQ-TREE bootstrap replicates | `IQTREE_BOOTSTRAP` | 1000 |

`RUN_MAFFT`, `IQTREE_BOOTSTRAP`, `MULTIQC_ALL` and `REPORT_ALL` are read by
their own step scripts rather than declared in `00_config.sh`, so they are set
on the command line or exported, not by editing the config file. The defaults
above are the ones those scripts apply.

Any of these can be set for a single run:

```bash
SCRATCH_DIR=$HOME/tbg_scratch FASTP_STALL_MIN=30 bash TB-Genomica_pipeline.sh
```

---

## 9b. Which samples each step uses

Everything after step 5b runs on the samples that passed the coverage filter,
and nothing else.

| Steps | Sample list used |
|-------|------------------|
| 1–5 | every sample found in `raw_reads/` |
| 5b | writes `csv_output/high_quality_samples.txt` |
| 6a, 6a2, 6b, 6c, 6d, 7, 7b | `high_quality_samples.txt` |
| 6a collation | filtered to the list, so results left by an earlier run whose sample has since failed QC are dropped |
| 7b | writes `csv_output/analysis_samples.txt` |
| 8, 9, 11, 12, 14, 15 | `analysis_samples.txt`, falling back to the high-quality list |
| 10, 13 | whatever is in the alignment and the tree |


### 9f. Resistance-gene coverage (step 6e)

Mean genome depth says nothing about whether `rpoB` or `pncA` specifically had
reads. A *susceptible* call in a gene with no coverage is absence of data, not
evidence of susceptibility. Step 6e measures every region in
`$DR_REGIONS_BED` (default `reference_genomes/tb_dr_regions.bed`) in every
analysis sample, using `samtools depth -a -b`.

| Output | Contents |
|---|---|
| `dr_gene_coverage_long.csv` | one row per sample x gene: mean, median, min depth, breadth at 1/10/20/30x, bases at 0x, verdict |
| `dr_gene_mean_depth_matrix.csv` | samples x genes, mean depth |
| `dr_gene_breadth10x_matrix.csv` | samples x genes, % of gene at >= 10x |
| `dr_gene_summary_by_gene.csv` | per gene across samples: median breadth, counts adequate/partial/poor |
| `dr_gene_coverage_flagged.csv` | every sample x gene below threshold, with the drug(s) it affects |
| `dr_calls_on_low_coverage.csv` | **resistance calls that rest on inadequately covered genes** |
| `tb_dr_coverage_mqc.csv` | MultiQC table |

Verdicts: `ADEQUATE` when at least `DR_COV_MIN_BREADTH` (0.95) of the gene sits
at `DR_COV_MIN_DEPTH` (10x) or more, `PARTIAL` down to 50%, `POOR` below that.

`dr_calls_on_low_coverage.csv` is the one to read before reporting anything: it
joins the concordance table to the coverage table and lists each call whose gene
was not adequately covered, marking susceptible calls as unsupported. The step
runs after 6d so that join is populated on the first pass.

Per-sample reports gain a "Resistance-gene coverage" section listing the genes
below threshold for that sample, immediately under its drug-by-drug calls.

The step aborts if the BED's chromosome name does not match the reference, since
coverage would otherwise come back as zero everywhere.

### 9e. SNP-only alignment and outgroup rooting

Step 9 writes **both** alignments:

| File | Contents |
|---|---|
| `mafft_aligned.fasta` | whole genome, used by SNP clustering and transmission |
| `snp_alignment.fasta` | variable sites only, used by the tree |
| `snp_alignment.fasta.constant_sites` | A,C,G,T counts of invariant sites |
| `snp_alignment.fasta.positions` | reference coordinate of each kept column |

Step 10 runs on the SNP alignment with `-fconst` rather than `+ASC`. Both correct
for the missing constant sites, but `+ASC` only knows they are absent, while
`-fconst` tells IQ-TREE exactly how many there were — so branch lengths stay on
a per-genome scale instead of being inflated.

`SNP_MAX_MISSING` drops columns above a given fraction of N/gap (default 1.0,
keep everything). `MAKE_SNP_ALIGNMENT=0` or `IQTREE_SNP_ONLY=0` reverts to the
whole-genome tree.

**Outgroup (step 8b).** H37Rv is lineage 4, so in an L3/L4 dataset it is the
reference, not an outgroup — rooting on it puts the root inside the ingroup. The
usual MTBC outgroup is *M. canettii*:

```bash
datasets download genome accession GCF_000253375.1      # M. canettii CIPT 140010059
OUTGROUP_CONTIGS=/path/to/M_canettii.fna bash 08b_outgroup_consensus.sh
```

Step 8b maps the assembly to H37Rv with `snippy --ctgs`, applies the same mask as
step 8, and writes a consensus of identical length. Step 9 adds it as one more
taxon; step 10 passes `-o`. Without an outgroup the tree is unrooted and step 13
midpoint-roots it for display only.

The outgroup is deliberately kept out of the SNP distance matrix, clustering and
transmission figures, which restrict themselves to `analysis_samples.txt`.

### 9d. Three-caller comparison (step 6d)

`DRUGS_ALL=1` (now the default) compares **every** drug any caller reports and
writes `NA` where a caller does not test that drug. Outputs in
`results/resistance_concordance/`:

| File | Shape |
|---|---|
| `tool_comparison_master.csv` | **one row per sample** — lineage from each caller, lineage agreement, then every drug x every caller, plus consensus, agreement and mutations |
| `resistance_concordance.csv` | one row per sample x drug (the detailed view) |
| `discordance_by_drug.csv` | per-drug discordance rates |
| `tb_tool_comparison_mqc.csv` | MultiQC custom content, picked up by step 11 |

Agreement codes: `FULL_AGREE`, `PARTIAL`, `DISCORDANT`, `SINGLE_TOOL` (only one
caller tests that drug), `NO_CALL`. Lineage comparison uses the main lineage, so
TB-Profiler's `lineage4` and Mykrobe's `lineage4.3.4.2` count as agreeing.

Steps 6b and 6c now print a per-sample line like step 6a's, and 6d ends with a
lineage and resistance tally for a quick scan.

### 9c. Which reads the resistance callers get

`CALLER_READS` in `00_config.sh` sets all three at once (`raw` by default);
`TBPROFILER_READS`, `MYKROBE_READS` and `TBTAMR_READS` override it individually.

| Step | `raw` | `trimmed` |
|---|---|---|
| 6a TB-Profiler | `raw_reads/`, trimmed by its own Trimmomatic | fastp output + `--no_trim` |
| 6b Mykrobe | `raw_reads/`, never trimmed (no trim step in Mykrobe) | fastp output |
| 6c tbtAMR | `raw_reads/`, never trimmed (mutAMR = bwa-mem + freebayes) | fastp output |

TB-Profiler trims with Trimmomatic unless `--no_trim` is passed, so `trimmed`
without that flag would trim twice; the step now sets the flag automatically and
warns if the installed build does not support it.

`analysis_samples.txt` equals the high-quality list unless `EXCLUDE_MIXED` is
set, in which case the mixed-infection screen removes the samples it flagged.
`high_quality_samples.txt` is never modified, so the original QC decision
stays auditable.

Two steps can be told to include the rejected samples anyway, because
sometimes that is what you want when reviewing a bad run:

```bash
MULTIQC_ALL=1 bash 11_multiqc.sh      # QC report covering every sample
REPORT_ALL=1  bash 15_sample_report.sh # a page for each rejected sample too
```

## 10. Resuming and re-running

Every step checks for existing output and skips samples already done. Completed samples are marked with a `.done` file, and output left behind by an interrupted run is detected and redone rather than trusted. If a run stops (power cut, closed terminal), start it again with the same command and it continues where it stopped.

To **redo** a step for one sample, delete that sample's output, for example:

```bash
rm -rf ../results/snippy_variants/SAMPLE
bash 04_snippy.sh
```

To **add new samples**, put their FASTQ files in `raw_reads/` and run the pipeline again. Only the new samples are processed in steps 1–8. Steps 9 and 10 compare their recorded sample list against the current one and rebuild the alignment and tree only when it has changed.

The CSV summaries in steps 1 and 3 are appended to, not overwritten. Step 5b rewrites its tables on every run.

---

## 11. Troubleshooting

| Problem | Likely cause | Fix |
|---------|--------------|-----|
| `❌ Missing reference file` | H37Rv files missing or named differently | Check [section 4.2](#42-reference-genome) |
| `❌ Conda env not found: X` | Environment not created, or a different name | Create it ([section 3.3](#33-create-the-conda-environments)) or edit `ENV_*` in `00_config.sh` |
| `No fastq files found` | Files not in `raw_reads/`, or not `.fastq.gz` | Check location and names ([section 4.3](#43-read-files)) |
| Sample missing after step 4 | Single-end library and an old snippy | Needs a snippy with `--se`; the log names the sample |
| Few or no samples pass step 5b | Low sequencing depth, or contamination | Check `sample_qc_metrics.csv` and the Qualimap reports |
| Sample rejected in step 7 | Fewer than 50 variants vs H37Rv | Check for contamination or a failed library; may not be MTB |
| High `N` fraction in step 8 | Low coverage or mask not matching | Check `consensus_masked_fraction.tsv` and the FASTA header (section 4.2) |
| MAFFT very slow or killed | Whole-genome alignment uses a lot of memory and time | Run on a machine with more RAM; see note in step 9 |
| TB-Profiler fails on first run | Database not downloaded | `conda activate tbprofiler_env && tb-profiler update_tbdb` |
| `Could not resolve host` | No internet / DNS | Check network; needed for installation and TB-Profiler database |
| A step appears to hang | Project on a slow NTFS/USB disk | Progress lines show the I/O; set `SCRATCH_DIR` to a local disk |
| `⛔ No disk activity for 20 min` | The tool really is stuck | The sample is logged and skipped; check its log under `logs/` |
| `❌ chromosome name mismatch` | FASTA header and VCFs disagree | Make them agree (section 4.2), then re-run steps 4 and 7 |
| `Corrupt or truncated input` | The `.fastq.gz` is incomplete | Copy that file again from the source |
| Step 12: `Sequences have unequal lengths` | Input is not an alignment | Use the step 9 output, or re-run step 8 |
| Step 12: `Duplicate sample IDs` | Old combined FASTA with repeats | Delete `consensus_fasta/all_samples_consensus.fasta` and re-run step 8 |
| Step 13: `missing R package(s)` | ggtree not in the active R | Create `phyloviz_env` (section 3.3) and set `ENV_PHYLOVIZ` |
| Step 13: tree drawn with no colours | Sample IDs don't match the tree tips | Check `phylogeny_visualization/tree_tip_annotation.csv` |
| Step 2b: `database not found` | `KRAKEN2_DB` path wrong | Point it at the folder holding `hash.k2d`, `taxo.k2d`, `opts.k2d` |
| Step 2b: killed, or the machine freezes | Database larger than free RAM | Set `KRAKEN2_MEMORY_MAPPING=1` |
| Step 7b: every sample warns `no AO/DP fields` | Snippy VCF lacks freebayes INFO | Check `SAMPLE.raw.vcf` exists in each Snippy folder |
| Step 7b: most samples flagged | Thresholds not calibrated for this run | Look at the figure and set `MIXED_HET_*_PCT` at the natural break |
| Step 6c: every sample susceptible | `TBTAMR_INPUT_MODE=vcf` with a Snippy VCF | Set it back to `reads`, delete `results/tbtamr/<sample>/`, re-run |
| Step 15: no PDFs | weasyprint or its Pango libs missing | See `pdf_bootstrap.log`; the HTML is unaffected |
| Step 7: `No drug-resistance gene matched` | GFF has no `gene=`/`Name=`/`locus_tag=` | Use the NCBI GFF3 for NC_000962.3, or set `MASK_DR_GENES=0` |

Every run writes a complete log to `logs/`. When reporting a problem, include the relevant part of the log.

---

## 12. Notes on behaviour

The issues listed in earlier versions of this README have been fixed. What
follows is what to expect from the current scripts.

1. **Every step keeps going after a failed sample.** A sample that fails is
   logged and skipped; the step reports how many succeeded, were skipped and
   failed. Per-sample failures are recorded in `results/csv_output/`:
   `fastp_zero_reads_dropped.csv`, `snippy_failed_samples.csv`,
   `qualimap_failed_samples.csv`, `tbprofiler_failed_samples.csv`,
   `rejected_by_snp_count.csv`, `consensus_failed_samples.csv`.

2. **Stuck tools are stopped, not waited on forever.** While a long tool runs,
   a progress line is printed every minute. If the process does no disk I/O
   for `FASTP_STALL_MIN` minutes (20 by default), it is stopped, logged and
   the step moves to the next sample. Set `FASTP_STALL_MIN=0` to switch this
   off.

3. **Resume never trusts a partial file.** Tools write into `SCRATCH_DIR` and
   the results are moved into place only on success, with a `.done` marker per
   sample. Output from an interrupted earlier run is detected and redone.

4. **Step 9 does not realign by default.** The step 8 consensus genomes are
   substituted into H37Rv, so they are already the reference length and match
   position by position. Step 9 verifies this and writes the alignment
   directly, which is both faster and exact. Run `RUN_MAFFT=1 bash
   09_mafft_alignment.sh` to force a real MAFFT run.

5. **Masking is verified, not assumed.** Step 7 builds the BED mask with the
   chromosome name taken from the reference FASTA, and stops with an error if
   that name does not match the Snippy VCFs. `results/csv_output/variant_filter_stats.csv`
   records how many variants the mask removed per sample.

6. **A slow or NTFS disk is the usual cause of "nothing is happening".** The
   runner warns when the project sits on an NTFS/fuse mount. Writing results
   there is slow, so point the scratch space at a local disk:

   ```bash
   SCRATCH_DIR=$HOME/tbg_scratch bash TB-Genomica_pipeline.sh
   ```

## 13. Tools and citations

If you use this pipeline, please cite the tools it relies on:

| Tool | Reference |
|------|-----------|
| fastp | Chen S. *et al.* (2018) *Bioinformatics* 34:i884–i890 |
| Snippy | Seemann T. https://github.com/tseemann/snippy |
| Qualimap 2 | Okonechnikov K. *et al.* (2016) *Bioinformatics* 32:292–294 |
| TB-Profiler | Phelan J.E. *et al.* (2019) *Genome Medicine* 11:41 |
| tb_variant_filter / RLC regions | van Heusden P. https://github.com/COMBAT-TB/tb_variant_filter; Marin M. *et al.* (2022) *Bioinformatics* 38:1781–1787 |
| BCFtools | Danecek P. *et al.* (2021) *GigaScience* 10:giab008 |
| MAFFT | Katoh K. & Standley D.M. (2013) *Mol. Biol. Evol.* 30:772–780 |
| IQ-TREE | Minh B.Q. *et al.* (2020) *Mol. Biol. Evol.* 37:1530–1534 |
| MultiQC | Ewels P. *et al.* (2016) *Bioinformatics* 32:3047–3048 |
| SeqKit | Shen W. *et al.* (2016) *PLoS ONE* 11:e0163962 |
| Kraken 2 | Wood D.E. *et al.* (2019) *Genome Biology* 20:257 |
| Mykrobe | Hunt M. *et al.* (2019) *Wellcome Open Res.* 4:191 |
| tbtAMR / mutAMR | Sherry N.L. *et al.* https://github.com/MDU-PHL/tbtamr |
| ggtree | Yu G. *et al.* (2017) *Methods Ecol. Evol.* 8:28–36 |

---

## 14. Contact

**Betselot Zerihun**
Ethiopian Public Health Institute (EPHI), Addis Ababa, Ethiopia

Questions, bugs and suggestions: please open an issue at
https://github.com/EPHI-Bioinformatics/TB-Genomica-bash/issues

## Version history

Entries are in release order, oldest first.

**On module names before v3.7.0.** Entries below that version refer to
`virulence_variants.py`, `virulence_selection.py`, `virulence_figures.py`,
`virulence_objectives.py`, `virulence_master.py`, `virulence_report.py` and
`virulence_genes_from_vfdb.py`. Those seven files no longer exist: v3.7.0
merged them into `virulence.py`, where each is reachable as a sub-command. The
entries are left as they were written, since they describe the version they
belong to.

## v1.14.0

Corrections found by reviewing the v1.13.1 run.

- **Step 7b: heteroresistance could never be found.** Step 7 merges the
  resistance genes into the tree mask (773 RLC + 59 DR = 812 regions), and
  step 7b discarded masked sites before collecting heteroresistance records.
  Every resistance gene was therefore excluded from the one search that is
  specifically about resistance genes, which is why the run reported
  `0 site(s) in 0 sample(s)` while the TB-Profiler-derived table still
  reported 42 sub-clonal mutations in 15 samples. The two numbers came from
  different sources; only the VCF-derived one was broken. Sites inside a
  resistance gene are now measured even when masked, and are kept out of the
  genome-wide fraction so the mixed-infection metric is unchanged.
- **Step 7b: a minor-allele read floor (`--min-alt-reads`, default 5).** At
  300-1000x, an allele fraction of 0.10 is reachable with one or two
  erroneous reads, so the fraction alone was counting sequencing noise.
- **Step 7b: cohort-relative outlier score.** `Het_robust_z` and
  `Cohort_outlier` (median + 3 x MAD) are reported next to the fixed
  threshold, so a cohort that sits entirely above the threshold is visible
  as a mis-set threshold rather than 106 mixed infections.
- **Step 6e measured the wrong samples.** It read `analysis_samples.txt`,
  which step 7b only writes later in the same run, so it used the previous
  run's list: 104 samples instead of 107. It now reads the quality-filter
  list directly.
- **Step 11 reported `MultiQC failed (exit 0)`.** `--title` makes MultiQC
  derive the output file name from the title, so the report was written as
  `TB-Genomica_QC_..._multiqc_report.html` while the check looked for
  `multiqc_report.html`. The name is now pinned with `--filename`, a report
  under any name is accepted, MultiQC's output is kept in
  `multiqc_run.log`, and the failure message distinguishes a non-zero exit
  from a missing report.
- **Step list removal is now an exact match.** `${STEPS[@]/$_key}` was a
  substring replacement: removing `6a` would have turned `6a2` into `2`.

## v1.14.1

- **`have_env` missed environments that conda lists by path.** `conda info
  --envs` prints a named environment as "name  path", but one created with
  `--prefix`, or living outside the configured envs dirs, is listed with an
  EMPTY name column -- only its path. Matching column 1 alone therefore
  reported a working environment as absent, which is why steps 6b and 6c
  were skipped in the v1.13.1 run even though Mykrobe had produced results
  for 107 samples. Detection now matches the name, any listed path's
  basename, or the environment directory itself.
- The skip message now names the environment and binary it looked for.

## v1.15.0

- **`--steps` now exists.** The script had no argument parsing at all, so
  `--steps 7b,6e,11,15` was accepted by bash and ignored: the full pipeline
  ran from step 1 and only the `.done` markers decided what was actually
  carried out. Added `--steps`, `--list-steps`, `--force` and `--help`.
  Steps run in the order given, an unknown key is rejected with the valid
  list, and an unknown option now exits 2 instead of being swallowed.
- **A step named in `--steps` runs even if stage 2 did not detect its tool.**
  The stage-2 probe only guesses; the step's own script reports a missing
  tool far more precisely. This is deliberate: it turns a silent skip into a
  real error message.

## v1.16.0

Step 14 (transmission network figures) now works. It had never run.

- **`14_transmission_dynamics.sh` did not exist.** Step 14 was registered in
  STEP_NAMES but had no entry in STEP_FUNCS and no script, so even with its
  environment present it would have failed with "script missing". Written,
  modelled on step 12: same sample restriction, same annotation source, and
  the same fallback to the current Python when `transmission_env` is absent,
  with an explicit install command naming networkx.
- **`transmission_dynamics.py` demanded a column named exactly `Sample`.**
  TB-Profiler's collated summary names it `sample`, so step 14 would have
  crashed with a KeyError on real data. The column is now resolved the way
  step 12 does it (sample / sample_id / isolate / id, case-insensitive), and
  a missing column leaves nodes unannotated instead of aborting.
- **Steps 13 and 14 used the single-condition env probe.** That is the same
  check that hid Mykrobe and tbtAMR: it matched only column 1 of
  `conda info --envs`, with no path fallback, unlike the required-env check
  which had one. Both now use `have_env`.
- `transmission_dynamics.py` accepts `.fa` and `.fna` as well as `.fasta`.
- Fixed `-o` precedence in step 14's consensus count, and excluded
  `all_samples_consensus.*` from it.

Verified end to end on seven synthetic genomes carrying two planted clusters
and one 400-SNP singleton: both clusters recovered, the singleton correctly
left unclustered, and the network figure rendered.

## v1.17.0

- **`FAILED_LOG` was referenced but never defined in steps 6c and 6e.** Under
  `set -u` the first per-sample failure aborted the entire step instead of
  recording the sample and continuing. In the 22 Dec run this cost 67 of 107
  tbtAMR samples: 39 had completed successfully over 3.5 hours when
  `601_S85` hit a tbtAMR internal error, and the step died on the very line
  meant to record it. Both steps now define the log as step 6a does
  (`csv_output/tbtamr_failed_samples.csv`,
  `csv_output/dr_gene_coverage_failed_samples.csv`) and carry on.
  Step 6e had the same latent bug and survived only because no sample failed.
- Audited every step script for the same class of defect — a capitalised
  variable read but never assigned and not `:-` guarded. Only these two and
  one cosmetic case in 00_config.sh (`SCRIPT_DIR`, now guarded) existed.

## v1.18.0

- **Step 7b: Status is now decided cohort-relatively.** The fixed 2.5%
  threshold is cohort-blind, and on the 22 Dec run it marked 80 of 107
  samples FAIL at a cohort median of 3.6% — a mis-set threshold, not 80
  mixed infections. That verdict propagated into the sample reports,
  MultiQC and `EXCLUDE_MIXED`. Status now comes from the robust z score
  (median + MAD): FAIL at z>=3, WARN at z>=2 or when a second main lineage
  is called, PASS otherwise. On the real distribution this gives 9 FAIL,
  2 WARN, 96 PASS, and 6 of the 9 are independently corroborated by
  TB-Profiler calling two lineages or two sublineages.
  - `MIXED_CRITERION=threshold` restores the old behaviour;
    `=outlier` forces the new one; the default `auto` uses the cohort
    measure when there are >=20 samples and a non-zero MAD, and falls back
    to the fixed threshold otherwise, so small runs still work.
  - The threshold verdict is kept in a new `Status_fixed_threshold` column,
    so nothing is lost and runs remain comparable.
  - A second main lineage never downgrades a sample to PASS: it is
    independent evidence of mixture.
- **Per-step locking.** Two pipeline copies competing for the same step
  corrupt each other's scratch directories and `.done` markers, which
  happened earlier in this project. Each step now takes an advisory
  `flock` in `results/.locks/`; a second run skips that step and says so.
  The lock is held by an open file descriptor, so a killed run releases it
  rather than leaving a stale lock. Without `flock` on the system the
  pipeline says so once and runs unguarded.

## v1.19.0

- **tbtAMR failures on large samples were a `/tmp` capacity problem.** mutAMR
  builds two piped `samtools sort -@ <threads> -m 571M -T /tmp` in one
  command, so it needs roughly `2 x threads x 571 MB` of temp space — about
  15.6 GB at 14 threads. On a large sample that overruns `/tmp`:

      samtools sort: failed writing to "/tmp/samtools.*.tmp.0000.bam"
      [bam_mating_core] ERROR: Couldn't read header

  No BAM is produced, mutAMR hands tbtAMR a `None` VCF path, and the error
  that surfaces is an unrelated `TypeError` three frames downstream. `/tmp`
  is hardcoded by mutAMR, so `TMPDIR` cannot redirect it; the thread count
  is the only lever.
- Step 6c now retries once at fewer threads when the log shows that
  signature, so samples that already succeed keep the full thread count and
  only the failures pay the cost. `TBTAMR_THREADS` sets the first attempt
  (default `$THREADS`), `TBTAMR_RETRY_THREADS` the retry (default 4 when
  threads >= 8), and `TBTAMR_RETRY_THREADS=0` disables it.

## v1.20.0

- **Race condition in `have_env` (present since v1.14.1).** It ended in
  `... | while read ...; done | grep -qx "$want"`. `grep -q` exits on its
  first match, the upstream writer then takes SIGPIPE and exits 141, and
  under `set -o pipefail` the pipeline's status becomes 141 — so a
  *successful* match could be reported as "not found", depending on which
  side of the pipe finished first. It surfaced while rendering the new
  stage-2 output: in one pass `fastp_env` read as MISSING while
  `tbprofiler_env`, in the same list, read as OK. Rewritten without the
  pipeline, using a here-string; verified deterministic over 1000 lookups
  under `pipefail`, with a non-existent env still correctly rejected.
- **Optional tools are now checked in the same format as the required ones**,
  under an "Optional tools" heading, each line naming the step it governs
  and the exact command to install what is missing. `check_env` also uses
  `have_env` now, so the required and optional checks can no longer disagree
  about the same conda installation.
- Step 14 falls back to the current Python when `transmission_env` is absent,
  so stage 2 now probes for `networkx` and reports that fallback explicitly
  instead of declaring the step skipped.

## v1.20.1

- **The optional checks now probe what the step actually needs.** v1.20.0
  reported `Rscript... ✅ on PATH → step 13 will run` on a machine where
  step 13 then died with `missing R package(s): ggtree, treeio`. A binary on
  PATH is not evidence the step works. `check_env_optional` takes an optional
  probe command: step 13 runs `library(ggtree); library(treeio)` and step 14
  imports networkx, pandas, numpy, scipy and matplotlib. A tool that is
  present but unusable now reports `⚠ not usable` with the install command,
  instead of promising a step that will fail.

## v1.21.0

- **Automatic cleanup of orphaned samtools temp files.** samtools does not
  remove its sort temp files when it is killed, and on this layout `/tmp` is
  a 16 GB tmpfs — so every crashed run left ~1.7 GB behind that occupied RAM
  as well as temp space. 12 GB had silently accumulated, leaving 3.1 GB free,
  which is why large tbtAMR samples failed: it was never a per-sample data
  problem. Clearing it also freed 5 GB of RAM and drained 6 GB of swap.
  Step 6c now sweeps orphans before it starts, via a new
  `clean_stale_samtools_tmp` helper in 00_config.sh. It removes only files
  the user owns whose owning PID is gone; a running sort, a non-numeric PID
  and unrelated files are all left untouched (verified).
- Stage 2 no longer claims `transmission_env ✅ OK` when that env does not
  exist and the probe actually succeeded in the current environment. It now
  reports `✅ via current env`.

## v1.22.0 — step 6f: virulence gene variants

Works only from the Snippy VCFs, as specified: no assembly, no gene-presence
calling, plus a coverage pass because a VCF is blind to deletions.

- **Effects are computed directly from H37Rv.fasta + H37Rv.gff.** Snippy was
  run with `--ref H37Rv.fasta`, a plain FASTA, so it never invoked SnpEff —
  none of the 107 samples' variants has ever carried an `ANN` field. Rather
  than add a SnpEff database build, step 6f derives the effect from the
  reference and annotation already present: bacterial CDS are single-exon, so
  the codon arithmetic is exact. A SnpEff `ANN` field is preferred when one
  exists, so re-running Snippy against the GenBank later changes nothing.
  Validated on 12 known-answer cases including both strands: missense,
  synonymous, stop_gained, stop_lost, start_lost, frameshift, inframe indel,
  promoter, and outside-gene. 12/12.
- **86 curated virulence loci** in `virulence_genes.tsv`, matched on Rv locus
  tag first (SnpEff and GFF gene names disagree; Rv numbers do not), grouped
  into ESX-1/3/5, mce1-4, two-component, sigma factors, cell envelope,
  oxidative stress, signalling and PE/PPE.
- **PE/PPE and other repetitive loci are flagged, not dropped.** They are
  themselves virulence genes, so excluding them would discard the question;
  variants inside the step 7 mask get `Confidence = low (repetitive region)`.
- **Lineage-defining SNPs are flagged** so phylogenetic markers are not read
  as functional change. The denominator is every screened sample from the
  metadata, not only those with surviving variants — taking it from the
  variant rows shrinks the denominator and mislabels ordinary variants as
  lineage-defining (caught in testing: a variant in 2 of 3 isolates of a
  lineage was being flagged because the third had been filtered out).
- Fisher exact per gene per lineage with Benjamini-Hochberg FDR, implemented
  locally so statsmodels is not required; scipy is used when present.
- Outputs: tidy `virulence_variants.tsv` (sample, gene, locus tag, position,
  REF/ALT, effect, impact, AA change, allele fraction, depth, lineage, DR
  type, confidence, lineage-defining), per-gene and per-lineage summaries,
  association table, MultiQC custom content, heatmap and per-gene bar plot,
  and a per-gene coverage pass over the same loci.
- Knobs: `VIR_MIN_QUAL` (30), `VIR_MIN_DEPTH` (10), `VIR_MIN_AF` (0.90),
  `VIR_UPSTREAM` (100 bp promoter window — eis and ahpC live there).

## v1.23.0 — step 6f extended to the five virulence objectives

1. **Profile high-priority genes.** esxA, esxB, phoP/phoR, hspX and mce1 were
   already covered; **fadD26 and ppsA-E were missing entirely**, so the whole
   PDIM locus is added (fadD26, ppsA-E, drrA-C, papA5, mas, mmpL10, mmpS3).
   99 loci now, with the genes named in the objectives flagged `priority` and
   reported per sample in `priority_gene_profile.csv`.
2. **Lineage-specific variation.** Already present: per-lineage matrix and
   Fisher with FDR. Extended with the same analysis by DR type (MDR/HR/XDR/
   sensitive) in `virulence_by_drtype.csv` and
   `virulence_drtype_association.csv`.
3. **Relationship to drug-resistance mutations.** Resistance targets (katG,
   rpoB, inhA, pncA, embB, gyrA/B, rpsL, …) are scanned in the same pass over
   the VCFs, and every virulence gene x resistance gene pair is tested by
   Fisher with BH-FDR in `virulence_vs_resistance_association.csv`.
4. **Coexistence with compensatory mutations.** Compensatory loci (rpoC, rpoA,
   ahpC, mshA, embR) are scanned alongside, and `coexistence_summary.csv`
   gives per sample the virulence genes, resistance genes and compensatory
   genes affected, with `Has_all_three`. It reports the virulence set twice:
   strictly (lineage-defining variants removed, right for association
   testing) and inclusively, because a virulence variant fixed in a lineage
   still coexists with that lineage's resistance mutations — reporting only
   the strict set showed 0 of 8 in testing where the true answer was 3 of 8.
5. **Predicted functional effect.** Grantham distance and its conservative /
   moderately conservative / moderately radical / radical class for every
   missense variant. Computed from Grantham's published composition,
   polarity and volume values rather than a hard-coded table, so it is short
   and checkable: S->R, G->W, I->V, C->W, L->I, D->K, A->G and F->Y all
   reproduce the published distances to within rounding. No database and no
   network, unlike SIFT or PROVEAN.

Both the lineage and DR-type denominators are taken from the metadata for
every screened sample, never from the surviving variant rows — a sample whose
variants were all filtered out still belongs to its lineage and DR type.

## v1.24.0 — comprehensive virulence factor detection

A curated shortlist cannot answer "all possible virulence factors": H37Rv
carries roughly 168 PE/PPE genes alone, about 10% of the genome, and the
curated list held five of them. Detection is now family-based, expanded
against the reference annotation at run time.

- **`virulence_patterns.tsv`**: 46 rules matched against gene name, locus tag
  or product description, covering PE/PE_PGRS/PPE, esx substrates, ESX
  machinery and accessories, mce operons, mmpL/mmpS lipid transport,
  polyketide and PDIM/PGL synthesis and transport, sigma factors, whiB redox
  regulators, toxin-antitoxin systems, lipases, antigen 85, oxidative stress,
  metal homeostasis and siderophores.
- **Tiered, not merged.** Everything the rules catch is reported with
  `Tier = family`; the literature-specific entries stay `Tier = curated`.
  Family membership is an inference and a curated entry is a published
  finding — a reviewer will ask which is which.
- **Specificity tested, not assumed.** Against a synthetic annotation of 231
  CDS containing 40 deliberate decoys (dnaA, gyrA, rpoB, rpoC, pepQ, ftsZ,
  murA, aroA, trpA and others), the rules matched 190 loci with **0 false
  positives**. Resistance and housekeeping genes are not swept in as
  virulence.
- `VIRULENCE_MODE=curated` restricts the screen to the literature list;
  `expanded` (the default) adds every family match.

**Dual-role loci.** katG, eis, ahpC and pepQ are both resistance loci and
genuine virulence factors. One `Role` per record meant whichever list loaded
first silently won and the gene disappeared from the other analysis. The
resistance role now takes `Role`, `Also_virulence` keeps the gene in the
virulence set, and both are listed per sample in `Dual_role_genes`.

**Coexistence requires distinct loci.** A dual-role gene satisfies both sides
by itself, which is not coexistence of two phenomena: a sample carrying only
katG was being counted. `Has_virulence_and_DR` now requires a virulence gene
that is not also one of that sample's resistance genes.

## v1.25.0 — step 6f aligned to published method

Changes made after reading how published MTB virulence studies actually do
this. Citations are in the chat log; the three that drove the changes are
Gessese 2025 (10.1038/s41598-025-01241-6), He 2022 (10.21037/atm-21-6863) and
Hou 2024 (10.3389/fmicb.2024.1398886).

- **Regions of Difference (`rd_regions.tsv`).** He 2022 shows RD virulence
  gene variation differs between lineages and tracks with TB recurrence, and
  the pipeline had nothing for RDs at all. Fifteen are defined as flanking
  locus tags and resolved against your own GFF at run time, so no coordinate
  is hard coded, then emitted into the coverage BED — an RD is a deletion and
  no VCF can show one. RD1 (ESX-1), RD5 (plcA-C), RD7 (mce3), RD9, RD105
  (lineage 2 marker) and RD750 (lineage 3 marker) are among them. Verify the
  spans against your reference before publishing: the literature does not
  define every RD identically.
- **plcA-D, lpq/lpr lipoproteins and a widened esp rule.** He 2022 found plcC
  SNPs associated with recurrence and Gessese 2025 names LpqH among the key
  MTB virulence factors; neither was matched by name. 53 rules now, and
  specificity is unchanged: 194 matches against the 231-CDS test annotation,
  still 0 false positives among the 40 decoys.
- **`VIR_MIN_CARRIERS` (default 3).** Hou 2024 filtered out sites mutated in
  fewer than 10 isolates before association testing; on ~13,500 genomes that
  is reasonable, on ~100 it would remove almost everything, so the floor is
  configurable. Genes below it stay in the tables and are simply not tested.

Two published approaches deliberately not adopted, and why:

- **ABRicate + VFDB at 80% identity / 80% coverage** (Gessese 2025) screens
  assemblies for virulence gene presence. This pipeline is reference-mapped
  and has no assemblies, and in MTB — a clonal organism with essentially no
  horizontal gene transfer — presence/absence screening returns nearly the
  same answer for every isolate. Variation is in SNPs, indels and RD
  deletions, which is what 6f measures. If you later assemble the genomes,
  ABRicate/VFDB would complement this rather than replace it.
- **Dropping PE/PPE entirely** (Hou 2024, via Tandem Repeat Finder and
  RepeatMasker). Defensible for a transmission-clustering study, but PE/PPE
  are themselves virulence genes and discarding them discards much of the
  question. They are kept here and flagged `Confidence = low (repetitive
  region)` from the step 7 mask, so the filtering decision stays yours and is
  visible in the data.

## v1.26.0 — virulence factors from the review the field cites

Following the citation chain out of Gessese 2025 found its reference [29],
Rahlwes 2023 (Virulence 14:2150449, 10.1080/21505594.2022.2150449), the review
it took its definition of an MTB virulence factor from. That review tabulates
64 experimentally characterised virulence factors with their Rv numbers,
protein names and mechanisms, and **most are named there only by Rv number** —
exactly what a gene-name pattern cannot find.

- **52 of them added** to the curated list, under that review's own functional
  grouping: TLR2 modulation, cytokine modulation, phagosome arrest, cell death
  modulation, other. 148 curated loci now, from 99.
  Among the additions: lpqH (Rv3763), pstS1 (Rv0934), sapM (Rv3310),
  hip1 (Rv2224c), secA2 (Rv1821), ndk (Rv2445c), tlyA (Rv1694),
  cpnT (Rv3903c), zmp1 (Rv0198c), ripA (Rv1477), PPE38 (Rv2352c),
  and a dozen PE_PGRS and PPE members with published phenotypes.
- **Duplicate guard.** Three loci (Rv0288 esxH, Rv3310 sapM, Rv3615c espC)
  were already in the list under a different category, and a repeated locus
  tag would have been scanned twice and double-counted every variant in it.
  The duplicates are removed and `load_list` now refuses a repeat, so a future
  edit to any gene list cannot reintroduce the fault.

The other references in that chain were checked and not adopted:
Chen 2016 (VFDB, 10.1093/nar/gkv1239) and Seemann's ABRicate are the
assembly-based route already discussed in v1.25.0; Phelan 2019
(10.1186/s13073-019-0650-x) is TB-Profiler, already step 6a; Hunt 2019
(10.12688/wellcomeopenres.15603.1) is Mykrobe, already step 6b.

## v1.27.0 — pre-run review of step 6f

Four defects found by auditing and by a full-scale rehearsal (107 isolates,
~2,000 variants each, 4.4 Mb reference, 2,035 CDS) before running on real
data. Two of them would have stopped the step dead.

- **Crash on loci with identical coordinates.** `sorted((start, end, rec)…)`
  falls through to comparing dicts when two entries tie on both coordinates,
  raising `TypeError: '<' not supported between instances of 'dict'`. The
  pipeline's own DR BED already has such a pair (mtrA/mtrB) and real GFFs
  have more. Only the scale test reached it. Fixed with an index tiebreaker.
- **`VIR_MIN_CARRIERS`, `VIRULENCE_MODE`, `RD_REGIONS_TSV`,
  `VIRULENCE_PATTERNS` and `RESISTANCE_GENES_TSV` were never added to
  00_config.sh.** An earlier patch's anchor did not exist, the edit failed
  silently, and 06f read all five. Under `set -u` that is the same fault that
  cost 67 tbtAMR samples. All five added; the audit for this fault class now
  comes back clean across every script.
- **Arbitrary 12-span lookback.** The variant-to-gene search walked back a
  fixed twelve spans, so a variant inside a long gene could be dropped once
  enough shorter genes started within it — silently, with nothing in the
  output to show it. The walk is now bounded by the longest span present.
- **CDS re-sliced per variant.** `effect_of` sliced and, on the minus strand,
  reverse-complemented the CDS for every variant, roughly 160,000 times over
  a cohort. Cached by gene.

Verified after the changes: the 12 known-answer effect cases still pass
12/12; the Benjamini-Hochberg implementation matches the textbook definition
exactly and yields 0.04 rejections per run over 200 runs of 2,330 null tests;
the scale rehearsal completes in 4.2 s at 315 MB peak.

## v1.28.0

- **Step 6d crashed after the six-hour tbtAMR run**, with
  `AttributeError: 'list' object has no attribute 'strip'`. The cause is in
  step 6c, not 6d: tbtAMR emits a different column count for samples where a
  drug was not tested (the run log shows "15 drug(s) tested" beside "14"),
  and `collate_files` took the header from the first file and appended the
  rest blind. That leaves rows longer than the header, which csv.DictReader
  returns as a list under the key None — and, worse, it files values under
  the wrong drug. A three-file demonstration had one isolate's isoniazid call
  read R under the old method and S under the correct one.
  - New `collate_csv.py` collates by column name, taking the union of all
    headers and reporting when inputs disagree on column count. 6c uses it,
    with the old behaviour as a fallback.
  - `grab_meta` in 6d now coerces any value type, so a ragged row can no
    longer stop the step whatever produced it.
  - **The existing master_tbtamr_results.csv was built the old way and may
    have misaligned columns. Re-run step 6c to rebuild it** — the per-sample
    results are intact and marked done, so only the collation repeats.
- **`ENV_PHYLOVIZ` now defaults to `phyloviz_env`**, so step 13 runs once
  that environment exists instead of needing the config edited by hand.
  Stage 2 still probes `library(ggtree); library(treeio)` inside it and falls
  back to the system R if it is absent.
- **Step 14 now writes the full clustering output set** into
  `results/transmission_dynamics/`: cluster assignments, close pairs, the
  clustering report, the SNP heatmap and the dendrogram, beside the network
  figures. Both run on the same `all_samples_consensus.fasta` the step
  writes, so the distance matrices cannot disagree.

## v1.29.0 — sample report rebuilt, MultiQC overview added

- **The sample report now matches the Nextflow design** supplied as
  ETH-28_report.html: the hero with its coverage-gate badge and six stat
  cards, the quick-nav, icon-badged section cards, R/S/NA and agreement
  pills, the first-line / second-line split with per-caller mutation
  columns, the catalogued emerging-resistance table and the mixed-infection
  panel. The stylesheet is that report's own, taken verbatim. Verified
  element by element against the attached file: hero, verdict badge, six
  stat cards, quick-nav, every section id, pills, icon badges and
  table-scroll wrappers all present.
- **Detailed heteroresistance added**, which the attached report does not
  have. Beside the catalogued table there is now a section listing *every*
  heterozygous site inside a resistance gene — gene, position, Ref→Alt,
  allele fraction with a bar, depth — sorted by allele fraction, capped at
  120 rows with a pointer to heteroresistance_sites.csv for the rest. These
  are masked out of the phylogeny but are exactly where a resistant
  sub-population first appears.
- The resistance-gene coverage section is kept (the Nextflow report has no
  equivalent): a call on a gene with inadequate coverage rests on too few
  reads, and 6e already measures it.
- **MultiQC now carries the screens that decide whether a sample is usable.**
  It auto-detects fastp, Qualimap, Snippy and TB-Profiler, but the coverage
  gate, the Kraken2 species screen and the mixed-infection verdict live in
  the pipeline's own CSVs and were absent from the report. New
  `make_mqc_tables.py` writes three custom-content tables — a per-sample
  overview (lineage, sub-lineage, DR type, mean depth, breadth, coverage
  verdict, MTBC %, species verdict, het %, cohort outlier, mixed verdict,
  SNP cluster, virulence variant count), the mixed-infection detail with the
  robust z score, and the species screen. Step 11 also now scans
  mixed_infection, kraken2_screen, virulence and snp_clustering.

## v1.63.0 — five objective figures, and two counting bugs they exposed

`virulence_objectives.py` draws one multi-panel figure for each stated
objective, in PDF, EPS, SVG and PNG (`TBG_FIGURE_FORMATS` overrides the set).
Step 6f runs it after `virulence_master.py`, which builds the per-gene
confidence tier the figures read.

- **Figure 3, priority genes.** Carrier counts for *esxA*, *esxB*, *phoP/phoR*,
  *hspX*, the *mce1* operon and *fadD26/ppsA–E*; predicted impact among those
  that vary; and a gene x isolate matrix ordered by lineage.
- **Figure 4, lineage.** Carrier fraction by sub-lineage and by DR type, and
  the loci carrying a lineage-defining variant.
- **Figure 5, resistance.** Carriage split by DR type, the strongest virulence x
  TB-Profiler mutation associations, and normalised burden by DR type.
- **Figure 6, coexistence.** Virulence, resistance and compensatory loci per
  isolate, and the combinations across the cohort.
- **Figure 7, functional effect.** Impact class by functional group, the
  Grantham distribution by the pipeline's own class, and pN/pS by category.

Two bugs surfaced while checking the panels against the tables:

- `virulence_master.py` matched the gene column on the name `Gene` alone, but
  `virulence_drtype_association.csv` names it `Virulence_gene`. `Best_q_DR_type`
  was therefore empty in all 590 rows; it is now filled in 388.
- `Isolates_with_variant` counts isolates with a HIGH or MODERATE
  non-lineage-defining call, so a gene carrying only synonymous changes reads
  as 0. Taken at face value that made *fadD26* look invariant when it carries a
  synonymous variant in 50 isolates. Figure 3 now shows both counts in one
  two-tone bar and reports them as "0 of 50".

Two further traps the figures avoid, both worth knowing when reading the
tables directly. The `Confidence` column in `virulence_variants.tsv` is a
per-variant mappability flag (`high` / `low (repetitive region)`), not the
per-gene confidence tier in `virulence_MASTER.csv`; the figures apply both
screens rather than confusing them. And the `MODIFIER` impact class, 2,754
calls here, is counted rather than dropped.

Figure 5b is annotated as confounded by population structure: its top hits
pair virulence loci with *gid* p.Gly69Asp and *ethA* p.Met1?, both near-fixed
within a lineage, so the test counts clonally inherited variants as
independent.

## v1.64.0 — the normalised burden was still a reference artefact

Reviewing figure 1c against the tables turned up a statistical error in the
burden normalisation, and three bugs that silently dropped loci from figures.

**The burden normalisation.** `Virulence_genes_per_1000_genome_wide` divides a
numerator that saturates — genes *hit*, where a gene counts once however many
variants it carries — by a denominator that does not, the variant count. The
ratio therefore falls as the total rises, with no biology involved. Over this
cohort genes hit scale as variants^0.85, and a single pooled curve predicts
both lineages almost exactly (L3 139 observed against 139 predicted; L4 98
against 97). About 70% of the apparent L3/L4 gap was that artefact: the
difference shrinks from 0.91x to 0.98x once corrected, and what remains is
2.5%, not 9%.

`virulence_burden_per_isolate.csv` now carries
`Expected_genes_for_this_variant_count` and `Observed_over_expected` from that
fit, figures 1c, 2b and 5c plot the corrected statistic against a line at 1.0,
and the report and the pipeline's closing summary point at it. The per-1000
column is kept for continuity but should not be quoted for a lineage or
DR-type comparison. The verdict itself does not change — the burden is flat
once corrected, which is the negative result worth reporting.

**Category normalisation.** `virulence_variants.tsv` stored the raw category
(`oxidative-stress`) while every other table stored the normalised one
(`oxidative stress`), so any join on (Locus_tag, Gene, Category) silently lost
32 loci, `katG` and `fbpC` among them. The TSV now stores the normalised
label. `gene_gains` was keyed raw while `per_gene` was keyed normalised, so
figure 1d's lookup missed those same loci; both are keyed consistently now.

**Figures.** `_spread` returned evenly spaced offsets in ascending order and
callers zipped it with sorted values, so every strip panel drew a diagonal
streak that read as a trend where the x position means nothing; the offsets
are now shuffled with a fixed seed. A locus at 0% breadth drew a zero-length
bar in figure 2c, making `esxR` and `esxS` — absent in 94 of 107 isolates, the
most important rows there — the only invisible ones; they now carry a stub and
a label. Figure 1c states n per sub-lineage, as the other strip panels do.

**`virulence_figures.py --indir` runs standalone.** Figures 1 and 2 could only
be redrawn by re-running all of step 6f, about 17 minutes, almost all of it
the coverage pass. Every input is already on disk, so the module now rebuilds
them from the tables, applying the same `vir_rows` filter, the same gains
de-duplication and the same category normalisation as the in-memory build —
verified to reproduce this cohort's panels exactly (42 genes at >=95%, 81 at
40-60%, 22 PE/PPE and 6 other at >=4 acquisitions).

**Logging.** The supplementary line used `echo` on a string holding `\x`
escapes, so the log showed the bytes rather than a tick, and it claimed 16
tables whether or not 16 moved; it now counts them and warns if any is
missing. The closing block listed only figures 1 and 2.

## v1.65.0 — a one-sided caveat, and figures that disagreed with each other

**The selection caveat applied in one direction only.** A category whose pN/pS
sits above 1 with no high-confidence gene was flagged as not reportable; the
same category below 1 was not, so a purifying-selection result resting
entirely on loci that failed the confidence screen passed through unmarked. In
this cohort that covered two of the three significant results — `annotated
virulence` (pN/pS 0.056) and `siderophore (mycobactin)` (0.282), both with
zero high-confidence genes. Only `PDIM` (0.370, five high-confidence genes) is
reportable. Both the step 6f log and the report now name which categories hold
a high-confidence gene and which do not.

**Figures 1 and 2 were corrected while figure 5 was not.** The burden
correction is written to `virulence_burden_per_isolate.csv` by step 6f, but
figures 1 and 2 derive it from the raw counts and so corrected themselves
immediately, while figure 5 read the column, found it absent and fell back to
the uncorrected ratio. One figure set disagreeing with itself is worse than
either convention, so figure 5 now derives it the same way when the column is
not yet there, and says so.

**`virulence_report.py --indir` works on a finished results folder.** It
resolved every path against the output directory, but step 6f moves the
supporting tables into `supplementary/` after the report is written, so
re-running it failed on the tables it had itself just used. It now looks in
`supplementary/` as the other modules do.

**`virulence_figures.py --indir` says what it wrote.** `draw_all` is silent,
so the CLI printed its rebuild line and nothing else, leaving no way to tell
whether the figures had been produced.

## v1.66.0 — figure 5b shows every resistance mutation

Panel 5b ranked all 3,146 virulence x TB-Profiler-mutation pairs by q and drew
the top ten. Because a mutation that is near-fixed in one lineage associates
with every virulence locus that lineage carries, those ten rows were the same
two mutations repeated — `gid` p.Gly69Asp and `ethA` p.Met1? — and `katG`
p.Ser315Thr and `rpoB` p.Ser450Leu, the two the study set out to examine, did
not appear at all.

The panel now shows one row per mutation: its strongest virulence-gene
association, all 13 tested, with the count of isolates carrying both. A locus
that is itself the resistance target is excluded from its own row, so `katG`
is not reported as associating with `katG` p.Ser315Thr. Rows where every
carrier of the mutation also carries the variant, in 25 isolates or fewer, are
drawn in amber: that pattern is a shared lineage rather than an association,
and it covers six of the thirteen. The panel takes a full-width row of its
own, since thirteen labelled rows do not fit a half-width cell.

## v1.67.0 — a pN/pS without its q is not a finding

The step 6f log headlined the three highest pN/pS values by ratio alone. After
v1.64.0 fixed the category join, `cell envelope` entered the table at 2.083
and led that line — on six nonsynonymous and one synonymous variant, at
q=0.912. It carries five high-confidence genes, so the existing
hollow-category warning did not catch it, and nothing on the line said how
little was behind it.

The line now prints each category's q and its variant count, says plainly that
none of them is significant unless its q says so, and warns separately when a
ratio above 1 rests on fewer than five synonymous variants — the denominator
being a count of 0 to 4, which no ratio survives. Twenty of this cohort's 43
categories are in that state. Figure 7c hatches those bars, so length is not
read as evidence, and panel 7a prints the count beside any bar too short to
see (`Stress response and detoxification` has exactly one trusted call).

Nothing in this cohort shows positive selection: every category above 1 has
q >= 0.79. Three reach q<0.05, all purifying, and only `PDIM` holds a
high-confidence gene.

## v1.68.0 — mce1E, and truncation position for objective 5

**`mce1E` added as Rv0173.** The curated list held `mce1A`-`mce1D` and
`mce1F` but not `mce1E`, so the operon was profiled five members of six. The
locus tag is derived from the cohort's own numbering rather than from memory:
`mce1A`-`mce1D` are Rv0169-Rv0172 and `mce1F` is Rv0174, leaving one gap at
Rv0173, and `mce3A`-`mce3F` run Rv1966-Rv1971 consecutively, confirming the
operon convention. Step 6f validates it against the GFF and will list it under
"not in the GFF" if it is wrong.

**Truncation position, for objective 5.** `Impact` cannot separate a stop
codon at residue 10 of 500 from one at residue 495: both are HIGH, and only
the first destroys the protein. `virulence_variants.tsv` now carries
`Variant_at_codon`, `Protein_length_aa` and, for frameshift and stop_gained
calls, `Protein_fraction_lost`, computed from the CDS coordinates the pipeline
already holds and correct on both strands. Frameshifts are covered too, whose
`AA_change` records a genomic position rather than a codon. Figure 7 gains
panel d, the distribution of truncation positions along the protein; it falls
back to a note until step 6f has written the columns.

This is the one functional measure obtainable from mapped short reads without
an external predictor, and it does not make the analysis a damage-prediction
study: there is no SIFT, PROVEAN or structural scoring here, and an objective
worded as "predict functional effects" should say so or be reworded.

## v1.69.0 — the Priority column was empty in every row

`virulence_master.py` built its priority set with
`{r.get("Gene") for r in read_csv("priority_gene_profile.csv")}`, but that
file is a WIDE table: one row per sample, with the priority genes as columns.
Every row returned `None`, so the set was empty and `Priority` was blank for
all 590 loci — the master table could not be filtered by priority at all,
though the gene list flags 19 and step 6f counts them correctly. The names are
taken from the header now, less the per-sample metadata columns.

Figure 3's priority list was hardcoded in `virulence_objectives.py`, so a gene
added to `virulence_genes.tsv` never reached the figure. It now reads the
`Priority` column, falling back to the built-in list with a warning if the
column is missing. On this cohort that brings in `fadD5` and `lpqH`, which
were flagged priority but had never been drawn.

**On Rv0173.** Adding it as `mce1E` in v1.68.0 did not add a locus to the
analysis: it was already there as `lprK`, caught by the lipoprotein family
rule under its H37Rv annotation name. Both names are correct — `lprK` is the
annotation, `mce1E` the mce1 operon designation. What changed is that the
locus is now curated rather than family-rule, categorised under `mce1`, and
flagged priority, which also moved it to High confidence. The earlier
statement that the operon was profiled five members of six was wrong; it was
six, under a name that did not look like one.

## v1.70.0 — ancestral sites are not truncations

At a site the parsimony reconstruction calls ancestral, the reference carries
the derived allele: the isolate did not lose the protein, H37Rv gained the
change. Counting those as truncations inverts the direction of the event.
Figure 7d now excludes them and says how many it dropped.

`sigM` (Rv3911) is the clearest case in this cohort, and a useful check that
the screens work. A single-base deletion at 4400660 frameshifts it at codon
159 of 222 in 106 of 107 isolates, at allele fraction 1.0 and QUAL 872 with
99.8% breadth — a solid call, not a mapping artefact. It is flagged
`Ancestral=yes`, so the lab-passaged reference is the outlier, not the
isolates, and the confidence screen had already excluded the locus on
"variant in >=95% of isolates". Across the cohort 558 of 1,555 truncating
calls (36%) are at such sites, though none of the eight in the reportable set
is.

## v1.70.1 — two text collisions

Figure 4c set its two text lines 0.062 apart in axes units, so each variant
label ran into the gene name above it; the rows are spread out now. Figure 7d
printed its summary over the tallest bar, so the panel gained headroom.

## v1.71.0 — "not in the GFF" was untrue

Three curated loci were reported as "not in the GFF": Rv1792 (esxM), Rv0590
(mce2B) and Rv2348. All three are in the annotation. `load_gff` parses CDS
features only, and Rv1792 is carried as a `pseudogene`
(`gene_biotype=pseudogene; pseudo=true`), so it was skipped and then named in
a warning that sent the reader looking for an annotation that is present and
correct.

The parser now records the locus tags it skips along with the feature type
that carried them, and the two diagnostics separate the cases: genuinely
absent tags keep the warning, while tags the GFF holds on a non-coding
feature get their own line naming the feature type. No variant is called in
them either way -- a pseudogene has no protein product, so an amino-acid
change in one would be meaningless -- but the reason is now accurate.

## v1.72.0 — two sections removed from the sample report

At the user's request, `generate_sample_report.py` no longer emits:

- the **"Possible emerging resistance (catalogued mutation)"** section, with
  its explanatory paragraph and its empty-case line, together with its
  quicknav entry and its print rule. The section is suppressed whether or not
  catalogued minority-allele variants were found, verified against an input
  that contained one.
- the **Top_nonMTBC_species**, **Top_nonMTBC_pct** and species-screen
  **Status** rows from the mixed-infection screen. `Species screen: MTBC_pct`
  is kept: a top non-MTBC hit reported at 0.0% reads as a finding when it is
  nothing, while the MTBC percentage carries the same information in a form
  the reader can judge.

`--heteroresistance-catalogued` is still accepted and the table still loaded,
so `15_sample_report.sh` needs no change and the section can be restored by
reverting one block.

## v1.73.0 — sample report: traceable, linked mutations

- The **coverage-gate verdict badge** is gone from the hero; the Coverage gate
  card still carries the status.
- **Lineages_called** shows the deepest call. "lineage4; lineage4.2;
  lineage4.2.1" is one assignment reported at three depths, and the parents
  add nothing.
- The **footer** reads "Generated by - TB-Genomica <version> - Betselot
  Zerihun Ayano (author)." with the DST note on its own line.
- **A dagger marks a mutation reported by only one of the three callers**, in
  the drug tables and in the details card. The legend states what it means and
  warns that it is matched on the exact string: TB-Profiler's `inhA:c.-777`
  and Mykrobe's `fabG1:pos-15` are one promoter variant under two names, so a
  dagger does not mean the other callers missed the variant.
- **Every mutation is a link** to its row in a new **Mutation details** card,
  which lists each distinct mutation with its gene, the change, the locus tag
  and which callers reported it, and links the locus tag to the gene's record
  in Mycobrowser. This works offline and in the PDF.

Locus tags come from `resistance_genes.tsv` first and then the reference GFF,
passed as the new `--gff` argument by `15_sample_report.sh`. The callers
report genes the pipeline does not track as resistance loci -- `fabG1`,
`hadA`, `rrs`, `bacA` and `PPE35` in this sample -- and reading their tags
from the annotation is the only way to get them right.

The card does not grade clinical significance: that needs the WHO mutation
catalogue, which this pipeline does not hold.

## v1.74.0 — breadth at three depths, full spoligotype, discordance split

**Breadth at 10x, 20x and 30x.** Qualimap writes one
"% of reference with a coverageData >= NX" line per threshold and step 5b read
only the 10X line. It now reads all three into `Genome_10X`, `Genome_20X` and
`Genome_30X`, and the coverage card labels them rather than printing the raw
column names. A threshold qualimap did not report stays `NA`, not 0, which
would read as no coverage instead of not measured. The pass/fail gate is
unchanged and still keyed on 10x. Needs a re-run of step 5b, which only
re-parses existing qualimap reports.

**The full spoligotype.** Step 6a already wrote Binary, Octal, Family and SIT
into `tbprofiler_summary_final.csv`; the report showed only Family and SIT.
All four now appear, with the binary and octal codes in monospace so the 43
spacers line up.

**Discordance split in two.** One count was conflating the callers disagreeing
about resistance with the callers agreeing about resistance but reporting
different mutations behind it. The second is common and informative -- tbtAMR
reports `bacA` and `rrs` changes the others do not -- and it is not a
disagreement about whether the isolate is resistant. Each drug table now
carries two chips, "discordant: resistance call" and "discordant: mutations",
and a new **Mutation-level discordance** card lists the drugs where the sets
differ:

- *additional mutation*: one caller reported everything the others did, plus
  more. The shared mutations and each caller's extras are named.
- *different mutation*: nothing was common to all callers. Each caller's full
  set is given, since listing only the unique entries would hide a mutation
  two of three agree on.

On 107_S4 that is three first-line drugs and one second-line drug with
mutation-level differences and no call-level disagreement at all.

## v1.75.0 — no em dashes in the report

Every em dash the sample report emitted is gone, replaced by wording that
reads without one rather than by a bare deletion: a colon in the page title
and in the "resistance calls", "by method" and "Heteroresistance" headings, a
full stop in the mutation legend and in the Mutation details blurb, and "TB-
Genomica sample report: " in the printed page footer. A hero stat card with
no value now shows `NA` instead of an em dash, which matches the rest of the
report. The heading of `mixed_infection_report.txt` lost its one too.

Verified by decoding the HTML entities of a generated report and counting: 0
in the sample report, 0 in the index page, 0 in the PDF text.

The en dash used as the empty-cell marker in the drug tables is untouched.

## v1.76.0 — Mutation details spells the change out

The card listed each mutation's gene and callers but left the change as the
caller's raw string. It now parses that string and gives, in their own
columns: the **type** of change, the **amino acids** by three-letter code and
full name, the **codon**, the **nucleotides**, and the **nucleotide
position**. `parse_change` handles every format the three callers produce
here: one- and three-letter protein substitutions (`S315T`, `p.Ser91Pro`),
stop-gained (`p.G440*`), start-lost (`p.Met1?`), HGVS nucleotide
substitutions coding and non-coding (`c.1349C>T`, `n.377G>A`), promoter
positions (`c.-15C>T`), insertions, deletions and duplications
(`c.192_193insA`), frameshifts against a genomic coordinate (`p.fs@2289123`),
and bare positions (`c.-777`, Mykrobe's `pos-15`).

Two gaps in the table are deliberate, and the card says so:

- A **protein substitution does not determine the nucleotide change** --
  several codons give the same amino-acid swap -- so the nucleotide columns
  stay empty for one rather than carrying a guess.
- A **position given without alleles** (`inhA:c.-777`, `fabG1:pos-15`) does
  not say what the alleles were, so only the position is shown.

Anything the parser cannot read confidently returns empty fields. Amino-acid
names come from the IUPAC table, which is fixed, not from interpreting the
data.

## v1.77.0 — nucleotide detail recovered from the callers' own strings

06d's normaliser reduces a Mykrobe key to `gene:posN` and drops the alleles:
`fabG1_C-15T-...` became `fabG1:pos-15`, so the report had a position with no
change to show. 06d already preserves each caller's unnormalised string in the
`tbprofiler_raw`, `mykrobe_raw` and `tbtamr_raw` columns, and the report was
not reading them.

It reads them now. Where the normalised string carries no alleles, the report
recovers them from the original, and the Mutation details card gains a
**Caller's original string** column so the reader can see what was actually
reported. Two unambiguous shapes are read and nothing else:

    <gene>_<REF><pos><ALT>...             fabG1_C-15T-...
    ...-<REF seq><genomic pos><ALT seq>   katG_S315T-GCT2155168GGT

A protein substitution with no raw string behind it still shows no
nucleotide, because the amino-acid change alone does not determine one.

## v1.79.0 - genomic coordinates in the mutation table

The position column reported whatever the caller gave, so a coding position
and a genome position appeared in the same column in different rows. It now
reports the H37Rv genomic coordinate.

Positions arrive from two places and only some are genomic, so nt_from_raw
returns a flag saying which shape it matched: fabG1_C-15T is gene-relative,
katG_S315T-GCT2155168GGT is genomic. The report keeps the two apart and
prints the genomic one. Where no caller gave a genomic coordinate, the
gene-relative position is shown and marked, as for the fabG1 promoter
variant at -15 and position 377 inside rrs.

The note about not grading clinical significance is replaced, since the
WHO confidence column added in v1.78.0 now carries that grading.

## v1.79.1 - the mutation table fits the page

In the PDF the caller's original string broke every six characters, so
bacA_p.Cys538Arg (Uncertain) printed as five stacked fragments and the row
ran five lines deep.

Two causes. The print stylesheet sets table-layout: fixed, and with eleven
columns and no widths each got about nine percent, far too little for the
text columns and far more than Codon needs. And code.spol carries
word-break: break-all, which is right for the 43-box spoligotype string,
which has no break points at all, but wrong for anything with spaces.

The table now declares column widths summing to 100, and the caller's
string uses a class of its own that breaks at its separators rather than
mid-word. The spoligotype keeps break-all.

The sample report is now four pages instead of five, and no word in the
table is split across lines.

## v1.80.0 - the caller's original string column is gone

The column repeated what the rest of the row already says. Every field it
carried is now spelled out in its own column: gene, locus tag, type, amino
acid change, codon, nucleotide change, genomic position.

Its 18 percent of the table width goes back to the ten remaining columns,
which all gain room.

nt_from_raw still reads the preserved raw strings to recover alleles the
normaliser dropped. Its docstring no longer says the raw string is shown
in the report, since it is not. A shape it does not recognise still leaves
the nucleotide columns empty rather than guessing.

## v1.81.0 - reading the whole TB-Profiler record

Three things in the per-sample JSON were going unread.

**consequences.** One genomic site sits in two genes' coordinate systems,
and the callers disagree on which to name: the isoniazid promoter variant
is inhA c.-777C>T to TB-Profiler and fabG1 pos-15 to Mykrobe, both at
1673425. TB-Profiler records every such reading under consequences. Each
now becomes a row carrying the same genomic position, so either caller's
name resolves.

**The WHO grading was in the wrong place.** confidence_of looked on the
variant and under drugs. The real schema puts it in annotation, a list of
who_confidence entries, one per drug. Nothing was being graded on real
data; the hand-built fixture used for v1.78.0 had the other shape and hid
this.

One variant can be graded differently for different drugs: bacA
p.Ile273Thr is Not assoc w R for amikacin and Uncertain significance for
streptomycin. The column shows the most serious grading and a new
WHO_confidence_drugs column carries the full breakdown, also shown as a
tooltip. A grading of Uncertain significance whose comment says the
variant was not found in the catalogue is reported as "not in WHO
catalogue", since "uncertain" would imply the catalogue weighed it.

**qc_fail_variants** are extracted too, labelled qc_fail so nothing reads
them as passing calls.

Matching no longer needs the exact string. A change is reduced to its
position and indexed under every spelling, in two passes so an exact
match is never displaced by a loose one.

## v1.81.1 - the resistance tables no longer overflow their columns

In the PDF the three mutation columns ran past their cell edges and were
cut off mid-string, so a caller's second and third mutation vanished:
Isoniazid showed "inhA:c.-777 ; katG:" and stopped.

The cause was the separator. The cells were joined with ";" and no space,
making each one a single unbreakable run with no break opportunity
anywhere. WeasyPrint, which renders the PDF, does not implement
overflow-wrap: anywhere, so instead of wrapping it overflowed and the
page box clipped it.

The separator is now "; ". Each mutation and its dagger are wrapped in a
span that is inline-block, so a cell breaks between mutations and never
inside one: rrs_n.377G>A stays whole instead of splitting after "rrs_n.".

The four caller columns hold a two-character pill and were 8 percent
each while the mutation columns, which hold the long content, were 14.33.
Now 6 and 18.

## v1.82.0 - the mixed-infection screen can tell a mixture from noise

The screen counted heterozygous sites and stopped there, and that count
alone cannot separate the two things it might mean. Two strains at ratio
p leave their shared sites at an allele fraction near p, so the fractions
cluster away from the cutoffs. Mismapped reads leave them just above the
low cutoff, spread out with no mode. Both raise the count equally, and
they call for opposite actions.

Each sample now reports the shape of those fractions: Het_AF_median,
Het_AF_IQR, Het_AF_balanced_pct (the share between 0.25 and 0.75) and
Het_pattern, which says mixture-like, noise-like or unclear in words.
On a synthetic cohort a true 32/68 mixture and a pure-noise sample with
the same heterozygous burden, 14.0 and 13.7 percent, are now plainly
different: median fraction 0.325 with 95.7 percent balanced against
0.141 with none.

Median_allele_fraction, taken over every site, stays in the CSV but is
out of the sample report: it is about 1.0 for any clonal sample and
filled a row without informing anyone.

The figure drew the fixed 1 and 2.5 percent lines even when the
cohort-relative criterion had decided the colours, so green PASS points
sat to the right of the red FAIL line and the figure argued with itself.
It now draws the rule in force and names it. A third panel plots the
count against the median fraction, where a real mixture and a noisy
sample separate vertically.

The figure honours TBG_FIGURE_FORMATS, as the virulence figures do.

The sample report's mixed-infection card used raw column names; they are
now written out.

## v1.83.0 - an interactive mixed-infection page

The static figure ranks every sample on one axis, so chasing one of them
meant carrying its name to three CSVs. Step 7b now also writes
mixed_infection.html: click a sample, in the list or on the scatter, and
its own evidence appears. Metrics with readable names, the allele
fractions of its heterozygous sites as a histogram, its heterozygous
sites inside resistance genes, and a button that saves just that sample
as CSV.

The histogram is the point. A verdict of FAIL says a sample has many
heterozygous sites; the histogram says whether they have a mode, and
where. Each sample carries twenty bins, which costs little and keeps the
page self-contained: no network and no libraries, since a pipeline output
is opened from disk.

Het_AF_hist rides on the row for the page only and is kept out of the
CSVs, where a list would be written as a Python repr.

het_pattern gained the skewed case. Fractions sitting just under the
upper cutoff mean a minority population carries the other allele at
roughly one minus the median; that was falling through to "unclear". It
now reports the minority percentage. Whether that is a minor strain or
contamination from another sample is for the lineage call and the species
screen to settle, so the wording says only what was measured.

## v1.84.0 - the sub-lineage call, and what it rests on

TB-Profiler names a lineage from barcode SNPs and records every marker it
checked, with how much of the read population carried each. The pipeline
read the names and threw the evidence away, so a sub-lineage resting on
two markers read exactly like one resting on twenty.

Each level of the call is now kept: the markers counted, their median and
minimum read percentage, and how many fall below 90 percent. A new
lineage_support.csv holds one row per level per sample, with the deepest
one flagged.

The interactive page gains a table covering every sample, sorted so the
thinnest evidence is at the top, and a per-sample breakdown level by
level with the reported sub-lineage highlighted. The spoligotype family
and SIT sit beside it as an independent typing; the two naming systems do
not map one to one, so no verdict is computed from the comparison.

The wording grades the evidence, never the biology. A call on two markers
is not wrong, it is thinly evidenced, and markers below 90 percent of
reads mean part of the population does not carry the lineage, which is
what a mixture looks like. Four states are reported: well supported,
thinly evidenced, below 90 percent, and conflicting, the last when two
different lineages are called at the same depth.

## v1.84.1 - the final sub-lineages, and nothing else

TB-Profiler reports a call at every depth, so one strain arrives as
lineage4; lineage4.2; lineage4.2.2; lineage4.2.2.2. Those are one call,
not four. Listing them all buried the answer: a genuine two-lineage
isolate read as seven lineages, and the reason line ran to three lines of
parent calls.

Only the end of each branch is reported now. Lineages_called, Sub_lineage,
N_lineages and the reason line all carry the branch ends alone, so the
sample above reads lineage3.1.1; lineage4.2.2.2.

Two things this fixed beyond the clutter. The sample report took the
single deepest call from that list, which hid lineage3.1.1 behind
lineage4.2.2.2 and reported a mixed infection as one strain; it now shows
both. And the support verdict tested only the deepest level, so it missed
a second branch ending higher up; it now compares branch ends and says
when two separate lineages were called.

Levels are ordered so a branch stays together rather than interleaving
with the other, and the page draws one chain per branch.

The red FAIL banner is gone from the sample card on the page. The verdict
is already carried by the colour of the sample in the list and on the
scatter, and it stays in mixed_infection_summary.csv and the flagged CSV;
the row above the sample's own figures only shouted.

## v1.85.0 - which of the two lineages is the majority

Reporting both final sub-lineages said an isolate carries two strains but
not which one most of it is. A lineage's own barcode SNPs are carried by
roughly that strain's share of the reads, so the marker percentage is the
answer and it was already being collected.

Each final sub-lineage is now reported with the share of reads carrying
its markers, the read depth at those positions, and, when there is more
than one, a majority or minority label. Ordered majority first:

  lineage4.2.2.2  100% of reads, depth 100  majority
  lineage3.1.1     83% of reads, depth 100  minority

The read depth is reported beside the share because a share means little
without it: 85% of six reads is not 85% of two hundred.

lineage_support.csv gains Median_marker_depth and Branch_role, and its
Is_deepest_call column becomes Is_final_sublineage. The two differ when
one branch ends higher than the other: with lineage3.1.1 beside
lineage4.2.2.2, only the second is the deepest level in the sample, but
both are final sub-lineages. Marking by depth labelled the lineage-3
branch as not a final call.

## v1.85.1 - the stale verdict is off the card

"Verdict by the fixed threshold" is what the old absolute cut-offs, 1
percent warn and 2.5 percent fail, would have said. It is kept so runs
stay comparable when a cohort shifts the relative thresholds, and it
belongs in the CSV, not on a sample's card.

On a cohort whose median sits above those cut-offs it says FAIL for
almost everything, including samples the screen passed. With the live
verdict removed from the card in v1.84.1, it was the only verdict left
there and contradicted the one that counts: 808_S137 is 1.42 MAD from the
cohort median and not an outlier, and its card said FAIL.

It stays in mixed_infection_summary.csv.

## v1.86.0 - one flag, for review

WARN and FAIL implied a severity ordering the evidence does not support.
Two main lineages and a high heterozygous count are different findings,
not a worse and a milder one, and ranking them forced a choice the data
cannot settle. A sample is now either PASS or FLAG, and FLAG means a
human should look at it. Why it was flagged stays in the reason, where
the detail belongs.

This also settles a rule that was indefensible. Under the cohort-relative
criterion a sample with two different main lineages was capped at WARN
unless its heterozygous count also cleared 3 MAD, so categorical evidence
of a mixed infection was being softened by the run's het distribution. A
second lineage now flags on its own, whatever the count.

Both the figure and the page mark where flagging starts, 2 MAD above the
cohort median; the 3 MAD line stays as a dotted reference.

**A silent failure fixed on the way.** EXCLUDE_MIXED read the Status
column as awk field NF-1. Three columns were appended to the summary
after it, so NF-1 had become Cohort_outlier and nothing ever matched:
EXCLUDE_MIXED=1 dropped no samples and reported no error. A field now
also contains a comma, which splitting on commas cannot parse at all.
The sample list is now built by reading the Status column by name with a
CSV parser. EXCLUDE_MIXED=1 drops the flagged samples; the old =2 does
the same thing, there being one level.

## v1.86.1 - the Kraken species screen uses one flag too

Same change as the mixed-infection screen, for the same reason. Too few
reads, a low MTBC share, a contaminant, human reads and unclassified
reads are different findings, not a worse and a milder one. A sample is
PASS or FLAG, and the reason says which it is.

Nothing downstream read the Kraken verdict, so no sample's treatment
changes. N_FAIL in 02b stays as it is: it counts samples Kraken itself
could not process, which is a run failure, not a judgement about the
sample.

--fail-mtbc-pct and --warn-mtbc-pct keep their names so existing
configuration still works. Both now flag; they differ only in the reason
they write.

## v1.87.0 - the species screen judges the reads Kraken could place

On this cohort the screen returned PASS 0, FLAG 144, which says nothing
at all. The cause was the metric, not the threshold. The run sits at a
median 86% MTBC with 10% unclassified and a top named non-MTBC of 0.01%,
so the missing fraction is reads Kraken could not place, which is normal
for a GC-rich genome against a standard database, and not another
organism. Every clean sample was failing a 90% bar it had no way to
clear.

MTBC is now judged as a share of classified reads. The same typical
sample is 86.0% of all reads and 95.6% of classified ones, and passes.
A sample that is genuinely not TB still fails on the same measure: 9.6%
MTBC with 50% unclassified is 19.2% of classified.

MTBC_pct_of_classified is a new column; MTBC_pct stays beside it.

**The contaminant was being hidden.** The checks for a named non-MTBC
species, for human reads and for unclassified reads sat in the else
branch of the MTBC test, so a sample whose MTBC share was low enough to
flag never ran them. A sample at 60% MTBC with 29% Staphylococcus
reported only its MTBC share: the one fact worth acting on was dropped
exactly when it mattered. Every check now reports independently, and
that sample names the Staphylococcus.

--fail-mtbc-pct is still accepted so existing configuration runs, but
with one flag level only --warn-mtbc-pct applies.

## v1.87.1 - a dead library is not a species finding

With the metric fixed the screen went from 144 flagged to 44, but most
of those were "too few reads to judge": libraries of 1, 5, 6, 29 and 70
reads. That is a sequencing failure the quality gate at step 5b already
owns, and it was arriving in the same undifferentiated list as the one
sample that turned out to be Mycolicibacter terrae rather than TB.

Flagged samples now carry a Flag_class of "too few reads" or "species
content", and the step counts them separately. The species findings are
printed first, because they are this screen's own and the only ones that
need a decision here; the thin libraries are listed by name on one line.

## v1.87.2 - the Kraken thresholds are reachable from the config

--max-other-pct, --max-human-pct and --max-unclassified-pct were
hardcoded defaults in collate_kraken.py that 02b never passed, so they
could not be changed without editing Python. They are now
KRAKEN_MAX_OTHER_PCT, KRAKEN_MAX_HUMAN_PCT and
KRAKEN_MAX_UNCLASSIFIED_PCT in 00_config.sh, with the same defaults, so
no verdict changes by itself.

This matters because, with the MTBC share now judged against classified
reads, the unclassified rule is what most of the remaining flags rest
on: a group of this cohort's samples sit at 20 to 24 percent unclassified
with more than 90 percent of their classified reads MTBC, and trip a 20
percent default by a little. Whether that is worth flagging is a
judgement about the run, which is why it belongs in the config rather
than in the code.

## v1.88.0 - the two screens now talk to each other

Four of this cohort's nine heterozygous outliers carry a named
non-tuberculous mycobacterium at 14 to 17 percent: M. simiae in
744_S129, M. fortuitum in 501_S75, M. chelonae in 706_S100, and 105_S2
with only 40.5 percent of its classified reads MTBC. Those reads are
mycobacterial, so they map to H37Rv at conserved loci and produce sites
that look heterozygous. A heterozygous count cannot tell that from a
second TB strain, and the two call for opposite actions: one sample is
contaminated, the other is a mixed infection.

Step 7b now reads kraken2_summary.csv. A flagged sample carrying a
non-MTBC species at or above 5 percent says so in its reason, in a new
Species_screen_note column and on its card:

  FLAG 744_S129: 50.18% het sites, ...; Mycobacterium simiae at 16.9%
  in the species screen: its reads map to conserved loci and can look
  heterozygous

The wording stops at what was measured. A mycobacterium in the sample
and a raised heterozygous count are two observations that fit together;
neither proves the reads are mismapped, and the reader decides. Samples
whose heterozygosity has no species explanation, 247_S51 among them with
two main lineages, are left to speak for themselves.

The threshold is --species-min-pct, default 5.

## v1.88.1 - a second lineage is reported with its share

"2 main lineages (lineage3.1.1; lineage4.2.2.2)" reads the same whether
the two are at 50/50 or at 100 and 12 percent, and those are different
findings: the first is a dual infection, the second is a minor population
that is more often contamination. The reason line now carries the share
of reads behind each call, majority first:

  2 main lineages (lineage4.2.2.2 100% of reads; lineage3.1.1 12% of reads)

The numbers were already in lineage_support.csv; they were just not where
the verdict is read.

## v1.88.2 - how much a second lineage actually rests on

Two cases in this cohort were being reported as plainly as a solid dual
infection.

232_S37's second lineage, lineage3.1, rests on a single barcode SNP at
depth 33, about three reads. One marker is not a lineage call, and it
read exactly like a call on ten. A branch with fewer than five markers
now says so, and so does a branch below depth 50.

501_S75's two calls are at 12.1 and 2.6 percent of reads. Labelling the
first "majority" implied it accounts for most of the sample when it
accounts for an eighth of it; most of that sample is not TB, which its
Mycolicibacterium fortuitum at 14.3 percent already suggested. Where the
larger branch is under 50 percent the line now says neither accounts for
most of the reads.

The verdict also notes when the smaller branch is a few percent of
reads, which is as consistent with carry-over between libraries as with
a second strain. It says that rather than choosing, because the data
does not choose.

## v1.89.0 - larger tips and bold sample IDs on the trees

The coloured tip symbols are drawn about 55 percent larger, in every
tree: circular and rectangular, cladogram and phylogram, with and
without the drug-resistance ring. One knob, TIP_SCALE, keeps the
circular and rectangular sizes in their existing proportion; set
TBG_TIP_SCALE to another number to go further or back.

Sample IDs are bold and black. They were #1F2937, a dark slate that
reads as grey next to the coloured symbols at these sizes.

Nothing else changed: the same geometry, colours, legends and layout.

## v1.89.1 - the annotation bars stop overlapping the sample IDs

In the rectangular cladogram the bars were drawn over the last character
or two of each label: 834_S161 read as 834_S16.

The room left for the labels was a flat 0.010 of tree depth per
character, with no reference to the font. Tip labels scale with the
space per row and reach a 6 mm cap on a tree this tall, where an
8-character ID is about 30 mm wide, so the allowance was roughly half of
what it needed. Bolding the IDs in v1.89.0 widened them further and
turned a marginal gap into a visible overlap.

The allowance now scales with the font size, floored at the old value so
a smaller font is never given less room than before. On this cohort it
goes from 0.115 to 0.203 of tree depth. Both rectangular paths use it,
phylogram and cladogram.

Tip symbols go from 1.55x to 1.8x.

## v1.90.0 - a circular cladogram that names the mixtures

tb_phylogeny_circular_cladogram_mixed is the circular cladogram with
the sub-lineages of each mixed isolate written out beside it:
3.1.1 + 4.2.2.2 rather than only a ring saying a mixture was found.
Which two lineages is the question a reader asks next.

The names sit outside the sample IDs, in red, with the room for the IDs
worked out per character and scaled to the font, the same calculation
that stopped the bars overlapping the labels in v1.89.1. The canvas is
wider and taller to hold them.

Only mixed isolates get a name; the rest are untouched. The drug-
resistance figures are unchanged, and step 13 picks the new one up by
itself since it globs its output directory.

## v1.91.0 - the figure is named tb_phylogeny_circular_cladogram_with_mixed

Two different builds went out as v1.90.0: the first put the sub-lineage
names on the circular drug-resistance figure, the second moved them to
the circular cladogram. Same file name, so the first one stayed in place
and kept producing
tb_phylogeny_circular_drug_resistance_with_sublineage. Any change to
what the pipeline produces gets its own version from here.

The figure is tb_phylogeny_circular_cladogram_with_mixed. The
drug-resistance figures carry no sub-lineage names.

Delete the stale output from the earlier build; the name changed, so it
will not be overwritten:

    rm -f results/phylogeny_visualization/tb_phylogeny_circular_drug_resistance_with_sublineage.*

## v1.92.0 - the mixtures are colours in the key, not text on the tree

tb_phylogeny_circular_cladogram_with_mixed no longer writes the mixed
sub-lineages in red beside the tips. Each mixture is now a colour of its
own in the Sub-lineage ring and a line of its own in the Sub-lineage key,
so the ring itself says which sub-lineages were mixed.

A mixture sits on neither family's ramp, so its colour is picked to lie
as far as possible in CIE Lab from every single-lineage colour and from
the other mixtures. Single sub-lineages keep exactly the colours they
had, and a mixed isolate no longer takes its primary call's colour on
this figure.

Past 14 entries the Sub-lineage key wraps into columns, so a long list
of mixtures does not run off the bottom of the canvas. With 11 entries
the other figures are unchanged.

## v1.93.0 - the phylogram gets the mixture colours too

tb_phylogeny_circular_mixed is the circular phylogram (real branch
lengths) with the same Sub-lineage key as
tb_phylogeny_circular_cladogram_with_mixed: each mixture its own colour
and its own line. Ten figures now.

Both mixed figures drop back to the height of their unmixed twins. The
extra height was for the red names that used to sit outside the tips;
with the mixtures in the key, and the key wrapping into two columns,
it only added whitespace. They stay wider for that second column.

## v1.94.0 - the rectangular pair gets the mixture colours too

tb_phylogeny_rectangular_mixed and
tb_phylogeny_rectangular_cladogram_mixed join the two circular ones:
same Sub-lineage key, each mixture its own colour and its own line.
Twelve figures.

The four drug-resistance figures are not in the set. They carry a
Cluster ring, a DR type ring and the per-drug panel, and no Sub-lineage
ring, so there is nothing on them to recolour. Giving them one would put
sub-lineage detail back on the drug-resistance trees, which is what
moving it to its own figure was for.

Internally the three builders now share one switch (MIXED_DETAIL) and
one helper (sub_ring_spec) for that ring, instead of a mixed_detail
argument threaded through each. The runner sets it from the job's
mixed = TRUE field, so a figure without that field is unchanged.

## v1.95.0 - a flag now says what it means

Step 7b gains an Interpretation column, shown on mixed_infection.html and
in the per-sample report, and the console separates the counts:

    PASS 94 | FLAG 13 (for review)
    of the 13 flagged, 4 carry a non-MTBC mycobacterium that accounts
    for the heterozygosity; those are contamination, not mixed infections

A non-MTBC mycobacterium maps to H37Rv at conserved loci, so its reads
surface as heterozygous sites - the signal this screen keys on. In this
cohort the samples carrying one showed no excess SNP distance to their
nearest relative (median 53 vs 48 in L4; within the divergent L3 tail
110.5 vs 73, Mann-Whitney p = 0.34), which is what you see when the
caller's consensus filter drops het sites before they reach a call. So
on such a sample the heterozygosity is evidence of contamination, not of
two tuberculosis strains.

A lineage call rests on barcode markers rather than het sites, so it is
separate evidence and still reported: 501_S75 reads "more than one
lineage called; heterozygosity attributable to non-MTBC mycobacterial
reads". Nothing is dropped or hidden - only the reading changes.

Only mycobacterial contaminants downgrade a flag. A distant organism
such as Staphylococcus cannot map to H37Rv, so 832_S159 keeps its
unexplained-heterozygosity reading.

Two smaller fixes. EXCLUDE_MIXED's comment still described levels 1 and 2
as dropping FAIL and WARN separately; they were collapsed into one FLAG,
so both levels now drop all 13 and the comment says so. And
tb_phylogeny_circular_cladogram_with_mixed is renamed
tb_phylogeny_circular_cladogram_mixed to match the other three; delete
the old output, which the new name will not overwrite:

    rm -f results/phylogeny_visualization/tb_phylogeny_circular_cladogram_with_mixed.*

## v1.96.0 - allele fraction decides, not the contaminant's presence

v1.95.0 credited a contaminating mycobacterium with the heterozygosity
whenever one was present above 5%. That was too blunt and it got 105_S2
wrong: 68.04% of sites heterozygous, excused on a 7.7% contaminant.

A contaminant at X% of the library puts het sites near allele fraction
X, so the allele fractions decide. On this cohort the test is sharp -
the ratio of median allele fraction to contaminant share:

    501_S75    AF 0.157  contaminant 14.3%   1.10x   contamination
    706_S100   AF 0.122  contaminant 15.7%   0.78x   contamination
    744_S129   AF 0.171  contaminant 16.9%   1.01x   contamination
    105_S2     AF 0.361  contaminant  7.7%   4.70x   two strains

A contaminant is credited only when the median allele fraction is within
2.5x its read share (--contam-af-ratio) and fewer than 30% of het sites
are balanced 0.25-0.75 (--contam-max-balanced). 105_S2 fails both: 4.7x,
and 64% of its sites balanced. It now reads "a 7.7% contaminant is
present but cannot account for these allele fractions": three samples
attributed to contamination, not four.

105_S2 joins 606_S90 (51% balanced) and 613_S96 (91% balanced) as a
mixture candidate, and carries the cohort's second-highest heterozygous
fraction.

Also fixed: a sub-lineage call was added to Reason only when nothing
else had already flagged the sample, so 108_S5 and 217_S25 never showed
theirs while the Interpretation column did - the same CSV contradicted
itself. Step 7b and step 13 now both report 9 isolates with more than
one lineage called.

## v1.97.0 - step 16: sample flow

How many libraries were sequenced, how many reached the analysis, and
where every one that dropped out was lost. results/sample_flow/:

    sample_flow.pdf / .svg   the diagram
    sample_flow.csv          one row per library: fate, gate, reason
    sample_flow.txt          the same cascade as text, samples named

The counts are reconstructed from the records each gate already writes -
the trimmed reads, the Qualimap reports, low_quality_samples_rejected.csv
and mixed_infection_summary.csv - so the diagram cannot drift from the run
it describes. Nothing is recorded specially for it.

Where a library disappears between two stages and no step wrote down why,
it is counted under "no recorded reason" instead of being assigned a
plausible one. A gap that shows is a prompt to record it; a guessed
reason is a wrong number in a paper.

The mixed-infection and species screens are advisory, so the final box
says how many analysed samples carry each flag rather than removing them.
With EXCLUDE_MIXED set, the screen becomes a real gate and the diagram
follows.

Runs last, after step 15. SAMPLE_FLOW_DIR moves the output,
SAMPLE_FLOW_TITLE changes the heading.

## v1.98.0 - the flow reads every failure log, not one

v1.97.0 read only low_quality_samples_rejected.csv, so everything lost
before the coverage filter came out as "no recorded reason". The reasons
were on file all along - each step writes its own Sample,Status,Reason
log. All nine are read now:

    fastp_zero_reads_dropped.csv          zero reads, corrupt input,
                                          stalls, non-zero exits
    snippy_failed_samples.csv
    qualimap_failed_samples.csv
    low_quality_samples_rejected.csv
    rejected_by_snp_count.csv
    consensus_failed_samples.csv
    tbprofiler_failed_samples.csv
    tbtamr_failed_samples.csv
    dr_gene_coverage_failed_samples.csv

Two gates the first version missed are now stages of their own: variant
calling (Snippy) and mapping QC (Qualimap). The SNP-count rejections from
step 7 are reported beside the coverage filter's.

A sample is explained first by the log of the step that dropped it, then
by any other log, which is named: "Corrupt input (recorded by fastp)".
"No recorded reason" is kept for the case where no step wrote anything,
and should now be rare.

## v1.99.0 - the flow diagram reads as a CONSORT chart

Exclusions now hang off the arrow between two stages, at the gate where
the samples actually left, instead of sitting beside the stage below
them. The 28 libraries lost to trimming branch off the arrow from
"Libraries sequenced" to "Read trimming", not beside "Read trimming",
which read as though they had been excluded one gate late.

The gap between two boxes grows to hold its exclusion box, so the
geometry follows the content however many reasons a gate records.

Also: counts right-aligned in each box, a subtitle giving the retained
percentage, a lighter palette, and a caption carrying the figure's
provenance into a supplement.

## v2.0.0 - step 16 also draws the pipeline's own workflow

results/sample_flow/pipeline_workflow.pdf and .svg: what the analysis
does, in order, with the tool and version behind each step - the methods
figure a paper needs. Written on every full run, after everything else.

Versions are read from the run's log, and the optional callers are
detected from their output directories, so the figure describes the run
that produced it rather than the pipeline in the abstract. With Mykrobe
absent the box reads "TB-Profiler and tbtAMR in parallel"; with both
absent, "TB-Profiler".

Two columns, so it is a page rather than a scroll, with the phase name
above each band. Step 16 is now "Workflow figures" and writes both it and
the sample flow.

WORKFLOW_TITLE and WORKFLOW_SUBTITLE override the headings.

## v2.1.0 - the workflow figure carries the sample counts

pipeline_workflow.pdf/.svg now shows how many libraries are still in at
each step, and how many that step removed:

    Adapter and quality trimming        -28   n = 144
    Coverage and depth filter           -37   n = 107

The count carries forward through steps that remove nobody, so the
reader can see where the cohort narrows without cross-referencing a
second figure. Methods and attrition read together.

Both figures take their counts from sample_flow.csv, which step 16
writes before drawing either, so the two can never disagree. Without
that file the workflow draws as before, with no counts.

The subtitle reports both ends of the cascade: "107 of 172 libraries
analysed".

## v2.2.0 - the workflow figure reads the real version strings

00_config.sh logs each tool's own --version output, and no two agree:
"fastp 0.23.4", "QualiMap v.2.3", "TBProfiler version 6.2.1",
"multiqc, version 1.21", "IQ-TREE multicore version 3.0.1 for Linux",
and mafft prints "v7.520 (2023/Feb/10)" without naming itself at all.

The old parser only matched "name version" on a line of its own, so it
would have found three of the ten. It now matches by tool name with the
hyphens and underscores removed, falls back to the fixed order the tools
are logged in for a line that never names itself, and skips NOT FOUND.
All ten parse. With no log, or no version block, the figure draws
without versions rather than failing.

## v2.3.0 - coverage rejections are banded, not listed one per sample

Each coverage rejection carries that sample's own depth and breadth, so
37 rejections produced 25 "reasons" that all said the same thing in
different numbers. Listed one per line they buried the finding. Banded,
the shape of the failure is the finding:

     9  no reads mapped (0x, 0% of the genome at 10x)
    17  below 0.5x mean depth (max 0.34x), at most 0.33% at 10x
     7  1.1-2.5x mean depth, 0.05-4.2% at 10x
     2  5.8-8.6x mean depth, 17-38% at 10x
     2  depth passed, only 55% of the genome at 10x

Ordered by how badly each library failed, not by how many did. The bands
and their ranges are computed from the run's own numbers, so they stay
truthful on a cohort that fails differently.

Banding applies to the figure and the console. sample_flow.txt keeps the
bands and then every reason as the step recorded it, and sample_flow.csv
still names each library with its exact string. Nothing is lost.

A reason that is not depth-and-breadth is left alone, and a gate with six
or fewer distinct reasons is not banded at all - the 28 fastp rejections
still read as one line.

## v2.4.0 - both figures are 16:9 slides

Both are now 13.333 x 7.5 inches, the standard widescreen slide, with type
sized to be read from the back of a room: 24pt titles, 25pt sample counts,
14pt step labels. Drop either straight onto a slide at full bleed.

The sample flow runs left to right across the top, with each gate's
exclusions dropped straight down beneath the arrow where they left. The
provenance caption is gone from the figure; sample_flow.csv still names
every excluded library and sample_flow.txt still carries every reason as
recorded.

The workflow runs in three columns, each step coloured by its phase, with
the phases named in a legend that wraps rather than running off the slide.
Step labels are shortened for the slide ("Adapter and quality trimming"
becomes "Read trimming") and a tool note is cut to one line, because a
second line costs a row of height on every box. The long forms stay in
this README and in the pipeline itself.

Figure geometry is derived from the content: the grid shrinks to fit the
canvas rather than overflowing it, and labels wrap to the width actually
left after the counts are placed.

## v2.5.0 - both figures back to portrait

Vertical again, as the earlier ones were, and both on a letter-width page
(8.5 in) whose height is computed from the content rather than fixed. Nothing
is squeezed to fit a canvas: if a reason line or a step label needs another
row, the page grows.

sample_flow.pdf is a proper CONSORT diagram: the cascade runs top to bottom in
one column, and each gate's exclusions branch off to the right of the arrow
they left on, so an exclusion panel can be as tall as it needs without
stretching the column. The sample count sits on the title line rather than the
box centre, which keeps the note underneath from running beneath the digits.

pipeline_workflow.pdf runs down two columns, each box coloured by its phase,
with the phases named in a legend at the foot that wraps instead of running off
the page.

Type is sized to be read: 19 pt titles, 20 pt sample counts, 13 pt step
labels, 10.5 pt exclusion reasons. The provenance caption stays removed.

Every box is the same height, so one label that wraps makes all of them taller.
Four workflow labels are therefore shortened ("Combined QC, per-sample reports
and figures" becomes "QC, reports and figures"); the other fifteen keep their
full names. The long forms are in this README and in the pipeline itself.

## v2.6.0 - virulence steps on the workflow figure

The workflow figure carried one box, "Resistance-gene coverage and virulence
genes", for work that is seven scripts and most of step 6f's runtime. It now
has a phase of its own:

  Virulence gene catalogue    VFDB and Mycobrowser coordinates
  Per-gene depth and breadth  callable fraction per gene
  Virulence variants          variants in callable regions only
  Selection and burden        pN/pS per gene, variants per isolate
  Virulence master table      one row per gene, figures and report

"Resistance-gene coverage" stays under Typing and resistance, where step 6e
belongs; the virulence work is step 6f and reads as its own phase.

The legend at the foot is gone. Phases are now named in the figure, above the
first box of each block, with a rule in the phase colour: a reader no longer
has to match a colour against a list at the bottom of the page to find out
what a block of the pipeline is for. Where a phase runs over the column
break, the second heading says "(cont.)" so it does not read as two phases
with the same name. Arrows join steps within a phase; the heading marks the
move between them.

The two columns are split wherever the headings balance them best, rather
than at a fixed halfway point.

## v2.7.0 - both figures redrawn as presentation cards

Same portrait layouts, new visual language. Outlined boxes and hairline rules
wash out on a projector, so both figures are now white cards on a lightly
tinted page, each with a soft shadow, a coloured spine down its left edge and
its sample count in a filled badge. A dark rule runs across the top of the
page.

On the workflow sheet the phase names are filled banners in the phase colour
with white type, in place of coloured text beside a rule, and the connectors
between steps are small chevrons rather than drawn arrows.

On the sample flow the final "Analysed" card is green so the endpoint of the
cascade reads at a glance, and the exclusion cards are a warm tint with a red
spine, connected to the arrow they left on.

Stage cards were widened so no step title wraps, which also shortens both
pages: the flow is 8.5 x 12.5 in and the workflow 8.5 x 14.8 in.

Two labels are shortened for the column width ("Mask repeats, PE/PPE and
PGRS" becomes "Mask repeats and PE/PPE"); the long forms stay in this README
and in the pipeline. The "Analysed" note is shortened the same way.

## v2.8.0 - the workflow figure is now a dependency graph

The workflow was drawn as two columns read top to bottom, which is a list, not
what the pipeline is. The pipeline is a directed graph: fastp feeds four
branches at once, three resistance callers run in parallel and converge on the
concordance step, and the per-sample report pulls from five places. A list
cannot show any of that.

pipeline_workflow.pdf is now that graph. Steps are laid out in rows by how far
they are from the raw reads (longest-path layering), ordered across each row
by a barycentre sweep to keep crossings down, and joined by orthogonal edges
with rounded corners. An edge spanning more than one row is taken out to a
side lane on the nearer margin, so it does not cut through the rows between;
those edges are drawn lighter so they read as routing rather than as steps.

Two changes to what the figure claims:

The sample count is now shown only where it changes - 172, 144, 107 - instead
of a badge on all twenty-four boxes. Repeating "107" twenty times said
nothing and crowded the titles.

The resistance callers take trimmed reads for the samples the coverage gate
kept. Drawing both edges meant three lines running the length of the page, so
the figure keeps the gating edge and the boxes say "reads of the kept set".

The page is 15.4 x 16.6 in - a graph needs the width. The CONSORT sample-flow
figure is unchanged at 8.5 x 12.5 in.

## v2.9.0 - two-part cards on the workflow graph

The graph layout is unchanged. Each step is now drawn as a two-part card: a
solid header in the phase colour carrying the step name in white, and a white
body below it carrying the tool and version. A coloured header reads at a
glance and across a room; a thin coloured spine on a white box does not.

The sample count sits on the header for the five steps where it changes, in
white on the colour, with the drop below it in red.

Each card is as tall as its own header plus one common body, rather than every
card being stretched to the tallest. A one-line title no longer leaves a block
of empty white underneath it. Rows are still pitched on the tallest card, so
nothing collides.

## v3.0.0 - edges routed through channels, larger type

Two changes to the workflow graph.

Type is larger throughout: 22pt title, 13pt step names, 14pt counts, 10.5pt
tool lines, 11pt legend. The cards widened to 2.62 in to hold it.

Edges that skip a row no longer go out to the page margin and back. Each one
is now broken into one-row hops through invisible waypoints, and every
waypoint takes a slot of its own in the row it passes through. A long edge
therefore gets a clear vertical channel between the cards and runs straight
down it. This is the step that makes a layered graph readable: the margin
lanes meant an edge from the coverage filter to the per-sample report
travelled the full width of the page twice, and no reader could follow it.

The waypoints also take part in the barycentre sweep, so the columns arrange
themselves around the edges rather than the edges being bent around fixed
columns. That is why the spacing differs from v2.9.0.

The legend's height is now measured before the page is sized, so a second row
of phase chips no longer runs off the bottom edge.

The page is 16.8 x 19.0 in. The channels need the width; crossing edges in
less space would be the thing that confuses.

## v3.1.0 - no chrome on the graph, the sample flow is a funnel

pipeline_workflow.pdf has no title, subtitle or legend: a figure for a paper
is labelled by its caption, not by type inside the frame. The space that
freed went into type - 14.5pt step names, 15.5pt counts, 11.5pt tool lines -
and the cards widened to 2.90 in to hold it. The phase colours now have no
key in the figure; the phases are listed in this README.

sample_flow.pdf is a different figure. The cascade is drawn as a proportional
funnel: each bar's width is its share of the libraries sequenced, so the
attrition is visible before a single number is read. The flow between stages
is a ribbon that splits - the part that carries on narrows into the next bar,
the part excluded peels off to the right into its panel. A column of
equal-sized boxes cannot show that 37 % of the run was lost; this does.

Stage names and notes are right-aligned to the left of the funnel, counts sit
inside the bars in white, and the exclusion panels keep the red header.

The flow is 11.8 x 13.2 in and the workflow 18.3 x 17.7 in.

## v3.1.1 - step 16 finds a Python that can draw

Step 16 called a bare `python3`, so it inherited whatever conda environment
the shell happened to be in. Launched from one without matplotlib the step
failed, on a machine where several other environments had it. It now probes,
in order: $TBG_PYTHON, the current python3, then the multiqc, tbprofiler,
transmission, consensus and kraken2 environments and conda's base. The first
that imports matplotlib runs the figures, and the step prints which. If none
has it, the step says so and gives the one-line conda install rather than a
traceback.

## v3.2.0 - the workflow graph reads at a glance

Type in pipeline_workflow.pdf: step names 21.5pt (was 10.5), counts 22.5pt
(was 11), tool lines 17pt (was 8.5). The drop markers (-28, -37) were pinned
at 9.5pt and never followed the rest; they now scale with the tool line.
Cards widened to 3.70 in so the larger names do not wrap three deep. The page
is 22.7 x 28.7 in; the name size against the page width is 0.95 pt/in, where
v3.0.0 was 0.71, and that ratio is what decides whether the figure reads when
it is shown whole.

Two defects the larger type exposed, both fixed:

- wrap() broke only on spaces, so "Maximum-likelihood", "Resistance-gene" and
  "Mixed-infection" ran past their cards with nowhere to break. It now breaks
  after a hyphen when a word alone is wider than its box. Every label was
  then measured against its own card with matplotlib's renderer rather than
  judged by eye: 0 of 50 overflow.
- A tool line longer than one line was cut with an ellipsis, so six cards
  read "reads of the kept set...", "agreement per drug and...". Two lines are
  now allowed, which is enough for every tool line in the figure.

## v3.2.1 - the connecting arrows carry weight

The edges in pipeline_workflow.pdf were drawn at 52 % of their phase colour
and 1.7 pt. That was set when the page was 18 in wide; at 22.7 in they read as
grey hairlines. They are now 88 % of the phase colour at 3.4 pt, and the
arrowheads grew with them (0.19 to 0.34 in across). The colour still tells you
which phase an edge feeds, so the graph is no harder to follow, only visible.

The funnel ribbons in sample_flow.pdf had the same problem and were lifted
too: the kept flow from 0.20 to 0.30 alpha, the excluded flow from 0.30 to
0.42. They stay translucent on purpose, so that a ribbon crossing a bar does
not hide it.

## v3.2.2 - the count no longer lands on the title

"172" sat on top of "Raw FASTQ reads". The cause was the wrapper: it counted
characters and multiplied by an assumed mean character width, and the space
reserved for the count badge (1.02 in) had been calibrated when the count was
11 pt. At 22.5 pt the badge is wider than the reserve, so the title was
allowed to run under it.

Rather than re-tune the guess, the figure now measures. text_width() asks
matplotlib's renderer for a string's width in inches, and wrap_fit() breaks a
label to a width in inches rather than a count of characters - on spaces, then
on hyphens. The badge's own width is measured per card and subtracted from
what the title may use, so a title cannot reach the count whatever the font
size or the number of digits.

Checked afterwards: of every title and tool line in the figure, 0 overflow
their card or reach their badge. The measurement also freed space that the
character guess had been wasting, so "Alignment quality" and "Sample flow
figures" now sit on one line each.

## v3.3.0 - two corrections and a self-test

**The nine empty libraries are no longer called a mapping failure.**
sample_flow.py reads step 3's combined_trimmed_fastq_summary.csv and, for a
library that reached the coverage gate with fewer than 1000 reads and a 0x
depth, reports "no usable reads from sequencing (N reads after trimming)"
instead of "no reads mapped (0x, 0% of the genome at 10x)". Both statements
are true of the alignment; only the second says where the run actually lost
the sample. They band into one line, so the gate's breakdown still sums to
the drop. With no trimmed summary on disk nothing is reclassified.

**Kraken percentages are suppressed below --min-reads.** A library of one
read was reporting Top_nonMTBC_pct = 100.0, which reads as "100 % human
contamination" to anyone quoting kraken2_summary.csv. Every composition
column is now blank below the threshold; Total_reads and Flag_class still
say what happened, so nothing is hidden, only nothing is overstated.

**selftest.py, and `TB-Genomica_pipeline.sh --selftest`.** 21 checks over the
reporting layer, against built-in fixtures: no data, no reference, no conda
environment beyond a Python with matplotlib. It covers what breaks quietly -
every .py compiles and every .sh parses; the flow figure's stages never rise
and every excluded library has a named reason whose bands sum to the drop;
every label in the workflow figure fits its card; the Kraken gate blanks a
one-read library and leaves a 60k-read one alone.

It was tested by breaking things: un-gating the Kraken percentages, removing
the wrapper, dropping a library from a band and inflating a stage count are
each caught by the check that should catch them.

pipeline_diagram.py also checks label fit on **every** run now, not only
under the self-test, and names any label that does not fit on stderr.

Not done here, and both need you: step 14 is skipped for want of networkx
(`conda install -n transmission_env -c conda-forge networkx`), and the
index-hopping check on the seven samples with a 2.6-10.1 % minor sub-lineage
needs the sample sheet with index sequences and run IDs.

## v3.4.1 - the self-test could not find a Python that draws

`--selftest` reported "needs a Python with matplotlib" on a cluster where ten
conda environments had it.

Both the step 16 probe and the runner's own built their candidate paths as
`$(conda info --base)/envs/<name>/bin/python3`. But `envs_dirs` is
configurable and on a shared system it rarely sits under the base install: on
the machine this surfaced on, the base is `/software/conda/mambaforge/24.3.0`
while the environments live under `/gpfs/project/<user>/conda/envs`. Every
candidate path was therefore wrong, and the probe fell through to a failure
message that pointed at the wrong problem.

Both now read `conda config --show envs_dirs` and scan the directories it
lists, falling back to the base install. The same probe runs step 16, so this
would otherwise have failed after everything else in a long run had finished.

## v3.5.0 - single-end libraries, and several samples at once

**Single-end libraries run through every step.** ENA and SRA publish a
single-end run as a bare `SAMPLE.fastq.gz` with no mate suffix, and discovery
recognised four paired spellings and nothing else, so those libraries were
invisible. On one public cohort that was 74 of 3,369 samples. They are now
found, and carried as single-end the whole way: fastp writes the trimmed
output back as a bare `SAMPLE.fastq.gz` rather than `_R1`, so every later step
rediscovers it as single-end instead of meeting a pair with a missing mate.
Kraken2 classifies them unpaired, Snippy maps them with `--se`, and the three
resistance callers each take one read file. `INCLUDE_SINGLE_END=0` restores
paired-only discovery. [Section 4b](#4b-read-file-naming-and-single-end-libraries)
has the naming rules and a warning about mixing them with paired-end data in
one transmission analysis.

**Steps 2, 4 and 6a can run N samples side by side.** Every per-sample tool
stops scaling well short of a large machine's core count, so one sample given
48 cores leaves most of them idle and the sequential loop, not the work, is
what costs weeks on a few thousand samples. Pools default to 1, which is the
old behaviour exactly. [Section 5b](#5b-running-several-samples-at-once) has
the memory guidance and what changes above 1.

Three things the pools needed. TB-Profiler uses fixed temporary names beneath
its working directory, so concurrent samples sharing one overwrite each other;
it now gets a directory per sample, and so does fastp. A subshell cannot write
to its parent's variables, so each worker records its own outcome in a status
file and the parent tallies them afterwards. And the failure CSVs are appended
under `flock`: without it concurrent writers lose rows or interleave them
mid-line, which 40 simultaneous writers reproduce reliably.

## v3.5.1 - `00_config.sh` could not be sourced on its own

The config sets `set -euo pipefail` itself and then read `$SCRIPT_DIR` in four
places. Every step script exports that variable first, so the pipeline worked;
anything that sourced the config directly aborted on the first of the four
under `set -u`.

The four now fall back to `_TBG_SCRIPT_DIR`, which the config derives from its
own `BASH_SOURCE`. Worth recording how this was found: the v3.5.0 discovery
checks had been passing only because `SCRIPT_DIR` was reaching the test process
by another route. Re-run under `env -u SCRIPT_DIR`, all four failed. A test
that depends on an inherited variable is testing the environment, not the code.

## v3.6.0 - the dendrograms are single linkage

A cluster is defined as the connected components of the <=12-SNP graph, and
cutting a **single**-linkage tree at height h returns exactly those components.
Under average linkage, used until this version, the dendrogram drawn beside the
cluster tables did not agree with them: in a 107-isolate cohort three isolates
sat inside the reported clusters and outside the coloured branches, so the
tables said 28 isolates clustered and the figure coloured 25. The cluster count
was 10 either way, so checking counts did not reveal it.

Node labels now give the largest pairwise distance among the isolates below
that node, as `max N SNPs`, instead of the linkage merge height, which produced
impossible values such as "4.7 SNPs" and understated a cluster's spread.
[Section 6b](#6b-how-a-cluster-is-defined-and-what-the-figures-draw) has the
reasoning and what to do if you prefer another linkage for a figure of your own.

## v3.6.1 - one colour per cluster, in every figure

Clusters are drawn by two different programs, and each had its own palette, so
seven of ten clusters changed colour between the transmission figures and the
tree figures: C1 was red in one and blue in the other. Anyone comparing two
figures of the same paper was following a different colour for the same
isolates. Both now read one list, identical entry for entry, and `--selftest`
fails if they drift apart.

The R legend was also ordered C1, C10, C2 ... because the script sorted the
cluster levels numerically but never made the column a factor, so ggplot
re-sorted them as text and C10 landed second. Reading the key in sequence
therefore gave nine labels before C10 appeared. Setting the factor levels is
not enough on its own here, since the ring builder rebuilds the data frame and
`gheatmap` reshapes it; the order is now pinned in the scale's own `breaks` and
`limits`, with absent categories dropped.
[Section 6c](#6c-one-colour-per-cluster-in-every-figure) has the detail.

## v3.7.0 - the virulence analysis is one file

Seven modules became `virulence.py`. Step 6f calls it and nothing else needed
to change. Each old module's command line is kept as a sub-command, because the
reason for them has not gone away: redrawing a figure reads tables already on
disk and takes seconds, where re-running the analysis takes about seventeen
minutes, almost all of it the coverage pass.
[Section 6d](#6d-the-virulence-analysis-is-one-file) lists the sub-commands.

Two Benjamini-Hochberg implementations had to survive the merge. They are both
correct BH and they agree exactly when no p-value is `None`, but one tolerates
`None` and returns `None` for those entries while the other raises on it and
caps at 1.0. Letting either replace the other would have changed q-values
across the virulence tables without failing anything, so each call site keeps
the one it was written against and `--selftest` checks that they still differ
in the right way. Every other duplicate was identical or a strict superset, and
one copy is kept.

`--selftest` grew from 21 checks to **53**, adding sample discovery, the
linkage-matches-clusters identity, the two palettes, and the merge itself.
