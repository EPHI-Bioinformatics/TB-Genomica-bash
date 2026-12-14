# TB-Genomica (bash)

**Whole-genome sequencing analysis pipeline for *Mycobacterium tuberculosis***

TB-Genomica takes paired-end Illumina reads from *M. tuberculosis* isolates and produces:

- read quality reports before and after trimming
- variant calls against the H37Rv reference
- per-sample coverage QC and a list of samples that pass
- lineage, drug-resistance and spoligotype predictions (TB-Profiler)
- masked whole-genome consensus sequences
- a maximum-likelihood phylogeny (IQ-TREE)
- pairwise SNP distances, transmission clusters and publication-ready figures
- one combined MultiQC report

It is written in plain Bash and Python, uses one conda environment per tool, and can be stopped and resumed at any step.

---

## Contents

1. [Workflow overview](#1-workflow-overview)
2. [Requirements](#2-requirements)
3. [Installation](#3-installation)
4. [Preparing your project](#4-preparing-your-project)
5. [Running the pipeline](#5-running-the-pipeline)
6. [Step-by-step description](#6-step-by-step-description)
7. [Transmission analysis](#7-transmission-analysis)
8. [Output files](#8-output-files)
9. [Configuration and thresholds](#9-configuration-and-thresholds)
10. [Resuming and re-running](#10-resuming-and-re-running)
11. [Troubleshooting](#11-troubleshooting)
12. [Known issues](#12-known-issues)
13. [Tools and citations](#13-tools-and-citations)
14. [Contact](#14-contact)

---

## 1. Workflow overview

```mermaid
flowchart TD
    A["Raw FASTQ reads"] --> B["01 Raw read stats"]
    A --> C["02 fastp trimming"]
    C --> D["03 Trimmed read stats"]
    C --> E["04 Snippy mapping and variant calling"]
    E --> F["05 Qualimap BAM QC"]
    F --> G["05b Coverage filter"]
    G --> H["06 TB-Profiler: lineage and drug resistance"]
    G --> I["07 Variant filtering: RLC mask"]
    I --> J["08 Masked consensus"]
    J --> K["09 MAFFT alignment"]
    K --> L["10 IQ-TREE phylogeny"]
    J --> M["Transmission analysis"]
    H --> M
    C --> N["11 MultiQC report"]
    F --> N
    H --> N
    L --> N
````

| Step | Script | What it does | Main tool |
|------|--------|--------------|-----------|
| 0  | `00_config.sh` | Paths, conda environment names, thresholds (sourced by every step) | – |
| 1  | `01_analyze_reads_counts_length.sh` | Counts reads and read lengths in raw FASTQ | awk |
| 2  | `02_fastp.sh` | Quality and length trimming | fastp |
| 3  | `03_analyze_trimmed_reads.sh` | Counts reads and read lengths after trimming | awk |
| 4  | `04_snippy.sh` | Maps reads to H37Rv and calls variants | Snippy |
| 5  | `05_qualimap.sh` | Coverage and mapping QC of each BAM | Qualimap |
| 5b | `05b_quality_filter.sh` | Keeps samples with enough depth and breadth | – |
| 6  | `06_tbprofiler.sh` | Lineage, drug resistance, spoligotype | TB-Profiler |
| 7  | `07_tb_variant_filter.sh` | Removes variants in repetitive / low-confidence regions | tb_variant_filter |
| 8  | `08_consensus.sh` | Builds a masked, reference-length consensus per sample | bcftools |
| 9  | `09_mafft_alignment.sh` | Multiple sequence alignment of consensus genomes | MAFFT |
| 10 | `10_iqtree_phylogeny.sh` | Maximum-likelihood tree with branch support | IQ-TREE 3 |
| 11 | `11_multiqc.sh` | Combines QC from all steps into one HTML report | MultiQC |
| –  | `transmission_dynamics.py` | SNP distance matrix, clusters, figures | Python |
| –  | `tb_figures.py` | Plotting functions used by `transmission_dynamics.py` | matplotlib / networkx |
| –  | `TB-Genomica_pipeline.sh` | Runs steps 1–11 in order | – |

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
```

> **Tip:** `mamba create ...` is much faster than `conda create ...` if you have mamba.

Python environment for the transmission analysis:

```bash
conda create -y -n transmission_env python=3.11 numpy pandas scipy networkx matplotlib biopython graphviz
```

`graphviz` is optional; it gives a cleaner layout for the MST figure.

### 3.4 Check the installation

```bash
conda env list
```

All ten tool environments should be listed. `TB-Genomica_pipeline.sh` also checks this before it starts.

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
- Every sample needs both R1 and R2. Single-end samples are trimmed, but Snippy (step 4) skips them.

---

## 5. Running the pipeline

### 5.1 Run everything

```bash
cd ~/TB_project/scripts
bash TB-Genomica_pipeline.sh
```

The runner:

1. checks that `raw_reads/` contains FASTQ files
2. checks that all conda environments exist
3. runs steps 1 → 11 in order, showing a progress bar
4. writes a full log to `logs/tb_genomica_<date>_<time>.log`

If a step fails, the runner prints a warning and continues with the next one, so always check the log.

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

## 6. Step-by-step description

### Step 1: Raw read statistics
`01_analyze_reads_counts_length.sh`

Counts reads and calculates minimum, maximum and mean read length for R1 and R2 of every sample. A missing or unreadable R2 is recorded as `NA`.

**Output:** `results/csv_output/combined_raw_fastq_summary.csv`

### Step 2: Trimming with fastp
`02_fastp.sh`

Removes low-quality bases and short reads (defaults: quality < Q20, length < 50 bp). Adapters are detected automatically. Samples with no reads left after trimming are dropped and logged.

**Output:**
- `results/fastp_trimmed/SAMPLE_R1.fastq.gz`, `SAMPLE_R2.fastq.gz`
- `results/fastp_trimmed/SAMPLE.fastp.html` / `.json` (per-sample report)
- `results/csv_output/fastp_zero_reads_dropped.csv`

### Step 3: Trimmed read statistics
`03_analyze_trimmed_reads.sh`

Same as step 1, on the trimmed reads. Compare with step 1 to see how much was removed.

**Output:** `results/csv_output/combined_trimmed_fastq_summary.csv`

### Step 4: Mapping and variant calling with Snippy
`04_snippy.sh`

Maps trimmed reads to H37Rv and calls SNPs and small indels (minimum depth 10, minimum quality 30). Samples run one after another, each using all CPU threads. At the end, it lists any sample that has reads but no Snippy result.

**Output:** `results/snippy_variants/SAMPLE/` containing `SAMPLE.vcf`, `SAMPLE.bam` and the other Snippy files.

### Step 5: BAM quality control with Qualimap
`05_qualimap.sh`

Measures mapping rate, mean depth and genome coverage for every BAM, using the H37Rv GFF.

**Output:** `results/qualimap_qc/SAMPLE/genome_results.txt` and `qualimapReport.html`

### Step 5b: Coverage filter
`05b_quality_filter.sh`

Reads each Qualimap report and keeps a sample only if it has **both**:
- mean depth **≥ 20X**
- **≥ 90%** of the genome covered at ≥ 10X

The passing samples are written to `high_quality_samples.txt`. **Steps 6–10 only use samples in this list.**

**Output:**
- `results/csv_output/high_quality_samples.txt`
- `results/csv_output/sample_qc_metrics.csv` (depth and breadth of every sample, PASS/FAIL)
- `results/csv_output/low_quality_samples_rejected.csv` (with the reason)

### Step 6: Lineage and drug resistance with TB-Profiler
`06_tbprofiler.sh`

Runs TB-Profiler on each high-quality sample, with spoligotyping. Results are collated into summary tables, including the metadata file used by the transmission analysis.

**Output (in `results/tbprofiler_results/`):**
- `reports/results/SAMPLE.results.json` / `.txt` / `.csv`
- `tbprofiler_summary_final.csv`: lineage, drug-resistance type and resistance mutations per sample
- `spoligotype_summary.csv`: binary, octal, family and SIT
- `transmission_dynamics_metadata.csv`: sample, family, main lineage, DR type

### Step 7: Variant filtering
`07_tb_variant_filter.sh`

1. Creates a BED mask of regions where variant calls are unreliable in *M. tuberculosis* (repetitive, PE/PPE and low-confidence regions; the `farhat_rlc` list from Marin *et al.* 2022).
2. Rejects samples with fewer than **50** raw variants. Very low counts usually mean a failed sample or a non-MTB sample.
3. Removes variants that fall in the masked regions.

**Output:**
- `results/tb_filtered_vcf/SAMPLE_snps.filtered.vcf`
- `results/masking_regions/Merged_farhat_rlc.bed`
- `results/csv_output/rejected_by_snp_count.csv`

### Step 8: Masked consensus genomes
`08_consensus.sh`

Applies each sample's filtered SNPs to the H37Rv sequence and replaces masked regions with `N`. Only SNPs are used, so every consensus is exactly the length of H37Rv (4,411,532 bp) and the genomes line up position by position.

**Output:**
- `results/consensus_fasta/SAMPLE.fasta`
- `results/consensus_fasta/all_samples_consensus.fasta` (all samples together)
- `results/consensus_fasta/consensus_masked_fraction.tsv` (fraction of `N` per sample)

### Step 9: Multiple sequence alignment
`09_mafft_alignment.sh`

Aligns the consensus genomes of all high-quality samples with MAFFT (memory-saving settings). If an alignment already exists with exactly the same samples, the step is skipped. Otherwise it is rebuilt.

**Output:** `results/mafft_alignment/mafft_aligned.fasta`

### Step 10: Phylogeny with IQ-TREE
`10_iqtree_phylogeny.sh`

Builds a maximum-likelihood tree with the GTR+F+I+G4 model, 1,000 ultrafast bootstraps and 1,000 SH-aLRT replicates. If `reference_genomes/outgroup.fasta` exists, the tree is rooted on the sequence named in that file. That sequence must also be in the alignment.

**Output:** `results/iqtree_phylogeny/mafft_aligned.treefile` (Newick tree; open in FigTree, iTOL or ggtree), plus `.iqtree` (model and statistics) and `.log`.

### Step 11: MultiQC report
`11_multiqc.sh`

Collects fastp, Qualimap, Snippy, TB-Profiler and IQ-TREE outputs into one interactive HTML report. If a report already exists, the step is skipped; delete the old report to rebuild it.

**Output:** `results/multiqc_report/final_combined_report/multiqc_report.html`

---

## 7. Transmission analysis

`transmission_dynamics.py` runs after the main pipeline. It uses the consensus genomes (step 8) and the TB-Profiler metadata (step 6).

### 7.1 What it does

1. Combines all per-sample consensus FASTAs.
2. Calculates the pairwise SNP distance between every pair of isolates. Positions that are `N` in either genome are ignored.
3. Groups isolates into **clusters**: isolates linked by ≤ `--recent` SNPs, directly or through other isolates, form one cluster.
4. Draws three figures, each saved as PDF, PNG, SVG and EPS.

### 7.2 Running it

```bash
conda activate transmission_env
cd ~/TB_project/scripts
python3 transmission_dynamics.py --recent 12 --probable 50
```

| Option | Default | Meaning |
|--------|---------|---------|
| `--recent`, `-r` | 12 | SNP cut-off for recent transmission (defines clusters) |
| `--probable`, `-p` | 50 | SNP cut-off for probable / older links (drawn dashed) |
| `--label-prefix`, `-l` | none | Text removed from the start of sample names on figures (e.g. `SRR`) |
| `--output-dir`, `-o` | `results/transmission_dynamics` | Where results are written |

Commonly used cut-offs in the literature are ≤ 5 SNPs and ≤ 12 SNPs for recent transmission. Choose the one that fits your study design and state it in your methods.

> **Important:** check the input paths at the top of the script before running it. See [Known issues](#12-known-issues).

### 7.3 Outputs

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

## 8. Output files

```
results/
├── csv_output/               # read statistics, QC tables, sample lists
├── fastp_trimmed/            # trimmed reads + fastp reports
├── snippy_variants/          # per-sample BAM, VCF
├── qualimap_qc/              # per-sample coverage reports
├── tbprofiler_results/       # drug resistance, lineage, spoligotype
├── masking_regions/          # BED mask
├── tb_filtered_vcf/          # masked VCFs
├── consensus_fasta/          # per-sample consensus genomes
├── mafft_alignment/          # alignment (+ failed_samples/)
├── iqtree_phylogeny/         # ML tree
├── multiqc_report/           # combined HTML report
└── transmission_dynamics/    # SNP matrix, clusters, figures
logs/                         # one log file per run
```

**Start with these:**

| Question | File |
|----------|------|
| Which samples passed QC? | `csv_output/sample_qc_metrics.csv` |
| Drug resistance and lineage per sample | `tbprofiler_results/tbprofiler_summary_final.csv` |
| Overall quality at a glance | `multiqc_report/final_combined_report/multiqc_report.html` |
| Phylogenetic tree | `iqtree_phylogeny/mafft_aligned.treefile` |
| Transmission clusters | `transmission_dynamics/TB_Cluster_Summary.csv` |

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

Some thresholds are set inside the step scripts:

| Setting | Script | Default |
|---------|--------|---------|
| Minimum mean depth | `05b_quality_filter.sh` (`MIN_MEAN_COVERAGE`) | 19X |
| Minimum breadth at ≥ 10X | `05b_quality_filter.sh` (`MIN_10X_BREADTH`) | 0.90 |
| Minimum raw variants per sample | `07_tb_variant_filter.sh` (`MIN_RAW_SNPS`) | 50 |
| Recent / probable transmission | `transmission_dynamics.py` (`--recent`, `--probable`) | 12 / 50 SNPs |

> `00_config.sh` also defines `MIN_MEAN_COVERAGE=30` and `MIN_1X_BREADTH=0.95`, but step 5b overrides them with its own values (19X and 90% at 10X). Edit `05b_quality_filter.sh` to change the filter actually applied.

---

## 10. Resuming and re-running

Every step checks for existing output and skips samples already done. If a run stops (power cut, closed terminal), start it again with the same command and it continues where it stopped.

To **redo** a step for one sample, delete that sample's output, for example:

```bash
rm -rf ../results/snippy_variants/SAMPLE
bash 04_snippy.sh
```

To **add new samples**, put their FASTQ files in `raw_reads/` and run the pipeline again. Only the new samples are processed in steps 1–8. Steps 9 and 10 notice the changed sample list and rebuild the alignment and tree.

The CSV summaries in steps 1 and 3 are appended to, not overwritten. Step 5b rewrites its tables on every run.

---

## 11. Troubleshooting

| Problem | Likely cause | Fix |
|---------|--------------|-----|
| `❌ Missing reference file` | H37Rv files missing or named differently | Check [section 4.2](#42-reference-genome) |
| `❌ Conda env not found: X` | Environment not created, or a different name | Create it ([section 3.3](#33-create-the-conda-environments)) or edit `ENV_*` in `00_config.sh` |
| `No fastq files found` | Files not in `raw_reads/`, or not `.fastq.gz` | Check location and names ([section 4.3](#43-read-files)) |
| Sample missing after step 4 | R2 file missing or named differently | Snippy needs both R1 and R2 |
| Few or no samples pass step 5b | Low sequencing depth, or contamination | Check `sample_qc_metrics.csv` and the Qualimap reports |
| Sample rejected in step 7 | Fewer than 50 variants vs H37Rv | Check for contamination or a failed library; may not be MTB |
| High `N` fraction in step 8 | Low coverage or mask not matching | Check `consensus_masked_fraction.tsv` and the FASTA header (section 4.2) |
| MAFFT very slow or killed | Whole-genome alignment uses a lot of memory and time | Run on a machine with more RAM; see note in step 9 |
| TB-Profiler fails on first run | Database not downloaded | `conda activate tbprofiler_env && tb-profiler update_tbdb` |
| `Could not resolve host` | No internet / DNS | Check network; needed for installation and TB-Profiler database |

Every run writes a complete log to `logs/`. When reporting a problem, include the relevant part of the log.

---

## 12. Known issues

These are being fixed. Until then:

1. **Runner lists steps 12–16 that do not exist.** In `TB-Genomica_pipeline.sh`, change the `STEPS=` line to:
   ```bash
   STEPS=(1 2 3 4 5 55 6 7 8 9 10 11)
   ```
   Otherwise the runner stops with an "unbound variable" error after step 11.

2. **`transmission_dynamics.py` input paths** point to `results/08_consensus_fasta` and `results/06_lineage_DR_resistance_analysis/...`. The pipeline writes to `results/consensus_fasta` and `results/tbprofiler_results/transmission_dynamics_metadata.csv`. Edit `CONSENSUS_DIR` and `METADATA_FILE` near the top of the script to match.

3. **`09_mafft_alignment.sh` uses a relative path** to the sample list, so run it from inside `scripts/`.

4. **Step 4's final check** only recognises sample folders starting with `SRR`. Other sample names are processed correctly but are reported as "missing" in the summary.

5. **Step 9 (MAFFT)** is not strictly needed: the step 8 consensus genomes are already the same length and position-matched to H37Rv. For large datasets you can give `consensus_fasta/all_samples_consensus.fasta` straight to IQ-TREE.

---

## 13. Tools and citations

If you use this pipeline, please cite the tools it relies on:

| Tool | Reference |
|------|-----------|
| fastp | Chen S. *et al.* (2018) *Bioinformatics* 34:i884–i890 | https://academic.oup.com/bioinformatics/article/34/17/i884/5093234 | 
| Snippy | Seemann T. https://github.com/tseemann/snippy | 
| Qualimap 2 | Okonechnikov K. *et al.* (2016) *Bioinformatics* 32:292–294 | http://qualimap.conesalab.org | 
| TB-Profiler | Phelan J.E. *et al.* (2019) *Genome Medicine* 11:41 | https://tbdr.lshtm.ac.uk | 
| tb_variant_filter / RLC regions | van Heusden P. https://github.com/COMBAT-TB/tb_variant_filter; Marin M. *et al.* (2022) *Bioinformatics* 38:1781–1787 |
| BCFtools | Danecek P. *et al.* (2021) *GigaScience* 10:giab008 | https://github.com/samtools/bcftools/ | 
| MAFFT | Katoh K. & Standley D.M. (2013) *Mol. Biol. Evol.* 30:772–780 | https://academic.oup.com/mbe/article/30/4/772/1073398/ | 
| IQ-TREE | Minh B.Q. *et al.* (2020) *Mol. Biol. Evol.* 37:1530–1534 | https://academic.oup.com/mbe/article/37/5/1530/5721363/ | 
| MultiQC | Ewels P. *et al.* (2016) *Bioinformatics* 32:3047–3048 | https://pubmed.ncbi.nlm.nih.gov/27312411/ | 
| SeqKit | Shen W. *et al.* (2016) *PLoS ONE* 11:e0163962 | https://github.com/shenwei356/seqkit | 

---

## 14. Contact

**Betselot Zerihun**
https://www.linkedin.com/in/betselot-zerihun-ayano-a90287189/
Ethiopian Public Health Institute (EPHI), Addis Ababa, Ethiopia

Questions, bugs and suggestions: please open an issue at
https://github.com/EPHI-Bioinformatics/TB-Genomica-bash/issues
