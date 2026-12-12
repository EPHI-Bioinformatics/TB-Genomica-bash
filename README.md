# TB-Genomica

Whole-genome sequencing pipeline for *Mycobacterium tuberculosis*: read QC, variant calling, drug-resistance profiling, phylogeny and transmission analysis.

Developed at the Ethiopian Public Health Institute (EPHI).
Author: Betselot Z. Ayano

## Workflow

| Step | Script | Tool |
|------|--------|------|
| 0  | `00_config.sh` | Shared paths, conda envs, thresholds |
| 1  | `01_analyze_reads_counts_length.sh` | Raw read counts and lengths (seqkit/awk) |
| 2  | `02_fastp.sh` | Trimming and filtering (fastp) |
| 3  | `03_analyze_trimmed_reads.sh` | Trimmed read counts and lengths |
| 4  | `04_snippy.sh` | Mapping and variant calling vs H37Rv (Snippy) |
| 5  | `05_qualimap.sh` | BAM QC (Qualimap) |
| 5b | `05b_quality_filter.sh` | Sample selection by depth and ≥10X breadth |
| 6  | `06_tbprofiler.sh` | Lineage, drug resistance, spoligotype (TB-Profiler) |
| 7  | `07_tb_variant_filter.sh` | Mask repetitive/low-confidence regions (Farhat RLC) |
| 8  | `08_consensus.sh` | Per-sample masked consensus (bcftools) |
| 9  | `09_mafft_alignment.sh` | Multiple sequence alignment (MAFFT) |
| 10 | `10_iqtree_phylogeny.sh` | Maximum-likelihood tree (IQ-TREE 3) |
| 11 | `11_multiqc.sh` | Combined QC report (MultiQC) |
| –  | `transmission_dynamics.py` + `tb_figures.py` | Pairwise SNP distances, clusters, transmission figures |

Run the whole pipeline with:

```bash
bash scripts/TB-Genomica_pipeline.sh
```

## Expected project layout

```
project/
├── scripts/            # this repository
├── raw_reads/          # *_R1.fastq.gz / *_R2.fastq.gz (or _1/_2)
├── reference_genomes/  # H37Rv.fasta, H37Rv.gff, H37Rv.gbk
└── results/            # created by the pipeline
```

## Conda environments

`fastp_env`, `snippy_env`, `qualimap_env`, `tbprofiler_env`, `tb_variant_filter_env`, `consensus_env`, `mafft_env`, `iqtree_env`, `multiqc_env`, `seqkit_env`

## Transmission analysis

```bash
python3 transmission_dynamics.py --recent 12 --probable 50 -o ../results/transmission_dynamics
```

Clusters are defined as isolates linked at ≤ the `--recent` SNP threshold.
