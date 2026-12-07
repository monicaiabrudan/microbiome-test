# Module 1 Adjusted Datasets — 8 GB RAM / 30 GB Disk Edition

Adapted from [WCS Human Gut Microbiome Metagenomics 2026 — Module 1](https://github.com/WCSCourses/Human_Gut_Microbiome_Metagenomics_2026/tree/may-2026/course_modules_2026/Module1_Data%20download_QC_and_decontamination) so the entire workflow (FastQC, MultiQC, TrimGalore, Bowtie2, and `metaWRAP read_qc`/BMTagger) runs comfortably on an **8 GB RAM / 30 GB hard disk** machine.

## What Was Adjusted

1. **Small Human Decontamination Reference (`REFERENCE/hg38_chr22_10Mb.fa`)**:
   - Extracted **10 Mb** of real, gap-free human GRCh38/hg38 sequence (`chr22:20,000,001–30,000,000`; 0 `N`s; 47.33% GC; **10.17 MB** uncompressed, **3.02 MB** gzipped).
   - Replaces full `hg38` (~3.1 GB FASTA, 10–16 GB RAM and 4–20 GB disk to index).
   - `bowtie2-build` finishes in **~5–10 s** (<120 MB RAM, ~13 MB index).
   - `bmtagger` (`bmtool` + `srprism`) finishes in **~15–30 s** (<400 MB RAM, ~50 MB index).

2. **Lightweight Paired-End Metagenomic Datasets (`RAW_READS/`)**:
   - Subsampled from the exact three ENA runs in Module 1 (`PRJNA1158700`: `SRR30598619`, `SRR30598621`, `SRR30598622`; 2 × 151 bp Illumina NovaSeq 6000) — **150,000 read pairs per sample** (**~72.7 MB total** across all 6 `.fastq.gz` files, vs. **~27.6 GB** originally).
   - Background microbial reads were screened against primate-specific Alu/LINE-1/satellite motifs and `hg38_chr22_10Mb` 25-mers to guarantee **zero off-target human reads**.
   - Realistic paired-end human contamination (FR orientation, insert size `N(330, 45)` clamped to `200–460 bp`, empirical NovaSeq quality strings and Phred-calibrated substitutions) was spiked **exclusively from `hg38_chr22_10Mb.fa`**:

| Sample | Total Pairs | Microbial Pairs | Human Pairs (`chr22:20-30 Mb`) | Host % | R1 + R2 Size (`.fastq.gz`) |
|---|---:|---:|---:|---:|---:|
| `SRR30598619` | 150,000 | 127,500 | 22,500 | **15.0%** | 23.96 MB |
| `SRR30598621` | 150,000 | 142,500 | 7,500 | **5.0%** | 24.13 MB |
| `SRR30598622` | 150,000 | 60,000 | 90,000 | **60.0%** | 24.57 MB |

## Resource Budget (All 3 Samples, End-to-End)

| Component | Original Module 1 | Adjusted Edition |
|---|---:|---:|
| Raw FASTQ inputs (`.fastq.gz`) | ~27.6 GB | **72.7 MB** |
| Human reference FASTA | ~3.1 GB | **10.2 MB** |
| Bowtie2 index (disk / build RAM) | ~3.9 GB / ~12 GB RAM | **~13 MB / <120 MB RAM** |
| BMTagger index (disk / build RAM) | ~18 GB / ~14 GB RAM | **~50 MB / <400 MB RAM** |
| Total working disk (incl. trimmed, SAM, dehosted, metaWRAP) | >150 GB | **~1.1 GB** |
| Peak RAM (all tools, `-t 4`) | >12–16 GB | **<1.0 GB** |

## Directory Layout

- `REFERENCE/` — `hg38_chr22_10Mb.fa` and `hg38_chr22_10Mb.fa.gz`
- `RAW_READS/` — Adjusted paired-end FASTQ files for `SRR30598619`, `SRR30598621`, `SRR30598622`
- `docs/` — Adapted `Module1_QC.md`, `Module1_QC_metaWRAP.md`, and `Module1_Practical.md`
- `scripts/` — `build_host_indexes.sh` (Linux/WSL index builder for Bowtie2 & BMTagger) and `build_adjusted_datasets.ps1` (reproducible dataset builder)
- `DATASET_MANIFEST.json` — Exact counts, parameters, and SHA-256 checksums

## Quickstart on the 8 GB / 30 GB Linux Course Machine

```bash
# 1. Copy Module1_8GB_dataset/ to the course machine and enter it
cd Module1_8GB_dataset

# 2. Build Bowtie2 and (optionally) BMTagger/metaWRAP host indexes (<1 min, <400 MB RAM)
bash scripts/build_host_indexes.sh 4

# 3. Follow docs/Module1_QC.md (manual) or docs/Module1_QC_metaWRAP.md (metaWRAP)
```
