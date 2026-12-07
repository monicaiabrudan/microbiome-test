# Practical Exercise — Quality Control and Decontamination of Metagenomic Reads (8 GB RAM / 30 GB Disk Edition)

---

## Exercise Overview

In this practical exercise, participants run read quality control, adapter trimming, and host decontamination directly on a machine with **8 GB RAM and 30 GB hard disk** (or inspect the generated QC reports), using the lightweight adjusted course datasets and a 10 Mb human reference slice (`hg38_chr22_10Mb.fa`).

This exercise demonstrates why preprocessing is essential before downstream metagenomic assembly, taxonomic profiling, and functional annotation.

---

## Adjusted Dataset Summary

All three datasets contain **150,000 paired-end Illumina NovaSeq 6000 reads (2 × 151 bp)** built from real human-scrubbed gut metagenome reads (`PRJNA1158700`) spiked with controlled human contamination drawn **strictly from `hg38 chr22:20,000,001–30,000,000` (10 Mb)**:

| Sample | Total Read Pairs | Microbial Pairs | Spiked Human Pairs (`chr22:20-30 Mb`) | Expected Host Contamination | Pedagogical Profile |
|---|---:|---:|---:|---:|---|
| `SRR30598619` | 150,000 | 127,500 | 22,500 | **~15.0%** | Moderate host contamination (typical stool sample) |
| `SRR30598621` | 150,000 | 142,500 | 7,500 | **~5.0%** | Low host contamination (high microbial yield) |
| `SRR30598622` | 150,000 | 60,000 | 90,000 | **~60.0%** | High host contamination outlier (>50%, low microbial biomass) |

---

## Exercise 1 — Run QC and Host Decontamination

### Option A: Manual Workflow (FastQC → TrimGalore → Bowtie2 → MultiQC)

```bash
# 1. Build lightweight Bowtie2 index (~5-10 seconds, <120 MB RAM, ~13 MB disk)
mkdir -p REFERENCE/bowtie2_index
bowtie2-build --threads 4 REFERENCE/hg38_chr22_10Mb.fa REFERENCE/bowtie2_index/hg38_chr22_10Mb

# 2. Run TrimGalore and Bowtie2 on SRR30598619 (repeat for SRR30598621 and SRR30598622)
mkdir -p TRIMMED_READS DEHOSTED_READS HOST_REMOVAL QC/fastqc_raw QC/fastqc_dehosted
fastqc -t 4 RAW_READS/SRR30598619_*.fastq.gz -o QC/fastqc_raw

trim_galore --paired --cores 2 \
    RAW_READS/SRR30598619_1.fastq.gz \
    RAW_READS/SRR30598619_2.fastq.gz \
    --output_dir TRIMMED_READS

bowtie2 \
    -x REFERENCE/bowtie2_index/hg38_chr22_10Mb \
    -1 TRIMMED_READS/SRR30598619_1_val_1.fq.gz \
    -2 TRIMMED_READS/SRR30598619_2_val_2.fq.gz \
    --very-sensitive \
    --threads 4 \
    --un-conc-gz DEHOSTED_READS/SRR30598619_dehosted.fastq.gz \
    -S HOST_REMOVAL/SRR30598619_host_alignment.sam

fastqc -t 4 DEHOSTED_READS/SRR30598619_dehosted.*.fastq.gz -o QC/fastqc_dehosted
```

### Option B: Automated Workflow (`metaWRAP read_qc`)

```bash
# Ensure BMTAGGER_DB in config-metawrap points to REFERENCE/BMTAGGER_INDEX
gunzip -c RAW_READS/SRR30598619_1.fastq.gz > SRR30598619_1.fastq
gunzip -c RAW_READS/SRR30598619_2.fastq.gz > SRR30598619_2.fastq

metawrap read_qc \
    -1 SRR30598619_1.fastq \
    -2 SRR30598619_2.fastq \
    -t 4 \
    -x hg38_chr22_10Mb \
    -o READ_QC/SRR30598619
```

Open the `pre-QC_report` and `post-QC_report` HTML files (or MultiQC summary) in a web browser.

---

## Questions

1. Are there any adapter or overrepresented sequences in the pre-QC report, and are they resolved after trimming?
2. What proportion of reads were trimmed or discarded during quality/adapter trimming?
3. What percentage of reads aligned to the host reference (`hg38_chr22_10Mb`) in each of the three samples (`SRR30598619`, `SRR30598621`, `SRR30598622`)?
4. How many microbial read pairs remain in each sample after host removal?
5. Which sample is a high-host-contamination outlier, and what biological or laboratory issues might cause this in a real stool metagenomics study?

---

## Final Discussion Questions

1. Why is quality control essential before downstream metagenomic analysis?
2. What types of sequencing artefacts can lead to false microbial detection?
3. Why is host filtering particularly important in human microbiome studies?
4. How could host contamination affect functional annotation results?
5. Why is it useful to summarize QC results across samples using MultiQC?

---

### Transition to the Next Module

The cleaned reads generated in this exercise represent high-quality microbial sequencing data. In Module 2, these reads are used for metagenomic assembly and genome binning to recover metagenome-assembled genomes (MAGs), followed by taxonomic profiling in Module 4 and community/functional profiling in Module 5.
