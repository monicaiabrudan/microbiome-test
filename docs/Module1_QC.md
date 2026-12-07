# Module 1: Data Download, Quality Control and Decontamination (8 GB RAM / 30 GB Disk Edition)
---
## Module leads

Boniface Gichuki  
Luicer Anne Ingasia Olubayo

> **Hardware Adaptation Note (8 GB RAM / 30 GB Disk)**  
> The full ENA datasets (`SRR30598619`, `SRR30598621`, `SRR30598622`) total **~27.6 GB compressed** (~110 GB uncompressed) and full `hg38` indexing requires **10–16 GB RAM** and **4–20 GB disk**.  
> In this lightweight course edition:
> - Each sample in `RAW_READS/` is subsampled to **150,000 paired-end reads (2 × 151 bp; ~25 MB per sample)** from the real ENA runs (`PRJNA1158700`).
> - **All human host contamination** in the three samples originates strictly from a **10 Mb region of GRCh38/hg38 chromosome 22 (`chr22:20,000,001–30,000,000`)** at controlled levels: `SRR30598619` (~15%), `SRR30598621` (~5%), and `SRR30598622` (~60%).
> - The host decontamination reference is **`REFERENCE/hg38_chr22_10Mb.fa`** (10.2 MB), which indexes in **<15 seconds** using **<120 MB RAM** (Bowtie2) or **<400 MB RAM** (BMTagger/metaWRAP).
> - Total disk space for all inputs, indexes, intermediates, and outputs across all 3 samples is **~1.1 GB**, with **<1 GB peak RAM**.

---
# Introduction
After library preparation and sequencing, the resulting raw reads enter the metagenomic bioinformatics workflow, where computational analyses transform large volumes of sequencing data into interpretable biological insights.

Quality control and decontamination are foundational pre-processing steps in metagenomic analysis because every downstream result depends on the integrity of the raw sequencing data. Before interpreting microbial community structure, functional potential, or reconstructing genomes, researchers must ensure that sequencing reads accurately represent the biological sample rather than technical artefacts.

Shotgun metagenomic sequencing generates millions of short DNA reads originating not only from microbes, but also potentially from host tissue, environmental contaminants, reagent impurities, and sequencing artefacts. Low-quality bases, adapter contamination, PCR duplicates, uneven coverage, and host DNA contamination can all distort taxonomic profiling, functional inference, and genome assembly. If these issues are not addressed, they may lead to false detection of taxa, biased functional profiles, and poor-quality metagenome-assembled genomes (MAGs).

Quality control therefore serves two essential purposes:
1. Technical validation — ensuring sequencing quality meets analytical standards.
2. Biological reliability — ensuring observed signals reflect true microbial composition rather than contamination or artefacts.

In this module, participants will learn how shotgun metagenomic data are downloaded from ENA, organize raw sequencing files, assess read quality, trim sequencing artefacts, remove host contamination, and interpret quality reports.

---

## Goal of this module
The goal of this module is to prepare raw shotgun metagenomic sequencing reads for downstream microbiome analysis by performing quality control, read trimming, and host decontamination.

## Learning outcomes

By the end of this module, participants will be able to:
1. Understand how to download shotgun metagenomic sequencing data from ENA.
2. Interpret FASTQ file structure and sequencing quality metrics.
3. Assess sequencing quality using FastQC and MultiQC.
4. Perform adapter trimming and read filtering.
5. Remove host contamination from metagenomic datasets using a lightweight reference index.
6. Evaluate how preprocessing affects downstream metagenomic analyses.
7. Understand the importance of reproducible workflows in microbiome research.

---
## Key tools used in this module

> **Tools introduced in this module**
>
> **FastQC & MultiQC** – per-sample and cross-sample sequencing quality assessment  
> **TrimGalore** – adapter trimming and read quality filtering  
> **Bowtie2** – alignment-based host DNA removal  
> **metaWRAP** – workflow automation for metagenomic preprocessing

---
# Part I — Understanding the data before cleaning it

### 1. What is a FASTQ file?
A FASTQ file is the standard format used to store raw sequencing reads. Each read consists of four lines:
```text
@SEQ_ID
ACGTAGCTAGCT
+
FFFFFFFFFFFF
```
These four lines represent:
- Read identifier
- DNA sequence
- Separator (`+`)
- Quality scores (Phred+33 encoded base-call error probabilities)

### 2. Sequencing platforms influence quality patterns
- Illumina sequencing → short reads with relatively low error rates
- Long-read platforms (e.g., ONT, PacBio) → longer reads with higher error rates
- PCR amplification → potential amplification bias
- DNA extraction kits → potential reagent contamination

### 3. Common sources of contamination
- Host DNA (e.g., human reads in gut microbiome samples)
- Reagent contamination from extraction kits (Salter SJ et al., 2014, *BMC Biology*)
- Environmental contamination during sampling or handling
- Index hopping or cross-sample contamination during sequencing

### Prepare directories
```bash
mkdir -p RAW_READS REFERENCE \
         QC/fastqc_raw QC/multiqc_raw \
         QC/fastqc_trimmed QC/multiqc_trimmed \
         QC/fastqc_dehosted QC/multiqc_dehosted \
         TRIMMED_READS DEHOSTED_READS HOST_REMOVAL
```

---
# Part II — Obtaining the dataset (ENA Reference vs. Adjusted Course Data)

The International Nucleotide Sequence Database Collaboration (INSDC) consists of NCBI (USA), ENA (UK), and DDBJ (Japan).

### Using the pre-adjusted 8 GB / 30 GB course dataset (Recommended for this workshop)
The full ENA files for `SRR30598619`, `SRR30598621`, and `SRR30598622` are ~8.7–9.9 GB each (~27.6 GB total) and will fill a 30 GB disk. Verify that the pre-adjusted datasets are present in `RAW_READS/` and the small human reference is in `REFERENCE/`:

```bash
ls -lh RAW_READS/ REFERENCE/
```

Expected files:
```text
RAW_READS/
    ├── SRR30598619_1.fastq.gz   (~12-14 MB; 150,000 read pairs, ~15% chr22 host)
    ├── SRR30598619_2.fastq.gz
    ├── SRR30598621_1.fastq.gz   (~12-14 MB; 150,000 read pairs,  ~5% chr22 host)
    ├── SRR30598621_2.fastq.gz
    ├── SRR30598622_1.fastq.gz   (~12-14 MB; 150,000 read pairs, ~60% chr22 host)
    └── SRR30598622_2.fastq.gz
REFERENCE/
    └── hg38_chr22_10Mb.fa       (10.2 MB; GRCh38 chr22:20,000,001-30,000,000)
```

### Reference only: Downloading full samples from ENA (for HPC clusters with >100 GB disk)
```bash
# Single sample (DO NOT run on 30 GB VM — ~8.7 GB compressed)
wget -c ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR305/019/SRR30598619/SRR30598619_1.fastq.gz
wget -c ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR305/019/SRR30598619/SRR30598619_2.fastq.gz

# Multiple samples using enadownloader (https://github.com/sanger-pathogens/enadownloader)
# enadownloader -t run -i run_accession_list.txt -o RAW_READS -d
```

---
# Part III — Initial quality control

## Step 1 — Run FastQC
```bash
fastqc -t 4 RAW_READS/*.fastq.gz -o QC/fastqc_raw
```
FastQC evaluates per-base sequence quality, adapter contamination, overrepresented sequences, GC content, and sequence duplication levels.

## Step 2 — Combine reports using MultiQC
```bash
multiqc QC/fastqc_raw -o QC/multiqc_raw
```
Open `QC/multiqc_raw/multiqc_report.html` to compare all three samples and check for adapter content and GC differences across samples.

---
# Part IV — Correcting identified problems

## 1. Adapter trimming and quality filtering (TrimGalore)

Run TrimGalore on `SRR30598619`:
```bash
trim_galore --paired --cores 2 \
    RAW_READS/SRR30598619_1.fastq.gz \
    RAW_READS/SRR30598619_2.fastq.gz \
    --output_dir TRIMMED_READS
```

Or process all three samples sequentially:
```bash
for sample in SRR30598619 SRR30598621 SRR30598622; do
    trim_galore --paired --cores 2 \
        "RAW_READS/${sample}_1.fastq.gz" \
        "RAW_READS/${sample}_2.fastq.gz" \
        --output_dir TRIMMED_READS
done
```

Typical output files:
```text
TRIMMED_READS/SRR30598619_1_val_1.fq.gz
TRIMMED_READS/SRR30598619_2_val_2.fq.gz
TRIMMED_READS/SRR30598619_1.fastq.gz_trimming_report.txt
TRIMMED_READS/SRR30598619_2.fastq.gz_trimming_report.txt
```

## 2. Post-trimming quality validation
```bash
fastqc -t 4 TRIMMED_READS/*_val_*.fq.gz -o QC/fastqc_trimmed
multiqc QC/fastqc_trimmed -o QC/multiqc_trimmed
```
Compare `QC/multiqc_raw/multiqc_report.html` and `QC/multiqc_trimmed/multiqc_report.html` to verify reduced adapter contamination (~5–8% before trimming → <0.2% after trimming) and improved 3′-end quality.

## 3. Host DNA removal (Bowtie2 with Lightweight 10 Mb Human Reference)

In production studies on an HPC cluster, you align against the full human genome (GRCh38/hg38 or T2T-CHM13 from `https://hgdownload.soe.ucsc.edu/downloads.html`). Because building a full `hg38` Bowtie2 index requires >10 GB RAM and ~4 GB disk, this workshop uses **`REFERENCE/hg38_chr22_10Mb.fa`** (`chr22:20,000,001–30,000,000`, 10 Mb), which matches 100% of the human reads present in the adjusted datasets.

### Step 2 — Build the lightweight host genome index
```bash
mkdir -p REFERENCE/bowtie2_index
bowtie2-build --threads 4 \
    REFERENCE/hg38_chr22_10Mb.fa \
    REFERENCE/bowtie2_index/hg38_chr22_10Mb
```
*(Takes ~5–10 seconds, uses ~80–120 MB RAM, and creates ~13 MB of `.bt2` index files.)*

### Step 3 — Align reads to the host reference and keep unmapped microbial reads
```bash
for sample in SRR30598619 SRR30598621 SRR30598622; do
    echo "=== Dehosting ${sample} ==="
    bowtie2 \
        -x REFERENCE/bowtie2_index/hg38_chr22_10Mb \
        -1 "TRIMMED_READS/${sample}_1_val_1.fq.gz" \
        -2 "TRIMMED_READS/${sample}_2_val_2.fq.gz" \
        --very-sensitive \
        --threads 4 \
        --un-conc-gz "DEHOSTED_READS/${sample}_dehosted.fastq.gz" \
        -S "HOST_REMOVAL/${sample}_host_alignment.sam"
done
```

> **Disk-saving tip for 30 GB machines:** Each `.sam` file for these 150k-pair datasets is ~110 MB (~330 MB total). In larger projects, discard the SAM stream directly with `-S /dev/null` (since `--un-conc-gz` already saves the clean microbial reads) or remove `HOST_REMOVAL/*.sam` after checking alignment stats.

This writes unaligned paired microbial reads to:
```text
DEHOSTED_READS/SRR30598619_dehosted.fastq.1.gz
DEHOSTED_READS/SRR30598619_dehosted.fastq.2.gz
```

## 4. Validate host removal

Inspect the Bowtie2 alignment summary printed for each sample. Example output for `SRR30598619`:
```text
~150000 reads; of these:
  ~150000 (100.00%) were paired; of these:
    ~127500 (~85.0%) aligned concordantly 0 times
    ~22500  (~15.0%) aligned concordantly exactly 1 time / >1 times
```

Expected host alignment rates across the three samples:
- `SRR30598619`: **~15%** host reads removed (~127,500 microbial pairs retained)
- `SRR30598621`: **~5%** host reads removed (~142,500 microbial pairs retained)
- `SRR30598622`: **~60%** host reads removed (~60,000 microbial pairs retained — **high host contamination outlier >50%**, indicating low microbial biomass or sample extraction issues)

Run final FastQC + MultiQC on the dehosted microbial reads:
```bash
fastqc -t 4 DEHOSTED_READS/*_dehosted.*.gz -o QC/fastqc_dehosted
multiqc QC/fastqc_dehosted -o QC/multiqc_dehosted
```

---
# Using a workflow (`metaWRAP read_qc`)

Workflow systems such as **Nextflow**, **Snakemake**, and **metaWRAP** automate preprocessing steps reproducibly across many samples.

To run the automated `metaWRAP read_qc` pipeline with the lightweight `hg38_chr22_10Mb` BMTagger index (see [Module1_QC_metaWRAP.md](Module1_QC_metaWRAP.md) for the one-time 20-second BMTagger index setup):

```bash
gunzip -c RAW_READS/SRR30598619_1.fastq.gz > SRR30598619_1.fastq
gunzip -c RAW_READS/SRR30598619_2.fastq.gz > SRR30598619_2.fastq

metawrap read_qc \
    -1 SRR30598619_1.fastq \
    -2 SRR30598619_2.fastq \
    -t 4 \
    -x hg38_chr22_10Mb \
    -o READ_QC/SRR30598619
```

> **Reference:**  
> Uritskiy GV, DiRuggiero J, Taylor J. MetaWRAP—a flexible pipeline for genome-resolved metagenomic data analysis. *Microbiome*. 2018 Sep 15;6(1):158. doi: 10.1186/s40168-018-0541-1.
