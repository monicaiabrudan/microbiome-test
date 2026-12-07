# A Guide to Preprocessing Metagenomic Data with metaWRAP (8 GB RAM / 30 GB Disk Edition)

> **Resource Adaptation Note**
> This guide is adapted for machines with **8 GB RAM and 30 GB disk space**. Instead of indexing the full 3.1 GB human genome (`hg38`, which requires >12 GB RAM and ~18 GB disk for BMTagger), all host contamination in the adjusted training datasets originates strictly from a **10 Mb region of human GRCh38 chromosome 22 (`chr22:20,000,001–30,000,000`)**. Decontaminating against `hg38_chr22_10Mb` uses **<500 MB RAM**, **~50 MB disk**, and completes in under 1 minute per sample.

Note: None of metaWRAP's modules depend on each other, so you are free to swap individual steps with alternative tools.

---

## Step 0: Build the Lightweight BMTagger Index (One-Time Setup)

Run this once inside your `metaWRAP` environment (requires **<400 MB RAM**, **~50 MB disk**, **~20 seconds**):

```bash
mkdir -p REFERENCE/BMTAGGER_INDEX
cp REFERENCE/hg38_chr22_10Mb.fa REFERENCE/BMTAGGER_INDEX/hg38_chr22_10Mb.fa

# Build BMTagger bitmask, srprism index (capped to 2048 MB RAM), and BLAST DB
bmtool -d REFERENCE/BMTAGGER_INDEX/hg38_chr22_10Mb.fa \
       -o REFERENCE/BMTAGGER_INDEX/hg38_chr22_10Mb.bitmask

srprism mkindex \
       -i REFERENCE/BMTAGGER_INDEX/hg38_chr22_10Mb.fa \
       -o REFERENCE/BMTAGGER_INDEX/hg38_chr22_10Mb.srprism \
       -M 2048

makeblastdb -in REFERENCE/BMTAGGER_INDEX/hg38_chr22_10Mb.fa -dbtype nucl
```

Then update `BMTAGGER_DB` in your `config-metawrap` file (locate it with `which config-metawrap`) to point to `$(pwd)/REFERENCE/BMTAGGER_INDEX`.

*(Or simply run `bash scripts/build_host_indexes.sh 4` to build both the Bowtie2 and BMTagger indexes automatically.)*

---

## Step 1: Prepare Uncompressed FASTQ Input for metaWRAP

`metaWRAP read_qc` expects uncompressed `_1.fastq` and `_2.fastq` input files. Because each adjusted sample is only ~55 MB uncompressed (~330 MB total for all 3 samples), decompressing them comfortably fits in a 30 GB disk:

```bash
mkdir -p RAW_READS_UNZIPPED READ_QC
for f in RAW_READS/*.fastq.gz; do
    base=$(basename "$f" .gz)
    gunzip -c "$f" > "RAW_READS_UNZIPPED/${base}"
done
```

---

## Step 2: Run `metaWRAP read_qc` to Trim Reads and Remove Human Contamination

### Process a single sample (`SRR30598619`)

```bash
metawrap read_qc \
    -1 RAW_READS_UNZIPPED/SRR30598619_1.fastq \
    -2 RAW_READS_UNZIPPED/SRR30598619_2.fastq \
    -t 4 \
    -x hg38_chr22_10Mb \
    -o READ_QC/SRR30598619
```

### Process all three samples sequentially (recommended for 8 GB RAM)

> **Important:** Avoid launching all samples simultaneously in the background (`&`) on an 8 GB RAM laptop/VM. Running sequentially with `-t 4` keeps peak RAM well below 1 GB and still finishes all 3 samples in ~2–3 minutes.

```bash
for F in RAW_READS_UNZIPPED/*_1.fastq; do
    R=${F%_1.fastq}_2.fastq
    BASE=${F##*/}
    SAMPLE=${BASE%_1.fastq}
    metawrap read_qc \
        -1 "$F" \
        -2 "$R" \
        -t 4 \
        -x hg38_chr22_10Mb \
        -o "READ_QC/${SAMPLE}"
done
```

---

## Step 3: Inspect Outputs and Collect Cleaned Reads

List one of the output folders:

```bash
ls READ_QC/SRR30598622
```

Key outputs:
- `pre-QC_report/` and `post-QC_report/` — FastQC HTML reports before and after trimming + host decontamination.
- `final_pure_reads_1.fastq` and `final_pure_reads_2.fastq` — final trimmed and de-contaminated microbial reads.

Collect the final cleaned reads and free up intermediate disk space:

```bash
mkdir -p CLEAN_READS
for d in READ_QC/*; do
    b=${d##*/}
    mv "${d}/final_pure_reads_1.fastq" "CLEAN_READS/${b}_1.fastq"
    mv "${d}/final_pure_reads_2.fastq" "CLEAN_READS/${b}_2.fastq"
done

# Optional: compress CLEAN_READS and remove temporary uncompressed RAW_READS_UNZIPPED
gzip CLEAN_READS/*.fastq
rm -rf RAW_READS_UNZIPPED
```
