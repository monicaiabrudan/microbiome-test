#!/usr/bin/env bash
# Builds lightweight host decontamination indexes for Module 1 on an 8 GB RAM / 30 GB disk machine
# Reference: hg38_chr22_10Mb.fa (GRCh38 chr22:20,000,001-30,000,000; 10 Mb, 0 Ns)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
REF_FA="${ROOT_DIR}/REFERENCE/hg38_chr22_10Mb.fa"
BT2_DIR="${ROOT_DIR}/REFERENCE/bowtie2_index"
BMT_DIR="${ROOT_DIR}/REFERENCE/BMTAGGER_INDEX"
THREADS="${1:-4}"

if [[ ! -f "${REF_FA}" ]]; then
    if [[ -f "${REF_FA}.gz" ]]; then
        echo "[INFO] Decompressing ${REF_FA}.gz ..."
        gunzip -kf "${REF_FA}.gz"
    else
        echo "[ERROR] Reference FASTA not found at ${REF_FA}" >&2
        exit 1
    fi
fi

# 1. Build Bowtie2 index (~80-120 MB RAM, ~13 MB disk, ~5-10 seconds)
if command -v bowtie2-build >/dev/null 2>&1; then
    echo "[1/2] Building Bowtie2 index in ${BT2_DIR} (threads=${THREADS})..."
    mkdir -p "${BT2_DIR}"
    bowtie2-build --threads "${THREADS}" "${REF_FA}" "${BT2_DIR}/hg38_chr22_10Mb"
    echo "[OK] Bowtie2 index built: ${BT2_DIR}/hg38_chr22_10Mb"
else
    echo "[SKIP] bowtie2-build not found in PATH. Activate your Bowtie2/QC conda environment and re-run."
fi

# 2. Build BMTagger index for metaWRAP read_qc (~200-400 MB RAM, ~50 MB disk, ~15-30 seconds)
if command -v bmtool >/dev/null 2>&1 && command -v srprism >/dev/null 2>&1; then
    echo "[2/2] Building BMTagger index for metaWRAP in ${BMT_DIR}..."
    mkdir -p "${BMT_DIR}"
    cp -f "${REF_FA}" "${BMT_DIR}/hg38_chr22_10Mb.fa"
    bmtool -d "${BMT_DIR}/hg38_chr22_10Mb.fa" -o "${BMT_DIR}/hg38_chr22_10Mb.bitmask"
    srprism mkindex -i "${BMT_DIR}/hg38_chr22_10Mb.fa" -o "${BMT_DIR}/hg38_chr22_10Mb.srprism" -M 2048
    if command -v makeblastdb >/dev/null 2>&1; then
        makeblastdb -in "${BMT_DIR}/hg38_chr22_10Mb.fa" -dbtype nucl
    fi
    echo "[OK] BMTagger index built in ${BMT_DIR}"
    echo "     Point metaWRAP to this folder by setting BMTAGGER_DB=${BMT_DIR} in config-metawrap,"
    echo "     then run: metawrap read_qc -1 ... -2 ... -t ${THREADS} -o READ_QC/SAMPLE -x hg38_chr22_10Mb"
else
    echo "[SKIP] bmtool/srprism not found in PATH. Activate your metaWRAP conda environment to build the BMTagger index."
fi

echo "[DONE] Disk usage of REFERENCE/:"
du -sh "${ROOT_DIR}/REFERENCE"
