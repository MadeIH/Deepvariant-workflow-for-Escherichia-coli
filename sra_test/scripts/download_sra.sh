#!/usr/bin/env bash
# ==============================================================================
# Test 2 - Step 1: Download E. coli B str. REL606 reference (CP000819.1)
# and SRA paired-end reads (SRR2584863), then build reference indexes.
# Reuses cached files unless --force-download is passed.
#
# Usage:
#   ./download_sra.sh [--out-dir DIR] [--sra-id ID] [--force-download]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

OUT_DIR="${SRA_CACHE_DIR}"
ACCESSION="${SRA_ID}"
FORCE_DOWNLOAD="no"

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --out-dir DIR     Directory for reference FASTA and raw FASTQs (default: ${SRA_CACHE_DIR})
  --sra-id ID       SRA run accession (default: ${SRA_ID})
  --force-download  Re-download reference and SRA reads even if already present
  -h, --help        Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --out-dir)        OUT_DIR="$2"; shift 2 ;;
    --sra-id)         ACCESSION="$2"; shift 2 ;;
    --force-download) FORCE_DOWNLOAD="yes"; shift ;;
    -h|--help)        usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools curl samtools bwa prefetch fasterq-dump gzip

mkdir -p "${OUT_DIR}"
OUT_DIR="$(abs_path "${OUT_DIR}")"

REF_FASTA="${OUT_DIR}/${SRA_REF_NAME}"
RAW_R1="${OUT_DIR}/${ACCESSION}_1.fastq.gz"
RAW_R2="${OUT_DIR}/${ACCESSION}_2.fastq.gz"

# --- 1. Reference genome (CP000819.1) -----------------------------------------
if [[ ! -s "${REF_FASTA}" || "${FORCE_DOWNLOAD}" == "yes" ]]; then
  echo "Downloading reference ${SRA_REF_ACCESSION} from NCBI E-utilities -> ${REF_FASTA}"
  curl -fsSL \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${SRA_REF_ACCESSION}&rettype=fasta&retmode=text" \
    -o "${REF_FASTA}.tmp"
  if [[ ! -s "${REF_FASTA}.tmp" ]] || ! head -n 1 "${REF_FASTA}.tmp" | grep -q '^>'; then
    rm -f "${REF_FASTA}.tmp"
    echo "ERROR: Failed to download valid FASTA for ${SRA_REF_ACCESSION}" >&2
    exit 1
  fi
  mv -f "${REF_FASTA}.tmp" "${REF_FASTA}"
  # Rebuild indexes if reference was refreshed
  rm -f "${REF_FASTA}.fai" "${REF_FASTA}.amb" "${REF_FASTA}.ann" "${REF_FASTA}.bwt" "${REF_FASTA}.pac" "${REF_FASTA}.sa"
else
  echo "Reusing cached reference: ${REF_FASTA}"
fi

if [[ ! -f "${REF_FASTA}.fai" ]]; then
  echo "Indexing reference with samtools faidx..."
  samtools faidx "${REF_FASTA}"
fi
if [[ ! -f "${REF_FASTA}.bwt" || ! -f "${REF_FASTA}.sa" ]]; then
  echo "Building BWA index for reference..."
  bwa index "${REF_FASTA}"
fi

# --- 2. SRA paired-end reads --------------------------------------------------
if [[ ! -s "${RAW_R1}" || ! -s "${RAW_R2}" || "${FORCE_DOWNLOAD}" == "yes" ]]; then
  echo "Downloading SRA accession ${ACCESSION} via prefetch + fasterq-dump..."
  TMP_DIR="$(mktemp -d "${OUT_DIR}/.sra_tmp.XXXXXX")"
  trap 'rm -rf "${TMP_DIR}"' EXIT

  prefetch "${ACCESSION}" --output-directory "${OUT_DIR}"

  SRA_FILE=""
  if [[ -f "${OUT_DIR}/${ACCESSION}/${ACCESSION}.sra" ]]; then
    SRA_FILE="${OUT_DIR}/${ACCESSION}/${ACCESSION}.sra"
  elif [[ -f "${OUT_DIR}/${ACCESSION}.sra" ]]; then
    SRA_FILE="${OUT_DIR}/${ACCESSION}.sra"
  else
    SRA_FILE="${ACCESSION}"
  fi

  fasterq-dump \
    --split-files \
    --threads "${THREADS}" \
    --temp "${TMP_DIR}" \
    --outdir "${OUT_DIR}" \
    --force \
    "${SRA_FILE}"

  FQ1="${OUT_DIR}/${ACCESSION}_1.fastq"
  FQ2="${OUT_DIR}/${ACCESSION}_2.fastq"
  if [[ ! -s "${FQ1}" || ! -s "${FQ2}" ]]; then
    echo "ERROR: fasterq-dump did not produce paired FASTQ files: ${FQ1}, ${FQ2}" >&2
    exit 1
  fi

  echo "Compressing FASTQ files deterministically (gzip -n)..."
  gzip -fn "${FQ1}" "${FQ2}"
else
  echo "Reusing cached SRA FASTQ files: ${RAW_R1}, ${RAW_R2}"
fi

echo "SRA inputs ready:"
echo "  Reference : ${REF_FASTA}"
echo "  Reads R1  : ${RAW_R1}"
echo "  Reads R2  : ${RAW_R2}"
