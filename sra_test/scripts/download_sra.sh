#!/usr/bin/env bash
# ==============================================================================
# Test 2 - Step 1: Download E. coli B str. REL606 reference (CP000819.1)
# and SRA paired-end reads (SRR2584863), then build reference indexes.
# Reuses cached files unless --force-download is passed. The cache is locked
# while it is written, so concurrent runs wait for each other.
#
# Usage:
#   ./download_sra.sh [--out-dir DIR] [--sra-id ID] [--ref-copy-dir DIR] \
#                     [--force-download]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

OUT_DIR="${SRA_CACHE_DIR}"
ACCESSION="${SRA_ID}"
FORCE_DOWNLOAD="no"
REF_COPY_DIR=""

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --out-dir DIR     Directory for reference FASTA and raw FASTQs (default: ${SRA_CACHE_DIR})
  --sra-id ID       SRA run accession (default: ${SRA_ID})
  --ref-copy-dir DIR  Also copy the reference and its indexes into DIR
  --force-download  Re-download reference and SRA reads even if already present
  -h, --help        Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --out-dir)        require_option_value "$@"; OUT_DIR="$2"; shift 2 ;;
    --sra-id)         require_name_option "$@"; ACCESSION="$2"; shift 2 ;;
    --ref-copy-dir)   require_option_value "$@"; REF_COPY_DIR="$2"; shift 2 ;;
    --force-download) FORCE_DOWNLOAD="yes"; shift ;;
    -h|--help)        usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools curl samtools bwa python3 prefetch fasterq-dump gzip flock sha256sum

mkdir -p "${OUT_DIR}"
OUT_DIR="$(abs_path "${OUT_DIR}")"

REF_FASTA="${OUT_DIR}/${SRA_REF_NAME}"
RAW_R1="${OUT_DIR}/${ACCESSION}_1.fastq.gz"
RAW_R2="${OUT_DIR}/${ACCESSION}_2.fastq.gz"

# --- 1. Reference genome ------------------------------------------------------
prepare_reference_cache() {
  if [[ -s "${REF_FASTA}" && "${FORCE_DOWNLOAD}" != "yes" ]]; then
    echo "Reusing cached reference: ${REF_FASTA}"
    ensure_reference_indexes "${REF_FASTA}"
    return 0
  fi

  require_writable_cache "${REF_FASTA}"
  echo "Downloading reference ${SRA_REF_ACCESSION} from NCBI E-utilities -> ${REF_FASTA}"
  local staged="${CACHE_SCRATCH}/${SRA_REF_NAME}"
  fetch_ncbi_fasta "${SRA_REF_ACCESSION}" "${staged}"
  build_reference_indexes "${staged}" "${staged}"
  mv -f "${staged}" "${REF_FASTA}"
  install_reference_indexes "${staged}" "${REF_FASTA}"
}

# --- 2. SRA paired-end reads --------------------------------------------------
prepare_reads_cache() {
  if [[ -s "${RAW_R1}" && -s "${RAW_R2}" && "${FORCE_DOWNLOAD}" != "yes" ]]; then
    echo "Reusing cached SRA FASTQ files: ${RAW_R1}, ${RAW_R2}"
    return 0
  fi

  require_writable_cache "${RAW_R1}"
  echo "Downloading SRA accession ${ACCESSION} via prefetch + fasterq-dump..."
  # Everything, the .sra container included, stays in the scratch directory.
  prefetch "${ACCESSION}" --output-directory "${CACHE_SCRATCH}"

  local sra_file="${ACCESSION}"
  if [[ -f "${CACHE_SCRATCH}/${ACCESSION}/${ACCESSION}.sra" ]]; then
    sra_file="${CACHE_SCRATCH}/${ACCESSION}/${ACCESSION}.sra"
  elif [[ -f "${CACHE_SCRATCH}/${ACCESSION}.sra" ]]; then
    sra_file="${CACHE_SCRATCH}/${ACCESSION}.sra"
  fi

  fasterq-dump \
    --split-files \
    --threads "${THREADS}" \
    --temp "${CACHE_SCRATCH}" \
    --outdir "${CACHE_SCRATCH}" \
    --force \
    "${sra_file}"

  local fq1="${CACHE_SCRATCH}/${ACCESSION}_1.fastq"
  local fq2="${CACHE_SCRATCH}/${ACCESSION}_2.fastq"
  if [[ ! -s "${fq1}" || ! -s "${fq2}" ]]; then
    echo "ERROR: fasterq-dump did not produce paired FASTQ files for ${ACCESSION}" >&2
    return 1
  fi

  echo "Compressing FASTQ files deterministically (gzip -n)..."
  gzip -fn "${fq1}" "${fq2}"
  mv -f "${fq1}.gz" "${RAW_R1}"
  mv -f "${fq2}.gz" "${RAW_R2}"
}

# The reference copy is taken under the same lock, so it matches the cache.
prepare_sra_inputs() {
  prepare_reference_cache
  prepare_reads_cache
  if [[ -n "${REF_COPY_DIR}" ]]; then
    copy_reference "${REF_FASTA}" "${REF_COPY_DIR}"
  fi
}

with_cache_lock "${OUT_DIR}" prepare_sra_inputs

echo "SRA inputs ready:"
echo "  Reference : ${REF_FASTA}"
echo "  Reads R1  : ${RAW_R1}"
echo "  Reads R2  : ${RAW_R2}"
