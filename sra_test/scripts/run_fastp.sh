#!/usr/bin/env bash
# ==============================================================================
# Test 2 - Step 2: Quality control and adapter trimming of SRA paired-end reads
# using fastp with pinned parameters.
#
# Usage:
#   ./run_fastp.sh [--in-dir DIR] [--out-dir DIR] [--sra-id ID]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

IN_DIR="${SRA_CACHE_DIR}"
OUT_DIR="${SRA_BASE_DIR}/output/fastp"
ACCESSION="${SRA_ID}"

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --in-dir DIR    Directory with raw ${SRA_ID}_{1,2}.fastq.gz (default: ${SRA_CACHE_DIR})
  --out-dir DIR   Output directory for cleaned FASTQs & fastp reports (default: ${SRA_BASE_DIR}/output/fastp)
  --sra-id ID     SRA run accession (default: ${SRA_ID})
  -h, --help      Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --in-dir)  require_option_value "$@"; IN_DIR="$2"; shift 2 ;;
    --out-dir) require_option_value "$@"; OUT_DIR="$2"; shift 2 ;;
    --sra-id)  require_option_value "$@"; ACCESSION="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools fastp

RAW_R1="${IN_DIR}/${ACCESSION}_1.fastq.gz"
RAW_R2="${IN_DIR}/${ACCESSION}_2.fastq.gz"

for f in "${RAW_R1}" "${RAW_R2}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: Required raw FASTQ not found: ${f}" >&2
    exit 1
  fi
done

mkdir -p "${OUT_DIR}"

CLEAN_R1="${OUT_DIR}/${ACCESSION}_1.clean.fastq.gz"
CLEAN_R2="${OUT_DIR}/${ACCESSION}_2.clean.fastq.gz"
FASTP_HTML="${OUT_DIR}/fastp.html"
FASTP_JSON="${OUT_DIR}/fastp.json"

echo "Running fastp on ${ACCESSION} (threads=${FASTP_THREADS}, Q>=${FASTP_QUAL}, unqual<=${FASTP_UNQUAL_PCT}%, N<=${FASTP_N_LIMIT}, min_len=${FASTP_MIN_LEN})..."
fastp \
  -i "${RAW_R1}" \
  -I "${RAW_R2}" \
  -o "${CLEAN_R1}" \
  -O "${CLEAN_R2}" \
  -h "${FASTP_HTML}" \
  -j "${FASTP_JSON}" \
  --detect_adapter_for_pe \
  --qualified_quality_phred "${FASTP_QUAL}" \
  --unqualified_percent_limit "${FASTP_UNQUAL_PCT}" \
  --n_base_limit "${FASTP_N_LIMIT}" \
  --length_required "${FASTP_MIN_LEN}" \
  --thread "${FASTP_THREADS}"

echo "fastp completed:"
echo "  Clean R1 : ${CLEAN_R1}"
echo "  Clean R2 : ${CLEAN_R2}"
echo "  HTML     : ${FASTP_HTML}"
echo "  JSON     : ${FASTP_JSON}"
