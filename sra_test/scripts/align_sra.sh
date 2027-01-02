#!/usr/bin/env bash
# ==============================================================================
# Test 2 - Step 3: Align cleaned SRA reads (fastp) against E. coli B str. REL606
# using BWA-MEM (-K 100000000 for thread-independent determinism) and sort/index
# with SAMtools. Outputs BAM directly into --out-dir (fixing the input/ vs
# output/ mismatch).
#
# Usage:
#   ./align_sra.sh [--ref FASTA] [--reads-dir DIR] [--out-dir DIR] \
#                  [--sra-id ID] [--markdup yes|no]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

REF_FASTA="${SRA_CACHE_DIR}/${SRA_REF_NAME}"
READS_DIR="${SRA_BASE_DIR}/fastp"
OUT_DIR="${SRA_BASE_DIR}/output"
ACCESSION="${SRA_ID}"
MARKDUP="${SRA_MARKDUP}"

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --ref FASTA       Reference FASTA (default: ${SRA_CACHE_DIR}/${SRA_REF_NAME})
  --reads-dir DIR   Directory with cleaned FASTQs (default: ${SRA_BASE_DIR}/fastp)
  --out-dir DIR     Output directory for sorted BAM, .bai, and flagstat (default: ${SRA_BASE_DIR}/output)
  --sra-id ID       SRA run accession (default: ${SRA_ID})
  --markdup yes|no  Enable duplicate marking via samtools markdup (default: ${SRA_MARKDUP})
  -h, --help        Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ref)       require_option_value "$@"; REF_FASTA="$2"; shift 2 ;;
    --reads-dir) require_option_value "$@"; READS_DIR="$2"; shift 2 ;;
    --out-dir)   require_option_value "$@"; OUT_DIR="$2"; shift 2 ;;
    --sra-id)    require_name_option "$@"; ACCESSION="$2"; shift 2 ;;
    --markdup)   require_option_value "$@"; MARKDUP="$2"; shift 2 ;;
    -h|--help)   usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools bwa samtools python3 flock sha256sum

TRIM_R1="${READS_DIR}/${ACCESSION}_1.clean.fastq.gz"
TRIM_R2="${READS_DIR}/${ACCESSION}_2.clean.fastq.gz"
READ_GROUP="@RG\tID:${ACCESSION}\tSM:${ACCESSION}\tPL:ILLUMINA"

for f in "${REF_FASTA}" "${TRIM_R1}" "${TRIM_R2}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: Required file not found: ${f}" >&2
    exit 1
  fi
done

mkdir -p "${OUT_DIR}"

# Same name with or without duplicate marking: later steps read this path.
OUT_BAM="${OUT_DIR}/${ACCESSION}.sorted.bam"
FLAGSTAT_TXT="${OUT_BAM%.bam}.flagstat.txt"

if ! reference_indexes_current "${REF_FASTA}"; then
  with_cache_lock "$(dirname "${REF_FASTA}")" ensure_reference_indexes "${REF_FASTA}"
fi

echo "Confirmed reference (.fai):"
cat "${REF_FASTA}.fai"

echo "Aligning ${ACCESSION} with BWA-MEM (-K ${BWA_BATCH_BASES}, -t ${THREADS}, markdup=${MARKDUP})..."
if [[ "${MARKDUP}" == "yes" ]]; then
  bwa mem \
    -K "${BWA_BATCH_BASES}" \
    -t "${THREADS}" \
    -R "${READ_GROUP}" \
    "${REF_FASTA}" \
    "${TRIM_R1}" \
    "${TRIM_R2}" \
  | samtools fixmate -u -m -@ "${SAM_SORT_THREADS}" - - \
  | samtools sort -u -@ "${SAM_SORT_THREADS}" -T "${OUT_DIR}/${ACCESSION}.tmp" - \
  | samtools markdup -s -@ "${SAM_SORT_THREADS}" - "${OUT_BAM}"
else
  bwa mem \
    -K "${BWA_BATCH_BASES}" \
    -t "${THREADS}" \
    -R "${READ_GROUP}" \
    "${REF_FASTA}" \
    "${TRIM_R1}" \
    "${TRIM_R2}" \
  | samtools sort -@ "${SAM_SORT_THREADS}" -T "${OUT_DIR}/${ACCESSION}.tmp" -o "${OUT_BAM}" -
fi

samtools index -@ "${SAM_SORT_THREADS}" "${OUT_BAM}"
samtools flagstat -@ "${SAM_SORT_THREADS}" "${OUT_BAM}" > "${FLAGSTAT_TXT}"
require_mapped_reads "${OUT_BAM}"

echo "BAM generated and indexed: ${OUT_BAM}"
echo "Alignment flagstat       : ${FLAGSTAT_TXT}"
cat "${FLAGSTAT_TXT}"
