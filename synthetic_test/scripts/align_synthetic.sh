#!/usr/bin/env bash
# ==============================================================================
# Test 1 - Step 3: Align synthetic paired-end reads to the 100 kb E. coli
# reference using BWA-MEM (-K 100000000 for thread-independent determinism)
# and sort/index with SAMtools.
#
# Usage:
#   ./align_synthetic.sh [--source wgsim|induced] [--ref FASTA] \
#                        [--reads-dir DIR] [--out-dir DIR]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

SOURCE="wgsim"
REF_FASTA="${SYN_BASE_DIR}/input/${SYN_REF_NAME}"
READS_DIR=""
OUT_DIR=""

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --source NAME      Read source label: wgsim or induced (default: wgsim)
  --ref FASTA        Reference FASTA (default: ${SYN_BASE_DIR}/input/${SYN_REF_NAME})
  --reads-dir DIR    Directory containing reads_R1.fastq.gz and reads_R2.fastq.gz
  --out-dir DIR      Output directory for sorted BAM & index (default: same as --reads-dir)
  -h, --help         Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --source)    require_option_value "$@"; SOURCE="$2"; shift 2 ;;
    --ref)       require_option_value "$@"; REF_FASTA="$2"; shift 2 ;;
    --reads-dir) require_option_value "$@"; READS_DIR="$2"; shift 2 ;;
    --out-dir)   require_option_value "$@"; OUT_DIR="$2"; shift 2 ;;
    -h|--help)   usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ "${SOURCE}" != "wgsim" && "${SOURCE}" != "induced" ]]; then
  echo "ERROR: --source must be 'wgsim' or 'induced' (got: ${SOURCE})" >&2
  exit 1
fi

READS_DIR="${READS_DIR:-${SYN_BASE_DIR}/${SOURCE}}"
OUT_DIR="${OUT_DIR:-${READS_DIR}}"

require_tools bwa samtools flock

READ1="${READS_DIR}/reads_R1.fastq.gz"
READ2="${READS_DIR}/reads_R2.fastq.gz"
OUT_BAM="${OUT_DIR}/ecoli_${SOURCE}.sorted.bam"
FLAGSTAT_TXT="${OUT_BAM%.bam}.flagstat.txt"
READ_GROUP="@RG\tID:ecoli_${SOURCE}\tSM:ecoli_${SOURCE}\tPL:ILLUMINA"

for f in "${REF_FASTA}" "${READ1}" "${READ2}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: Required file not found: ${f}" >&2
    exit 1
  fi
done

mkdir -p "${OUT_DIR}"

if ! reference_indexes_complete "${REF_FASTA}"; then
  with_cache_lock "$(dirname "${REF_FASTA}")" ensure_reference_indexes "${REF_FASTA}"
fi

echo "Aligning '${SOURCE}' reads with BWA-MEM (-K ${BWA_BATCH_BASES}, -t ${THREADS})..."
bwa mem \
  -K "${BWA_BATCH_BASES}" \
  -t "${THREADS}" \
  -R "${READ_GROUP}" \
  "${REF_FASTA}" \
  "${READ1}" \
  "${READ2}" \
| samtools sort -@ "${THREADS}" -T "${OUT_DIR}/ecoli_${SOURCE}.tmp" -o "${OUT_BAM}" -

samtools index "${OUT_BAM}"
samtools flagstat "${OUT_BAM}" > "${FLAGSTAT_TXT}"

echo "Sorted BAM and index generated: ${OUT_BAM}"
cat "${FLAGSTAT_TXT}"
