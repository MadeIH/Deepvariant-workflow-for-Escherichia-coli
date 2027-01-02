#!/usr/bin/env bash
# ==============================================================================
# Test 1 - Step 2: Inject controlled SNPs (artificialmutation.py, --seed 42),
# mark those in repeats as the calls will be, and simulate paired-end Illumina
# reads with wgsim (-S 42).
#
# Usage:
#   ./simulate_reads.sh [--ref FASTA] [--induced-dir DIR] [--wgsim-dir DIR]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

REF_FASTA="${SYN_BASE_DIR}/input/${SYN_REF_NAME}"
INDUCED_DIR="${SYN_BASE_DIR}/induced"
WGSIM_DIR="${SYN_BASE_DIR}/wgsim"

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --ref FASTA         Trimmed reference FASTA (default: ${SYN_BASE_DIR}/input/${SYN_REF_NAME})
  --induced-dir DIR   Output directory for mutant FASTA and truth VCF (default: ${SYN_BASE_DIR}/induced)
  --wgsim-dir DIR     Output directory for simulated FASTQ files (default: ${SYN_BASE_DIR}/wgsim)
  -h, --help          Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ref)         require_option_value "$@"; REF_FASTA="$2"; shift 2 ;;
    --induced-dir) require_option_value "$@"; INDUCED_DIR="$2"; shift 2 ;;
    --wgsim-dir)   require_option_value "$@"; WGSIM_DIR="$2"; shift 2 ;;
    -h|--help)     usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools python3 bcftools wgsim gzip

for f in "${REF_FASTA}" "${REF_FASTA}.repeats.bed"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: Required file not found: ${f}" >&2
    exit 1
  fi
done

mkdir -p "${INDUCED_DIR}" "${WGSIM_DIR}"

MUTANT_FASTA="${INDUCED_DIR}/ecoli_mutant.fasta"
PLANTED_VCF="${INDUCED_DIR}/planted.vcf"
TRUTH_VCF="${INDUCED_DIR}/truth.raw.vcf"
R1_RAW="${WGSIM_DIR}/reads_R1.fastq"
R2_RAW="${WGSIM_DIR}/reads_R2.fastq"

echo "=== Injecting synthetic mutations (seed=${MUT_SEED}, density=${MUT_DENSITY}/kb, Ti/Tv=${MUT_TITV}, cluster_prob=${MUT_CLUSTER_PROB}) ==="
python3 "${SCRIPT_DIR}/artificialmutation.py" \
  -r "${REF_FASTA}" \
  -o "${MUTANT_FASTA}" \
  -v "${PLANTED_VCF}" \
  --density "${MUT_DENSITY}" \
  --titv "${MUT_TITV}" \
  --cluster-prob "${MUT_CLUSTER_PROB}" \
  --seed "${MUT_SEED}"
mark_repeats "${REF_FASTA}" -Ov -o "${TRUTH_VCF}" "${PLANTED_VCF}"

echo "=== Simulating paired-end reads with wgsim (seed=${WGSIM_SEED}, N=${WGSIM_PAIRS}, len=${WGSIM_READ_LEN}, d=${WGSIM_INSERT_MEAN}, s=${WGSIM_INSERT_SD}, e=${WGSIM_ERROR_RATE}) ==="
wgsim \
  -N "${WGSIM_PAIRS}" \
  -1 "${WGSIM_READ_LEN}" \
  -2 "${WGSIM_READ_LEN}" \
  -d "${WGSIM_INSERT_MEAN}" \
  -s "${WGSIM_INSERT_SD}" \
  -r 0 -R 0 -X 0 \
  -e "${WGSIM_ERROR_RATE}" \
  -S "${WGSIM_SEED}" \
  "${MUTANT_FASTA}" \
  "${R1_RAW}" \
  "${R2_RAW}"

echo "Compressing simulated FASTQ files deterministically (gzip -n)..."
gzip -fn "${R1_RAW}" "${R2_RAW}"

echo "Synthetic reads generated:"
echo "  Mutant FASTA : ${MUTANT_FASTA}"
echo "  Truth VCF    : ${TRUTH_VCF}"
echo "  Reads R1     : ${R1_RAW}.gz"
echo "  Reads R2     : ${R2_RAW}.gz"
