#!/usr/bin/env bash
# ==============================================================================
# Test 2 - Step 6: Independent haploid variant calling using bcftools mpileup +
# bcftools call (--ploidy 1) + bcftools norm for concordance comparison against
# DeepVariant. Calls in repeats are marked, as in the DeepVariant VCF.
#
# Usage:
#   ./call_bcftools_sra.sh [--ref FASTA] [--bam BAM] [--out-dir DIR] [--sra-id ID]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

REF_FASTA="${SRA_CACHE_DIR}/${SRA_REF_NAME}"
OUT_DIR="${SRA_BASE_DIR}/output"
ACCESSION="${SRA_ID}"
BAM_FILE=""

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --ref FASTA    Reference FASTA with .fai index (default: ${SRA_CACHE_DIR}/${SRA_REF_NAME})
  --bam BAM      Sorted, indexed BAM file (default: <out-dir>/<sra-id>.sorted.bam)
  --out-dir DIR  Output directory (default: ${SRA_BASE_DIR}/output)
  --sra-id ID    SRA run accession (default: ${SRA_ID})
  -h, --help     Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ref)     require_option_value "$@"; REF_FASTA="$2"; shift 2 ;;
    --bam)     require_option_value "$@"; BAM_FILE="$2"; shift 2 ;;
    --out-dir) require_option_value "$@"; OUT_DIR="$2"; shift 2 ;;
    --sra-id)  require_name_option "$@"; ACCESSION="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools bcftools tabix

BAM_FILE="${BAM_FILE:-${OUT_DIR}/${ACCESSION}.sorted.bam}"

for f in "${REF_FASTA}" "${REF_FASTA}.fai" "${REF_FASTA}.repeats.bed" "${BAM_FILE}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: Required file not found: ${f}" >&2
    exit 1
  fi
done

if [[ ! -f "${BAM_FILE}.bai" && ! -f "${BAM_FILE}.csi" ]]; then
  echo "ERROR: Missing BAM index (.bai or .csi) for: ${BAM_FILE}" >&2
  exit 1
fi

mkdir -p "${OUT_DIR}"

BCF_VCF="${OUT_DIR}/${ACCESSION}_bcftools.haploid.vcf.gz"
BCF_STATS="${OUT_DIR}/${ACCESSION}_bcftools.haploid.stats.txt"

echo "Running bcftools mpileup | call (--ploidy 1) | norm | filter (QUAL>=${BCFTOOLS_MIN_QUAL}, DP>=${FILTER_MIN_DP})..."
bcftools mpileup -Ou \
  --threads "${THREADS}" \
  -f "${REF_FASTA}" \
  -a FORMAT/AD,FORMAT/DP \
  "${BAM_FILE}" \
| bcftools call -mv --ploidy 1 --threads "${THREADS}" -Ou \
| bcftools norm -f "${REF_FASTA}" -m -both -Ou \
| bcftools view -i "QUAL>=${BCFTOOLS_MIN_QUAL} && FMT/DP>=${FILTER_MIN_DP}" -Ou \
| mark_repeats "${REF_FASTA}" -Oz -o "${BCF_VCF}"

tabix -f -p vcf "${BCF_VCF}"
bcftools stats -f PASS -F "${REF_FASTA}" "${BCF_VCF}" > "${BCF_STATS}"

echo "=== bcftools Haploid Variant Summary (${ACCESSION}) ==="
grep '^SN' "${BCF_STATS}"
echo "Ti/Tv: $(awk -F'\t' '$1=="TSTV"{print $5; exit}' "${BCF_STATS}")"
echo "Output VCF   : ${BCF_VCF}"
echo "Stats file   : ${BCF_STATS}"
