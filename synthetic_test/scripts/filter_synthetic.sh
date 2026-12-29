#!/usr/bin/env bash
# ==============================================================================
# Test 1 - Step 5: Filter DeepVariant VCF (PASS, DP>=10, GQ>=20), enforce
# haploid ploidy (bcftools +fixploidy -f 1), index, and compute statistics.
#
# Usage:
#   ./filter_synthetic.sh [--ref FASTA] [--raw-vcf VCF.GZ] [--out-dir DIR]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

REF_FASTA="${SYN_BASE_DIR}/input/${SYN_REF_NAME}"
RAW_VCF="${SYN_BASE_DIR}/output/${SYN_RUN_NAME}/${SYN_RUN_NAME}.vcf.gz"
OUT_DIR="${SYN_BASE_DIR}/output"

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --ref FASTA       Reference FASTA (default: ${SYN_BASE_DIR}/input/${SYN_REF_NAME})
  --raw-vcf VCF.GZ  Raw DeepVariant VCF (default: ${SYN_BASE_DIR}/output/${SYN_RUN_NAME}/${SYN_RUN_NAME}.vcf.gz)
  --out-dir DIR     Output directory for filtered & haploid VCFs (default: ${SYN_BASE_DIR}/output)
  -h, --help        Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ref)     require_option_value "$@"; REF_FASTA="$2"; shift 2 ;;
    --raw-vcf) require_option_value "$@"; RAW_VCF="$2"; shift 2 ;;
    --out-dir) require_option_value "$@"; OUT_DIR="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools bcftools tabix

for f in "${REF_FASTA}" "${RAW_VCF}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: Required file not found: ${f}" >&2
    exit 1
  fi
done

mkdir -p "${OUT_DIR}"

FILT_VCF="${OUT_DIR}/ecoli_filtered.vcf.gz"
HAP_VCF="${OUT_DIR}/ecoli_haploid_final.vcf.gz"
STATS_TXT="${OUT_DIR}/ecoli_haploid_final.stats.txt"

echo "--- Raw DeepVariant VCF validation (Test 1) ---"
echo "Sample name          : $(bcftools query -l "${RAW_VCF}")"
echo "Total records        : $(bcftools view -H "${RAW_VCF}" | wc -l)"
echo "PASS records         : $(bcftools view -H -f PASS "${RAW_VCF}" | wc -l)"
echo "RefCall records      : $(bcftools view -H -f RefCall "${RAW_VCF}" | wc -l)"
echo "Heterozygous calls   : $(bcftools view -H -g het "${RAW_VCF}" | wc -l)"

echo "--- Filtering (PASS, FMT/DP>=${FILTER_MIN_DP}, FMT/GQ>=${FILTER_MIN_GQ}) ---"
bcftools view \
  -f PASS \
  -i "FMT/DP>=${FILTER_MIN_DP} && FMT/GQ>=${FILTER_MIN_GQ}" \
  "${RAW_VCF}" \
  -Oz -o "${FILT_VCF}"
tabix -f -p vcf "${FILT_VCF}"

echo "--- Enforcing haploid ploidy (ploidy=1) ---"
bcftools +fixploidy "${FILT_VCF}" \
  -Oz -o "${HAP_VCF}" -- -f 1
tabix -f -p vcf "${HAP_VCF}"

echo "--- Summary statistics (bcftools stats) ---"
bcftools stats -F "${REF_FASTA}" "${HAP_VCF}" > "${STATS_TXT}"
grep '^SN' "${STATS_TXT}"
echo "Ti/Tv: $(awk -F'\t' '$1=="TSTV"{print $5; exit}' "${STATS_TXT}")"

echo "Filtered VCF  : ${FILT_VCF}"
echo "Haploid VCF   : ${HAP_VCF}"
echo "Stats file    : ${STATS_TXT}"
