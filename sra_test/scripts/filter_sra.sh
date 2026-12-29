#!/usr/bin/env bash
# ==============================================================================
# Test 2 - Step 5: Validate and filter DeepVariant VCF for SRA E. coli REL606
# (PASS, DP>=10, GQ>=20), enforce haploid ploidy (ploidy=1), index, and compute
# bcftools stats.
#
# Usage:
#   ./filter_sra.sh [--ref FASTA] [--out-dir DIR] [--sra-id ID]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

REF_FASTA="${SRA_CACHE_DIR}/${SRA_REF_NAME}"
OUT_DIR="${SRA_BASE_DIR}/output"
ACCESSION="${SRA_ID}"

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --ref FASTA    Reference FASTA with .fai index (default: ${SRA_CACHE_DIR}/${SRA_REF_NAME})
  --out-dir DIR  Directory containing <sra-id>_dv.vcf.gz (default: ${SRA_BASE_DIR}/output)
  --sra-id ID    SRA run accession (default: ${SRA_ID})
  -h, --help     Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ref)     require_option_value "$@"; REF_FASTA="$2"; shift 2 ;;
    --out-dir) require_option_value "$@"; OUT_DIR="$2"; shift 2 ;;
    --sra-id)  require_option_value "$@"; ACCESSION="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools bcftools tabix

RAW_VCF="${OUT_DIR}/${ACCESSION}_dv.vcf.gz"
FILT_VCF="${OUT_DIR}/${ACCESSION}_dv.filtered.vcf.gz"
HAP_VCF="${OUT_DIR}/${ACCESSION}_dv.haploid.vcf.gz"
STATS_TXT="${OUT_DIR}/${ACCESSION}_dv.haploid.stats.txt"

for f in "${REF_FASTA}" "${REF_FASTA}.fai" "${RAW_VCF}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: Required file not found: ${f}" >&2
    exit 1
  fi
done

echo "--- Raw DeepVariant VCF validation (${ACCESSION}) ---"
echo "Sample in VCF           : $(bcftools query -l "${RAW_VCF}")"
echo "Reference contig(s)     : $(cut -f1 "${REF_FASTA}.fai" | paste -sd ',' -)"
echo "Contig(s) with calls    : $(bcftools query -f '%CHROM\n' "${RAW_VCF}" | sort -u | paste -sd ',' -)"
echo "Total records           : $(bcftools view -H "${RAW_VCF}" | wc -l)"
echo "PASS records            : $(bcftools view -H -f PASS "${RAW_VCF}" | wc -l)"
echo "RefCall records         : $(bcftools view -H -f RefCall "${RAW_VCF}" | wc -l)"
echo "Heterozygous calls (0?) : $(bcftools view -H -g het "${RAW_VCF}" | wc -l)"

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

echo "--- Variant summary (bcftools stats) ---"
bcftools stats -F "${REF_FASTA}" "${HAP_VCF}" > "${STATS_TXT}"
grep '^SN' "${STATS_TXT}"
echo "Ti/Tv: $(awk -F'\t' '$1=="TSTV"{print $5; exit}' "${STATS_TXT}")"

echo "--- First 20 variants ---"
echo -e "CHROM\tPOS\tREF\tALT\tQUAL\tGT\tDP\tGQ"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t[%GT\t%DP\t%GQ]\n' "${HAP_VCF}" | awk 'NR<=20'

echo "Filtered VCF : ${FILT_VCF}"
echo "Haploid VCF  : ${HAP_VCF}"
echo "Stats file   : ${STATS_TXT}"
