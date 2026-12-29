#!/usr/bin/env bash
# ==============================================================================
# Test 2 - Step 6: Quality validation summary of the filtered haploid
# DeepVariant VCF for SRA E. coli REL606.
#
# Usage:
#   ./validate_sra.sh [--out-dir DIR] [--sra-id ID]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

OUT_DIR="${SRA_BASE_DIR}/output"
ACCESSION="${SRA_ID}"

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --out-dir DIR  Directory containing DeepVariant VCF outputs (default: ${SRA_BASE_DIR}/output)
  --sra-id ID    SRA run accession (default: ${SRA_ID})
  -h, --help     Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --out-dir) require_option_value "$@"; OUT_DIR="$2"; shift 2 ;;
    --sra-id)  require_option_value "$@"; ACCESSION="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools bcftools

RAW_VCF="${OUT_DIR}/${ACCESSION}_dv.vcf.gz"
HAP_VCF="${OUT_DIR}/${ACCESSION}_dv.haploid.vcf.gz"
HTML_REPORT="${OUT_DIR}/${ACCESSION}_dv.visual_report.html"

if [[ ! -f "${RAW_VCF}" || ! -f "${HAP_VCF}" ]]; then
  echo "ERROR: Missing ${RAW_VCF} or ${HAP_VCF} (run run_deepvariant_sra.sh and filter_sra.sh first)" >&2
  exit 1
fi

echo "=== Filtered Haploid VCF Summary (DeepVariant, ${ACCESSION}) ==="
bcftools stats "${HAP_VCF}" | grep '^SN'

echo ""
echo -n "PASS variants with VAF < 0.85 (inspect in IGV if > 0): "
bcftools view -H -i 'FMT/VAF<0.85' "${HAP_VCF}" | wc -l

echo -n "RefCall sites with intermediate VAF (0.20-0.80, DP>=${FILTER_MIN_DP}): "
bcftools view -H -f RefCall -i "FMT/DP>=${FILTER_MIN_DP} && FMT/VAF>=0.20 && FMT/VAF<=0.80" "${RAW_VCF}" | wc -l

echo ""
echo "=== PASS Variants Table (first 20 with AD and VAF) ==="
echo -e "CHROM\tPOS\tREF\tALT\tQUAL\tGT\tDP\tGQ\tAD\tVAF"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t[%GT\t%DP\t%GQ\t%AD\t%VAF]\n' "${HAP_VCF}" \
  | awk 'NR<=20'

echo ""
echo "Visual HTML report:"
if [[ -f "${HTML_REPORT}" ]]; then
  ls -lh "${HTML_REPORT}"
else
  echo "(Visual report not found at ${HTML_REPORT})"
fi
