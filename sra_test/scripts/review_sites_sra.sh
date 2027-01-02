#!/usr/bin/env bash
# ==============================================================================
# Test 2 - Step 8: Extract sites for manual inspection in IGV:
#   1) final calls with VAF < 0.85, or in a repeat  (filtered haploid VCF)
#   2) discarded candidates with VAF >= 0.20, DP>=10 (raw DeepVariant VCF)
# Generates TSV (with BAM mean MAPQ & MAPQ0 counts), windowed BED, and an IGV
# batch script using dynamically resolved paths.
#
# Usage:
#   ./review_sites_sra.sh [--ref FASTA] [--bam BAM] [--out-dir DIR] [--sra-id ID]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

REF_FASTA="${SRA_CACHE_DIR}/${SRA_REF_NAME}"
OUT_DIR="${SRA_BASE_DIR}/output"
ACCESSION="${SRA_ID}"
BAM_FILE=""
# Bases shown on each side of a site in the BED file and in IGV.
WINDOW=100

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --ref FASTA    Reference FASTA (default: ${SRA_CACHE_DIR}/${SRA_REF_NAME})
  --bam BAM      Sorted, indexed BAM file (default: <out-dir>/<sra-id>.sorted.bam)
  --out-dir DIR  Output directory containing DeepVariant VCFs (default: ${SRA_BASE_DIR}/output)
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

require_tools bcftools samtools python3

BAM_FILE="${BAM_FILE:-${OUT_DIR}/${ACCESSION}.sorted.bam}"
RAW_VCF="${OUT_DIR}/${ACCESSION}_dv.vcf.gz"
HAP_VCF="${OUT_DIR}/${ACCESSION}_dv.haploid.vcf.gz"
REVIEW_DIR="${OUT_DIR}/review"

for f in "${REF_FASTA}" "${BAM_FILE}" "${RAW_VCF}" "${HAP_VCF}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: Required file not found: ${f}" >&2
    exit 1
  fi
done

if [[ ! -f "${BAM_FILE}.bai" && ! -f "${BAM_FILE}.csi" ]]; then
  echo "ERROR: Missing BAM index (.bai or .csi) for: ${BAM_FILE}" >&2
  exit 1
fi

mkdir -p "${REVIEW_DIR}/snapshots"

REF_ABS="$(abs_path "${REF_FASTA}")"
BAM_ABS="$(abs_path "${BAM_FILE}")"
RAW_ABS="$(abs_path "${RAW_VCF}")"
REVIEW_ABS="$(abs_path "${REVIEW_DIR}")"

REVIEW_TSV="${REVIEW_DIR}/${ACCESSION}_review_sites.tsv"
REVIEW_BED="${REVIEW_DIR}/${ACCESSION}_review_sites.bed"
IGV_BATCH="${REVIEW_DIR}/${ACCESSION}_igv_batch.txt"

QFMT='%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t[%GT\t%DP\t%GQ\t%AD\t%VAF]\n'

# --- Site table with BAM mean MAPQ and MAPQ=0 read counts ---------------------
# Haploid mode never calls a site with mixed reads heterozygous: depending on the
# mixture it becomes RefCall, NoCall or a PASS call with a low GQ. Each category
# is listed, or the report would look clean for a mixed sample.
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT
SITES="${TMP_DIR}/sites.tsv"
SUPPORTED="FMT/DP>=${FILTER_MIN_DP} && FMT/VAF>=0.20"
{
  bcftools query -i 'FILTER="PASS" && FMT/VAF<0.85' -f "PASS_lowVAF\t${QFMT}" "${HAP_VCF}"
  bcftools query -i 'FILTER!="PASS"' -f "PASS_repeat\t${QFMT}" "${HAP_VCF}"
  bcftools query -i "FILTER=\"PASS\" && FMT/GQ<${FILTER_MIN_GQ} && ${SUPPORTED}" \
    -f "PASS_lowGQ\t${QFMT}" "${RAW_VCF}"
  bcftools query -i "FILTER!=\"PASS\" && ${SUPPORTED}" -f "%FILTER\t${QFMT}" "${RAW_VCF}"
} > "${SITES}"

echo -e "CATEGORY\tCHROM\tPOS\tREF\tALT\tQUAL\tFILTER\tGT\tDP\tGQ\tAD\tVAF\tMEAN_MAPQ\tMAPQ0_READS" > "${REVIEW_TSV}"
# One pass over the reads that cover any site. samtools rejects an empty region
# list, so there is nothing to read without sites.
if [[ -s "${SITES}" ]]; then
  awk 'BEGIN{FS=OFS="\t"} {print $2, $3-1, $3}' "${SITES}" > "${TMP_DIR}/sites.bed"
  samtools view -M -L "${TMP_DIR}/sites.bed" "${BAM_ABS}" \
    | python3 "${SCRIPT_DIR}/site_mapq.py" "${SITES}" >> "${REVIEW_TSV}"
fi

N_SITES=$(( $(wc -l < "${REVIEW_TSV}") - 1 ))

# --- Windowed BED (0-based) ---------------------------------------------------
awk -v w="${WINDOW}" 'BEGIN{OFS="\t"} NR>1{s=$3-1-w; if(s<0)s=0; print $2, s, $3+w, $1"_"$3}' \
  "${REVIEW_TSV}" > "${REVIEW_BED}"

# --- IGV batch script (Tools > Run Batch Script in IGV Desktop) ---------------
{
  echo "new"
  echo "genome \"${REF_ABS}\""
  echo "load \"${BAM_ABS}\""
  echo "load \"${RAW_ABS}\""
  echo "snapshotDirectory \"${REVIEW_ABS}/snapshots\""
  echo "maxPanelHeight 600"
  awk -v w="${WINDOW}" 'NR>1{s=$3-w; if(s<1)s=1; printf "goto %s:%d-%d\nsnapshot %s_%s.png\n", $2, s, $3+w, $1, $3}' "${REVIEW_TSV}"
} > "${IGV_BATCH}"

echo "=== Sites flagged for manual review (${ACCESSION}): ${N_SITES} ==="
if command -v column >/dev/null 2>&1; then
  column -t -s $'\t' "${REVIEW_TSV}"
else
  cat "${REVIEW_TSV}"
fi
echo ""
echo "TSV table : ${REVIEW_TSV}"
echo "BED file  : ${REVIEW_BED}"
echo "IGV batch : ${IGV_BATCH}  (IGV Desktop > Tools > Run Batch Script)"
