#!/usr/bin/env bash
# ==============================================================================
# Test 2 - Step 4: Run DeepVariant (haploid mode, pinned Docker digest) on the
# aligned SRA BAM. Reads the BAM from --out-dir by default (matching align_sra.sh).
#
# Usage:
#   ./run_deepvariant_sra.sh [--ref FASTA] [--bam BAM] [--out-dir DIR] [--sra-id ID]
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
  --out-dir DIR  Output directory for DeepVariant outputs (default: ${SRA_BASE_DIR}/output)
  --sra-id ID    SRA run accession (default: ${SRA_ID})
  -h, --help     Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ref)     require_option_value "$@"; REF_FASTA="$2"; shift 2 ;;
    --bam)     require_option_value "$@"; BAM_FILE="$2"; shift 2 ;;
    --out-dir) require_option_value "$@"; OUT_DIR="$2"; shift 2 ;;
    --sra-id)  require_option_value "$@"; ACCESSION="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools docker realpath

BAM_FILE="${BAM_FILE:-${OUT_DIR}/${ACCESSION}.sorted.bam}"

for f in "${REF_FASTA}" "${REF_FASTA}.fai" "${BAM_FILE}"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: Required file not found: ${f}" >&2
    exit 1
  fi
done

if [[ ! -f "${BAM_FILE}.bai" && ! -f "${BAM_FILE}.csi" ]]; then
  echo "ERROR: Missing BAM index (.bai or .csi) for: ${BAM_FILE}" >&2
  exit 1
fi

mkdir -p "${OUT_DIR}/logs" "${OUT_DIR}/intermediate"

REF_ABS="$(abs_path "${REF_FASTA}")"
BAM_ABS="$(abs_path "${BAM_FILE}")"
OUT_ABS="$(abs_path "${OUT_DIR}")"

REF_BASE="$(basename "${REF_ABS}")"
BAM_BASE="$(basename "${BAM_ABS}")"

CONTIGS="$(cut -f1 "${REF_ABS}.fai" | paste -sd "," -)"

echo "DeepVariant image : ${DEEPVARIANT_IMAGE}"
echo "Reference         : ${REF_ABS}"
echo "Input BAM         : ${BAM_ABS}"
echo "Haploid contigs   : ${CONTIGS}"
echo "CPU shards        : ${DV_SHARDS}"
echo "Output directory  : ${OUT_ABS}"

set_deepvariant_input_mounts "${REF_ABS}" "${BAM_ABS}"

run_deepvariant_container \
  --user "$(id -u):$(id -g)" \
  -e MPLCONFIGDIR=/tmp \
  "${DOCKER_MOUNTS[@]}" \
  -v "${OUT_ABS}:/output" \
  "${DEEPVARIANT_IMAGE}" \
  /opt/deepvariant/bin/run_deepvariant \
  --model_type="${DEEPVARIANT_MODEL_TYPE}" \
  --ref="/ref/${REF_BASE}" \
  --reads="/bam/${BAM_BASE}" \
  --output_vcf="/output/${ACCESSION}_dv.vcf.gz" \
  --output_gvcf="/output/${ACCESSION}_dv.g.vcf.gz" \
  --haploid_contigs="${CONTIGS}" \
  --num_shards="${DV_SHARDS}" \
  --vcf_stats_report=true \
  --intermediate_results_dir="/output/intermediate" \
  --logging_dir="/output/logs"

echo "DeepVariant completed: ${OUT_ABS}/${ACCESSION}_dv.vcf.gz"
