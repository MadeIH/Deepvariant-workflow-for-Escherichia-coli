#!/usr/bin/env bash
# ==============================================================================
# Test 1 - Step 4: Run DeepVariant (haploid CPU mode, pinned Docker digest)
# on the aligned synthetic E. coli BAM.
#
# Usage:
#   ./run_deepvariant_synthetic.sh [--ref FASTA] [--bam BAM] \
#                                  [--out-dir DIR] [--run-name NAME]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

REF_FASTA="${SYN_BASE_DIR}/input/${SYN_REF_NAME}"
BAM_FILE="${SYN_BASE_DIR}/wgsim/${SYN_RUN_NAME}.sorted.bam"
OUT_BASE_DIR="${SYN_BASE_DIR}/output"
RUN_NAME=""

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --ref FASTA       Reference FASTA with .fai index (default: ${SYN_BASE_DIR}/input/${SYN_REF_NAME})
  --bam BAM         Sorted, indexed BAM file (default: ${SYN_BASE_DIR}/wgsim/${SYN_RUN_NAME}.sorted.bam)
  --out-dir DIR     Parent output directory (default: ${SYN_BASE_DIR}/output)
  --run-name NAME   Run subfolder & output prefix (default: derived from BAM basename)
  -h, --help        Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ref)      require_option_value "$@"; REF_FASTA="$2"; shift 2 ;;
    --bam)      require_option_value "$@"; BAM_FILE="$2"; shift 2 ;;
    --out-dir)  require_option_value "$@"; OUT_BASE_DIR="$2"; shift 2 ;;
    --run-name) require_option_value "$@"; RUN_NAME="$2"; shift 2 ;;
    -h|--help)  usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools docker realpath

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

BAM_BASE="$(basename "${BAM_FILE}")"
if [[ -z "${RUN_NAME}" ]]; then
  RUN_NAME="${BAM_BASE%.sorted.bam}"
  RUN_NAME="${RUN_NAME%.bam}"
fi

REF_ABS="$(abs_path "${REF_FASTA}")"
BAM_ABS="$(abs_path "${BAM_FILE}")"
REF_NAME="$(basename "${REF_ABS}")"
BAM_NAME="$(basename "${BAM_ABS}")"

RUN_OUT_DIR="${OUT_BASE_DIR}/${RUN_NAME}"
mkdir -p "${RUN_OUT_DIR}/logs" "${RUN_OUT_DIR}/intermediate"
RUN_OUT_ABS="$(abs_path "${RUN_OUT_DIR}")"

CONTIGS="$(cut -f1 "${REF_ABS}.fai" | paste -sd "," -)"

echo "DeepVariant image : ${DEEPVARIANT_IMAGE}"
echo "Reference         : ${REF_ABS}"
echo "Input BAM         : ${BAM_ABS}"
echo "Haploid contigs   : ${CONTIGS}"
echo "CPU shards        : ${DV_SHARDS}"
echo "Output directory  : ${RUN_OUT_ABS}"

set_deepvariant_input_mounts "${REF_ABS}" "${BAM_ABS}"

run_deepvariant_container \
  --user "$(id -u):$(id -g)" \
  -e MPLCONFIGDIR=/tmp \
  "${DOCKER_MOUNTS[@]}" \
  -v "${RUN_OUT_ABS}:/output" \
  "${DEEPVARIANT_IMAGE}" \
  /opt/deepvariant/bin/run_deepvariant \
  --model_type="${DEEPVARIANT_MODEL_TYPE}" \
  --ref="/ref/${REF_NAME}" \
  --reads="/bam/${BAM_NAME}" \
  --output_vcf="/output/${RUN_NAME}.vcf.gz" \
  --output_gvcf="/output/${RUN_NAME}.g.vcf.gz" \
  --haploid_contigs="${CONTIGS}" \
  --num_shards="${DV_SHARDS}" \
  --vcf_stats_report=true \
  --intermediate_results_dir="/output/intermediate" \
  --logging_dir="/output/logs"

echo "DeepVariant completed: ${RUN_OUT_ABS}/${RUN_NAME}.vcf.gz"
