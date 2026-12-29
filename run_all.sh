#!/usr/bin/env bash
# ==============================================================================
# Usage:
#   ./run_all.sh [--run-id NAME] [--force-download] [--skip-synthetic] [--skip-sra]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=config.sh
source "${SCRIPT_DIR}/config.sh"

RUN_ID="$(date -u '+%Y%m%dT%H%M%SZ')"
FORCE_DOWNLOAD="no"
SKIP_SYNTHETIC="no"
SKIP_SRA="no"

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --run-id NAME      Name of the new run folder under ${RUNS_DIR}/ (default: UTC timestamp;
                     letters, digits, '.', '_' and '-')
  --force-download   Force re-downloading references and SRA reads even if cached
  --skip-synthetic   Skip Test 1 (synthetic benchmark)
  --skip-sra         Skip Test 2 (real SRA benchmark)
  -h, --help         Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --run-id)         require_option_value "$@"; RUN_ID="$2"; shift 2 ;;
    --force-download) FORCE_DOWNLOAD="yes"; shift ;;
    --skip-synthetic) SKIP_SYNTHETIC="yes"; shift ;;
    --skip-sra)       SKIP_SRA="yes"; shift ;;
    -h|--help)        usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_run_id "${RUN_ID}"

# --- 1. Pre-flight tool verification ------------------------------------------
require_tools \
  bwa samtools bcftools tabix wgsim fastp \
  fasterq-dump prefetch jq python3 curl gzip docker sha256sum flock realpath

if ! bcftools +fixploidy --help >/dev/null 2>&1; then
  echo "ERROR: bcftools +fixploidy plugin is not available in PATH." >&2
  exit 1
fi

# --- 2. Create isolated run folder (never overwrite or mix runs) --------------
RUN_DIR="${RUNS_DIR}/${RUN_ID}"
# Plain mkdir creates the folder or fails, in a single step: two runs with the
# same ID cannot both get it.
mkdir -p "$(dirname "${RUN_DIR}")"
if ! mkdir "${RUN_DIR}"; then
  echo "ERROR: Run directory already exists or cannot be created (refusing to overwrite or mix runs): ${RUN_DIR}" >&2
  exit 1
fi

mkdir -p \
  "${RUN_DIR}/logs" \
  "${RUN_DIR}/synthetic_test/input" \
  "${RUN_DIR}/synthetic_test/induced" \
  "${RUN_DIR}/synthetic_test/wgsim" \
  "${RUN_DIR}/synthetic_test/output" \
  "${RUN_DIR}/sra_test/input" \
  "${RUN_DIR}/sra_test/fastp" \
  "${RUN_DIR}/sra_test/output" \
  "${RUN_DIR}/report"

RUN_DIR="$(abs_path "${RUN_DIR}")"
METADATA_FILE="${RUN_DIR}/run_metadata.txt"
COMMANDS_LOG="${RUN_DIR}/commands.log"
CHECKSUMS_FILE="${RUN_DIR}/checksums_inputs.sha256"

# --- 3. Record run metadata, versions, Docker digest, and parameters ----------
{
  echo "=================================================================="
  echo "PIPELINE RUN METADATA"
  echo "=================================================================="
  echo "RUN_ID          : ${RUN_ID}"
  echo "START_UTC       : $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
  echo "HOSTNAME        : $(hostname)"
  echo "OS              : $(uname -a)"
  echo "CPU_CORES       : $(nproc 2>/dev/null || echo unknown)"
  echo "PROJECT_DIR     : ${PROJECT_DIR}"
  echo "RUN_DIR         : ${RUN_DIR}"
  echo "SYN_CACHE_DIR   : ${SYN_CACHE_DIR}"
  echo "SRA_CACHE_DIR   : ${SRA_CACHE_DIR}"
  echo ""
  echo "--- Software Versions ---"
  echo "bwa             : $(bwa 2>&1 | awk '/^Version:/{print $2; exit}')"
  echo "samtools        : $(samtools --version | awk 'NR==1')"
  echo "bcftools        : $(bcftools --version | awk 'NR==1')"
  echo "tabix           : $(tabix --version | awk 'NR==1')"
  echo "wgsim           : $(wgsim 2>&1 | awk '/^Version:/{print $2; exit}')"
  echo "fastp           : $(fastp --version 2>&1 | awk 'NR==1')"
  echo "fasterq-dump    : $(fasterq-dump --version 2>&1 | awk 'NF{print; exit}')"
  echo "prefetch        : $(prefetch --version 2>&1 | awk 'NF{print; exit}')"
  echo "jq              : $(jq --version)"
  echo "python3         : $(python3 --version)"
  echo "docker          : $(docker --version)"
  echo "deepvariant_ref : ${DEEPVARIANT_IMAGE}"
  echo "deepvariant_id  : $(docker image inspect "${DEEPVARIANT_IMAGE}" --format '{{.Id}} {{.RepoDigests}}' 2>/dev/null || echo 'not yet pulled locally')"
  echo ""
  echo "--- Pinned Parameters & Seeds ---"
  echo "THREADS         : ${THREADS} (MAX_THREADS=${MAX_THREADS})"
  echo "DV_SHARDS       : ${DV_SHARDS}"
  echo "FASTP_THREADS   : ${FASTP_THREADS}"
  echo "BWA_BATCH_BASES : ${BWA_BATCH_BASES}"
  echo "MUT_SEED        : ${MUT_SEED} (density=${MUT_DENSITY}, titv=${MUT_TITV}, cluster_prob=${MUT_CLUSTER_PROB})"
  echo "WGSIM_SEED      : ${WGSIM_SEED} (N=${WGSIM_PAIRS}, len=${WGSIM_READ_LEN}, d=${WGSIM_INSERT_MEAN}, s=${WGSIM_INSERT_SD}, e=${WGSIM_ERROR_RATE})"
  echo "SRA_ID          : ${SRA_ID} (ref=${SRA_REF_ACCESSION}, markdup=${SRA_MARKDUP})"
  echo "FILTER          : PASS, FMT/DP>=${FILTER_MIN_DP}, FMT/GQ>=${FILTER_MIN_GQ}, bcftools QUAL>=${BCFTOOLS_MIN_QUAL}"
} > "${METADATA_FILE}"

: > "${COMMANDS_LOG}"

CURRENT_STEP="init"
# An EXIT trap is used because Bash does not run ERR traps inside functions
# such as run_step, so step failures would go unrecorded.
on_exit() {
  local rc=$?
  [[ "${rc}" -ne 0 ]] || return 0
  echo "ERROR: Pipeline stopped at step '${CURRENT_STEP}' (exit code ${rc})." >&2
  echo "       Inspect log: ${RUN_DIR}/logs/${CURRENT_STEP}.log" >&2
  {
    echo ""
    echo "END_UTC         : $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
    echo "STATUS          : FAILED (step=${CURRENT_STEP}, exit_code=${rc})"
  } >> "${METADATA_FILE}"
}
trap on_exit EXIT

run_step() {
  local step_name="$1"
  shift
  CURRENT_STEP="${step_name}"
  local log_file="${RUN_DIR}/logs/${step_name}.log"
  local start_iso start_s end_iso end_s dur
  start_iso="$(date -u '+%Y-%m-%dT%H:%M:%SZ')"
  start_s="$(date +%s)"

  echo ""
  echo "=================================================================="
  echo "[${start_iso}] STEP: ${step_name}"
  echo "=================================================================="
  {
    echo "[${start_iso}] START ${step_name}"
    printf '  CMD:'
    printf ' %q' "$@"
    printf '\n'
  } >> "${COMMANDS_LOG}"

  "$@" 2>&1 | tee "${log_file}"

  end_iso="$(date -u '+%Y-%m-%dT%H:%M:%SZ')"
  end_s="$(date +%s)"
  dur=$(( end_s - start_s ))
  echo "[${end_iso}] DONE  ${step_name} (exit=0, duration=${dur}s, log=${log_file})" >> "${COMMANDS_LOG}"
}

record_input_checksums() {
  local out_file="$1"
  : > "${out_file}"
  local entries=()
  if [[ "${SKIP_SYNTHETIC}" != "yes" ]]; then
    entries+=(
      "syn_full_ref:${SYN_CACHE_DIR}/${SYN_REF_ACCESSION}.fasta"
      "syn_trimmed_ref:${RUN_DIR}/synthetic_test/input/${SYN_REF_NAME}"
      "syn_mutant_fasta:${RUN_DIR}/synthetic_test/induced/ecoli_mutant.fasta"
      "syn_reads_r1:${RUN_DIR}/synthetic_test/wgsim/reads_R1.fastq.gz"
      "syn_reads_r2:${RUN_DIR}/synthetic_test/wgsim/reads_R2.fastq.gz"
    )
  fi
  if [[ "${SKIP_SRA}" != "yes" ]]; then
    entries+=(
      "sra_ref:${SRA_REF_PATH}"
      "sra_raw_r1:${SRA_CACHE_DIR}/${SRA_ID}_1.fastq.gz"
      "sra_raw_r2:${SRA_CACHE_DIR}/${SRA_ID}_2.fastq.gz"
      "sra_clean_r1:${RUN_DIR}/sra_test/fastp/${SRA_ID}_1.clean.fastq.gz"
      "sra_clean_r2:${RUN_DIR}/sra_test/fastp/${SRA_ID}_2.clean.fastq.gz"
    )
  fi

  local entry label path hash
  for entry in "${entries[@]}"; do
    label="${entry%%:*}"
    path="${entry#*:}"
    if [[ ! -f "${path}" ]]; then
      echo "ERROR: Expected input file missing for checksum: ${path}" >&2
      return 1
    fi
    hash="$(sha256sum "${path}" | awk '{print $1}')"
    printf '%s  %s  (%s)\n' "${hash}" "${label}" "$(basename "${path}")" >> "${out_file}"
  done

  echo "Input SHA256 checksums recorded in: ${out_file}"
  cat "${out_file}"
}

FORCE_FLAG=()
if [[ "${FORCE_DOWNLOAD}" == "yes" ]]; then
  FORCE_FLAG=(--force-download)
fi

# --- 4. Test 1: Controlled Synthetic Benchmark --------------------------------
if [[ "${SKIP_SYNTHETIC}" != "yes" ]]; then
  SYN_RUN_DIR="${RUN_DIR}/synthetic_test"
  SYN_REF_PATH="${SYN_RUN_DIR}/input/${SYN_REF_NAME}"
  SYN_BAM_PATH="${SYN_RUN_DIR}/wgsim/${SYN_RUN_NAME}.sorted.bam"
  SYN_RAW_VCF="${SYN_RUN_DIR}/output/${SYN_RUN_NAME}/${SYN_RUN_NAME}.vcf.gz"

  run_step "01_syn_prepare_reference" \
    "${PROJECT_DIR}/synthetic_test/scripts/prepare_reference.sh" \
    --cache-dir "${SYN_CACHE_DIR}" \
    --out-dir "${SYN_RUN_DIR}/input" \
    --length "${SYN_REF_LENGTH}" \
    "${FORCE_FLAG[@]}"

  run_step "02_syn_simulate_reads" \
    "${PROJECT_DIR}/synthetic_test/scripts/simulate_reads.sh" \
    --ref "${SYN_REF_PATH}" \
    --induced-dir "${SYN_RUN_DIR}/induced" \
    --wgsim-dir "${SYN_RUN_DIR}/wgsim"

  run_step "03_syn_align" \
    "${PROJECT_DIR}/synthetic_test/scripts/align_synthetic.sh" \
    --source wgsim \
    --ref "${SYN_REF_PATH}" \
    --reads-dir "${SYN_RUN_DIR}/wgsim" \
    --out-dir "${SYN_RUN_DIR}/wgsim"

  run_step "04_syn_deepvariant" \
    "${PROJECT_DIR}/synthetic_test/scripts/run_deepvariant_synthetic.sh" \
    --ref "${SYN_REF_PATH}" \
    --bam "${SYN_BAM_PATH}" \
    --out-dir "${SYN_RUN_DIR}/output" \
    --run-name "${SYN_RUN_NAME}"

  run_step "05_syn_filter" \
    "${PROJECT_DIR}/synthetic_test/scripts/filter_synthetic.sh" \
    --ref "${SYN_REF_PATH}" \
    --raw-vcf "${SYN_RAW_VCF}" \
    --out-dir "${SYN_RUN_DIR}/output"
fi

# --- 5. Test 2: Real SRA Dataset (download -> fastp -> align -> DV & bcftools)
if [[ "${SKIP_SRA}" != "yes" ]]; then
  SRA_RUN_FASTP="${RUN_DIR}/sra_test/fastp"
  SRA_RUN_OUT="${RUN_DIR}/sra_test/output"
  # Private copy: another run refreshing the cache cannot affect this one.
  SRA_REF_PATH="${RUN_DIR}/sra_test/input/${SRA_REF_NAME}"
  SRA_BAM_PATH="${SRA_RUN_OUT}/${SRA_ID}.sorted.bam"

  run_step "06_sra_download" \
    "${PROJECT_DIR}/sra_test/scripts/download_sra.sh" \
    --out-dir "${SRA_CACHE_DIR}" \
    --sra-id "${SRA_ID}" \
    --ref-copy-dir "${RUN_DIR}/sra_test/input" \
    "${FORCE_FLAG[@]}"

  run_step "07_sra_fastp" \
    "${PROJECT_DIR}/sra_test/scripts/run_fastp.sh" \
    --in-dir "${SRA_CACHE_DIR}" \
    --out-dir "${SRA_RUN_FASTP}" \
    --sra-id "${SRA_ID}"
fi

# --- 6. Record input checksums before downstream SRA variant calling ----------
run_step "08_record_input_checksums" \
  record_input_checksums "${CHECKSUMS_FILE}"

if [[ "${SKIP_SRA}" != "yes" ]]; then
  run_step "09_sra_align" \
    "${PROJECT_DIR}/sra_test/scripts/align_sra.sh" \
    --ref "${SRA_REF_PATH}" \
    --reads-dir "${SRA_RUN_FASTP}" \
    --out-dir "${SRA_RUN_OUT}" \
    --sra-id "${SRA_ID}" \
    --markdup "${SRA_MARKDUP}"

  run_step "10_sra_deepvariant" \
    "${PROJECT_DIR}/sra_test/scripts/run_deepvariant_sra.sh" \
    --ref "${SRA_REF_PATH}" \
    --bam "${SRA_BAM_PATH}" \
    --out-dir "${SRA_RUN_OUT}" \
    --sra-id "${SRA_ID}"

  run_step "11_sra_filter" \
    "${PROJECT_DIR}/sra_test/scripts/filter_sra.sh" \
    --ref "${SRA_REF_PATH}" \
    --out-dir "${SRA_RUN_OUT}" \
    --sra-id "${SRA_ID}"

  run_step "12_sra_validate" \
    "${PROJECT_DIR}/sra_test/scripts/validate_sra.sh" \
    --out-dir "${SRA_RUN_OUT}" \
    --sra-id "${SRA_ID}"

  run_step "13_sra_bcftools_call" \
    "${PROJECT_DIR}/sra_test/scripts/call_bcftools_sra.sh" \
    --ref "${SRA_REF_PATH}" \
    --bam "${SRA_BAM_PATH}" \
    --out-dir "${SRA_RUN_OUT}" \
    --sra-id "${SRA_ID}"

  run_step "14_sra_review_sites" \
    "${PROJECT_DIR}/sra_test/scripts/review_sites_sra.sh" \
    --ref "${SRA_REF_PATH}" \
    --bam "${SRA_BAM_PATH}" \
    --out-dir "${SRA_RUN_OUT}" \
    --sra-id "${SRA_ID}"
fi

# --- 7. Consolidated report & manifest ----------------------------------------
run_step "15_global_summary" \
  "${PROJECT_DIR}/global_summary.sh" \
  --run-dir "${RUN_DIR}" \
  --sra-input-dir "${SRA_CACHE_DIR}"

{
  echo ""
  echo "END_UTC         : $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
  echo "STATUS          : SUCCESS"
} >> "${METADATA_FILE}"

echo ""
echo "=================================================================="
echo "PIPELINE COMPLETED SUCCESSFULLY"
echo "  Run folder      : ${RUN_DIR}"
echo "  Metadata        : ${METADATA_FILE}"
echo "  Input checksums : ${CHECKSUMS_FILE}"
echo "  Commands log    : ${COMMANDS_LOG}"
echo "  Summary report  : ${RUN_DIR}/report/summary_metrics_report.txt"
echo "=================================================================="
