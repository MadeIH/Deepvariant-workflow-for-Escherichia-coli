#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=config.sh
source "${SCRIPT_DIR}/config.sh"
# shellcheck source=lib/run_metadata.sh
source "${SCRIPT_DIR}/lib/run_metadata.sh"

require_tools bcftools diff jq mktemp

# Private directory (mode 0700) for diff output: no predictable path in /tmp,
# and no collision between concurrent comparisons.
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT

usage() {
  cat <<EOF
Usage:
  $(basename "$0") <RUN_DIR_A> <RUN_DIR_B>
  $(basename "$0") --vcf <VCF_A> <VCF_B>

Compares VCF variant records without headers (bcftools view -H) and key
alignment/QC/benchmark metrics between two runs. Exits 0 if identical, 1 otherwise.
Runs made with --skip-synthetic or --skip-sra can be compared if both skipped the
same test.
EOF
}

compare_vcf_pair() {
  local label="$1" vcf_a="$2" vcf_b="$3"
  if [[ ! -f "${vcf_a}" || ! -f "${vcf_b}" ]]; then
    echo "[FAIL] ${label}: missing file(s): ${vcf_a} | ${vcf_b}"
    return 1
  fi
  # The records go to files so that a failure is seen: two commands that fail
  # both print nothing, which looks identical.
  local records_a="${TMP_DIR}/records.a" records_b="${TMP_DIR}/records.b"
  if ! bcftools view -H "${vcf_a}" >"${records_a}" \
    || ! bcftools view -H "${vcf_b}" >"${records_b}"; then
    echo "[FAIL] ${label}: could not be read: ${vcf_a} | ${vcf_b}"
    return 1
  fi
  if diff -u "${records_a}" "${records_b}" >"${TMP_DIR}/vcf.diff"; then
    echo "[PASS] ${label}: IDENTICAL ($(wc -l < "${records_a}") variant records, headers ignored)"
    return 0
  else
    echo "[FAIL] ${label}: DIFFERS (A=$(wc -l < "${records_a}") records, B=$(wc -l < "${records_b}") records)"
    head -n 40 "${TMP_DIR}/vcf.diff"
    return 1
  fi
}

compare_text_pair() {
  local label="$1" file_a="$2" file_b="$3"
  if [[ ! -f "${file_a}" || ! -f "${file_b}" ]]; then
    echo "[FAIL] ${label}: missing file(s): ${file_a} | ${file_b}"
    return 1
  fi
  if diff -u "${file_a}" "${file_b}" >"${TMP_DIR}/txt.diff"; then
    echo "[PASS] ${label}: IDENTICAL"
    return 0
  else
    echo "[FAIL] ${label}: DIFFERS"
    head -n 40 "${TMP_DIR}/txt.diff"
    return 1
  fi
}

if [[ $# -eq 0 || "$1" == "-h" || "$1" == "--help" ]]; then
  usage
  exit 0
fi

if [[ "$1" == "--vcf" ]]; then
  if [[ $# -ne 3 ]]; then
    usage >&2
    exit 1
  fi
  compare_vcf_pair "VCF comparison" "$2" "$3"
  exit $?
fi

if [[ $# -ne 2 ]]; then
  usage >&2
  exit 1
fi

# Every comparison below reads RUN_A and RUN_B and counts into FAILURES.
compare_run_vcf() {
  compare_vcf_pair "$1" "${RUN_A}/$2" "${RUN_B}/$2" || FAILURES=$((FAILURES + 1))
}

compare_run_text() {
  compare_text_pair "$1" "${RUN_A}/$2" "${RUN_B}/$2" || FAILURES=$((FAILURES + 1))
}

compare_synthetic_test() {
  local report="report/test1_synthetic"
  compare_run_vcf "Test 1 Truth VCF" "${report}/truth.vcf.gz"
  compare_run_vcf "Test 1 DeepVariant Haploid VCF" \
    "synthetic_test/output/ecoli_haploid_final.vcf.gz"
  compare_run_text "Test 1 Benchmark Metrics (TP/FP/FN/Precision/Recall/F1)" \
    "${report}/benchmark_vs_truth/benchmark_metrics.tsv"
  compare_run_text "Test 1 Alignment flagstat" \
    "${report}/${SYN_RUN_NAME}.sorted.flagstat.txt"
}

# fastp numeric summaries only: the reports also hold timestamps and paths.
extract_fastp_metrics() {
  jq '{before: .summary.before_filtering, after: .summary.after_filtering, filt: .filtering_result}
      | if all(.[]; . != null) then . else error("not a fastp report") end' "$1"
}

compare_fastp_metrics() {
  local label="Test 2 fastp QC metrics" json="report/test2_sra_real/${SRA_ID}_fastp.json"
  local metrics_a="${TMP_DIR}/fastp.a" metrics_b="${TMP_DIR}/fastp.b"
  if [[ ! -f "${RUN_A}/${json}" || ! -f "${RUN_B}/${json}" ]]; then
    echo "[FAIL] ${label}: missing file(s): ${RUN_A}/${json} | ${RUN_B}/${json}"
  elif ! extract_fastp_metrics "${RUN_A}/${json}" >"${metrics_a}" \
    || ! extract_fastp_metrics "${RUN_B}/${json}" >"${metrics_b}"; then
    echo "[FAIL] ${label}: could not be read: ${RUN_A}/${json} | ${RUN_B}/${json}"
  elif diff -u "${metrics_a}" "${metrics_b}" >"${TMP_DIR}/fp.diff"; then
    echo "[PASS] ${label}: IDENTICAL"
    return 0
  else
    echo "[FAIL] ${label}: DIFFERS"
    head -n 30 "${TMP_DIR}/fp.diff"
  fi
  FAILURES=$((FAILURES + 1))
}

compare_sra_test() {
  local report="report/test2_sra_real" kind
  compare_run_vcf "Test 2 DeepVariant Haploid VCF (${SRA_ID})" \
    "sra_test/output/${SRA_ID}_dv.haploid.vcf.gz"
  compare_run_vcf "Test 2 bcftools Haploid VCF (${SRA_ID})" \
    "sra_test/output/${SRA_ID}_bcftools.haploid.vcf.gz"
  compare_run_text "Test 2 Alignment flagstat" "${report}/${SRA_ID}.sorted.flagstat.txt"
  compare_fastp_metrics
  for kind in only_deepvariant only_bcftools shared; do
    compare_run_vcf "Test 2 DV vs bcftools (${kind})" \
      "${report}/comparison_dv_vs_bcftools/${kind}.vcf"
  done
}

RUN_A="$(abs_path "$1")"
RUN_B="$(abs_path "$2")"
FAILURES=0

SCOPE="$(read_run_scope "${RUN_A}")"
SCOPE_B="$(read_run_scope "${RUN_B}")"
if [[ "${SCOPE}" != "${SCOPE_B}" ]]; then
  echo "ERROR: The runs included different tests (A: ${SCOPE}; B: ${SCOPE_B})." >&2
  exit 1
fi
if [[ "${SCOPE}" == "synthetic=skipped, sra=skipped" ]]; then
  echo "ERROR: Both runs skipped both tests: nothing to compare." >&2
  exit 1
fi

# Load a setting that names files from both runs, which must agree on it.
load_shared_parameter() {
  local name="$1" value_b
  value_b="$(read_run_parameter "${RUN_B}" "${name}")"
  load_run_parameter "${RUN_A}" "${name}"
  if [[ "${!name}" != "${value_b}" ]]; then
    echo "ERROR: The runs used a different ${name} (A: ${!name}; B: ${value_b})." >&2
    exit 1
  fi
}

[[ "${SCOPE}" == *"synthetic=skipped"* ]] || load_shared_parameter SYN_RUN_NAME
[[ "${SCOPE}" == *"sra=skipped"* ]] || load_shared_parameter SRA_ID

echo "=================================================================="
echo "COMPARING PIPELINE RUNS (VCF headers excluded)"
echo "  Run A : ${RUN_A}"
echo "  Run B : ${RUN_B}"
echo "  Tests : ${SCOPE}"
echo "=================================================================="

echo ""
echo "--- Test 1: synthetic ---"
if [[ "${SCOPE}" == *"synthetic=skipped"* ]]; then
  echo "[SKIP] Not part of these runs."
else
  compare_synthetic_test
fi

echo ""
echo "--- Test 2: SRA ---"
if [[ "${SCOPE}" == *"sra=skipped"* ]]; then
  echo "[SKIP] Not part of these runs."
else
  compare_sra_test
fi

echo ""
echo "=================================================================="
if [[ "${FAILURES}" -eq 0 ]]; then
  echo "REPRODUCIBILITY CHECK PASSED: All VCF records and metrics match identically."
  exit 0
else
  echo "REPRODUCIBILITY CHECK FAILED: ${FAILURES} comparison(s) differed."
  exit 1
fi
