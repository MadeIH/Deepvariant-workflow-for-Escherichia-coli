#!/usr/bin/env bash
# ==============================================================================
# Reproducibility Verification Helper: Compare two pipeline runs (or two VCFs)
# ignoring VCF headers (which include dates, command lines, and absolute paths).
#
# Usage:
#   ./compare_runs.sh <RUN_DIR_A> <RUN_DIR_B>
#   ./compare_runs.sh --vcf <VCF_A> <VCF_B>
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=config.sh
source "${SCRIPT_DIR}/config.sh"

require_tools bcftools diff jq

usage() {
  cat <<EOF
Usage:
  $(basename "$0") <RUN_DIR_A> <RUN_DIR_B>
  $(basename "$0") --vcf <VCF_A> <VCF_B>

Compares VCF variant records without headers (bcftools view -H) and key
alignment/QC/benchmark metrics between two runs. Exits 0 if identical, 1 otherwise.
EOF
}

compare_vcf_pair() {
  local label="$1" vcf_a="$2" vcf_b="$3"
  if [[ ! -f "${vcf_a}" || ! -f "${vcf_b}" ]]; then
    echo "[FAIL] ${label}: missing file(s): ${vcf_a} | ${vcf_b}"
    return 1
  fi
  local n_a n_b
  n_a="$(bcftools view -H "${vcf_a}" | wc -l)"
  n_b="$(bcftools view -H "${vcf_b}" | wc -l)"
  if diff -u <(bcftools view -H "${vcf_a}") <(bcftools view -H "${vcf_b}") >/tmp/compare_vcf.diff; then
    echo "[PASS] ${label}: IDENTICAL (${n_a} variant records, headers ignored)"
    rm -f /tmp/compare_vcf.diff
    return 0
  else
    echo "[FAIL] ${label}: DIFFERS (A=${n_a} records, B=${n_b} records)"
    head -n 40 /tmp/compare_vcf.diff
    rm -f /tmp/compare_vcf.diff
    return 1
  fi
}

compare_text_pair() {
  local label="$1" file_a="$2" file_b="$3"
  if [[ ! -f "${file_a}" || ! -f "${file_b}" ]]; then
    echo "[FAIL] ${label}: missing file(s): ${file_a} | ${file_b}"
    return 1
  fi
  if diff -u "${file_a}" "${file_b}" >/tmp/compare_txt.diff; then
    echo "[PASS] ${label}: IDENTICAL"
    rm -f /tmp/compare_txt.diff
    return 0
  else
    echo "[FAIL] ${label}: DIFFERS"
    head -n 40 /tmp/compare_txt.diff
    rm -f /tmp/compare_txt.diff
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

RUN_A="$(abs_path "$1")"
RUN_B="$(abs_path "$2")"
FAILURES=0

echo "=================================================================="
echo "COMPARING PIPELINE RUNS (VCF headers excluded)"
echo "  Run A : ${RUN_A}"
echo "  Run B : ${RUN_B}"
echo "=================================================================="

echo ""
echo "--- 1. Headerless VCF Variant Comparisons ---"
compare_vcf_pair "Test 1 Truth VCF" \
  "${RUN_A}/report/test1_synthetic/truth.vcf.gz" \
  "${RUN_B}/report/test1_synthetic/truth.vcf.gz" || FAILURES=$((FAILURES + 1))

compare_vcf_pair "Test 1 DeepVariant Haploid VCF" \
  "${RUN_A}/synthetic_test/output/ecoli_haploid_final.vcf.gz" \
  "${RUN_B}/synthetic_test/output/ecoli_haploid_final.vcf.gz" || FAILURES=$((FAILURES + 1))

compare_vcf_pair "Test 2 DeepVariant Haploid VCF (${SRA_ID})" \
  "${RUN_A}/sra_test/output/${SRA_ID}_dv.haploid.vcf.gz" \
  "${RUN_B}/sra_test/output/${SRA_ID}_dv.haploid.vcf.gz" || FAILURES=$((FAILURES + 1))

compare_vcf_pair "Test 2 bcftools Haploid VCF (${SRA_ID})" \
  "${RUN_A}/sra_test/output/${SRA_ID}_bcftools.haploid.vcf.gz" \
  "${RUN_B}/sra_test/output/${SRA_ID}_bcftools.haploid.vcf.gz" || FAILURES=$((FAILURES + 1))

echo ""
echo "--- 2. Metrics & Summary Comparisons ---"
compare_text_pair "Test 1 Benchmark Metrics (TP/FP/FN/Precision/Recall/F1)" \
  "${RUN_A}/report/test1_synthetic/benchmark_vs_truth/benchmark_metrics.tsv" \
  "${RUN_B}/report/test1_synthetic/benchmark_vs_truth/benchmark_metrics.tsv" || FAILURES=$((FAILURES + 1))

compare_text_pair "Test 1 Alignment flagstat" \
  "${RUN_A}/report/test1_synthetic/${SYN_RUN_NAME}.sorted.flagstat.txt" \
  "${RUN_B}/report/test1_synthetic/${SYN_RUN_NAME}.sorted.flagstat.txt" || FAILURES=$((FAILURES + 1))

compare_text_pair "Test 2 Alignment flagstat" \
  "${RUN_A}/report/test2_sra_real/${SRA_ID}.sorted.flagstat.txt" \
  "${RUN_B}/report/test2_sra_real/${SRA_ID}.sorted.flagstat.txt" || FAILURES=$((FAILURES + 1))

# Compare fastp numeric summaries (ignoring timestamps/command paths)
FP_A="${RUN_A}/report/test2_sra_real/${SRA_ID}_fastp.json"
FP_B="${RUN_B}/report/test2_sra_real/${SRA_ID}_fastp.json"
if [[ -f "${FP_A}" && -f "${FP_B}" ]]; then
  if diff -u \
    <(jq '{before: .summary.before_filtering, after: .summary.after_filtering, filt: .filtering_result}' "${FP_A}") \
    <(jq '{before: .summary.before_filtering, after: .summary.after_filtering, filt: .filtering_result}' "${FP_B}") \
    >/tmp/compare_fp.diff; then
    echo "[PASS] Test 2 fastp QC metrics: IDENTICAL"
  else
    echo "[FAIL] Test 2 fastp QC metrics: DIFFERS"
    head -n 30 /tmp/compare_fp.diff
    FAILURES=$((FAILURES + 1))
  fi
  rm -f /tmp/compare_fp.diff
else
  echo "[FAIL] Test 2 fastp JSON missing"
  FAILURES=$((FAILURES + 1))
fi

# Compare DeepVariant vs bcftools concordance VCFs (headerless)
for kind in only_deepvariant only_bcftools shared; do
  compare_vcf_pair "Test 2 DV vs bcftools (${kind})" \
    "${RUN_A}/report/test2_sra_real/comparison_dv_vs_bcftools/${kind}.vcf" \
    "${RUN_B}/report/test2_sra_real/comparison_dv_vs_bcftools/${kind}.vcf" || FAILURES=$((FAILURES + 1))
done

echo ""
echo "=================================================================="
if [[ "${FAILURES}" -eq 0 ]]; then
  echo "REPRODUCIBILITY CHECK PASSED: All VCF records and metrics match identically."
  exit 0
else
  echo "REPRODUCIBILITY CHECK FAILED: ${FAILURES} comparison(s) differed."
  exit 1
fi
