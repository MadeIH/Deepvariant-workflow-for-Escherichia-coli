#!/usr/bin/env bash
# ==============================================================================
# Regression tests for the pipeline scripts. They use small local fixtures and a
# stub docker command, so no image, download or Docker daemon is needed.
#
# Usage (inside the dv-ecoli-repro environment):
#   ./tests/test_regressions.sh
# ==============================================================================
set -uo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=../config.sh
source "${REPO_DIR}/config.sh"
require_tools bwa samtools bcftools tabix python3 git

WORK_DIR="$(mktemp -d)"
trap 'rm -rf "${WORK_DIR}"' EXIT

fail() {
  echo "    $*" >&2
  return 1
}

# run_all.sh only needs `docker --version` before the DeepVariant steps.
create_docker_stub() {
  mkdir -p "${WORK_DIR}/bin"
  printf '#!/bin/sh\necho "Docker stub"\n' > "${WORK_DIR}/bin/docker"
  chmod +x "${WORK_DIR}/bin/docker"
}

# --- Every script that is executed directly must be executable in Git ---------
test_scripts_are_executable_in_git() {
  local not_executable
  not_executable="$(git -C "${REPO_DIR}" ls-files -s -- '*.sh' \
    | awk '$1 != "100755" && $4 != "config.sh" {print $4}')"
  [[ -z "${not_executable}" ]] || fail "not executable: ${not_executable//$'\n'/ }"
}

# --- A failed step must be recorded once in run_metadata.txt ------------------
test_failed_step_is_recorded() {
  local runs_dir="${WORK_DIR}/runs" metadata rc=0
  create_docker_stub

  # A length beyond the end of the genome makes prepare_reference.sh fail.
  PATH="${WORK_DIR}/bin:${PATH}" RUNS_DIR="${runs_dir}" SYN_REF_LENGTH=99999999 \
    "${REPO_DIR}/run_all.sh" --run-id failing --skip-sra >/dev/null 2>&1 || rc=$?
  metadata="${runs_dir}/failing/run_metadata.txt"

  [[ "${rc}" -ne 0 ]] || fail "run_all.sh returned 0 after a failed step" || return 1
  [[ "$(grep -c '^STATUS' "${metadata}")" -eq 1 ]] \
    || fail "expected exactly one STATUS line in run_metadata.txt" || return 1
  grep -q "FAILED (step=01_syn_prepare_reference, exit_code=${rc})" "${metadata}" \
    || fail "STATUS does not name the failed step and exit code"
}

# --- Duplicate marking must not change the BAM name that later steps read -----
test_markdup_keeps_bam_name() {
  local reads_dir="${WORK_DIR}/reads" out_dir="${WORK_DIR}/markdup" mate
  mkdir -p "${reads_dir}"
  for mate in 1 2; do
    cp "${REPO_DIR}/synthetic_test/wgsim/reads_R${mate}.fastq.gz" \
      "${reads_dir}/sample_${mate}.clean.fastq.gz"
  done
  cp "${REPO_DIR}"/synthetic_test/input/ecoli_100kb_ref.fasta* "${WORK_DIR}/"

  bash "${REPO_DIR}/sra_test/scripts/align_sra.sh" \
    --ref "${WORK_DIR}/ecoli_100kb_ref.fasta" --reads-dir "${reads_dir}" \
    --out-dir "${out_dir}" --sra-id sample --markdup yes >/dev/null 2>&1 \
    || fail "align_sra.sh --markdup yes failed" || return 1

  [[ -s "${out_dir}/sample.sorted.bam" && -s "${out_dir}/sample.sorted.flagstat.txt" ]] \
    || fail "missing sample.sorted.bam or its flagstat" || return 1
  grep -q 'samtools markdup' < <(samtools view -H "${out_dir}/sample.sorted.bam") \
    || fail "BAM was not processed by samtools markdup"
}

# --- The same indel written at two positions must count as shared -------------
write_indel_vcf() {
  local out_vcf="$1" pos="$2" ref="$3" alt="$4"
  {
    printf '##fileformat=VCFv4.2\n##contig=<ID=chr,length=20>\n'
    printf '##FILTER=<ID=PASS,Description="All filters passed">\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    printf '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    printf '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
    printf '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">\n'
    printf '##FORMAT=<ID=VAF,Number=A,Type=Float,Description="Allele fraction">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
    printf 'chr\t%s\t.\t%s\t%s\t50\tPASS\t.\tGT:DP:GQ:AD:VAF\t1:30:50:0,30:1\n' \
      "${pos}" "${ref}" "${alt}"
  } | bcftools view -Oz -o "${out_vcf}"
  tabix -f -p vcf "${out_vcf}"
}

test_equivalent_indels_are_shared() {
  local run_dir="${WORK_DIR}/norm_run" ref_dir="${WORK_DIR}/norm_ref"
  local out_dir="${run_dir}/sra_test/output"
  local cmp_dir="${run_dir}/report/test2_sra_real/comparison_dv_vs_bcftools"
  local name expected actual
  mkdir -p "${out_dir}" "${ref_dir}"
  printf '>chr\nCGTACGAAAAAATCGCTAGC\n' > "${ref_dir}/${SRA_REF_NAME}"
  samtools faidx "${ref_dir}/${SRA_REF_NAME}"

  # One A deleted from the A6 tract (7-12): right-aligned vs. left-aligned.
  write_indel_vcf "${out_dir}/${SRA_ID}_dv.haploid.vcf.gz" 11 AA A
  write_indel_vcf "${out_dir}/${SRA_ID}_bcftools.haploid.vcf.gz" 6 GA G

  bash "${REPO_DIR}/global_summary.sh" --run-dir "${run_dir}" \
    --sra-input-dir "${ref_dir}" >/dev/null 2>&1 \
    || fail "global_summary.sh failed" || return 1

  for name in shared:1 only_deepvariant:0 only_bcftools:0; do
    expected="${name#*:}"
    actual="$(bcftools view -H "${cmp_dir}/${name%%:*}.vcf" | wc -l)"
    [[ "${actual}" -eq "${expected}" ]] \
      || fail "${name%%:*}.vcf has ${actual} records, expected ${expected}" || return 1
  done
}

# --- Runner -------------------------------------------------------------------
FAILURES=0
for test_name in \
  test_scripts_are_executable_in_git \
  test_failed_step_is_recorded \
  test_markdup_keeps_bam_name \
  test_equivalent_indels_are_shared
do
  if "${test_name}"; then
    echo "[PASS] ${test_name}"
  else
    echo "[FAIL] ${test_name}"
    FAILURES=$((FAILURES + 1))
  fi
done

echo "${FAILURES} test(s) failed."
[[ "${FAILURES}" -eq 0 ]]
