# shellcheck shell=bash
# Regression tests for compare_runs.sh. Sourced by test_regressions.sh.

# Write the smallest run folder that compare_runs.sh can compare.
create_fake_run() {
  local run_dir="$1" report="$1/report" vcf
  local bench="${report}/test1_synthetic/benchmark_vs_truth"
  local cmp_dir="${report}/test2_sra_real/comparison_dv_vs_bcftools"
  mkdir -p "${bench}" "${cmp_dir}" \
    "${run_dir}/synthetic_test/output" "${run_dir}/sra_test/output"

  for vcf in \
    "${report}/test1_synthetic/truth.vcf.gz" \
    "${run_dir}/synthetic_test/output/ecoli_haploid_final.vcf.gz" \
    "${run_dir}/sra_test/output/${SRA_ID}_dv.haploid.vcf.gz" \
    "${run_dir}/sra_test/output/${SRA_ID}_bcftools.haploid.vcf.gz" \
    "${cmp_dir}/only_deepvariant.vcf" \
    "${cmp_dir}/only_bcftools.vcf" \
    "${cmp_dir}/shared.vcf"
  do
    printf '##fileformat=VCFv4.2\n##contig=<ID=chr>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr\t5\t.\tA\tG\t50\tPASS\t.\n' \
      | bcftools view -Oz -o "${vcf}"
  done

  printf 'TP\tFP\tFN\n1\t0\t0\n' > "${bench}/benchmark_metrics.tsv"
  echo "1 + 0 mapped" > "${report}/test1_synthetic/${SYN_RUN_NAME}.sorted.flagstat.txt"
  echo "1 + 0 mapped" > "${report}/test2_sra_real/${SRA_ID}.sorted.flagstat.txt"
  echo '{"summary":{"before_filtering":1,"after_filtering":1},"filtering_result":1}' \
    > "${report}/test2_sra_real/${SRA_ID}_fastp.json"
}

# A file planted at a predictable temporary path must not redirect the output.
test_compare_does_not_follow_planted_symlinks() {
  local name link planted=() damaged=() rc=0
  create_fake_run "${WORK_DIR}/a"
  create_fake_run "${WORK_DIR}/b"

  for name in vcf txt fp; do
    link="/tmp/compare_${name}.diff"
    # Never touch a file that somebody else owns.
    [[ ! -e "${link}" && ! -L "${link}" ]] || continue
    echo "canary" > "${WORK_DIR}/canary_${name}"
    ln -s "${WORK_DIR}/canary_${name}" "${link}"
    planted+=("${name}")
  done
  [[ "${#planted[@]}" -gt 0 ]] || fail "no free /tmp path to run the check" || return 1

  "${REPO_DIR}/compare_runs.sh" "${WORK_DIR}/a" "${WORK_DIR}/b" >/dev/null 2>&1 || rc=$?

  for name in "${planted[@]}"; do
    link="/tmp/compare_${name}.diff"
    [[ "$(cat "${WORK_DIR}/canary_${name}")" == "canary" ]] || damaged+=("${link}")
    if [[ -L "${link}" && "$(readlink "${link}")" == "${WORK_DIR}/canary_${name}" ]]; then
      rm -f "${link}"
    fi
  done

  [[ "${#damaged[@]}" -eq 0 ]] || fail "overwrote files through: ${damaged[*]}" || return 1
  [[ "${rc}" -eq 0 ]] || fail "identical runs returned ${rc}"
}

# A failed comparison must show the difference and leave no temporary files.
test_compare_cleans_up_after_a_difference() {
  local output rc=0
  create_fake_run "${WORK_DIR}/a"
  create_fake_run "${WORK_DIR}/b"
  echo "2 + 0 mapped" > "${WORK_DIR}/b/report/test2_sra_real/${SRA_ID}.sorted.flagstat.txt"
  mkdir "${WORK_DIR}/tmp"

  output="$(TMPDIR="${WORK_DIR}/tmp" \
    "${REPO_DIR}/compare_runs.sh" "${WORK_DIR}/a" "${WORK_DIR}/b" 2>&1)" || rc=$?

  [[ "${rc}" -eq 1 ]] || fail "expected exit code 1, got ${rc}" || return 1
  grep -q '^+2 + 0 mapped' <<<"${output}" || fail "diff lines not shown" || return 1
  [[ -z "$(ls -A "${WORK_DIR}/tmp")" ]] || fail "temporary files left behind"
}

# Reduce a fake run to what run_all.sh leaves when a test is skipped.
# <skipped> is "synthetic", "sra" or "both".
skip_in_fake_run() {
  local run_dir="$1" skipped="$2" synthetic="run" sra="run"
  if [[ "${skipped}" == "synthetic" || "${skipped}" == "both" ]]; then
    rm -rf "${run_dir}/synthetic_test" "${run_dir}/report/test1_synthetic"
    synthetic="skipped"
  fi
  if [[ "${skipped}" == "sra" || "${skipped}" == "both" ]]; then
    rm -rf "${run_dir}/sra_test" "${run_dir}/report/test2_sra_real"
    sra="skipped"
  fi
  echo "TESTS           : synthetic=${synthetic}, sra=${sra}" > "${run_dir}/run_metadata.txt"
}

# Compare two fake runs that skipped <skipped_a> and <skipped_b> ("none" for a
# full run). Sets COMPARE_OUTPUT and COMPARE_RC.
compare_fake_runs() {
  local skipped_a="$1" skipped_b="$2"
  rm -rf "${WORK_DIR:?}/a" "${WORK_DIR}/b"
  create_fake_run "${WORK_DIR}/a"
  create_fake_run "${WORK_DIR}/b"
  [[ "${skipped_a}" == "none" ]] || skip_in_fake_run "${WORK_DIR}/a" "${skipped_a}"
  [[ "${skipped_b}" == "none" ]] || skip_in_fake_run "${WORK_DIR}/b" "${skipped_b}"
  COMPARE_RC=0
  COMPARE_OUTPUT="$("${REPO_DIR}/compare_runs.sh" "${WORK_DIR}/a" "${WORK_DIR}/b" 2>&1)" \
    || COMPARE_RC=$?
}

test_compare_accepts_partial_runs() {
  local skipped expected
  for skipped in sra synthetic; do
    expected=4
    [[ "${skipped}" == "sra" ]] || expected=7
    compare_fake_runs "${skipped}" "${skipped}"
    [[ "${COMPARE_RC}" -eq 0 ]] \
      || fail "without ${skipped}: exit code ${COMPARE_RC}" || return 1
    [[ "$(grep -c '^\[PASS\]' <<<"${COMPARE_OUTPUT}")" -eq "${expected}" ]] \
      || fail "without ${skipped}: expected ${expected} comparisons" || return 1
    grep -q '^\[SKIP\]' <<<"${COMPARE_OUTPUT}" \
      || fail "without ${skipped}: the skipped test is not reported" || return 1
  done
}

test_compare_rejects_runs_with_different_tests() {
  compare_fake_runs none sra
  [[ "${COMPARE_RC}" -eq 1 ]] || fail "exit code ${COMPARE_RC}" || return 1
  grep -q 'different tests' <<<"${COMPARE_OUTPUT}" || fail "no explanation"
}

# A check that compares nothing must not report success.
test_compare_fails_when_nothing_ran() {
  compare_fake_runs both both
  [[ "${COMPARE_RC}" -eq 1 ]] || fail "exit code ${COMPARE_RC}" || return 1
  grep -q 'nothing to compare' <<<"${COMPARE_OUTPUT}" || fail "no explanation"
}

# Two empty outputs look identical, so a tool that fails must fail the check.
test_compare_fails_when_a_tool_fails() {
  local tool
  for tool in bcftools jq; do
    rm -rf "${WORK_DIR:?}"/*
    create_fake_run "${WORK_DIR}/a"
    create_fake_run "${WORK_DIR}/b"
    mkdir "${WORK_DIR}/bin"
    printf '#!/bin/sh\necho "%s: cannot load a shared library" >&2\nexit 127\n' "${tool}" \
      > "${WORK_DIR}/bin/${tool}"
    chmod +x "${WORK_DIR}/bin/${tool}"
    ! PATH="${WORK_DIR}/bin:${PATH}" "${REPO_DIR}/compare_runs.sh" \
      "${WORK_DIR}/a" "${WORK_DIR}/b" >"${WORK_DIR}/log" 2>&1 \
      || fail "passed although ${tool} does not work" || return 1
    grep -q '^\[FAIL\].*could not be read' "${WORK_DIR}/log" \
      || fail "${tool}: no explanation" || return 1
  done
}

test_compare_fails_on_unreadable_files() {
  local run vcf="sra_test/output/${SRA_ID}_dv.haploid.vcf.gz"
  local json="report/test2_sra_real/${SRA_ID}_fastp.json"
  create_fake_run "${WORK_DIR}/a"
  create_fake_run "${WORK_DIR}/b"
  for run in a b; do
    echo "not a VCF" > "${WORK_DIR}/${run}/${vcf}"
    echo '{}' > "${WORK_DIR}/${run}/${json}"
  done
  ! "${REPO_DIR}/compare_runs.sh" "${WORK_DIR}/a" "${WORK_DIR}/b" >"${WORK_DIR}/log" 2>&1 \
    || fail "two unreadable files were reported as identical" || return 1
  [[ "$(grep -c '^\[FAIL\].*could not be read' "${WORK_DIR}/log")" -eq 2 ]] \
    || fail "expected the VCF and the fastp report to fail"
}

# The sample name comes from the runs, not from the caller's environment.
test_compare_reads_the_sample_from_the_runs() {
  local run
  for run in a b other; do
    (
      SRA_ID="custom"
      [[ "${run}" != "other" ]] || SRA_ID="different"
      create_fake_run "${WORK_DIR}/${run}"
      # The line as written by runs made before every parameter was recorded.
      echo "SRA_ID          : ${SRA_ID} (ref=CP000819.1, markdup=no)" \
        > "${WORK_DIR}/${run}/run_metadata.txt"
    )
  done
  "${REPO_DIR}/compare_runs.sh" "${WORK_DIR}/a" "${WORK_DIR}/b" >"${WORK_DIR}/log" 2>&1 \
    || fail "identical runs of another sample: $(grep -m1 FAIL "${WORK_DIR}/log")" || return 1
  ! "${REPO_DIR}/compare_runs.sh" "${WORK_DIR}/a" "${WORK_DIR}/other" >"${WORK_DIR}/log" 2>&1 \
    || fail "runs of two samples were accepted" || return 1
  grep -q 'different SRA_ID' "${WORK_DIR}/log" || fail "no explanation"
}
