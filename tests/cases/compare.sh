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
