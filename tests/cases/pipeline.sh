# shellcheck shell=bash
# Regression tests for script permissions, failure tracking and the callers.
# Sourced by test_regressions.sh.

# --- Every script that is executed directly must be executable in Git ---------
test_scripts_are_executable_in_git() {
  local script not_executable=()
  while read -r mode _ _ script; do
    # config.sh and files without a shebang are sourced, never executed.
    if [[ "${mode}" == "100755" || "${script}" == "config.sh" ]]; then
      continue
    fi
    [[ "$(head -c 2 "${REPO_DIR}/${script}")" != "#!" ]] || not_executable+=("${script}")
  done < <(git -C "${REPO_DIR}" ls-files -s -- '*.sh')
  [[ "${#not_executable[@]}" -eq 0 ]] || fail "not executable: ${not_executable[*]}"
}

# --- A failed step must be recorded once in run_metadata.txt ------------------
test_failed_step_is_recorded() {
  local runs_dir="${WORK_DIR}/runs" cache_dir="${WORK_DIR}/cache"
  local ref_length=99999999 metadata rc=0
  create_command_stubs

  # A cached reference shorter than the requested length makes
  # prepare_reference.sh fail without downloading anything.
  mkdir -p "${cache_dir}"
  printf '>stub\nACGTACGTAC\n' > "${cache_dir}/${SYN_REF_ACCESSION}.fasta"

  PATH="${WORK_DIR}/bin:${PATH}" RUNS_DIR="${runs_dir}" \
    SYN_CACHE_DIR="${cache_dir}" SYN_REF_LENGTH="${ref_length}" \
    "${REPO_DIR}/run_all.sh" --run-id failing --skip-sra >/dev/null 2>&1 || rc=$?
  metadata="${runs_dir}/failing/run_metadata.txt"

  [[ "${rc}" -ne 0 ]] || fail "run_all.sh returned 0 after a failed step" || return 1
  grep -q "Expected ${ref_length} bp" \
    "${runs_dir}/failing/logs/01_syn_prepare_reference.log" \
    || fail "the step did not fail for the expected reason" || return 1
  [[ "$(grep -c '^STATUS' "${metadata}")" -eq 1 ]] \
    || fail "expected exactly one STATUS line in run_metadata.txt" || return 1
  grep -q "FAILED (step=01_syn_prepare_reference, exit_code=${rc})" "${metadata}" \
    || fail "STATUS does not name the failed step and exit code"
}

# --- Duplicate marking must not change the BAM name that later steps read -----
test_markdup_keeps_bam_name() {
  local fixture_dir="${WORK_DIR}/markdup" out_dir="${WORK_DIR}/markdup/out"
  local bam duplicates
  mkdir -p "${fixture_dir}"
  python3 "${REPO_DIR}/tests/fixtures/generate_fixtures.py" "${fixture_dir}" \
    || fail "could not generate the alignment fixture" || return 1

  bash "${REPO_DIR}/sra_test/scripts/align_sra.sh" \
    --ref "${fixture_dir}/reference.fasta" --reads-dir "${fixture_dir}" \
    --out-dir "${out_dir}" --sra-id sample --markdup yes >/dev/null 2>&1 \
    || fail "align_sra.sh --markdup yes failed" || return 1

  bam="${out_dir}/sample.sorted.bam"
  [[ -s "${bam}" && -s "${out_dir}/sample.sorted.flagstat.txt" ]] \
    || fail "missing sample.sorted.bam or its flagstat" || return 1
  # The fixture holds one duplicated pair, so two reads must carry flag 0x400.
  duplicates="$(samtools view -c -f 1024 "${bam}")"
  [[ "${duplicates}" -eq 2 ]] \
    || fail "expected 2 reads marked as duplicates, found ${duplicates}"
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

# --- Two runs with the same ID must never share a folder ----------------------
test_concurrent_run_cannot_share_a_folder() {
  local runs_dir="${WORK_DIR}/runs" output rc=0
  create_command_stubs

  # This mkdir lets another run create the folder first, right after run_all.sh
  # has had its chance to check that the folder does not exist.
  cat > "${WORK_DIR}/bin/mkdir" <<EOF
#!/bin/bash
for arg in "\$@"; do
  [[ "\${arg}" != "${runs_dir}/same"* ]] || $(command -v mkdir) -p "${runs_dir}/same"
done
exec $(command -v mkdir) "\$@"
EOF
  chmod +x "${WORK_DIR}/bin/mkdir"

  output="$(PATH="${WORK_DIR}/bin:${PATH}" RUNS_DIR="${runs_dir}" \
    "${REPO_DIR}/run_all.sh" --run-id same --skip-synthetic --skip-sra 2>&1)" || rc=$?

  [[ "${rc}" -ne 0 ]] || fail "run_all.sh reused a folder it did not create" || return 1
  grep -q 'already exists' <<<"${output}" || fail "unexpected error message" || return 1
  [[ ! -e "${runs_dir}/same/run_metadata.txt" ]] \
    || fail "run_all.sh wrote into the other run's folder"
}

# --- Steps run by hand use the same folders as run_all.sh ---------------------
test_manual_sra_steps_use_the_run_layout() {
  local base="${WORK_DIR}/sra_test" fixture="${WORK_DIR}/fixture" mate
  mkdir -p "${base}/input" "${fixture}"
  python3 "${REPO_DIR}/tests/fixtures/generate_fixtures.py" "${fixture}" --sample sample
  for mate in 1 2; do
    cp "${fixture}/sample_${mate}.clean.fastq.gz" "${base}/input/sample_${mate}.fastq.gz"
  done
  cp "${fixture}/reference.fasta" "${base}/input/${SRA_REF_NAME}"

  export SRA_BASE_DIR="${base}" SRA_CACHE_DIR="${base}/input" SRA_ID="sample"
  export SYN_BASE_DIR="${WORK_DIR}/synthetic_test"
  "${REPO_DIR}/sra_test/scripts/run_fastp.sh" >"${WORK_DIR}/log" 2>&1 \
    || fail "run_fastp.sh: $(tail -n 1 "${WORK_DIR}/log")" || return 1
  [[ -s "${base}/fastp/sample_1.clean.fastq.gz" ]] \
    || fail "fastp did not write to sra_test/fastp" || return 1
  "${REPO_DIR}/sra_test/scripts/align_sra.sh" >"${WORK_DIR}/log" 2>&1 \
    || fail "align_sra.sh: $(tail -n 1 "${WORK_DIR}/log")" || return 1
  "${REPO_DIR}/global_summary.sh" --report-dir "${WORK_DIR}/report" >"${WORK_DIR}/log" 2>&1 \
    || fail "global_summary.sh: $(tail -n 1 "${WORK_DIR}/log")" || return 1
  grep -q 'Reads before / after' "${WORK_DIR}/report/summary_metrics_report.txt" \
    || fail "the summary did not find the fastp report"
}
