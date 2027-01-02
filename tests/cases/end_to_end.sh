# shellcheck shell=bash
# The whole pipeline, offline: real tools on a small genome, with a DeepVariant
# stub. Sourced by test_regressions.sh.

# Create the two caches: a genome, by default the one of the fixtures, and reads
# of a mutated copy of it that take the place of the SRA sample <name>.
create_pipeline_inputs() {
  local name="$1" genome="${2:-}" fixture="${WORK_DIR}/fixture"
  mkdir -p "${fixture}" "${WORK_DIR}/syn_cache" "${WORK_DIR}/sra_cache"
  if [[ -z "${genome}" ]]; then
    genome="${fixture}/reference.fasta"
    python3 "${REPO_DIR}/tests/fixtures/generate_fixtures.py" "${fixture}"
  fi
  cp "${genome}" "${WORK_DIR}/syn_cache/${SYN_REF_ACCESSION}.fasta"
  cp "${genome}" "${WORK_DIR}/sra_cache/${SRA_REF_NAME}"
  python3 "${REPO_DIR}/synthetic_test/scripts/artificialmutation.py" \
    -r "${genome}" -o "${fixture}/sample.fasta" \
    -v "${fixture}/sample.vcf" --density 8 --seed 7 >/dev/null
  wgsim -N 200 -1 100 -2 100 -d 250 -s 20 -r 0 -R 0 -X 0 -e 0.002 -S 7 \
    "${fixture}/sample.fasta" "${fixture}/r1.fq" "${fixture}/r2.fq" >/dev/null 2>&1
  gzip -nc "${fixture}/r1.fq" > "${WORK_DIR}/sra_cache/${name}_1.fastq.gz"
  gzip -nc "${fixture}/r2.fq" > "${WORK_DIR}/sra_cache/${name}_2.fastq.gz"
}

# Usage: run_pipeline <run_id> [NAME=value...]
run_pipeline() {
  local run_id="$1"
  shift
  set_run_all_command
  # The last --run-id wins over the default of set_run_all_command.
  env SYN_REF_LENGTH=1000 MUT_DENSITY=8 WGSIM_PAIRS=200 WGSIM_READ_LEN=100 \
    WGSIM_INSERT_MEAN=250 WGSIM_INSERT_SD=20 THREADS=2 "$@" \
    "${RUN_ALL[@]}" --run-id "${run_id}" >"${WORK_DIR}/${run_id}.log" 2>&1 \
    || fail "run ${run_id}: $(grep -m1 ERROR "${WORK_DIR}/${run_id}.log")"
}

test_pipeline_runs_from_start_to_end() {
  local run="${WORK_DIR}/runs/one" report truth metrics
  create_deepvariant_stub
  create_pipeline_inputs sample
  run_pipeline one SRA_ID=sample || return 1
  report="${run}/report/summary_metrics_report.txt"

  grep -q '^STATUS .*SUCCESS' "${run}/run_metadata.txt" || fail "not a success" || return 1
  [[ "$(grep -c ' START ' "${run}/commands.log")" -eq "$(grep -c ' DONE ' "${run}/commands.log")" ]] \
    || fail "a step was not closed" || return 1
  ! grep -q WARNING "${report}" || fail "the report lists missing files" || return 1

  truth="$(grep -vc '^#' "${run}/synthetic_test/induced/truth.raw.vcf")"
  metrics="$(sed -n 2p "${run}/report/test1_synthetic/benchmark_vs_truth/benchmark_metrics.tsv")"
  [[ "${metrics}" == "${truth}"$'\t0\t0\t'* ]] \
    || fail "benchmark: ${metrics} for ${truth} planted variants" || return 1

  truth="$(grep -vc '^#' "${WORK_DIR}/fixture/sample.vcf")"
  grep -A3 'CONCORDANCE (sample)' "${report}" | tr -s ' ' | grep -qx " Shared : ${truth}" \
    || fail "concordance does not show ${truth} shared variants"
}

# A report can be rebuilt, and two runs compared, without repeating the
# settings the runs were made with.
test_later_scripts_use_the_settings_of_the_run() {
  local run="${WORK_DIR}/runs/one" report before
  report="${run}/report/summary_metrics_report.txt"
  create_deepvariant_stub
  create_pipeline_inputs sample
  run_pipeline one SRA_ID=sample FILTER_MIN_DP=12 || return 1
  run_pipeline two SRA_ID=sample FILTER_MIN_DP=12 || return 1

  "${REPO_DIR}/compare_runs.sh" "${run}" "${WORK_DIR}/runs/two" >"${WORK_DIR}/log" 2>&1 \
    || fail "compare: $(grep -m1 -E 'FAIL|ERROR' "${WORK_DIR}/log")" || return 1

  before="$(grep -v '^Generated' "${report}")"
  "${REPO_DIR}/global_summary.sh" --run-dir "${run}" >"${WORK_DIR}/log" 2>&1 \
    || fail "global_summary: $(tail -n 1 "${WORK_DIR}/log")" || return 1
  diff <(echo "${before}") <(grep -v '^Generated' "${report}") >"${WORK_DIR}/log" \
    || fail "the rebuilt report differs: $(sed -n 2p "${WORK_DIR}/log")"
}

# SYN_RUN_NAME is a setting, and PROJECT_DIR a common variable that other tools
# export: neither may break a run.
test_pipeline_accepts_other_environments() {
  local bam="${WORK_DIR}/runs/one/synthetic_test/wgsim/my_test.sorted.bam"
  create_deepvariant_stub
  create_pipeline_inputs sample
  run_pipeline one SRA_ID=sample SYN_RUN_NAME=my_test PROJECT_DIR="${WORK_DIR}/elsewhere" \
    || return 1
  [[ -s "${bam}" ]] || fail "the BAM does not use SYN_RUN_NAME" || return 1
  [[ ! -e "${WORK_DIR}/elsewhere" ]] || fail "wrote to the folder in PROJECT_DIR"
}

# A report describes one run, so it cannot mix files of several samples.
test_summary_needs_a_run_folder() {
  ! "${REPO_DIR}/global_summary.sh" >"${WORK_DIR}/log" 2>&1 \
    || fail "accepted no run folder" || return 1
  grep -q -- '--run-dir' "${WORK_DIR}/log" || fail "no explanation" || return 1
  ! "${REPO_DIR}/global_summary.sh" --run-dir "${WORK_DIR}/missing" >"${WORK_DIR}/log" 2>&1 \
    || fail "accepted a missing run folder" || return 1
  [[ ! -e "${WORK_DIR}/missing" ]] || fail "created the missing folder"
}
