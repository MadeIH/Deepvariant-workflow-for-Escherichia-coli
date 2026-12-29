# shellcheck shell=bash
# Regression tests for command line parsing. Sourced by test_regressions.sh.

# Point every default directory of config.sh into WORK_DIR, so a script that
# wrongly accepts its arguments cannot touch the repository or the network.
sandbox_defaults() {
  export SYN_BASE_DIR="${WORK_DIR}/synthetic_test" SRA_BASE_DIR="${WORK_DIR}/sra_test"
  export RUNS_DIR="${WORK_DIR}/runs"
  create_command_stubs
  export PATH="${WORK_DIR}/bin:${PATH}"
  cd "${WORK_DIR}" || return 1
}

# Every option that takes a value, found in the scripts themselves.
test_options_require_a_value() {
  local script option value output rc checked=0
  sandbox_defaults || return 1
  while read -r script; do
    while read -r option; do
      for value in "" "--help"; do
        rc=0
        output="$("${REPO_DIR}/${script}" "${option}" ${value:+"${value}"} 2>&1)" || rc=$?
        [[ "${rc}" -ne 0 && "${output}" == *"${option} requires a value"* ]] \
          || fail "${script} ${option} ${value}: rc=${rc}, ${output%%$'\n'*}" || return 1
      done
      checked=$((checked + 1))
    done < <(sed -nE 's/^ +(--[a-z0-9-]+)\) .*shift 2.*/\1/p' "${REPO_DIR}/${script}")
  done < <(git -C "${REPO_DIR}" ls-files -- '*.sh' ':!tests')
  [[ "${checked}" -ge 30 ]] || fail "only ${checked} options found"
}

test_run_id_must_be_a_folder_name() {
  local run_id output rc
  sandbox_defaults || return 1
  for run_id in "../escaped" "a/b" ".." ".hidden" "with space" "a:b" "-x"; do
    rc=0
    output="$(RUNS_DIR="${WORK_DIR}/area/runs" "${REPO_DIR}/run_all.sh" \
      --run-id "${run_id}" --skip-synthetic --skip-sra 2>&1)" || rc=$?
    [[ "${rc}" -ne 0 && "${output}" == *"Invalid --run-id"* ]] \
      || fail "accepted: '${run_id}'" || return 1
    [[ ! -e "${WORK_DIR}/area" ]] || fail "created files for: '${run_id}'" || return 1
  done
}

test_ordinary_run_ids_are_accepted() {
  local run_id
  sandbox_defaults || return 1
  for run_id in demo_A 20261229T080000Z v1.2-rc1; do
    # The run itself fails later without inputs; only the folder matters here.
    RUNS_DIR="${WORK_DIR}/runs" "${REPO_DIR}/run_all.sh" \
      --run-id "${run_id}" --skip-synthetic --skip-sra >/dev/null 2>&1 || true
    [[ -d "${WORK_DIR}/runs/${run_id}" ]] || fail "rejected: ${run_id}" || return 1
  done
}

# A sample name is used in file names and Docker mounts, so it must not be able
# to leave its folder. Every script with --sra-id is checked.
test_sra_id_option_must_be_a_file_name() {
  local script value output rc checked=0
  sandbox_defaults || return 1
  while read -r script; do
    for value in "../escaped" "a/b" ".hidden" "with space" "a:b" "-x"; do
      rc=0
      output="$("${REPO_DIR}/${script}" --sra-id "${value}" 2>&1)" || rc=$?
      [[ "${rc}" -ne 0 && "${output}" == *"Invalid --sra-id"* ]] \
        || fail "${script} accepted '${value}'" || return 1
    done
    checked=$((checked + 1))
  done < <(git -C "${REPO_DIR}" grep -lE '^ +--sra-id\)' -- '*.sh' ':!tests')
  [[ "${checked}" -ge 7 ]] || fail "only ${checked} scripts found"
}

test_names_from_the_environment_are_checked() {
  local name output rc
  sandbox_defaults || return 1
  for name in SRA_ID SYN_RUN_NAME; do
    rc=0
    output="$(env "${name}=../escaped" "${REPO_DIR}/run_all.sh" --run-id t 2>&1)" || rc=$?
    [[ "${rc}" -ne 0 && "${output}" == *"Invalid ${name}"* ]] \
      || fail "accepted ${name}=../escaped" || return 1
    [[ ! -e "${WORK_DIR}/runs" ]] || fail "a run folder was created" || return 1
  done
}

# Local reads may carry any plain name, not only an SRA accession.
test_custom_sample_names_are_accepted() {
  local output
  sandbox_defaults || return 1
  output="$("${REPO_DIR}/sra_test/scripts/filter_sra.sh" \
    --sra-id "sample-1.v2_b" 2>&1)" || true
  [[ "${output}" != *"Invalid"* ]] || fail "${output%%$'\n'*}"
}
