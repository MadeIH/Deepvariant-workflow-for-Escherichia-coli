# shellcheck shell=bash
# Regression tests for command line parsing. Sourced by test_regressions.sh.

# Point every default directory of config.sh into WORK_DIR, so a script that
# wrongly accepts its arguments cannot touch the repository or the network.
sandbox_defaults() {
  export PROJECT_DIR="${WORK_DIR}/project"
  mkdir -p "${PROJECT_DIR}"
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
