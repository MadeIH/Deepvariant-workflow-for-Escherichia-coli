# shellcheck shell=bash
# Regression tests for what run_all.sh records about a run. Sourced by
# test_regressions.sh.

# Set RUN_ALL to a run_all.sh command with every writable folder in WORK_DIR.
# It is an array, not a function, so that a background start gets the script's
# own PID.
set_run_all_command() {
  RUN_ALL=(env PATH="${WORK_DIR}/bin:${PATH}" RUNS_DIR="${WORK_DIR}/runs"
    SYN_CACHE_DIR="${WORK_DIR}/syn_cache" SRA_CACHE_DIR="${WORK_DIR}/sra_cache"
    "${REPO_DIR}/run_all.sh" --run-id t "$@")
}

# Start a command in the background with SIGINT deliverable, as from a
# terminal. Its PID is left in SCRIPT_PID.
start_like_from_a_terminal() {
  set -m
  "$@" >"${WORK_DIR}/output" 2>&1 &
  SCRIPT_PID=$!
  set +m
}

# Wait until a stub reports that it is running and print the stub's PID.
wait_for_stub() {
  local tries
  for (( tries = 0; tries < 100; tries++ )); do
    [[ ! -s "$1" ]] || { cat "$1"; return 0; }
    sleep 0.1
  done
  return 1
}

# Signal only the script itself and check that it stops at once.
interrupt_script() {
  local signal="$1" expected_rc="$2" started rc=0
  started="${SECONDS}"
  kill "-${signal}" "${SCRIPT_PID}"
  wait "${SCRIPT_PID}" || rc=$?
  [[ "${rc}" -eq "${expected_rc}" ]] \
    || fail "SIG${signal}: exit code ${rc}, expected ${expected_rc}" || return 1
  [[ $(( SECONDS - started )) -lt 8 ]] \
    || fail "SIG${signal}: waited for the step to finish"
}

check_interrupted_run() {
  local signal="$1" expected_rc="$2" stub_pid run="${WORK_DIR}/runs/t"
  rm -rf "${WORK_DIR:?}/runs" "${WORK_DIR}/stub.pid"
  set_run_all_command --skip-sra
  start_like_from_a_terminal "${RUN_ALL[@]}"
  stub_pid="$(wait_for_stub "${WORK_DIR}/stub.pid")" \
    || fail "the step never started" || return 1
  interrupt_script "${signal}" "${expected_rc}" || return 1

  ! kill -0 "${stub_pid}" 2>/dev/null \
    || fail "SIG${signal}: the step is still running" || return 1
  grep -q "^STATUS .*INTERRUPTED (signal=SIG${signal}, step=01_syn_prepare_reference, exit_code=${expected_rc})" \
    "${run}/run_metadata.txt" || fail "SIG${signal}: status not recorded" || return 1
  grep -q "INTERRUPTED 01_syn_prepare_reference (exit=${expected_rc}, duration=" \
    "${run}/commands.log" || fail "SIG${signal}: step not closed in commands.log"
}

test_interrupted_run_is_recorded() {
  create_command_stubs
  # A download that hangs keeps the first step busy.
  cat > "${WORK_DIR}/bin/curl" <<EOF
#!/bin/sh
echo \$\$ > "${WORK_DIR}/stub.pid"
exec sleep 15
EOF
  check_interrupted_run HUP 129 || return 1
  check_interrupted_run INT 130 || return 1
  check_interrupted_run TERM 143
}

test_failed_step_is_closed_in_commands_log() {
  local log="${WORK_DIR}/runs/t/commands.log"
  create_command_stubs
  set_run_all_command --skip-sra
  "${RUN_ALL[@]}" >/dev/null 2>&1 \
    && { fail "run_all.sh succeeded without a reference"; return 1; }
  grep -Eq 'FAIL +01_syn_prepare_reference \(exit=[0-9]+, duration=[0-9]+s, log=' "${log}" \
    || fail "no FAIL line in commands.log" || return 1
  grep -q '^STATUS .*FAILED (step=01_syn_prepare_reference' "${WORK_DIR}/runs/t/run_metadata.txt" \
    || fail "status not recorded"
}

# Interrupting a DeepVariant script must remove its container.
test_interrupt_removes_the_container() {
  local script started_name client
  create_linked_inputs
  mkdir -p "${WORK_DIR}/bin"
  cat > "${WORK_DIR}/bin/docker" <<EOF
#!/bin/bash
case "\$1" in
  run)
    while [[ \$# -gt 0 ]]; do [[ "\$1" == "--name" ]] && echo "\$2" > "${WORK_DIR}/name"; shift; done
    echo \$\$ > "${WORK_DIR}/stub.pid"
    exec sleep 15 ;;
  rm) echo "\${!#}" >> "${WORK_DIR}/removed" ;;
esac
EOF
  chmod +x "${WORK_DIR}/bin/docker"

  for script in sra_test/scripts/run_deepvariant_sra.sh \
                synthetic_test/scripts/run_deepvariant_synthetic.sh
  do
    rm -f "${WORK_DIR}/stub.pid" "${WORK_DIR}/name" "${WORK_DIR}/removed"
    PATH="${WORK_DIR}/bin:${PATH}" start_like_from_a_terminal "${REPO_DIR}/${script}" \
      --ref "${WORK_DIR}/in/ref.fasta" --bam "${WORK_DIR}/in/sample.sorted.bam" \
      --out-dir "${WORK_DIR}/out"
    client="$(wait_for_stub "${WORK_DIR}/stub.pid")" \
      || fail "${script}: docker never started" || return 1
    started_name="$(cat "${WORK_DIR}/name" 2>/dev/null)"
    interrupt_script TERM 143 || return 1
    [[ -n "${started_name}" && "$(cat "${WORK_DIR}/removed" 2>/dev/null)" == "${started_name}" ]] \
      || fail "${script}: container not removed" || return 1
    ! kill -0 "${client}" 2>/dev/null || fail "${script}: docker client still running" || return 1
  done
}

# The ID must be the one the daemon resolved, even on a machine without the
# image before the run.
test_image_id_is_recorded_after_the_pull() {
  create_command_stubs
  cat > "${WORK_DIR}/bin/docker" <<EOF
#!/bin/sh
case "\$1 \$2" in
  "image inspect") [ -e "${WORK_DIR}/pulled" ] || exit 1
                   echo "sha256:resolved-id [google/deepvariant@sha256:digest]" ;;
  "pull "*) touch "${WORK_DIR}/pulled" ;;
  *) echo "Docker stub" ;;
esac
EOF
  set_run_all_command --skip-sra
  "${RUN_ALL[@]}" >/dev/null 2>&1 || true

  grep -q '^deepvariant_id  : sha256:resolved-id ' "${WORK_DIR}/runs/t/run_metadata.txt" \
    || fail "$(grep '^deepvariant_id' "${WORK_DIR}/runs/t/run_metadata.txt")"
}

# The checksum file must be usable with `sha256sum -c` from the run folder.
assert_checksums_verify() {
  local run="${WORK_DIR}/runs/t" label
  (cd "${run}" && sha256sum --check --quiet checksums_inputs.sha256) >/dev/null 2>&1 \
    || fail "sha256sum -c fails: $(head -n 2 "${run}/checksums_inputs.sha256")" || return 1
  for label in "$@"; do
    grep -qx "# ${label}" "${run}/checksums_inputs.sha256" \
      || fail "no checksum for ${label}" || return 1
  done
}

# Test 1 inputs are recorded as soon as they exist: the run below fails later,
# at the filter step, because the Docker stub produces no VCF.
test_synthetic_checksums_survive_a_later_failure() {
  create_command_stubs
  mkdir -p "${WORK_DIR}/syn_cache" "${WORK_DIR}/fixture"
  python3 "${REPO_DIR}/tests/fixtures/generate_fixtures.py" "${WORK_DIR}/fixture"
  cp "${WORK_DIR}/fixture/reference.fasta" "${WORK_DIR}/syn_cache/${SYN_REF_ACCESSION}.fasta"
  set_run_all_command --skip-sra
  SYN_REF_LENGTH=1000 WGSIM_PAIRS=50 "${RUN_ALL[@]}" >"${WORK_DIR}/output" 2>&1 \
    && { fail "the run was expected to fail"; return 1; }
  assert_checksums_verify syn_full_ref syn_trimmed_ref syn_mutant_fasta syn_reads_r1 syn_reads_r2
}

test_sra_checksums_verify() {
  create_command_stubs
  create_sra_stubs
  set_run_all_command --skip-synthetic
  "${RUN_ALL[@]}" >"${WORK_DIR}/output" 2>&1 || true
  assert_checksums_verify sra_ref sra_raw_r1 sra_raw_r2 sra_clean_r1 sra_clean_r2
}

# A skipped test must be visible in the metadata, not only as missing files.
test_run_scope_is_recorded() {
  create_command_stubs
  set_run_all_command --skip-sra
  "${RUN_ALL[@]}" >/dev/null 2>&1 || true
  grep -qx 'TESTS           : synthetic=run, sra=skipped' "${WORK_DIR}/runs/t/run_metadata.txt" \
    || fail "run scope not recorded"
}

# Every setting of config.sh that can change a result must be in the metadata.
# Folders are recorded apart, and the digest is part of the image name.
test_every_parameter_is_recorded() {
  local name metadata="${WORK_DIR}/runs/t/run_metadata.txt" checked=0
  create_command_stubs
  set_run_all_command --skip-sra
  DEEPVARIANT_MODEL_TYPE=WES FASTP_QUAL=33 "${RUN_ALL[@]}" >/dev/null 2>&1 || true
  while read -r name; do
    grep -qE "^${name} +: ." "${metadata}" || fail "not recorded: ${name}" || return 1
    checked=$((checked + 1))
  done < <(sed -nE 's/^([A-Z_]+)="\$\{.*/\1/p' "${REPO_DIR}/config.sh" \
    | grep -vE '_DIR$|^DEEPVARIANT_DIGEST$|^SRA_REF_DESC$')
  [[ "${checked}" -ge 25 ]] || fail "only ${checked} parameters found" || return 1
  grep -qxE 'DEEPVARIANT_MODEL_TYPE +: WES' "${metadata}" || fail "wrong model type" || return 1
  grep -qxE 'FASTP_QUAL +: 33' "${metadata}" || fail "wrong FASTP_QUAL"
}
