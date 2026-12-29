# shellcheck shell=bash
# ==============================================================================
# Step execution and run bookkeeping. Sourced by run_all.sh, which must set
# RUN_DIR, METADATA_FILE and COMMANDS_LOG.
# ==============================================================================

CURRENT_STEP="init"
STEP_START_S=""        # set only while a step is running
INTERRUPT_SIGNAL=""

utc_now() { date -u '+%Y-%m-%dT%H:%M:%SZ'; }

# Record how the run ended on every exit path. An EXIT trap is used because
# Bash does not run ERR traps inside functions such as run_step.
install_run_traps() {
  trap record_run_exit EXIT
  trap 'interrupt_run SIGHUP 129' HUP
  trap 'interrupt_run SIGINT 130' INT
  trap 'interrupt_run SIGTERM 143' TERM
}

interrupt_run() {
  INTERRUPT_SIGNAL="$1"
  exit "$2"
}

# Write the closing line of the running step to commands.log.
log_step_end() {
  local outcome="$1" rc="$2"
  local log_file="${RUN_DIR}/logs/${CURRENT_STEP}.log"
  printf '[%s] %s %s (exit=%s, duration=%ss, log=%s)\n' "$(utc_now)" "${outcome}" \
    "${CURRENT_STEP}" "${rc}" "$(( $(date +%s) - STEP_START_S ))" "${log_file}" \
    >> "${COMMANDS_LOG}"
}

# Run one step, copying its output to logs/<step>.log. The step is a background
# job with its own process group: a signal then interrupts `wait` at once, and
# the whole step can be stopped.
run_step() {
  local step_name="$1"
  shift
  CURRENT_STEP="${step_name}"
  local log_file="${RUN_DIR}/logs/${step_name}.log"
  local start_iso
  start_iso="$(utc_now)"
  STEP_START_S="$(date +%s)"

  echo ""
  echo "=================================================================="
  echo "[${start_iso}] STEP: ${step_name}"
  echo "=================================================================="
  {
    echo "[${start_iso}] START ${step_name}"
    printf '  CMD:'
    printf ' %q' "$@"
    printf '\n'
  } >> "${COMMANDS_LOG}"

  set -m
  ( "$@" 2>&1 | tee "${log_file}" ) </dev/null &
  set +m
  wait "$!"

  log_step_end "DONE " 0
  STEP_START_S=""
}

# Terminate the process group of a step that is still running, giving it up to
# 10 seconds to clean up.
stop_running_steps() {
  local leader tries
  for leader in $(jobs -p); do
    kill -TERM -- "-${leader}" 2>/dev/null || true
    for (( tries = 0; tries < 100; tries++ )); do
      kill -0 -- "-${leader}" 2>/dev/null || break
      sleep 0.1
    done
    kill -KILL -- "-${leader}" 2>/dev/null || true
  done
}

record_run_exit() {
  local rc=$? outcome="FAIL " status
  # A second signal must not cut the bookkeeping short.
  trap '' HUP INT TERM
  [[ "${rc}" -ne 0 ]] || return 0
  stop_running_steps

  status="FAILED (step=${CURRENT_STEP}, exit_code=${rc})"
  if [[ -n "${INTERRUPT_SIGNAL}" ]]; then
    outcome="INTERRUPTED"
    status="INTERRUPTED (signal=${INTERRUPT_SIGNAL}, step=${CURRENT_STEP}, exit_code=${rc})"
  fi
  [[ -z "${STEP_START_S}" ]] || log_step_end "${outcome}" "${rc}"
  {
    echo ""
    echo "END_UTC         : $(utc_now)"
    echo "STATUS          : ${status}"
  } >> "${METADATA_FILE}"

  # Written last: after a hangup there may be no terminal to write to.
  echo "ERROR: Pipeline stopped. ${status}" >&2 || true
  echo "       Inspect log: ${RUN_DIR}/logs/${CURRENT_STEP}.log" >&2 || true
}
