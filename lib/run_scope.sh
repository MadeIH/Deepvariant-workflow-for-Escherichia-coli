# shellcheck shell=bash
# ==============================================================================
# The TESTS line of run_metadata.txt, which says what a run included. Written by
# run_all.sh and read by compare_runs.sh.
# ==============================================================================

# "skipped" if the --skip flag of a test was given.
test_scope() {
  if [[ "$1" == "yes" ]]; then echo "skipped"; else echo "run"; fi
}

# Usage: format_run_scope <skip_synthetic yes|no> <skip_sra yes|no>
format_run_scope() {
  printf 'TESTS           : synthetic=%s, sra=%s\n' "$(test_scope "$1")" "$(test_scope "$2")"
}

# Print "synthetic=<run|skipped>, sra=<run|skipped>" for a run folder. Folders
# without the line, made before it existed, are taken to include both tests.
read_run_scope() {
  local metadata="$1/run_metadata.txt" scope=""
  if [[ -f "${metadata}" ]]; then
    scope="$(sed -n 's/^TESTS *: //p' "${metadata}")"
  fi
  echo "${scope:-synthetic=run, sra=run}"
}
