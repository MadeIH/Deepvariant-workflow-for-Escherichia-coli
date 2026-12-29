# shellcheck shell=bash
# ==============================================================================
# Command line validation. Sourced by config.sh.
# ==============================================================================

# Call as `require_option_value "$@"` while $1 is an option that takes a value.
# The calling script must define usage().
require_option_value() {
  if [[ $# -lt 2 || -z "$2" || "$2" == --* ]]; then
    echo "ERROR: Option $1 requires a value." >&2
    usage >&2
    exit 1
  fi
}

# A run ID names one folder under RUNS_DIR and ends up in Docker mounts, so it
# cannot contain path separators, colons or spaces.
require_run_id() {
  if [[ ! "$1" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]]; then
    echo "ERROR: Invalid --run-id '$1': use letters, digits, '.', '_' or '-'," \
      "starting with a letter or digit." >&2
    exit 1
  fi
}
