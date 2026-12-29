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

# A run ID or sample name becomes part of file names and Docker mounts, so it
# cannot contain path separators, colons or spaces. <label> says where the
# value came from.
require_plain_name() {
  local label="$1" value="$2"
  if [[ ! "${value}" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]]; then
    echo "ERROR: Invalid ${label} '${value}': use letters, digits, '.', '_' or '-'," \
      "starting with a letter or digit." >&2
    exit 1
  fi
}

# require_option_value for an option whose value is used as a file name.
require_name_option() {
  require_option_value "$@"
  require_plain_name "$1" "$2"
}
