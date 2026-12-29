# shellcheck shell=bash
# ==============================================================================
# Input checksums in the format `sha256sum -c` reads. Sourced by run_all.sh.
# ==============================================================================

# Append one checksum per <label>:<path> entry to <out_file>. Paths are written
# relative to <base_dir>, where `sha256sum -c` must be run, and each label goes
# on a comment line, which sha256sum ignores.
append_checksums() {
  local out_file="$1" base_dir="$2" entry label path relative
  shift 2
  for entry in "$@"; do
    label="${entry%%:*}"
    path="${entry#*:}"
    if [[ ! -f "${path}" ]]; then
      echo "ERROR: Expected input file missing for checksum: ${path}" >&2
      return 1
    fi
    relative="$(realpath --relative-to="${base_dir}" -- "${path}")"
    {
      echo "# ${label}"
      (cd "${base_dir}" && sha256sum -- "${relative}")
    } >> "${out_file}"
  done
}
