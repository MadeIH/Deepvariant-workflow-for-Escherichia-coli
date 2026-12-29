# shellcheck shell=bash
# ==============================================================================
# Path helpers. Sourced by config.sh.
# ==============================================================================

# Print the absolute path of <target>, with linked folders resolved as the
# kernel resolves them. A final file link keeps its own name, so the files
# beside it (indexes) are still found. Fails if the parent folder is missing.
abs_path() {
  local target="$1" dir
  if [[ -d "${target}" ]]; then
    (CDPATH='' cd -P -- "${target}" && pwd -P)
  else
    dir="$(CDPATH='' cd -P -- "$(dirname -- "${target}")" && pwd -P)" || return 1
    printf '%s/%s\n' "${dir%/}" "$(basename -- "${target}")"
  fi
}
