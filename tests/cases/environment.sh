# shellcheck shell=bash
# Checks on the pinned software environment. Sourced by test_regressions.sh.

# Every dependency must be pinned, and the lockfile must install that version.
test_lockfile_matches_the_environment() {
  local spec name version checked=0 lock="${REPO_DIR}/conda-linux-64.lock"
  [[ -f "${lock}" ]] || fail "missing lockfile: ${lock##*/}" || return 1
  grep -qx '@EXPLICIT' "${lock}" || fail "not an explicit spec file" || return 1

  while read -r spec; do
    [[ "${spec}" == *=* ]] || fail "not pinned: ${spec}" || return 1
    name="${spec%%=*}"
    version="${spec#*=}"
    grep -Eq "/${name}-${version//./\\.}-[^/-]+\.(conda|tar\.bz2)#[0-9a-f]+$" "${lock}" \
      || fail "lockfile does not install ${spec}" || return 1
    checked=$((checked + 1))
  done < <(sed -n '/^dependencies:/,$s/^  - //p' "${REPO_DIR}/environment.yml")

  [[ "${checked}" -gt 0 ]] || fail "no dependencies read from environment.yml"
}
