# shellcheck shell=bash
# Helpers shared by the regression tests. Sourced by test_regressions.sh, which
# defines REPO_DIR and gives every test its own empty WORK_DIR.

fail() {
  echo "    $*" >&2
  return 1
}

# run_all.sh only needs `docker --version` before the DeepVariant steps. The
# curl stub always fails, so a test can never reach the network.
create_command_stubs() {
  mkdir -p "${WORK_DIR}/bin"
  printf '#!/bin/sh\necho "Docker stub"\n' > "${WORK_DIR}/bin/docker"
  printf '#!/bin/sh\necho "curl stub: network is disabled" >&2\nexit 1\n' \
    > "${WORK_DIR}/bin/curl"
  chmod +x "${WORK_DIR}/bin/docker" "${WORK_DIR}/bin/curl"
}
