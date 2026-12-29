#!/usr/bin/env bash
# ==============================================================================
# Regression tests for the pipeline scripts. All inputs are generated in a
# temporary directory and external services are replaced by stubs, so no image,
# download, Docker daemon or pipeline output is needed.
#
# Every function named test_* in tests/cases/*.sh runs in its own subshell with
# an empty WORK_DIR.
#
# Usage (inside the dv-ecoli-repro environment):
#   ./tests/test_regressions.sh
# ==============================================================================
set -uo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=../config.sh
source "${REPO_DIR}/config.sh"
require_tools bwa samtools bcftools tabix python3 git jq diff flock

TEST_ROOT="$(mktemp -d)"
trap 'rm -rf "${TEST_ROOT}"' EXIT

# shellcheck source=helpers.sh
source "${REPO_DIR}/tests/helpers.sh"
for case_file in "${REPO_DIR}"/tests/cases/*.sh; do
  # shellcheck source=/dev/null
  source "${case_file}"
done

FAILURES=0
while read -r test_name; do
  if (
    WORK_DIR="$(mktemp -d "${TEST_ROOT}/XXXXXX")"
    "${test_name}"
  ); then
    echo "[PASS] ${test_name}"
  else
    echo "[FAIL] ${test_name}"
    FAILURES=$((FAILURES + 1))
  fi
done < <(declare -F | awk '$3 ~ /^test_/ {print $3}')

echo "${FAILURES} test(s) failed."
[[ "${FAILURES}" -eq 0 ]]
