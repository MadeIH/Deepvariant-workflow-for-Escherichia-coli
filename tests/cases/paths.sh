# shellcheck shell=bash
# Regression tests for path resolution and Docker inputs. Sourced by
# test_regressions.sh.

test_abs_path_follows_linked_directories() {
  local actual
  mkdir -p "${WORK_DIR}/real/sub" "${WORK_DIR}/other"
  ln -s "${WORK_DIR}/real/sub" "${WORK_DIR}/other/link"

  # "link/.." is the parent of the link target, as samtools or cp would see it.
  actual="$(abs_path "${WORK_DIR}/other/link/../file")"
  [[ "${actual}" == "$(realpath "${WORK_DIR}/real")/file" ]] \
    || fail "unexpected path: ${actual}"
}

test_abs_path_fails_for_a_missing_folder() {
  local actual
  if actual="$(abs_path "${WORK_DIR}/missing/file" 2>/dev/null)"; then
    fail "expected a failure, got: ${actual}"
  fi
}

# A Docker stub that checks the run_deepvariant inputs the way the container
# would see them: every mounted source must be a real file, and the reference,
# the BAM and their indexes must all be mounted.
create_docker_input_check() {
  mkdir -p "${WORK_DIR}/bin"
  cat > "${WORK_DIR}/bin/docker" <<'EOF'
#!/bin/bash
targets=" "
while [[ $# -gt 0 ]]; do
  case "$1" in
    -v)
      IFS=: read -r source target mode <<<"$2"
      if [[ "${target}" != "/output" ]]; then
        [[ -f "${source}" && ! -L "${source}" ]] || { echo "bad source: ${source}" >&2; exit 1; }
        [[ "${mode}" == "ro" ]] || { echo "input not read-only: ${target}" >&2; exit 1; }
        targets+="${target} "
      fi
      shift ;;
    --ref=*)   ref="${1#--ref=}" ;;
    --reads=*) reads="${1#--reads=}" ;;
  esac
  shift
done
for needed in "${ref}" "${ref}.fai" "${reads}" "${reads}.bai"; do
  [[ "${targets}" == *" ${needed} "* ]] || { echo "not mounted: ${needed}" >&2; exit 1; }
done
EOF
  chmod +x "${WORK_DIR}/bin/docker"
}

# Links whose names differ from their targets, with indexes beside the links.
create_linked_inputs() {
  local store="${WORK_DIR}/store" in="${WORK_DIR}/in"
  mkdir -p "${store}" "${in}"
  printf '>chr\nACGT\n' > "${store}/genome_v1.fa"
  printf 'chr\t4\t5\t4\t5\n' > "${store}/genome_v1.index"
  echo "bam" > "${store}/sample_v1.data"
  echo "bai" > "${store}/sample_v1.index"
  ln -s ../store/genome_v1.fa "${in}/ref.fasta"
  ln -s ../store/genome_v1.index "${in}/ref.fasta.fai"
  ln -s ../store/sample_v1.data "${in}/sample.sorted.bam"
  ln -s ../store/sample_v1.index "${in}/sample.sorted.bam.bai"
}

test_deepvariant_reads_linked_inputs() {
  local script out="${WORK_DIR}/out"
  create_docker_input_check
  create_linked_inputs
  for script in sra_test/scripts/run_deepvariant_sra.sh \
                synthetic_test/scripts/run_deepvariant_synthetic.sh
  do
    PATH="${WORK_DIR}/bin:${PATH}" "${REPO_DIR}/${script}" \
      --ref "${WORK_DIR}/in/ref.fasta" --bam "${WORK_DIR}/in/sample.sorted.bam" \
      --out-dir "${out}" >"${WORK_DIR}/log" 2>&1 \
      || fail "${script}: $(tail -n 1 "${WORK_DIR}/log")" || return 1
  done
}
