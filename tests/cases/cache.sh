# shellcheck shell=bash
# Regression tests for the shared download cache. Sourced by test_regressions.sh.

# Offline stand-ins for NCBI and the SRA Toolkit. The curl stub sleeps so that
# two concurrent callers overlap.
create_sra_stubs() {
  local bin="${WORK_DIR}/bin" fixture="${WORK_DIR}/fixture"
  mkdir -p "${bin}" "${fixture}"
  python3 "${REPO_DIR}/tests/fixtures/generate_fixtures.py" "${fixture}"

  cat > "${bin}/curl" <<EOF
#!/bin/bash
while [[ \$# -gt 0 ]]; do [[ "\$1" == "-o" ]] && out="\$2"; shift; done
sleep 0.5
cp "${fixture}/reference.fasta" "\${out}"
EOF
  cat > "${bin}/prefetch" <<'EOF'
#!/bin/bash
mkdir -p "$3/$1"
echo "sra" > "$3/$1/$1.sra"
EOF
  cat > "${bin}/fasterq-dump" <<'EOF'
#!/bin/bash
sra="${*: -1}"
name="$(basename "${sra}" .sra)"
while [[ $# -gt 0 ]]; do [[ "$1" == "--outdir" ]] && out="$2"; shift; done
for mate in 1 2; do printf '@r\nACGT\n+\nIIII\n' > "${out}/${name}_${mate}.fastq"; done
EOF
  chmod +x "${bin}/curl" "${bin}/prefetch" "${bin}/fasterq-dump"
}

run_download() {
  local cache_dir="$1"
  shift
  PATH="${WORK_DIR}/bin:${PATH}" "${REPO_DIR}/sra_test/scripts/download_sra.sh" \
    --out-dir "${cache_dir}" --sra-id sample "$@"
}

# Run the same command twice at once and fail if either copy fails.
run_twice_in_parallel() {
  local first second rc=0
  "$@" >"${WORK_DIR}/first.log" 2>&1 &
  first=$!
  "$@" >"${WORK_DIR}/second.log" 2>&1 &
  second=$!
  wait "${first}" || rc=1
  wait "${second}" || rc=1
  return "${rc}"
}

assert_reference_complete() {
  local fasta="$1" ext
  for ext in "" .fai .amb .ann .bwt .pac .sa; do
    [[ -s "${fasta}${ext}" ]] || fail "missing or empty: ${fasta##*/}${ext}" || return 1
  done
}

assert_no_leftover_directories() {
  local leftovers
  leftovers="$(find "$1" -mindepth 1 -type d)"
  [[ -z "${leftovers}" ]] || fail "temporary directories left: ${leftovers}"
}

test_parallel_downloads_share_the_cache() {
  local cache="${WORK_DIR}/cache"
  create_sra_stubs
  run_twice_in_parallel run_download "${cache}" \
    || fail "a concurrent download failed" || return 1
  assert_reference_complete "${cache}/${SRA_REF_NAME}" || return 1
  [[ -s "${cache}/sample_1.fastq.gz" && -s "${cache}/sample_2.fastq.gz" ]] \
    || fail "missing FASTQ files" || return 1
  assert_no_leftover_directories "${cache}"
}

test_force_download_keeps_cache_complete() {
  local cache="${WORK_DIR}/cache" real_bwa
  create_sra_stubs
  run_download "${cache}" >/dev/null 2>&1 || fail "initial download failed" || return 1

  # While new indexes are built, another run must still see the complete set.
  real_bwa="$(command -v bwa)"
  cat > "${WORK_DIR}/bin/bwa" <<EOF
#!/bin/bash
if [[ "\$1" == "index" ]]; then
  for ext in "" .fai .amb .ann .bwt .pac .sa; do
    [[ -s "${cache}/${SRA_REF_NAME}\${ext}" ]] || touch "${WORK_DIR}/incomplete"
  done
fi
exec "${real_bwa}" "\$@"
EOF
  chmod +x "${WORK_DIR}/bin/bwa"

  run_download "${cache}" --force-download >/dev/null 2>&1 \
    || fail "forced download failed" || return 1
  [[ ! -e "${WORK_DIR}/incomplete" ]] \
    || fail "cached files disappeared during --force-download"
}

test_incomplete_index_is_rebuilt() {
  local cache="${WORK_DIR}/cache"
  create_sra_stubs
  run_download "${cache}" >/dev/null 2>&1 || fail "initial download failed" || return 1
  : > "${cache}/${SRA_REF_NAME}.bwt"
  run_download "${cache}" >/dev/null 2>&1 || fail "second download failed" || return 1
  assert_reference_complete "${cache}/${SRA_REF_NAME}"
}

test_run_gets_its_own_reference_copy() {
  local cache="${WORK_DIR}/cache" copy="${WORK_DIR}/run_input" ext
  create_sra_stubs
  run_download "${cache}" --ref-copy-dir "${copy}" >/dev/null 2>&1 \
    || fail "download with --ref-copy-dir failed" || return 1
  assert_reference_complete "${copy}/${SRA_REF_NAME}" || return 1
  for ext in "" .fai .bwt .sa; do
    cmp -s "${cache}/${SRA_REF_NAME}${ext}" "${copy}/${SRA_REF_NAME}${ext}" \
      || fail "copy differs from the cache: ${SRA_REF_NAME}${ext}" || return 1
  done
}

test_parallel_reference_preparation() {
  local cache="${WORK_DIR}/cache" out="${WORK_DIR}/out"
  create_sra_stubs
  PATH="${WORK_DIR}/bin:${PATH}" run_twice_in_parallel \
    "${REPO_DIR}/synthetic_test/scripts/prepare_reference.sh" \
    --cache-dir "${cache}" --out-dir "${out}" --length 500 \
    || fail "a concurrent preparation failed" || return 1
  assert_reference_complete "${out}/${SYN_REF_NAME}" || return 1
  assert_no_leftover_directories "${cache}" || return 1
  assert_no_leftover_directories "${out}"
}

# Each accession has its own file, so another reference neither reuses the
# cached one nor replaces it.
test_another_reference_gets_its_own_file() {
  local cache="${WORK_DIR}/cache" default
  default="${cache}/${SRA_REF_NAME}"
  create_sra_stubs
  mkdir -p "${cache}"
  printf '>default\nACGTACGTAC\n' > "${default}"
  SRA_REF_ACCESSION=OTHER.1 run_download "${cache}" --force-download >"${WORK_DIR}/log" 2>&1 \
    || fail "download failed: $(tail -n 1 "${WORK_DIR}/log")" || return 1
  cmp -s "${cache}/OTHER.1.fasta" "${WORK_DIR}/fixture/reference.fasta" \
    || fail "the other reference was not downloaded" || return 1
  [[ "$(head -n 1 "${default}")" == ">default" ]] || fail "the default reference was replaced"
}

test_trimmed_contig_is_named_after_its_accession() {
  create_sra_stubs
  SYN_REF_ACCESSION=OTHER.1 PATH="${WORK_DIR}/bin:${PATH}" \
    "${REPO_DIR}/synthetic_test/scripts/prepare_reference.sh" --length 500 \
    --cache-dir "${WORK_DIR}/cache" --out-dir "${WORK_DIR}/out" >"${WORK_DIR}/log" 2>&1 \
    || fail "$(tail -n 1 "${WORK_DIR}/log")" || return 1
  [[ "$(cut -f 1 "${WORK_DIR}/out/${SYN_REF_NAME}.fai")" == "OTHER.1" ]] \
    || fail "contig: $(cut -f 1 "${WORK_DIR}/out/${SYN_REF_NAME}.fai")"
}
