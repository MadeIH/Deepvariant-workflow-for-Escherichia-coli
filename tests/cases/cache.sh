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
  for ext in "" .fai .amb .ann .bwt .pac .sa .repeats.bed; do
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
  : > "${cache}/${SRA_REF_NAME}.repeats.bed"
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

# Replace one base, which keeps the length and every file name.
change_one_base() {
  sed -i '2s/^A/C/; t; 2s/^[CGT]/A/' "$1"
}

# Indexes left behind by an older FASTA must be rebuilt, by the download step
# and by the alignment step.
test_indexes_of_an_older_fasta_are_rebuilt() {
  local cache="${WORK_DIR}/cache" fresh="${WORK_DIR}/fresh" ref step
  ref="${cache}/${SRA_REF_NAME}"
  create_sra_stubs
  mkdir -p "${fresh}" "${WORK_DIR}/reads"
  python3 "${REPO_DIR}/tests/fixtures/generate_fixtures.py" "${WORK_DIR}/reads" --sample sample
  run_download "${cache}" >/dev/null 2>&1 || fail "initial download failed" || return 1
  for step in download align; do
    change_one_base "${ref}"
    if [[ "${step}" == "download" ]]; then
      run_download "${cache}" >/dev/null 2>&1 || fail "second download failed" || return 1
    else
      "${REPO_DIR}/sra_test/scripts/align_sra.sh" --ref "${ref}" --sra-id sample \
        --reads-dir "${WORK_DIR}/reads" --out-dir "${WORK_DIR}/out" >/dev/null 2>&1 \
        || fail "alignment failed" || return 1
    fi
    bwa index -p "${fresh}/ref" "${ref}" >/dev/null 2>&1
    cmp -s "${ref}.pac" "${fresh}/ref.pac" \
      || fail "${step}: used the indexes of the older FASTA" || return 1
  done
}

# Run a command while <folder> cannot be written. Permissions do not stop root,
# so root gets a read-only mount in a private namespace.
with_read_only_folder() {
  local folder="$1" rc=0
  shift
  if [[ "$(id -u)" -eq 0 ]]; then
    # shellcheck disable=SC2016
    unshare --mount bash -c \
      'mount --bind "$0" "$0" && mount -o remount,bind,ro "$0" && "$@"' "${folder}" "$@"
  else
    chmod a-w "${folder}"
    "$@" || rc=$?
    chmod u+w "${folder}"
    return "${rc}"
  fi
}

test_complete_read_only_cache_is_enough() {
  local cache="${WORK_DIR}/cache" download=(
    env PATH="${WORK_DIR}/bin:${PATH}" "${REPO_DIR}/sra_test/scripts/download_sra.sh"
    --out-dir "${WORK_DIR}/cache" --sra-id sample)
  create_sra_stubs
  run_download "${cache}" >/dev/null 2>&1 || fail "initial download failed" || return 1
  with_read_only_folder "${cache}" "${download[@]}" --ref-copy-dir "${WORK_DIR}/copy" \
    >"${WORK_DIR}/log" 2>&1 || fail "$(tail -n 1 "${WORK_DIR}/log")" || return 1
  assert_reference_complete "${WORK_DIR}/copy/${SRA_REF_NAME}" || return 1

  ! with_read_only_folder "${cache}" "${download[@]}" --force-download \
    >"${WORK_DIR}/log" 2>&1 || fail "claimed to update a read-only cache" || return 1
  grep -q 'read-only' "${WORK_DIR}/log" || fail "no explanation: $(tail -n 1 "${WORK_DIR}/log")"
}

# A local server that fails once, as NCBI does under load, then answers.
test_download_is_retried_after_a_server_error() {
  local server port
  create_sra_stubs
  cat > "${WORK_DIR}/server.py" <<'EOF'
import http.server, pathlib, sys
fasta, port_file = map(pathlib.Path, sys.argv[1:])
class Handler(http.server.BaseHTTPRequestHandler):
    requests = 0
    def do_GET(self):
        Handler.requests += 1
        self.send_response(503 if Handler.requests == 1 else 200)
        self.end_headers()
        self.wfile.write(b"busy" if Handler.requests == 1 else fasta.read_bytes())
    def log_message(self, *args): pass
server = http.server.HTTPServer(("127.0.0.1", 0), Handler)
port_file.write_text(str(server.server_port))
server.serve_forever()
EOF
  python3 "${WORK_DIR}/server.py" "${WORK_DIR}/fixture/reference.fasta" "${WORK_DIR}/port" &
  server=$!
  port="$(wait_for_stub "${WORK_DIR}/port")" || fail "the server did not start" || return 1
  cat > "${WORK_DIR}/bin/curl" <<EOF
#!/bin/bash
exec env no_proxy='*' $(command -v curl) "\${@/#https:\/\/*/http://127.0.0.1:${port}/}"
EOF
  run_download "${WORK_DIR}/cache" >"${WORK_DIR}/log" 2>&1 || true
  kill "${server}"
  cmp -s "${WORK_DIR}/cache/${SRA_REF_NAME}" "${WORK_DIR}/fixture/reference.fasta" \
    || fail "gave up: $(grep -m1 curl "${WORK_DIR}/log")"
}

# Caches made before the indexes were stamped cannot be checked, so the copy
# that a run works with gets indexes of its own.
test_unstamped_read_only_cache_gives_correct_indexes() {
  local cache="${WORK_DIR}/cache" copy="${WORK_DIR}/copy"
  create_sra_stubs
  run_download "${cache}" >/dev/null 2>&1 || fail "initial download failed" || return 1
  rm "${cache}/${SRA_REF_NAME}.indexed.sha256"
  change_one_base "${cache}/${SRA_REF_NAME}"
  with_read_only_folder "${cache}" env PATH="${WORK_DIR}/bin:${PATH}" \
    "${REPO_DIR}/sra_test/scripts/download_sra.sh" --out-dir "${cache}" --sra-id sample \
    --ref-copy-dir "${copy}" >"${WORK_DIR}/log" 2>&1 \
    || fail "$(tail -n 1 "${WORK_DIR}/log")" || return 1
  bwa index -p "${WORK_DIR}/fresh" "${copy}/${SRA_REF_NAME}" >/dev/null 2>&1
  cmp -s "${copy}/${SRA_REF_NAME}.pac" "${WORK_DIR}/fresh.pac" \
    || fail "the run got the indexes of an older FASTA"
}
