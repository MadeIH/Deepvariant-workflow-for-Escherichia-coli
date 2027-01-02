# shellcheck shell=bash
# ==============================================================================
# Shared-cache helpers: serialized access and atomic installation of reference
# genomes and their indexes. Sourced by config.sh.
#
# Cached files are never modified in place. They are built in a private scratch
# directory and renamed over the old ones, so a process that is reading the
# cache sees either the previous file or the new one, never a partial file.
# ==============================================================================

CACHE_LOCK_NAME=".cache.lock"
REFERENCE_INDEX_EXTENSIONS=(fai amb ann bwt pac sa repeats.bed)
# Holds the SHA256 of the FASTA that the indexes were built from.
REFERENCE_INDEX_STAMP="indexed.sha256"

# Run a command while holding an exclusive lock on <cache_dir>. The command gets
# a private CACHE_SCRATCH directory on the same filesystem, removed on exit.
# Calls must not be nested on the same directory.
#
# A read-only directory needs no lock, because nobody can change it. The command
# then runs with an empty CACHE_SCRATCH and can only reuse what is there.
with_cache_lock() {
  local cache_dir="$1"
  shift
  if [[ ! -w "${cache_dir}" ]]; then
    ( CACHE_SCRATCH=""; "$@" )
    return
  fi
  (
    if ! flock -n 9; then
      echo "Waiting for another process to release ${cache_dir}..." >&2
      flock 9
    fi
    CACHE_SCRATCH="$(mktemp -d "${cache_dir}/.scratch.XXXXXX")"
    trap 'rm -rf "${CACHE_SCRATCH}"' EXIT
    "$@"
  ) 9>"${cache_dir}/${CACHE_LOCK_NAME}"
}

# Fail unless the cache can be written. Call before creating <file>.
require_writable_cache() {
  if [[ -z "${CACHE_SCRATCH}" ]]; then
    echo "ERROR: $1 has to be created or updated, but its folder is read-only." >&2
    return 1
  fi
}

fasta_checksum() { sha256sum < "$1" | cut -d ' ' -f 1; }

# True if every index of <fasta> exists and was built from its current content.
reference_indexes_current() {
  local fasta="$1" ext stamp="$1.${REFERENCE_INDEX_STAMP}"
  for ext in "${REFERENCE_INDEX_EXTENSIONS[@]}"; do
    [[ -s "${fasta}.${ext}" ]] || return 1
  done
  if [[ ! -f "${stamp}" && ! -w "$(dirname "${fasta}")" ]]; then
    echo "WARNING: cannot check that the indexes in the read-only folder match ${fasta}." >&2
    return 0
  fi
  [[ -f "${stamp}" && "$(cat "${stamp}")" == "$(fasta_checksum "${fasta}")" ]]
}

# Build the SAMtools and BWA indexes of <fasta>, and the list of its repeats, as
# <prefix>.<extension>.
build_reference_indexes() {
  local fasta="$1" prefix="$2"
  samtools faidx "${fasta}" --fai-idx "${prefix}.fai"
  bwa index -p "${prefix}" "${fasta}"
  python3 "${PROJECT_DIR}/lib/find_repeats.py" "${fasta}" > "${prefix}.repeats.bed"
  fasta_checksum "${fasta}" > "${prefix}.${REFERENCE_INDEX_STAMP}"
}

# Move the indexes built as <staged_prefix>.* next to <fasta>. The stamp goes
# last: if this is interrupted, the indexes do not count as current.
install_reference_indexes() {
  local staged_prefix="$1" fasta="$2" ext
  for ext in "${REFERENCE_INDEX_EXTENSIONS[@]}" "${REFERENCE_INDEX_STAMP}"; do
    mv -f "${staged_prefix}.${ext}" "${fasta}.${ext}"
  done
}

# Build the indexes of an existing FASTA unless they are current. Run via
# with_cache_lock.
ensure_reference_indexes() {
  local fasta="$1" staged
  if reference_indexes_current "${fasta}"; then
    return 0
  fi
  require_writable_cache "The index of ${fasta}"
  echo "Building the indexes of ${fasta}..."
  staged="${CACHE_SCRATCH}/$(basename "${fasta}")"
  build_reference_indexes "${fasta}" "${staged}"
  install_reference_indexes "${staged}" "${fasta}"
}

# Copy a FASTA and its indexes into <dest_dir>. Without a stamp, which only
# happens in a read-only cache, nobody checked the indexes: build new ones.
copy_reference() {
  local fasta="$1" dest_dir="$2" ext copy
  mkdir -p "${dest_dir}"
  if [[ "${dest_dir}" -ef "$(dirname "${fasta}")" ]]; then
    return 0
  fi
  copy="${dest_dir}/$(basename "${fasta}")"
  cp -f "${fasta}" "${copy}"
  if [[ ! -f "${fasta}.${REFERENCE_INDEX_STAMP}" ]]; then
    build_reference_indexes "${copy}" "${copy}"
    return
  fi
  for ext in "${REFERENCE_INDEX_EXTENSIONS[@]}" "${REFERENCE_INDEX_STAMP}"; do
    cp -f "${fasta}.${ext}" "${copy}.${ext}"
  done
}

# Download an NCBI nucleotide record in FASTA format to <dest>. NCBI often
# answers with a temporary error under load, so failures are retried. A server
# that sends nothing for a minute counts as a failure: other runs may be waiting
# for the cache lock.
fetch_ncbi_fasta() {
  local accession="$1" dest="$2"
  curl -fsSL \
    --retry 4 --retry-all-errors \
    --connect-timeout 30 --speed-limit 1 --speed-time 60 \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${accession}&rettype=fasta&retmode=text" \
    -o "${dest}"
  if [[ ! -s "${dest}" || "$(head -c 1 "${dest}")" != ">" ]]; then
    echo "ERROR: Failed to download valid FASTA for ${accession}" >&2
    return 1
  fi
}
