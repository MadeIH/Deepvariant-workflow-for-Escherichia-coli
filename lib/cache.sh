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
REFERENCE_INDEX_EXTENSIONS=(fai amb ann bwt pac sa)

# Run a command while holding an exclusive lock on <cache_dir>. The command gets
# a private CACHE_SCRATCH directory on the same filesystem, removed on exit.
# Calls must not be nested on the same directory.
with_cache_lock() {
  local cache_dir="$1"
  shift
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

# True if every index of <fasta> exists and is not empty.
reference_indexes_complete() {
  local fasta="$1" ext
  for ext in "${REFERENCE_INDEX_EXTENSIONS[@]}"; do
    [[ -s "${fasta}.${ext}" ]] || return 1
  done
}

# Build the SAMtools and BWA indexes of <fasta> as <prefix>.<extension>.
build_reference_indexes() {
  local fasta="$1" prefix="$2"
  samtools faidx "${fasta}" --fai-idx "${prefix}.fai"
  bwa index -p "${prefix}" "${fasta}"
}

# Move the indexes built as <staged_prefix>.* next to <fasta>.
install_reference_indexes() {
  local staged_prefix="$1" fasta="$2" ext
  for ext in "${REFERENCE_INDEX_EXTENSIONS[@]}"; do
    mv -f "${staged_prefix}.${ext}" "${fasta}.${ext}"
  done
}

# Build missing or empty indexes of an existing FASTA. Run via with_cache_lock.
ensure_reference_indexes() {
  local fasta="$1" staged
  if reference_indexes_complete "${fasta}"; then
    return 0
  fi
  echo "Building SAMtools and BWA indexes for ${fasta}..."
  staged="${CACHE_SCRATCH}/$(basename "${fasta}")"
  build_reference_indexes "${fasta}" "${staged}"
  install_reference_indexes "${staged}" "${fasta}"
}

# Copy a FASTA and its indexes into <dest_dir>.
copy_reference() {
  local fasta="$1" dest_dir="$2" ext
  mkdir -p "${dest_dir}"
  if [[ "${dest_dir}" -ef "$(dirname "${fasta}")" ]]; then
    return 0
  fi
  cp -f "${fasta}" "${dest_dir}/"
  for ext in "${REFERENCE_INDEX_EXTENSIONS[@]}"; do
    cp -f "${fasta}.${ext}" "${dest_dir}/"
  done
}

# Download an NCBI nucleotide record in FASTA format to <dest>.
fetch_ncbi_fasta() {
  local accession="$1" dest="$2"
  curl -fsSL \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${accession}&rettype=fasta&retmode=text" \
    -o "${dest}"
  if [[ ! -s "${dest}" || "$(head -c 1 "${dest}")" != ">" ]]; then
    echo "ERROR: Failed to download valid FASTA for ${accession}" >&2
    return 1
  fi
}
