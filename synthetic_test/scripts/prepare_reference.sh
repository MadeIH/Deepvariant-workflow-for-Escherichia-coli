#!/usr/bin/env bash
# ==============================================================================
# Test 1 - Step 1: Download (if needed) and trim the E. coli K-12 MG1655
# reference genome (NC_000913.3) to the first 100,000 bp, then index for
# SAMtools (.fai) and BWA.
#
# Usage:
#   ./prepare_reference.sh [--cache-dir DIR] [--out-dir DIR] [--length BP] \
#                          [--force-download]
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../config.sh
source "${SCRIPT_DIR}/../../config.sh"

CACHE_DIR="${SYN_CACHE_DIR}"
OUT_DIR="${SYN_BASE_DIR}/input"
TRIM_LEN="${SYN_REF_LENGTH}"
FORCE_DOWNLOAD="no"

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --cache-dir DIR     Directory to cache the full downloaded FASTA (default: ${SYN_CACHE_DIR})
  --out-dir DIR       Output directory for the trimmed FASTA & indexes (default: ${SYN_BASE_DIR}/input)
  --length BP         Number of leading bases to retain (default: ${SYN_REF_LENGTH})
  --force-download    Re-download the full reference even if cached
  -h, --help          Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --cache-dir)      require_option_value "$@"; CACHE_DIR="$2"; shift 2 ;;
    --out-dir)        require_option_value "$@"; OUT_DIR="$2"; shift 2 ;;
    --length)         require_option_value "$@"; TRIM_LEN="$2"; shift 2 ;;
    --force-download) FORCE_DOWNLOAD="yes"; shift ;;
    -h|--help)        usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

require_tools python3 samtools bwa curl flock sha256sum

mkdir -p "${CACHE_DIR}" "${OUT_DIR}"

FULL_FASTA="${CACHE_DIR}/${SYN_REF_ACCESSION}.fasta"
OUT_REF="${OUT_DIR}/${SYN_REF_NAME}"

# --- Full genome, cached and shared between runs ------------------------------
prepare_full_reference() {
  if [[ -s "${FULL_FASTA}" && "${FORCE_DOWNLOAD}" != "yes" ]]; then
    echo "Reusing cached full reference: ${FULL_FASTA}"
    return 0
  fi
  require_writable_cache "${FULL_FASTA}"
  echo "Downloading ${SYN_REF_ACCESSION} from NCBI E-utilities -> ${FULL_FASTA}"
  local staged="${CACHE_SCRATCH}/${SYN_REF_ACCESSION}.fasta"
  fetch_ncbi_fasta "${SYN_REF_ACCESSION}" "${staged}"
  mv -f "${staged}" "${FULL_FASTA}"
}

with_cache_lock "${CACHE_DIR}" prepare_full_reference

# --- Trimmed reference and indexes --------------------------------------------
build_trimmed_reference() {
  require_writable_cache "${OUT_REF}"
  local staged="${CACHE_SCRATCH}/${SYN_REF_NAME}" actual_len

  echo "Trimming first ${TRIM_LEN} bp of ${FULL_FASTA} -> ${OUT_REF}"
  python3 - "${FULL_FASTA}" "${staged}" "${TRIM_LEN}" "${SYN_REF_DESC}" <<'PY'
import sys

in_path, out_path, length_str, header_desc = sys.argv[1:5]
target_len = int(length_str)

chunks = []
collected = 0
seen_header = False
with open(in_path, "r") as fh:
    for line in fh:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if seen_header:
                break
            seen_header = True
            continue
        need = target_len - collected
        if need <= 0:
            break
        part = line[:need].upper()
        chunks.append(part)
        collected += len(part)

seq = "".join(chunks)
if len(seq) != target_len:
    sys.exit(f"ERROR: Expected {target_len} bp, got {len(seq)} bp from {in_path}")

with open(out_path, "w") as out:
    out.write(f">{header_desc}\n")
    for i in range(0, len(seq), 70):
        out.write(seq[i : i + 70] + "\n")
PY

  echo "Indexing trimmed reference with SAMtools and BWA..."
  build_reference_indexes "${staged}" "${staged}"
  actual_len="$(awk 'NR==1{print $2}' "${staged}.fai")"
  if [[ "${actual_len}" -ne "${TRIM_LEN}" ]]; then
    echo "ERROR: Trimmed FASTA length mismatch (expected ${TRIM_LEN}, got ${actual_len})" >&2
    return 1
  fi

  mv -f "${staged}" "${OUT_REF}"
  install_reference_indexes "${staged}" "${OUT_REF}"
}

with_cache_lock "${OUT_DIR}" build_trimmed_reference

echo "Reference prepared successfully: ${OUT_REF}"
cat "${OUT_REF}.fai"
