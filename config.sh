#!/usr/bin/env bash
# ==============================================================================
# Central Configuration for the Reproducible E. coli DeepVariant Pipeline
# ==============================================================================
# Edit values in this file — or override any variable via environment variables —
# to adapt paths, accessions, thread caps, or parameters to another machine.
# All default paths are resolved relative to this file (no hardcoded user paths).
# ==============================================================================

# The scripts live here, so this is not a setting. To move the data, override the
# folders below.
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# --- User-modifiable base directories (relative to PROJECT_DIR by default) ----
SYN_BASE_DIR="${SYN_BASE_DIR:-${PROJECT_DIR}/synthetic_test}"
SRA_BASE_DIR="${SRA_BASE_DIR:-${PROJECT_DIR}/sra_test}"
SYN_CACHE_DIR="${SYN_CACHE_DIR:-${SYN_BASE_DIR}/input}"
SRA_CACHE_DIR="${SRA_CACHE_DIR:-${SRA_BASE_DIR}/input}"
RUNS_DIR="${RUNS_DIR:-${PROJECT_DIR}/runs}"

# --- Pinned DeepVariant Docker image (tag + immutable digest) -----------------
DEEPVARIANT_VERSION="${DEEPVARIANT_VERSION:-1.10.0}"
DEEPVARIANT_DIGEST="${DEEPVARIANT_DIGEST:-sha256:962e5a83b1d76aae6990625d47102785f791603f2138aa1fa9aa4fb6a2eecbe6}"
DEEPVARIANT_IMAGE="${DEEPVARIANT_IMAGE:-google/deepvariant:${DEEPVARIANT_VERSION}@${DEEPVARIANT_DIGEST}}"
DEEPVARIANT_MODEL_TYPE="${DEEPVARIANT_MODEL_TYPE:-WGS}"

# --- Compute resources & determinism settings ---------------------------------
MAX_THREADS="${MAX_THREADS:-8}"

resolve_threads() {
  local avail
  avail="$(nproc 2>/dev/null || echo 1)"
  if [[ "${avail}" -gt "${MAX_THREADS}" ]]; then
    echo "${MAX_THREADS}"
  else
    echo "${avail}"
  fi
}

THREADS="${THREADS:-$(resolve_threads)}"
DV_SHARDS="${DV_SHARDS:-${THREADS}}"
SAM_SORT_THREADS="${SAM_SORT_THREADS:-2}"
# Single-threaded fastp guarantees deterministic output read order across runs
FASTP_THREADS="${FASTP_THREADS:-1}"
# Fixed BWA-MEM batch size (-K) ensures identical alignments regardless of -t
BWA_BATCH_BASES="${BWA_BATCH_BASES:-100000000}"

# --- Test 1: Controlled Synthetic Benchmark (E. coli K-12 MG1655, 100 kb) -----
SYN_REF_ACCESSION="${SYN_REF_ACCESSION:-NC_000913.3}"
SYN_REF_LENGTH="${SYN_REF_LENGTH:-100000}"
SYN_REF_NAME="${SYN_REF_NAME:-ecoli_100kb_ref.fasta}"
# Not a setting: the first word names the contig, so it must be the accession.
# shellcheck disable=SC2034  # used by prepare_reference.sh
SYN_REF_DESC="${SYN_REF_ACCESSION} first ${SYN_REF_LENGTH} bp"
SYN_RUN_NAME="${SYN_RUN_NAME:-ecoli_wgsim}"

# Pinned mutation injection parameters (artificialmutation.py)
MUT_SEED="${MUT_SEED:-42}"
MUT_DENSITY="${MUT_DENSITY:-2.0}"
# 2.1 is the usual value for human genomes. Spontaneous mutations of wild-type
# E. coli give 1.3 (Lee et al. 2012, https://doi.org/10.1073/pnas.1210309109).
MUT_TITV="${MUT_TITV:-2.1}"
MUT_CLUSTER_PROB="${MUT_CLUSTER_PROB:-0.12}"

# Pinned short-read simulation parameters (wgsim)
WGSIM_SEED="${WGSIM_SEED:-42}"
WGSIM_PAIRS="${WGSIM_PAIRS:-10000}"
WGSIM_READ_LEN="${WGSIM_READ_LEN:-150}"
WGSIM_INSERT_MEAN="${WGSIM_INSERT_MEAN:-350}"
WGSIM_INSERT_SD="${WGSIM_INSERT_SD:-35}"
WGSIM_ERROR_RATE="${WGSIM_ERROR_RATE:-0.002}"

# --- Test 2: Real SRA Dataset (SRR2584863 vs E. coli B str. REL606) -----------
SRA_ID="${SRA_ID:-SRR2584863}"
SRA_REF_ACCESSION="${SRA_REF_ACCESSION:-CP000819.1}"
# Not a setting: one file per accession, so that two references never share one.
# shellcheck disable=SC2034  # used by the scripts of Test 2
SRA_REF_NAME="${SRA_REF_ACCESSION}.fasta"
SRA_MARKDUP="${SRA_MARKDUP:-no}"

# Pinned fastp QC parameters
FASTP_QUAL="${FASTP_QUAL:-20}"
FASTP_UNQUAL_PCT="${FASTP_UNQUAL_PCT:-40}"
FASTP_N_LIMIT="${FASTP_N_LIMIT:-5}"
FASTP_MIN_LEN="${FASTP_MIN_LEN:-50}"

# --- Variant filtering thresholds (shared across Test 1 and Test 2) -----------
FILTER_MIN_DP="${FILTER_MIN_DP:-10}"
FILTER_MIN_GQ="${FILTER_MIN_GQ:-20}"
BCFTOOLS_MIN_QUAL="${BCFTOOLS_MIN_QUAL:-20}"

# --- Shared helper functions --------------------------------------------------
# shellcheck source=lib/alignments.sh
source "${PROJECT_DIR}/lib/alignments.sh"
# shellcheck source=lib/cache.sh
source "${PROJECT_DIR}/lib/cache.sh"
# shellcheck source=lib/cli.sh
source "${PROJECT_DIR}/lib/cli.sh"
# shellcheck source=lib/deepvariant.sh
source "${PROJECT_DIR}/lib/deepvariant.sh"
# shellcheck source=lib/paths.sh
source "${PROJECT_DIR}/lib/paths.sh"
# shellcheck source=lib/variants.sh
source "${PROJECT_DIR}/lib/variants.sh"

require_tools() {
  local missing=0 tool
  for tool in "$@"; do
    if ! command -v "${tool}" >/dev/null 2>&1; then
      echo "ERROR: Required tool not found in PATH: ${tool}" >&2
      missing=1
    fi
  done
  if [[ "${missing}" -ne 0 ]]; then
    echo "Hint: Activate the pinned conda environment: conda activate dv-ecoli-repro" >&2
    exit 1
  fi
}

# --- Values that may come from the environment --------------------------------
# These name files, so they follow the same rule as the --sra-id option.
require_plain_name "SRA_ID" "${SRA_ID}"
require_plain_name "SRA_REF_ACCESSION" "${SRA_REF_ACCESSION}"
require_plain_name "SYN_REF_ACCESSION" "${SYN_REF_ACCESSION}"
require_plain_name "SYN_RUN_NAME" "${SYN_RUN_NAME}"
