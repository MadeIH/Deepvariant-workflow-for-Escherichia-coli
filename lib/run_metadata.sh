# shellcheck shell=bash
# ==============================================================================
# The parts of run_metadata.txt that other scripts read back: which tests a run
# included and the settings it used. Written by run_all.sh and read by
# compare_runs.sh and global_summary.sh.
# ==============================================================================

# Settings of config.sh that can change a result or a label in the report.
RUN_PARAMETERS=(
  DEEPVARIANT_IMAGE DEEPVARIANT_VERSION DEEPVARIANT_MODEL_TYPE
  THREADS MAX_THREADS DV_SHARDS SAM_SORT_THREADS FASTP_THREADS BWA_BATCH_BASES
  SYN_REF_ACCESSION SYN_REF_LENGTH SYN_REF_NAME SYN_REF_DESC SYN_RUN_NAME
  MUT_SEED MUT_DENSITY MUT_TITV MUT_CLUSTER_PROB
  WGSIM_SEED WGSIM_PAIRS WGSIM_READ_LEN WGSIM_INSERT_MEAN WGSIM_INSERT_SD
  WGSIM_ERROR_RATE
  SRA_ID SRA_REF_ACCESSION SRA_REF_NAME SRA_MARKDUP
  FASTP_QUAL FASTP_UNQUAL_PCT FASTP_N_LIMIT FASTP_MIN_LEN
  FILTER_MIN_DP FILTER_MIN_GQ BCFTOOLS_MIN_QUAL
)
RUN_PARAMETERS_HEADER="--- Run Parameters ---"

# "skipped" if the --skip flag of a test was given.
test_scope() {
  if [[ "$1" == "yes" ]]; then echo "skipped"; else echo "run"; fi
}

# Usage: format_run_scope <skip_synthetic yes|no> <skip_sra yes|no>
format_run_scope() {
  printf 'TESTS           : synthetic=%s, sra=%s\n' "$(test_scope "$1")" "$(test_scope "$2")"
}

# Print "synthetic=<run|skipped>, sra=<run|skipped>" for a run folder. Folders
# without the line, made before it existed, are taken to include both tests.
read_run_scope() {
  local metadata="$1/run_metadata.txt" scope=""
  if [[ -f "${metadata}" ]]; then
    scope="$(sed -n 's/^TESTS *: //p' "${metadata}")"
  fi
  echo "${scope:-synthetic=run, sra=run}"
}

format_run_parameters() {
  local name
  echo "${RUN_PARAMETERS_HEADER}"
  for name in "${RUN_PARAMETERS[@]}"; do
    printf '%-22s : %s\n' "${name}" "${!name}"
  done
}

# Print the value of a setting in a run folder. Runs made before every setting
# was recorded only have SRA_ID, as the first word of its line; for the rest,
# the current value is used.
read_run_parameter() {
  local metadata="$1/run_metadata.txt" name="$2" value=""
  if [[ -f "${metadata}" ]]; then
    if grep -qxF -e "${RUN_PARAMETERS_HEADER}" "${metadata}"; then
      value="$(sed -n "s/^${name} *: //p" "${metadata}")"
    elif [[ "${name}" == "SRA_ID" ]]; then
      value="$(sed -n 's/^SRA_ID *: \([^ ]*\).*/\1/p' "${metadata}")"
    fi
  fi
  echo "${value:-${!name}}"
}

# Set the variable <name> to its value in a run folder.
load_run_parameter() {
  local run_dir="$1" name="$2" value
  value="$(read_run_parameter "${run_dir}" "${name}")"
  # These become part of a path, and a run folder may come from someone else.
  case "${name}" in
    SRA_ID|SRA_REF_NAME|SYN_REF_NAME|SYN_RUN_NAME)
      require_plain_name "${name} in ${run_dir}/run_metadata.txt" "${value}" ;;
  esac
  printf -v "${name}" '%s' "${value}"
}

load_run_parameters() {
  local run_dir="$1" name
  for name in "${RUN_PARAMETERS[@]}"; do
    load_run_parameter "${run_dir}" "${name}"
  done
}
