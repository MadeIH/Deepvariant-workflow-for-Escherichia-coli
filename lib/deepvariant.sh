# shellcheck shell=bash
# ==============================================================================
# DeepVariant container helpers. Sourced by config.sh.
#
# Input files are mounted one by one instead of by folder. Docker resolves each
# source on the host, so linked inputs work, and the container sees only the
# files it needs.
# ==============================================================================

# Add to DOCKER_MOUNTS a read-only mount of <file> as <container_dir>/<name>.
add_input_mount() {
  local file="$1" container_dir="$2" host_path
  host_path="$(realpath -e -- "${file}")"
  DOCKER_MOUNTS+=(-v "${host_path}:${container_dir}/$(basename -- "${file}"):ro")
}

# Set DOCKER_MOUNTS to the reference (under /ref), the BAM (under /bam) and
# their indexes.
set_deepvariant_input_mounts() {
  local ref="$1" bam="$2" index
  DOCKER_MOUNTS=()
  add_input_mount "${ref}" /ref
  add_input_mount "${ref}.fai" /ref
  # Only bgzip-compressed references have a .gzi index.
  if [[ -f "${ref}.gzi" ]]; then
    add_input_mount "${ref}.gzi" /ref
  fi
  add_input_mount "${bam}" /bam
  for index in "${bam}.bai" "${bam}.csi"; do
    if [[ -f "${index}" ]]; then
      add_input_mount "${index}" /bam
    fi
  done
}
