# shellcheck shell=bash
# ==============================================================================
# DeepVariant container helpers. Sourced by config.sh.
#
# Input files are mounted one by one instead of by folder. Docker resolves each
# source on the host, so linked inputs work, and the container sees only the
# files it needs.
# ==============================================================================

DEEPVARIANT_CONTAINER=""

# Pull the pinned image if the Docker daemon does not have it yet.
ensure_deepvariant_image() {
  docker image inspect "${DEEPVARIANT_IMAGE}" >/dev/null 2>&1 \
    || docker pull "${DEEPVARIANT_IMAGE}"
}

# Print the ID and repository digests that the daemon resolved for the image.
deepvariant_image_id() {
  docker image inspect "${DEEPVARIANT_IMAGE}" --format '{{.Id}} {{.RepoDigests}}'
}

# Remove the running container, then stop its client. A signal sent to the
# client alone is forwarded to the container, where it is ignored.
stop_deepvariant_container() {
  docker rm --force "${DEEPVARIANT_CONTAINER}" >/dev/null 2>&1 || true
  kill "$1" 2>/dev/null || true
  wait "$1" 2>/dev/null || true
}

# `docker run --rm` that also removes the container if the script is interrupted.
run_deepvariant_container() {
  local client rc=0
  DEEPVARIANT_CONTAINER="deepvariant-$$-${RANDOM}"
  docker run --rm --name "${DEEPVARIANT_CONTAINER}" "$@" &
  client=$!
  trap 'stop_deepvariant_container "${client}"; exit 129' HUP
  trap 'stop_deepvariant_container "${client}"; exit 130' INT
  trap 'stop_deepvariant_container "${client}"; exit 143' TERM
  wait "${client}" || rc=$?
  trap - HUP INT TERM
  return "${rc}"
}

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
