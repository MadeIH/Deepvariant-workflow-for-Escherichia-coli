# shellcheck shell=bash
# ==============================================================================
# Checks on alignments. Sourced by config.sh.
# ==============================================================================

# Fail if no read of an indexed BAM is mapped. Without this, later steps would
# end in success with no variants.
require_mapped_reads() {
  local bam="$1" mapped
  mapped="$(samtools idxstats "${bam}" | awk '{sum += $3} END {print sum + 0}')"
  if [[ "${mapped}" -eq 0 ]]; then
    echo "ERROR: No reads are mapped in ${bam}. Check that the reads belong to this" \
      "reference and that quality control did not discard them all." >&2
    return 1
  fi
}
