# shellcheck shell=bash
# ==============================================================================
# From DeepVariant's calls to the final haploid calls, in the same way for both
# tests. Sourced by config.sh, which defines the thresholds.
# ==============================================================================

# Set FILTER to Repeat for the calls that lie in a repeat of <ref>, and to PASS
# for the rest. They are kept, but counted apart: short reads cannot be placed
# there with certainty. The other arguments go to bcftools.
mark_repeats() {
  local ref="$1"
  shift
  bcftools filter --mask-file "${ref}.repeats.bed" --soft-filter Repeat "$@"
}

# Keep the PASS calls of <raw_vcf> that reach the thresholds, as <out_vcf>, and
# mark those that lie in a repeat of <ref>.
filter_calls() {
  local raw_vcf="$1" ref="$2" out_vcf="$3"
  echo "--- Filtering (PASS, FMT/DP>=${FILTER_MIN_DP}, FMT/GQ>=${FILTER_MIN_GQ}) ---"
  bcftools view -f PASS \
    -i "FMT/DP>=${FILTER_MIN_DP} && FMT/GQ>=${FILTER_MIN_GQ}" -Ou "${raw_vcf}" \
    | mark_repeats "${ref}" -Oz -o "${out_vcf}"
  tabix -f -p vcf "${out_vcf}"
}

# Rewrite diploid notation as haploid (1/1 becomes 1), as <out_vcf>. PL is
# dropped because its values stay diploid, which is not valid for a haploid
# genotype. Alternate alleles that were considered but not called are dropped
# too: they are not calls. The raw VCF keeps both.
make_calls_haploid() {
  local in_vcf="$1" out_vcf="$2"
  echo "--- Enforcing haploid ploidy (ploidy=1) ---"
  bcftools annotate -x FORMAT/PL -Ou "${in_vcf}" \
    | bcftools +fixploidy -Ou -- -f 1 \
    | bcftools view --trim-alt-alleles --no-update -Oz -o "${out_vcf}"
  tabix -f -p vcf "${out_vcf}"
}
