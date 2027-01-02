# shellcheck shell=bash
# Regression tests for the repeats of the reference, where short reads cannot be
# placed with certainty. Sourced by test_regressions.sh.

# Write a 1000 bp genome in which one 50 bp element appears five times.
write_genome_with_repeats() {
  python3 - "$1" <<'PY'
import random
import sys

rng = random.Random(5)
element = "".join(rng.choices("ACGT", k=50))
spacers = ["".join(rng.choices("ACGT", k=150)) for _ in range(5)]
with open(sys.argv[1], "w") as fasta:
    fasta.write(">genome\n" + "".join(spacer + element for spacer in spacers) + "\n")
PY
}

# Print how many records of a VCF have each FILTER, as "PASS=<n> Repeat=<n>",
# and fail if any of them contradicts its position.
count_by_filter() {
  local vcf="$1" bed="$2"
  bcftools query -f '%POS\t%FILTER\n' "${vcf}" | awk -v bed="${bed}" '
    BEGIN {while ((getline line < bed) > 0) if (line !~ /^#/) {split(line, f, "\t"); from[++n]=f[2]; to[n]=f[3]}}
    {expected="PASS"; for (i=1; i<=n; i++) if ($1>from[i] && $1<=to[i]) expected="Repeat"
     if ($2!=expected) {print "position " $1 " is " $2; exit 1}
     count[$2]++}
    END {print "PASS=" count["PASS"]+0 " Repeat=" count["Repeat"]+0}'
}

# The calls of both callers and the planted variants that lie in a repeat must
# be kept, marked, and counted apart.
test_repeats_are_reported_apart() {
  local run="${WORK_DIR}/runs/one" genome="${WORK_DIR}/genome.fasta" bed report vcf
  local planted outside inside counts
  write_genome_with_repeats "${genome}"
  create_deepvariant_stub
  create_pipeline_inputs sample "${genome}"
  run_pipeline one SRA_ID=sample || return 1
  report="${run}/report/summary_metrics_report.txt"

  bed="${run}/synthetic_test/input/${SYN_REF_NAME}.repeats.bed"
  planted="$(count_by_filter "${run}/synthetic_test/induced/truth.raw.vcf" "${bed}")" \
    || fail "planted variants: ${planted}" || return 1
  [[ "${planted}" == PASS=[1-9]*" Repeat="[1-9]* ]] || fail "useless test: ${planted}" || return 1
  counts="$(count_by_filter "${run}/synthetic_test/output/ecoli_haploid_final.vcf.gz" "${bed}")"
  [[ "${counts}" == "${planted}" ]] || fail "Test 1 calls: ${counts}, not ${planted}" || return 1
  outside="${planted%% *}"
  [[ "$(sed -n 2p "${run}/report/test1_synthetic/benchmark_vs_truth/benchmark_metrics.tsv")" \
    == "${outside#PASS=}"$'\t0\t0\t'* ]] || fail "the benchmark counts repeats" || return 1

  bed="${run}/sra_test/input/${SRA_REF_NAME}.repeats.bed"
  for vcf in sample_dv.haploid sample_bcftools.haploid; do
    counts="$(count_by_filter "${run}/sra_test/output/${vcf}.vcf.gz" "${bed}")"
    [[ "${counts}" == PASS=[1-9]*" Repeat="[1-9]* ]] || fail "${vcf}: ${counts}" || return 1
  done
  outside="${counts%% *}" inside="${counts##*=}"
  grep -A4 'CONCORDANCE (sample)' "${report}" | tr -s ' ' > "${WORK_DIR}/concordance"
  grep -qx " Shared : ${outside#PASS=}" "${WORK_DIR}/concordance" \
    || fail "concordance counts repeats" || return 1
  grep -qx " In repeats, not counted above: ${inside} shared, 0 DeepVariant only, 0 bcftools only" \
    "${WORK_DIR}/concordance" || fail "concordance hides repeats" || return 1
  [[ "$(grep -c '^PASS_repeat' "${run}/sra_test/output/review/sample_review_sites.tsv")" \
    -eq "${inside}" ]] || fail "the review list misses calls in repeats"
}
