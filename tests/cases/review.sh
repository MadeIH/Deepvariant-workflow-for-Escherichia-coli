# shellcheck shell=bash
# Regression tests for review_sites_sra.sh. Sourced by test_regressions.sh.

# Write a VCF with one record per "position:FILTER:VAF" argument.
write_site_vcf() {
  local out="$1" record pos filter vaf
  shift
  {
    printf '##fileformat=VCFv4.2\n##contig=<ID=chr,length=1000>\n'
    printf '##FILTER=<ID=RefCall,Description="RefCall">\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
    printf '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
    printf '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
    printf '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
    printf '##FORMAT=<ID=VAF,Number=A,Type=Float,Description="VAF">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
    for record in "$@"; do
      IFS=: read -r pos filter vaf <<<"${record}"
      printf 'chr\t%s\t.\tA\tG\t30\t%s\t.\tGT:DP:GQ:AD:VAF\t1:20:30:10,10:%s\n' \
        "${pos}" "${filter}" "${vaf}"
    done
  } | bcftools view -Oz -o "${out}"
}

# Write reads that a region query treats in different ways, as
# "name flag start MAPQ CIGAR". Sites under test: 100, 150, 200 and 400.
write_review_bam() {
  local out="$1" name flag start mapq cigar
  {
    printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr\tLN:1000\n'
    while read -r name flag start mapq cigar; do
      printf '%s\t%s\tchr\t%s\t%s\t%s\t*\t0\t0\t*\t*\n' \
        "${name}" "${flag}" "${start}" "${mapq}" "${cigar}"
    done <<'READS'
ends_before     0    90  11  10M
ends_on_site    0    91  60  10M
plain           0    95  60  10M
placed_unmapped 4   100   0  10M
soft_clip_only  0   100  33  10S
deletion_across 0   100   7  2M60D2M
starts_after    0   101  22  10M
secondary       256 145   0  10M
supplementary   2048 146 13  10M
duplicate       1024 147 29  10M
qc_fail         512 148  41  5S5M
insertion       0   150  17  2M5I3M
skip_across     0   180  50  2M40N2M
READS
  } | samtools view -b -o "${out}" -
  samtools index "${out}"
}

# <variant_sites> fills the haploid VCF and <refcall_sites> the raw VCF.
create_review_inputs() {
  local out="$1" variant_sites="$2" refcall_sites="$3"
  mkdir -p "${out}"
  printf '>chr\nACGT\n' > "${out}/ref.fasta"
  write_review_bam "${out}/sample.sorted.bam"
  # shellcheck disable=SC2086
  write_site_vcf "${out}/sample_dv.haploid.vcf.gz" ${variant_sites}
  # shellcheck disable=SC2086
  write_site_vcf "${out}/sample_dv.vcf.gz" ${refcall_sites}
}

run_review() {
  "${REPO_DIR}/sra_test/scripts/review_sites_sra.sh" \
    --ref "$1/ref.fasta" --out-dir "$1" --sra-id sample >"${WORK_DIR}/log" 2>&1 \
    || fail "review_sites_sra.sh: $(tail -n 1 "${WORK_DIR}/log")"
}

# The per-site MAPQ columns must match one region query per site.
test_review_mapq_matches_a_region_query() {
  local out="${WORK_DIR}/out" tsv chrom pos actual expected rows=0
  create_review_inputs "${out}" "100:PASS:0.5 150:PASS:0.7 400:PASS:0.6" \
    "150:RefCall:0.5 200:RefCall:0.4"
  run_review "${out}" || return 1
  tsv="${out}/review/sample_review_sites.tsv"

  while IFS=$'\t' read -r _ chrom pos _ _ _ _ _ _ _ _ _ actual; do
    expected="$(samtools view "${out}/sample.sorted.bam" "${chrom}:${pos}-${pos}" \
      | awk '{s+=$5; n++; if($5==0) z++} END{printf "%.1f\t%d", (n?s/n:0), z+0}')"
    [[ "${actual}" == "${expected}" ]] \
      || fail "site ${pos}: got '${actual}', expected '${expected}'" || return 1
    rows=$((rows + 1))
  done < <(tail -n +2 "${tsv}")
  [[ "${rows}" -eq 5 ]] || fail "expected 5 sites, got ${rows}"
}

test_review_reads_the_bam_once() {
  local out="${WORK_DIR}/out" views
  create_review_inputs "${out}" "100:PASS:0.5 150:PASS:0.7 400:PASS:0.6" "200:RefCall:0.4"
  mkdir -p "${WORK_DIR}/bin"
  cat > "${WORK_DIR}/bin/samtools" <<EOF
#!/bin/bash
[[ "\$1" != "view" ]] || echo view >> "${WORK_DIR}/views"
exec "$(command -v samtools)" "\$@"
EOF
  chmod +x "${WORK_DIR}/bin/samtools"

  PATH="${WORK_DIR}/bin:${PATH}" run_review "${out}" || return 1
  views="$(wc -l < "${WORK_DIR}/views")"
  [[ "${views}" -eq 1 ]] || fail "the BAM was read ${views} times for 4 sites"
}

test_review_without_candidate_sites() {
  local out="${WORK_DIR}/out"
  create_review_inputs "${out}" "100:PASS:0.99" "200:RefCall:0.05"
  run_review "${out}" || return 1
  [[ "$(wc -l < "${out}/review/sample_review_sites.tsv")" -eq 1 ]] \
    || fail "the table should hold only its header" || return 1
  [[ ! -s "${out}/review/sample_review_sites.bed" ]] || fail "the BED file is not empty"
}
