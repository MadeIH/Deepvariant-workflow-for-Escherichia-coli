# shellcheck shell=bash
# Regression tests for the final variant calls and for empty alignments. Sourced
# by test_regressions.sh.

# Write a VCF as DeepVariant does. Each argument is a record:
# "pos ref alt filter gt:gq:dp:ad:vaf:pl".
write_deepvariant_vcf() {
  local out="$1" record pos ref alt filter sample
  shift
  {
    printf '##fileformat=VCFv4.2\n##contig=<ID=chr,length=40>\n'
    printf '##FILTER=<ID=RefCall,Description="RefCall">\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
    printf '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
    printf '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
    printf '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
    printf '##FORMAT=<ID=VAF,Number=A,Type=Float,Description="VAF">\n'
    printf '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
    for record in "$@"; do
      read -r pos ref alt filter sample <<<"${record}"
      printf 'chr\t%s\t.\t%s\t%s\t50\t%s\t.\tGT:GQ:DP:AD:VAF:PL\t%s\n' \
        "${pos}" "${ref}" "${alt}" "${filter}" "${sample}"
    done
  } | bcftools view -Oz -o "${out}"
  tabix -f -p vcf "${out}"
}

# A 40 bp genome without repeats, and raw calls at sites with two candidate
# alleles, of which only one is called, next to records that the filter must
# remove.
create_multiallelic_calls() {
  local folder="$1" vcf="$2"
  mkdir -p "${folder}"
  printf '>chr\nAGCGAAATCCTCTCGTGTGTGATGAATCGTGTCTCTTAAA\n' > "${folder}/ref.fasta"
  build_reference_indexes "${folder}/ref.fasta" "${folder}/ref.fasta" 2>/dev/null
  write_deepvariant_vcf "${vcf}" \
    "5 A C PASS 1/1:50:30:0,30:1:50,60,0" \
    "10 C G,T PASS 2/2:50:40:0,10,30:0.25,0.75:50,90,9,90,90,0" \
    "15 GT G,AT PASS 2/2:50:40:0,8,32:0.2,0.8:50,90,9,90,90,0" \
    "20 T A PASS 1/1:5:30:0,30:1:5,6,0" \
    "25 A G RefCall 0/0:50:30:15,15:0.5:0,50,60"
}

# Both filter scripts must keep the called allele only, with one value per
# allele, and drop PL, whose diploid values do not fit a haploid genotype.
test_final_calls_only_hold_the_called_allele() {
  local folder="${WORK_DIR}/f" expected final
  create_multiallelic_calls "${folder}" "${folder}.vcf.gz"
  cp "${folder}.vcf.gz" "${folder}/sample_dv.vcf.gz"
  "${REPO_DIR}/synthetic_test/scripts/filter_synthetic.sh" --ref "${folder}/ref.fasta" \
    --raw-vcf "${folder}.vcf.gz" --out-dir "${folder}" >"${WORK_DIR}/log" 2>&1 \
    || fail "filter_synthetic.sh: $(tail -n 1 "${WORK_DIR}/log")" || return 1
  "${REPO_DIR}/sra_test/scripts/filter_sra.sh" --ref "${folder}/ref.fasta" \
    --sra-id sample --out-dir "${folder}" >"${WORK_DIR}/log" 2>&1 \
    || fail "filter_sra.sh: $(tail -n 1 "${WORK_DIR}/log")" || return 1

  expected=$'5 A C 1 0,30 1\n10 C T 1 0,30 0.75\n15 GT AT 1 0,32 0.8'
  for final in ecoli_haploid_final sample_dv.haploid; do
    [[ "$(bcftools query -f '%POS %REF %ALT [%GT %AD %VAF]\n' "${folder}/${final}.vcf.gz")" \
      == "${expected}" ]] || fail "${final}: wrong records" || return 1
    ! bcftools view "${folder}/${final}.vcf.gz" | grep -qE '^##FORMAT=<ID=PL|:PL' \
      || fail "${final}: PL is still there" || return 1
  done
}

# The same calls in the report: every one is right, and bcftools agrees.
test_multiallelic_calls_are_scored_correctly() {
  local run="${WORK_DIR}/run" folder="${WORK_DIR}/f" name metrics
  local report="${run}/report"
  create_multiallelic_calls "${folder}" "${folder}.vcf.gz"
  mkdir -p "${run}/synthetic_test/induced" "${run}/synthetic_test/input" \
    "${run}/synthetic_test/output" "${run}/sra_test/input" "${run}/sra_test/output"
  cp "${folder}/ref.fasta" "${run}/synthetic_test/input/${SYN_REF_NAME}"
  cp "${folder}/ref.fasta" "${run}/sra_test/input/${SRA_REF_NAME}"
  cp "${folder}.vcf.gz" "${run}/sra_test/output/${SRA_ID}_dv.vcf.gz"
  build_reference_indexes "${run}/sra_test/input/${SRA_REF_NAME}" \
    "${run}/sra_test/input/${SRA_REF_NAME}" 2>/dev/null
  "${REPO_DIR}/synthetic_test/scripts/filter_synthetic.sh" --ref "${folder}/ref.fasta" \
    --raw-vcf "${folder}.vcf.gz" --out-dir "${run}/synthetic_test/output" >/dev/null 2>&1
  "${REPO_DIR}/sra_test/scripts/filter_sra.sh" --out-dir "${run}/sra_test/output" \
    --ref "${run}/sra_test/input/${SRA_REF_NAME}" >/dev/null 2>&1

  write_deepvariant_vcf "${run}/sra_test/output/${SRA_ID}_bcftools.haploid.vcf.gz" \
    "5 A C PASS 1:50:30:0,30:1:50,0" "10 C T PASS 1:50:30:0,30:1:50,0" \
    "15 G A PASS 1:50:30:0,30:1:50,0"
  bcftools view "${run}/sra_test/output/${SRA_ID}_bcftools.haploid.vcf.gz" \
    > "${run}/synthetic_test/induced/truth.raw.vcf"

  "${REPO_DIR}/global_summary.sh" --run-dir "${run}" >"${WORK_DIR}/log" 2>&1 \
    || fail "global_summary.sh: $(tail -n 1 "${WORK_DIR}/log")" || return 1
  metrics="$(sed -n 2p "${report}/test1_synthetic/benchmark_vs_truth/benchmark_metrics.tsv")"
  [[ "${metrics}" == $'3\t0\t0\t'* ]] || fail "TP FP FN: ${metrics}" || return 1
  for name in shared:3 only_deepvariant:0 only_bcftools:0; do
    [[ "$(grep -vc '^#' "${report}/test2_sra_real/comparison_dv_vs_bcftools/${name%:*}.vcf")" \
      -eq "${name#*:}" ]] || fail "expected ${name}" || return 1
  done
}

# Callers such as FreeBayes write neighbouring changes as one block. It must match
# the same changes written one by one: two SNPs (10-13), and a SNP with a deletion
# at the same base (17-20).
test_blocks_match_single_changes() {
  local run="${WORK_DIR}/run" folder name metrics
  local report="${run}/report" blocks single
  blocks=("10 CGTA TGTC PASS 1:50:30:0,30:1:50,0" "17 ACGT TGT PASS 1:50:30:0,30:1:50,0")
  single=("10 C T PASS 1:50:30:0,30:1:50,0" "13 A C PASS 1:50:30:0,30:1:50,0"
    "17 A T PASS 1:50:30:0,30:1:50,0" "17 AC A PASS 1:50:30:0,30:1:50,0")
  for folder in synthetic_test sra_test; do
    mkdir -p "${run}/${folder}/input" "${run}/${folder}/output"
  done
  mkdir -p "${run}/synthetic_test/induced"
  printf '>chr\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n' > "${WORK_DIR}/ref.fasta"
  cp "${WORK_DIR}/ref.fasta" "${run}/synthetic_test/input/${SYN_REF_NAME}"
  cp "${WORK_DIR}/ref.fasta" "${run}/sra_test/input/${SRA_REF_NAME}"
  write_deepvariant_vcf "${run}/synthetic_test/output/ecoli_haploid_final.vcf.gz" "${blocks[@]}"
  write_deepvariant_vcf "${WORK_DIR}/truth.vcf.gz" "${single[@]}"
  bcftools view -o "${run}/synthetic_test/induced/truth.raw.vcf" "${WORK_DIR}/truth.vcf.gz"
  write_deepvariant_vcf "${run}/sra_test/output/${SRA_ID}_dv.haploid.vcf.gz" "${single[@]}"
  write_deepvariant_vcf "${run}/sra_test/output/${SRA_ID}_bcftools.haploid.vcf.gz" "${blocks[@]}"

  "${REPO_DIR}/global_summary.sh" --run-dir "${run}" >"${WORK_DIR}/log" 2>&1 \
    || fail "global_summary.sh: $(tail -n 1 "${WORK_DIR}/log")" || return 1
  metrics="$(sed -n 2p "${report}/test1_synthetic/benchmark_vs_truth/benchmark_metrics.tsv")"
  [[ "${metrics}" == $'4\t0\t0\t'* ]] || fail "TP FP FN: ${metrics}" || return 1
  for name in shared:4 only_deepvariant:0 only_bcftools:0; do
    [[ "$(grep -vc '^#' "${report}/test2_sra_real/comparison_dv_vs_bcftools/${name%:*}.vcf")" \
      -eq "${name#*:}" ]] || fail "expected ${name}" || return 1
  done
}

# Reads of something else, or none left after fastp, must not end in a
# successful run with no variants.
test_alignment_without_mapped_reads_fails() {
  local fixture="${WORK_DIR}/fixture" reads mate
  mkdir -p "${fixture}"
  python3 "${REPO_DIR}/tests/fixtures/generate_fixtures.py" "${fixture}"
  for reads in empty foreign; do
    mkdir -p "${WORK_DIR}/${reads}"
    for mate in 1 2; do
      if [[ "${reads}" == "foreign" ]]; then
        printf '@r\n%s\n+\n%s\n' "$(printf 'AC%.0s' {1..50})" "$(printf 'I%.0s' {1..100})"
      fi | gzip -c > "${WORK_DIR}/${reads}/reads_R${mate}.fastq.gz"
      cp "${WORK_DIR}/${reads}/reads_R${mate}.fastq.gz" \
        "${WORK_DIR}/${reads}/sample_${mate}.clean.fastq.gz"
    done
    ! "${REPO_DIR}/sra_test/scripts/align_sra.sh" --ref "${fixture}/reference.fasta" \
      --sra-id sample --reads-dir "${WORK_DIR}/${reads}" --out-dir "${WORK_DIR}/out" \
      >"${WORK_DIR}/log" 2>&1 || fail "align_sra.sh accepted ${reads} reads" || return 1
    grep -q 'No reads' "${WORK_DIR}/log" || fail "no explanation" || return 1
    ! "${REPO_DIR}/synthetic_test/scripts/align_synthetic.sh" \
      --ref "${fixture}/reference.fasta" --reads-dir "${WORK_DIR}/${reads}" \
      >"${WORK_DIR}/log" 2>&1 || fail "align_synthetic.sh accepted ${reads} reads" || return 1
    grep -q 'No reads' "${WORK_DIR}/log" || fail "no explanation" || return 1
  done
}
