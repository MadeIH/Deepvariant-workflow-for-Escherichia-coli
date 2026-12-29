#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=config.sh
source "${SCRIPT_DIR}/config.sh"
# shellcheck source=lib/run_metadata.sh
source "${SCRIPT_DIR}/lib/run_metadata.sh"

RUN_DIR=""
SYN_DIR=""
SRA_IN_DIR="${SRA_CACHE_DIR}"
SRA_FASTP_DIR=""
SRA_OUT_DIR=""
REPORT_DIR=""

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --run-dir DIR        Run folder created by run_all.sh (sets syn/sra/report paths automatically)
  --syn-dir DIR        Test 1 working directory (default: <run-dir>/synthetic_test or ${SYN_BASE_DIR})
  --sra-input-dir DIR  Test 2 raw input directory with reference & raw FASTQs (default: ${SRA_CACHE_DIR})
  --sra-fastp-dir DIR  Test 2 fastp output directory (default: <run-dir>/sra_test/fastp or ${SRA_BASE_DIR}/fastp)
  --sra-out-dir DIR    Test 2 output directory with BAM & VCFs (default: <run-dir>/sra_test/output or ${SRA_BASE_DIR}/output)
  --report-dir DIR     Consolidated report output directory (default: <run-dir>/report or ${PROJECT_DIR}/final_report)
  -h, --help           Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --run-dir)       require_option_value "$@"; RUN_DIR="$2"; shift 2 ;;
    --syn-dir)       require_option_value "$@"; SYN_DIR="$2"; shift 2 ;;
    --sra-input-dir) require_option_value "$@"; SRA_IN_DIR="$2"; shift 2 ;;
    --sra-fastp-dir) require_option_value "$@"; SRA_FASTP_DIR="$2"; shift 2 ;;
    --sra-out-dir)   require_option_value "$@"; SRA_OUT_DIR="$2"; shift 2 ;;
    --report-dir)    require_option_value "$@"; REPORT_DIR="$2"; shift 2 ;;
    -h|--help)       usage; exit 0 ;;
    *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 1 ;;
  esac
done

# A run folder and the project hold the two tests in the same layout.
if [[ -n "${RUN_DIR}" ]]; then
  RUN_DIR="$(abs_path "${RUN_DIR}")"
  load_run_parameters "${RUN_DIR}"
  SYN_ROOT="${RUN_DIR}/synthetic_test"
  SRA_ROOT="${RUN_DIR}/sra_test"
  REPORT_DIR="${REPORT_DIR:-${RUN_DIR}/report}"
else
  SYN_ROOT="${SYN_BASE_DIR}"
  SRA_ROOT="${SRA_BASE_DIR}"
  REPORT_DIR="${REPORT_DIR:-${PROJECT_DIR}/final_report}"
fi
SYN_DIR="${SYN_DIR:-${SYN_ROOT}}"
SRA_FASTP_DIR="${SRA_FASTP_DIR:-${SRA_ROOT}/fastp}"
SRA_OUT_DIR="${SRA_OUT_DIR:-${SRA_ROOT}/output}"

require_tools bcftools tabix samtools jq sha256sum

mkdir -p "${REPORT_DIR}"
REPORT_DIR="$(abs_path "${REPORT_DIR}")"

# --- Test 1 paths -------------------------------------------------------------
SYN_REF="${SYN_DIR}/input/${SYN_REF_NAME}"
SYN_BAM="${SYN_DIR}/wgsim/${SYN_RUN_NAME}.sorted.bam"
SYN_DV_DIR="${SYN_DIR}/output/${SYN_RUN_NAME}"
SYN_HTML="${SYN_DV_DIR}/${SYN_RUN_NAME}.visual_report.html"
SYN_RAW_VCF="${SYN_DV_DIR}/${SYN_RUN_NAME}.vcf.gz"
SYN_HAP_VCF="${SYN_DIR}/output/ecoli_haploid_final.vcf.gz"
SYN_TRUTH_RAW="${SYN_DIR}/induced/truth.raw.vcf"

# --- Test 2 paths (unified BAM in SRA_OUT_DIR) --------------------------------
SRA_REF="${SRA_IN_DIR}/${SRA_REF_NAME}"
# Prefer the reference copy that the run actually used.
if [[ -n "${RUN_DIR}" && -f "${RUN_DIR}/sra_test/input/${SRA_REF_NAME}" ]]; then
  SRA_REF="${RUN_DIR}/sra_test/input/${SRA_REF_NAME}"
fi
SRA_BAM="${SRA_OUT_DIR}/${SRA_ID}.sorted.bam"
SRA_FLAGSTAT="${SRA_OUT_DIR}/${SRA_ID}.sorted.flagstat.txt"
SRA_FASTP_HTML="${SRA_FASTP_DIR}/fastp.html"
SRA_FASTP_JSON="${SRA_FASTP_DIR}/fastp.json"
SRA_HTML="${SRA_OUT_DIR}/${SRA_ID}_dv.visual_report.html"
SRA_RAW_VCF="${SRA_OUT_DIR}/${SRA_ID}_dv.vcf.gz"
SRA_HAP_VCF="${SRA_OUT_DIR}/${SRA_ID}_dv.haploid.vcf.gz"
SRA_STATS="${SRA_OUT_DIR}/${SRA_ID}_dv.haploid.stats.txt"
SRA_REVIEW_DIR="${SRA_OUT_DIR}/review"
SRA_BCF_VCF="${SRA_OUT_DIR}/${SRA_ID}_bcftools.haploid.vcf.gz"

# --- Report directories -------------------------------------------------------
REP1="${REPORT_DIR}/test1_synthetic"
REP2="${REPORT_DIR}/test2_sra_real"
BENCH_DIR="${REP1}/benchmark_vs_truth"
CMP_DIR="${REP2}/comparison_dv_vs_bcftools"
SUMMARY_FILE="${REPORT_DIR}/summary_metrics_report.txt"
INPUT_CHECKSUMS="${REPORT_DIR}/INPUT_CHECKSUMS.sha256"
MANIFEST="${REPORT_DIR}/MANIFEST.sha256"

mkdir -p "${REP1}" "${REP2}" "${BENCH_DIR}"
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT

MISSING=()

# --- Helper functions ---------------------------------------------------------
copy_file() {
  local src="$1" dest_dir="$2" name="${3:-$(basename "$1")}"
  if [[ ! -f "${src}" ]]; then
    MISSING+=("${src}")
    return 0
  fi
  cp -f "${src}" "${dest_dir}/${name}"
  local ext
  for ext in tbi csi; do
    if [[ -f "${src}.${ext}" ]]; then
      cp -f "${src}.${ext}" "${dest_dir}/${name}.${ext}"
    fi
  done
}

have() {
  local ok=0 f
  for f in "$@"; do
    if [[ ! -f "${f}" ]]; then
      MISSING+=("${f}")
      ok=1
    fi
  done
  return "${ok}"
}

# Split multiallelic sites and left-align indels so that equivalent variants
# from different callers have the same representation.
normalize_vcf() {
  local ref="$1" in_vcf="$2" out_vcf="$3"
  bcftools norm -m -any -f "${ref}" -Oz -o "${out_vcf}" "${in_vcf}"
  tabix -f -p vcf "${out_vcf}"
}

count_records() { bcftools view -H "$@" | wc -l; }

sn_block() {
  awk -F'\t' '$1=="SN"{printf "  %-34s %s\n", $3, $4}' "$1"
}

tstv() { awk -F'\t' '$1=="TSTV"{print $5; exit}' "$1"; }

vaf_stats() {
  bcftools query -f '[%VAF\n]' "$1" | awk '$1!="."' | sort -g | awk '
    {a[NR]=$1}
    END{
      if (NR==0) { print "  (no variants)"; exit }
      med = (NR%2) ? a[(NR+1)/2] : (a[NR/2]+a[NR/2+1])/2
      printf "  n=%d  min=%s  median=%s  max=%s\n", NR, a[1], med, a[NR]
    }'
}

coverage_line() {
  awk -F'\t' 'NR>1{printf "  %s: reads=%s  covered_bases=%s (%.2f%%)  mean_depth=%.1fx  mean_MAPQ=%.1f\n", $1, $4, $5, $6, $7, $9}' "$1"
}

flagstat_val() {
  awk -v k="$2" '{
    line=$0; sub(/^[0-9]+ \+ [0-9]+ /, "", line)
    if (index(line, k " (") == 1) { pct=line; sub(/.*\(/, "", pct); sub(/ :.*/, "", pct); print $1 " (" pct ")"; exit }
  }' "$1"
}

VAR_QFMT='%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t[%GT\t%DP\t%GQ\t%AD\t%VAF]\n'
VAR_HEADER='CHROM\tPOS\tREF\tALT\tQUAL\tFILTER\tGT\tDP\tGQ\tAD\tVAF'

# ==============================================================================
# Test 1 (Synthetic): copy artifacts & compute benchmark metrics
# ==============================================================================
echo ">> Test 1 (Synthetic): ${SYN_DIR}"
copy_file "${SYN_HTML}"    "${REP1}"
copy_file "${SYN_HAP_VCF}" "${REP1}"

SYN_STATS_OUT="${REP1}/ecoli_haploid_final.stats.txt"
SYN_VARS_TSV="${REP1}/ecoli_haploid_final.variants.tsv"
SYN_FLAGSTAT_OUT="${REP1}/${SYN_RUN_NAME}.sorted.flagstat.txt"
SYN_COV_OUT="${REP1}/${SYN_RUN_NAME}.coverage.txt"
SYN_TRUTH_GZ="${REP1}/truth.vcf.gz"
BENCH_TSV="${BENCH_DIR}/benchmark_metrics.tsv"

if have "${SYN_HAP_VCF}" "${SYN_REF}"; then
  bcftools stats -F "${SYN_REF}" "${SYN_HAP_VCF}" > "${SYN_STATS_OUT}"
  { echo -e "${VAR_HEADER}"; bcftools query -f "${VAR_QFMT}" "${SYN_HAP_VCF}"; } > "${SYN_VARS_TSV}"
fi

if have "${SYN_BAM}"; then
  samtools flagstat "${SYN_BAM}" > "${SYN_FLAGSTAT_OUT}"
  samtools coverage "${SYN_BAM}" > "${SYN_COV_OUT}"
fi

if have "${SYN_TRUTH_RAW}"; then
  bcftools sort -T "${TMP_DIR}" -Oz -o "${SYN_TRUTH_GZ}" "${SYN_TRUTH_RAW}" 2>/dev/null
  tabix -f -p vcf "${SYN_TRUTH_GZ}"
fi

if [[ -f "${SYN_HAP_VCF}" && -f "${SYN_TRUTH_GZ}" ]]; then
  bcftools isec -f PASS -c none -p "${TMP_DIR}/isec_syn" "${SYN_HAP_VCF}" "${SYN_TRUTH_GZ}"
  mv -f "${TMP_DIR}/isec_syn/0000.vcf" "${BENCH_DIR}/FP_deepvariant_only.vcf"
  mv -f "${TMP_DIR}/isec_syn/0001.vcf" "${BENCH_DIR}/FN_truth_only.vcf"
  mv -f "${TMP_DIR}/isec_syn/0002.vcf" "${BENCH_DIR}/TP_shared.vcf"
  TP=$(count_records "${BENCH_DIR}/TP_shared.vcf")
  FP=$(count_records "${BENCH_DIR}/FP_deepvariant_only.vcf")
  FN=$(count_records "${BENCH_DIR}/FN_truth_only.vcf")
  awk -v tp="${TP}" -v fp="${FP}" -v fn="${FN}" 'BEGIN{
    p = (tp+fp) ? tp/(tp+fp) : 0
    r = (tp+fn) ? tp/(tp+fn) : 0
    f = (p+r)   ? 2*p*r/(p+r) : 0
    print "TP\tFP\tFN\tPRECISION\tRECALL\tF1"
    printf "%d\t%d\t%d\t%.4f\t%.4f\t%.4f\n", tp, fp, fn, p, r, f
  }' > "${BENCH_TSV}"
fi

# ==============================================================================
# Test 2 (SRA Real): copy artifacts & compute concordance metrics
# ==============================================================================
echo ">> Test 2 (SRA real): ${SRA_OUT_DIR}"
copy_file "${SRA_FASTP_HTML}" "${REP2}" "${SRA_ID}_fastp.html"
copy_file "${SRA_FASTP_JSON}" "${REP2}" "${SRA_ID}_fastp.json"
copy_file "${SRA_FLAGSTAT}"   "${REP2}"
copy_file "${SRA_HTML}"       "${REP2}"
copy_file "${SRA_RAW_VCF}"    "${REP2}"
copy_file "${SRA_HAP_VCF}"    "${REP2}"
copy_file "${SRA_STATS}"      "${REP2}"
copy_file "${SRA_BCF_VCF}"    "${REP2}"
copy_file "${SRA_REVIEW_DIR}/${SRA_ID}_review_sites.tsv" "${REP2}"
copy_file "${SRA_REVIEW_DIR}/${SRA_ID}_review_sites.bed" "${REP2}"
copy_file "${SRA_REVIEW_DIR}/${SRA_ID}_igv_batch.txt"    "${REP2}"

SRA_VARS_TSV="${REP2}/${SRA_ID}_dv.haploid.variants.tsv"
SRA_COV_OUT="${REP2}/${SRA_ID}.coverage.txt"

if have "${SRA_HAP_VCF}"; then
  { echo -e "${VAR_HEADER}"; bcftools query -f "${VAR_QFMT}" "${SRA_HAP_VCF}"; } > "${SRA_VARS_TSV}"
fi
if have "${SRA_BAM}"; then
  samtools coverage "${SRA_BAM}" > "${SRA_COV_OUT}"
fi

if [[ -f "${SRA_BCF_VCF}" && -f "${SRA_HAP_VCF}" ]] && have "${SRA_REF}"; then
  mkdir -p "${CMP_DIR}"
  normalize_vcf "${SRA_REF}" "${SRA_HAP_VCF}" "${TMP_DIR}/deepvariant.norm.vcf.gz"
  normalize_vcf "${SRA_REF}" "${SRA_BCF_VCF}" "${TMP_DIR}/bcftools.norm.vcf.gz"
  bcftools isec -c none -p "${TMP_DIR}/isec_cmp" \
    "${TMP_DIR}/deepvariant.norm.vcf.gz" "${TMP_DIR}/bcftools.norm.vcf.gz"
  mv -f "${TMP_DIR}/isec_cmp/0000.vcf" "${CMP_DIR}/only_deepvariant.vcf"
  mv -f "${TMP_DIR}/isec_cmp/0001.vcf" "${CMP_DIR}/only_bcftools.vcf"
  mv -f "${TMP_DIR}/isec_cmp/0002.vcf" "${CMP_DIR}/shared.vcf"
fi

# ==============================================================================
# Plain-text consolidated metrics summary
# ==============================================================================
{
  echo "=================================================================="
  echo "CONSOLIDATED RESULTS SUMMARY - DEEPVARIANT v${DEEPVARIANT_VERSION} (E. COLI)"
  echo "=================================================================="
  echo "Generated (UTC) : $(date -u '+%Y-%m-%d %H:%M:%S UTC')"
  echo "DeepVariant     : ${DEEPVARIANT_IMAGE}"
  echo "Software        : $(bcftools --version | awk 'NR==1') | $(samtools --version | awk 'NR==1')"

  # ---------------------------- Test 1 ---------------------------------------
  echo ""
  echo "[TEST 1: CONTROLLED SYNTHETIC - ${SYN_REF_ACCESSION} (100 kb), wgsim reads]"
  echo "Seeds           : mutations=--seed ${MUT_SEED}, wgsim=-S ${WGSIM_SEED}, bwa=-K ${BWA_BATCH_BASES}"
  if [[ -f "${SYN_COV_OUT}" ]]; then
    echo "BAM coverage (samtools coverage):"
    coverage_line "${SYN_COV_OUT}"
    echo "  Mapped reads: $(flagstat_val "${SYN_FLAGSTAT_OUT}" mapped)  |  properly paired: $(flagstat_val "${SYN_FLAGSTAT_OUT}" 'properly paired')"
  fi
  if [[ -f "${SYN_RAW_VCF}" ]]; then
    echo "Raw DeepVariant VCF: total=$(count_records "${SYN_RAW_VCF}")  PASS=$(count_records -f PASS "${SYN_RAW_VCF}")  RefCall=$(count_records -f RefCall "${SYN_RAW_VCF}")"
  fi
  if [[ -f "${SYN_STATS_OUT}" ]]; then
    echo "Final haploid VCF (bcftools stats):"
    sn_block "${SYN_STATS_OUT}"
    echo "  Ti/Tv                              $(tstv "${SYN_STATS_OUT}")"
    echo "VAF distribution (final variants):"
    vaf_stats "${SYN_HAP_VCF}"
  fi
  if [[ -f "${SYN_TRUTH_GZ}" ]]; then
    echo "Induced variants (truth): $(count_records "${SYN_TRUTH_GZ}")"
  fi
  if [[ -f "${BENCH_TSV}" ]]; then
    echo "Benchmark vs truth (exact CHROM/POS/REF/ALT match):"
    awk -F'\t' 'NR==2{printf "  TP=%s  FP=%s  FN=%s\n  Precision=%s  Recall=%s  F1=%s\n", $1,$2,$3,$4,$5,$6}' "${BENCH_TSV}"
  fi

  # ---------------------------- Test 2 ---------------------------------------
  echo ""
  echo "[TEST 2: REAL SRA DATA - ${SRA_ID} vs ${SRA_REF_ACCESSION} REL606 (4.63 Mb)]"
  if [[ -f "${SRA_FASTP_JSON}" ]]; then
    echo "Quality control (fastp):"
    jq -r '"  Reads before / after   : \(.summary.before_filtering.total_reads) / \(.summary.after_filtering.total_reads) (\((.summary.after_filtering.total_reads / .summary.before_filtering.total_reads * 10000 | round) / 100)% retained)",
           "  Q30 before / after     : \((.summary.before_filtering.q30_rate*10000|round)/100)% / \((.summary.after_filtering.q30_rate*10000|round)/100)%",
           "  GC content             : \((.summary.after_filtering.gc_content*10000|round)/100)%",
           "  Duplication rate       : \((.duplication.rate*10000|round)/100)%",
           "  Discarded (low Q / N / short): \(.filtering_result.low_quality_reads) / \(.filtering_result.too_many_N_reads) / \(.filtering_result.too_short_reads)"' \
      "${SRA_FASTP_JSON}"
  fi
  if [[ -f "${SRA_COV_OUT}" ]]; then
    echo "BAM coverage (samtools coverage):"
    coverage_line "${SRA_COV_OUT}"
  fi
  if [[ -f "${SRA_FLAGSTAT}" ]]; then
    echo "  Mapped reads: $(flagstat_val "${SRA_FLAGSTAT}" mapped)  |  properly paired: $(flagstat_val "${SRA_FLAGSTAT}" 'properly paired')"
  fi
  if [[ -f "${SRA_RAW_VCF}" ]]; then
    echo "Raw DeepVariant VCF: total=$(count_records "${SRA_RAW_VCF}")  PASS=$(count_records -f PASS "${SRA_RAW_VCF}")  RefCall=$(count_records -f RefCall "${SRA_RAW_VCF}")  NoCall=$(count_records -f NoCall "${SRA_RAW_VCF}")"
    echo "  Heterozygous calls (expected 0 in haploid): $(count_records -g het "${SRA_RAW_VCF}")"
  fi
  if [[ -f "${SRA_HAP_VCF}" ]]; then
    TMP_STATS="${TMP_DIR}/sra_hap.stats"
    bcftools stats -F "${SRA_REF}" "${SRA_HAP_VCF}" > "${TMP_STATS}"
    echo "Filtered haploid VCF (PASS, DP>=${FILTER_MIN_DP}, GQ>=${FILTER_MIN_GQ}) - bcftools stats:"
    sn_block "${TMP_STATS}"
    echo "  Ti/Tv                              $(tstv "${TMP_STATS}")"
    echo "VAF distribution (filtered PASS variants):"
    vaf_stats "${SRA_HAP_VCF}"
  fi
  REVIEW_TSV="${REP2}/${SRA_ID}_review_sites.tsv"
  if [[ -f "${REVIEW_TSV}" ]]; then
    echo "Sites flagged for manual review in IGV:"
    awk -F'\t' 'NR>1{c[$1]++} END{for (k in c) printf "  %-16s %d\n", k, c[k]}' "${REVIEW_TSV}" | sort
  fi

  echo ""
  echo "[DEEPVARIANT VS BCFTOOLS CONCORDANCE (${SRA_ID})]"
  if [[ -d "${CMP_DIR}" ]]; then
    echo "  DeepVariant only : $(count_records "${CMP_DIR}/only_deepvariant.vcf")"
    echo "  bcftools only    : $(count_records "${CMP_DIR}/only_bcftools.vcf")"
    echo "  Shared           : $(count_records "${CMP_DIR}/shared.vcf")"
  else
    echo "  Not available: requires ${SRA_HAP_VCF}, ${SRA_BCF_VCF} and ${SRA_REF}"
  fi

  if (( ${#MISSING[@]} > 0 )); then
    echo ""
    echo "[WARNING] Expected files not found:"
    printf '  - %s\n' "${MISSING[@]}"
  fi
} > "${SUMMARY_FILE}"

# --- Input checksums (preserve inside report alongside output manifest) -------
if [[ -n "${RUN_DIR}" && -f "${RUN_DIR}/checksums_inputs.sha256" ]]; then
  cp -f "${RUN_DIR}/checksums_inputs.sha256" "${INPUT_CHECKSUMS}"
else
  : > "${INPUT_CHECKSUMS}"
  for inp in \
    "${SYN_REF}" \
    "${SYN_DIR}/induced/ecoli_mutant.fasta" \
    "${SYN_DIR}/wgsim/reads_R1.fastq.gz" \
    "${SYN_DIR}/wgsim/reads_R2.fastq.gz" \
    "${SRA_REF}" \
    "${SRA_IN_DIR}/${SRA_ID}_1.fastq.gz" \
    "${SRA_IN_DIR}/${SRA_ID}_2.fastq.gz" \
    "${SRA_FASTP_DIR}/${SRA_ID}_1.clean.fastq.gz" \
    "${SRA_FASTP_DIR}/${SRA_ID}_2.clean.fastq.gz"
  do
    if [[ -f "${inp}" ]]; then
      sha256sum "${inp}" >> "${INPUT_CHECKSUMS}"
    fi
  done
fi

# --- Output manifest (SHA256 of all report artifacts + input checksums) -------
( cd "${REPORT_DIR}" && find . -type f ! -name "$(basename "${MANIFEST}")" -print0 | sort -z | xargs -0 sha256sum ) > "${MANIFEST}"

cat "${SUMMARY_FILE}"
echo ""
echo "Report organized in : ${REPORT_DIR}"
echo "Input checksums     : ${INPUT_CHECKSUMS}"
echo "Output manifest     : ${MANIFEST}"
