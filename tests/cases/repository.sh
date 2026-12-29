# shellcheck shell=bash
# Checks on what the repository versions. Sourced by test_regressions.sh.

# Generated files must not be versioned: running a step rewrites them, which
# leaves the working tree modified and lets stale copies pass for new output.
test_generated_files_are_not_versioned() {
  local path tracked
  for path in \
    synthetic_test/input/ecoli_100kb_ref.fasta \
    synthetic_test/input/ecoli_100kb_ref.fasta.bwt \
    synthetic_test/induced/truth.raw.vcf \
    synthetic_test/wgsim/reads_R1.fastq.gz \
    synthetic_test/output/ecoli_haploid_final.vcf.gz \
    sra_test/input/ecoli_REL606.fasta.sa \
    sra_test/input/SRR2584863_1.fastq.gz \
    sra_test/fastp/SRR2584863_1.clean.fastq.gz \
    sra_test/output/SRR2584863.sorted.bam \
    final_report/summary_metrics_report.txt \
    synthetic_test/scripts/__pycache__/artificialmutation.pyc \
    runs/demo/run_metadata.txt
  do
    git -C "${REPO_DIR}" check-ignore -q --no-index "${path}" \
      || fail "not ignored: ${path}" || return 1
  done

  tracked="$(git -C "${REPO_DIR}" ls-files --cached --ignored --exclude-standard)"
  [[ -z "${tracked}" ]] || fail "tracked although ignored: ${tracked}" || return 1

  # The reference genomes stay, so a clone can start without downloading them.
  for path in synthetic_test/input/NC_000913.3.fasta sra_test/input/ecoli_REL606.fasta; do
    git -C "${REPO_DIR}" ls-files --error-unmatch "${path}" >/dev/null 2>&1 \
      || fail "reference genome not tracked: ${path}" || return 1
    ! git -C "${REPO_DIR}" check-ignore -q --no-index "${path}" \
      || fail "reference genome is ignored: ${path}" || return 1
  done
}
