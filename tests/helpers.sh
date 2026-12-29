# shellcheck shell=bash
# Helpers shared by the regression tests. Sourced by test_regressions.sh, which
# defines REPO_DIR and gives every test its own empty WORK_DIR.

fail() {
  echo "    $*" >&2
  return 1
}

# run_all.sh only needs `docker --version` before the DeepVariant steps. The
# curl stub always fails, so a test can never reach the network.
create_command_stubs() {
  mkdir -p "${WORK_DIR}/bin"
  printf '#!/bin/sh\necho "Docker stub"\n' > "${WORK_DIR}/bin/docker"
  printf '#!/bin/sh\necho "curl stub: network is disabled" >&2\nexit 1\n' \
    > "${WORK_DIR}/bin/curl"
  chmod +x "${WORK_DIR}/bin/docker" "${WORK_DIR}/bin/curl"
}

# A docker stub that stands in for DeepVariant: it calls variants with bcftools
# on the mounted inputs and writes them the way DeepVariant does (diploid
# genotypes, GQ, VAF, PL), plus one RefCall site.
create_deepvariant_stub() {
  create_command_stubs
  cat > "${WORK_DIR}/bin/docker" <<'EOF'
#!/bin/bash
set -euo pipefail
case "$1" in
  run) ;;
  image) echo "sha256:stub [stub]"; exit 0 ;;
  *) echo "Docker stub"; exit 0 ;;
esac
declare -A host
while [[ $# -gt 0 ]]; do
  case "$1" in
    -v) IFS=: read -r source target _ <<<"$2"; host["${target}"]="${source}"; shift ;;
    --ref=*)        ref="${1#*=}" ;;
    --reads=*)      reads="${1#*=}" ;;
    --output_vcf=*) vcf="${1#*=}" ;;
  esac
  shift
done
out="${host[/output]}/${vcf#/output/}"
fields='%CHROM\t%POS\t.\t%REF\t%ALT\t[%AD{0}\t%AD{1}]\n'
{
  printf '##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description="pass">\n'
  printf '##FILTER=<ID=RefCall,Description="reference">\n'
  awk '{printf "##contig=<ID=%s,length=%s>\n", $1, $2}' "${host[${ref}.fai]}"
  printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
  printf '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
  printf '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
  printf '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
  printf '##FORMAT=<ID=VAF,Number=A,Type=Float,Description="VAF">\n'
  printf '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">\n'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
  awk '{printf "%s\t5\t.\tN\tA\t1\tRefCall\t.\tGT:GQ:DP:AD:VAF:PL\t0/0:30:20:10,10:0.5:0,30,40\n", $1}' \
    "${host[${ref}.fai]}"
  bcftools mpileup -Ou -f "${host[${ref}]}" -a FORMAT/AD "${host[${reads}]}" 2>/dev/null \
    | bcftools call -mv --ploidy 1 -Ou \
    | bcftools query -f "${fields}" \
    | awk 'BEGIN{FS=OFS="\t"} {dp=$6+$7; print $1,$2,$3,$4,$5,50,"PASS",".","GT:GQ:DP:AD:VAF:PL",
        "1/1:50:" dp ":" $6 "," $7 ":" $7/dp ":50,60,0"}'
} | bcftools view -Oz -o "${out}"
bcftools index -t "${out}"
touch "${out%.vcf.gz}.visual_report.html"
EOF
}
