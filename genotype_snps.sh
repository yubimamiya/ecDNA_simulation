#!/usr/bin/env bash
#
# genotype_snps.sh
# -----------------------------------------------------------------------------
# Call bi-allelic SNPs (het ref/alt + hom-alt) at a set of target positions
# from ONE BAM, using bcftools mpileup | call, per chromosome.
#
# For allele-specific CNA on ecDNA: run this SEPARATELY on the short-read (SR)
# and long-read (LR) BAMs of the same sample -- their error profiles differ, so
# mpileup is tuned per platform (-p). Recommended downstream: use the SR het
# sites as the truth set, then measure allelic depth in the LR at those same
# sites (feed the SR het positions back in as the target dir for the LR run).
#
# Mirrors proj-copy_number_variation/universal-genotyping genotype_snps.smk.
#
# INPUTS
#   -b BAM            coordinate-sorted, indexed BAM (required)
#   -t TARGET_DIR     dir of per-chrom target files: target.<chrom>.pos.gz(.tbi),
#                     2 columns CHROM<TAB>POS, tabix-indexed (required)
#   -f REFERENCE      reference FASTA matching the BAM (required; .fai auto-made)
#   -p PLATFORM       illumina | ont | pacbio-ccs   (default: illumina)
#   -o OUTDIR         output dir (default: ./snps)
#   -j THREADS        threads for mpileup (default: 4)
#       --min-mapq N  (20)   --min-baseq N (20)   --min-dp N (5)
#       --max-depth N (1000) --min-qual N  (30)
#   -h                help
#
# OUTPUT   OUTDIR/<chrom>.vcf.gz (+ .tbi), one per target file, plus a
#          OUTDIR/snp_counts.tsv summary.
#
# EXAMPLE (COLO320-DM monoclonal, hg38)
#   ./genotype_snps.sh -b COLO320-DM_SR.bam  -f hg38.fa -p illumina    \
#       -t human_target_positions -o snps_SR
#   ./genotype_snps.sh -b COLO320-DM_LR.bam  -f hg38.fa -p ont         \
#       -t snps_SR_hetsites          -o snps_LR      # allelic depth at SR hets
# -----------------------------------------------------------------------------
set -euo pipefail

BAM=""; TARGET_DIR=""; REF=""; PLATFORM="illumina"; OUTDIR="./snps"; THREADS=4
MIN_MAPQ=20; MIN_BASEQ=20; MIN_DP=5; MAX_DEPTH=1000; MIN_QUAL=30

while [ $# -gt 0 ]; do
  case "$1" in
    -b) BAM="$2"; shift ;;
    -t) TARGET_DIR="$2"; shift ;;
    -f) REF="$2"; shift ;;
    -p) PLATFORM="$2"; shift ;;
    -o) OUTDIR="$2"; shift ;;
    -j) THREADS="$2"; shift ;;
    --min-mapq)  MIN_MAPQ="$2"; shift ;;
    --min-baseq) MIN_BASEQ="$2"; shift ;;
    --min-dp)    MIN_DP="$2"; shift ;;
    --max-depth) MAX_DEPTH="$2"; shift ;;
    --min-qual)  MIN_QUAL="$2"; shift ;;
    -h|--help) sed -n '2,45p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "Unknown arg: $1" >&2; exit 2 ;;
  esac
  shift
done

[ -z "$BAM" ] || [ -z "$TARGET_DIR" ] || [ -z "$REF" ] && { echo "ERROR: -b BAM, -t TARGET_DIR and -f REFERENCE are required. See -h." >&2; exit 2; }
for f in "$BAM" "$REF" "$TARGET_DIR"; do [ -e "$f" ] || { echo "ERROR: not found: $f" >&2; exit 1; }; done
for t in bcftools samtools tabix; do command -v "$t" >/dev/null 2>&1 || { echo "ERROR: '$t' not found. Try: mamba install -c bioconda bcftools samtools htslib" >&2; exit 1; }; done

# Platform-specific mpileup tuning.
#   illumina    -> standard base-quality model, skip indels
#   ont         -> -X ont      preset (disables BAQ, low min base-qual for noisy reads)
#   pacbio-ccs  -> -X pacbio-ccs preset (HiFi)
case "$PLATFORM" in
  illumina)   PLAT_OPTS=(--skip-indels -Q "$MIN_BASEQ") ;;
  ont)        PLAT_OPTS=(-X ont) ;;
  pacbio-ccs) PLAT_OPTS=(-X pacbio-ccs) ;;
  *) echo "ERROR: -p must be illumina|ont|pacbio-ccs (got '$PLATFORM')" >&2; exit 2 ;;
esac

# Ensure indexes exist.
[ -f "${REF}.fai" ] || { echo ">> indexing reference"; samtools faidx "$REF"; }
{ [ -f "${BAM}.bai" ] || [ -f "${BAM%.bam}.bai" ]; } || { echo ">> indexing BAM"; samtools index -@ "$THREADS" "$BAM"; }

mkdir -p "$OUTDIR"
SUMMARY="${OUTDIR}/snp_counts.tsv"; printf "chrom\ttotal_called\tpassed\n" > "$SUMMARY"
shopt -s nullglob
targets=( "${TARGET_DIR}"/target.*.pos.gz )
[ ${#targets[@]} -gt 0 ] || { echo "ERROR: no target.*.pos.gz files in ${TARGET_DIR}" >&2; exit 1; }

echo ">> genotyping ${BAM##*/} (platform=${PLATFORM}) over ${#targets[@]} chromosomes -> ${OUTDIR}"
for tp in "${targets[@]}"; do
  # chrom from the filename target.<chrom>.pos.gz (avoids a gzip|head pipe that
  # SIGPIPEs under `set -o pipefail` and silently aborts the script).
  base="$(basename "$tp")"; chrom="${base#target.}"; chrom="${chrom%.pos.gz}"
  [ -n "$chrom" ] || { echo "   skip empty target: $tp"; continue; }
  out="${OUTDIR}/${chrom}.vcf.gz"
  echo "   [$chrom]"

  bcftools mpileup "$BAM" \
      -f "$REF" -Ou --threads "$THREADS" \
      -a INFO/AD,AD,DP \
      "${PLAT_OPTS[@]}" \
      -q "$MIN_MAPQ" \
      -d "$MAX_DEPTH" \
      -r "$chrom" \
      -T "$tp" \
    | bcftools call -m -Oz -o "${out%.vcf.gz}.unfiltered.vcf.gz"

  bcftools view "${out%.vcf.gz}.unfiltered.vcf.gz" -v snps -m2 -M2 \
      -i "QUAL>=${MIN_QUAL} && GT=\"alt\" && FMT/DP>=${MIN_DP}" \
      -Oz -o "$out"
  tabix -f -p vcf "$out"

  tot=$(bcftools view -H "${out%.vcf.gz}.unfiltered.vcf.gz" | wc -l | tr -d ' ')
  pass=$(bcftools view -H "$out" | wc -l | tr -d ' ')
  printf "%s\t%s\t%s\n" "$chrom" "$tot" "$pass" >> "$SUMMARY"
  rm -f "${out%.vcf.gz}.unfiltered.vcf.gz"
done

echo ">> done. per-chrom VCFs in ${OUTDIR}; summary:"
column -t "$SUMMARY"
