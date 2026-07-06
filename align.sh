#!/usr/bin/env bash
#
# align.sh
# -----------------------------------------------------------------------------
# Align FASTQ -> coordinate-sorted, indexed BAM. Short reads with bwa mem,
# long reads with minimap2. Adds a read group (needed downstream by genotyping).
#
# USAGE
#   ./align.sh -p PLATFORM -f REF.fa -o OUT.bam [-s SAMPLE] [-t THREADS] FASTQ...
#     illumina : FASTQ = R1.fastq.gz R2.fastq.gz   (paired)
#     ont      : FASTQ = one or more long-read fastq.gz
#     pacbio   : FASTQ = one or more HiFi fastq.gz
#
# OPTIONS
#   -p PLATFORM   illumina | ont | pacbio          (required)
#   -f REF        reference FASTA, chr-prefixed     (required; .fai/bwa index auto-built)
#   -o OUT.bam    output sorted BAM                 (required)
#   -s SAMPLE     read-group sample (SM) tag        (default: OUT basename)
#   -t THREADS    threads                            (default: 8)
#   -h            help
#
# EXAMPLES
#   ./align.sh -p illumina -f hg38.fa -o COLO320_SR.bam \
#       datasets/CoRAL/COLO320-DM_monoclonal_SR/*_1.fastq.gz \
#       datasets/CoRAL/COLO320-DM_monoclonal_SR/*_2.fastq.gz
#   ./align.sh -p ont -f hg38.fa -o COLO320_LR.bam \
#       datasets/CoRAL/COLO320-DM_monoclonal_LR/*_1.fastq.gz
# -----------------------------------------------------------------------------
set -euo pipefail

PLATFORM=""; REF=""; OUT=""; SAMPLE=""; THREADS=8
while [ $# -gt 0 ]; do
  case "$1" in
    -p) PLATFORM="$2"; shift ;;
    -f) REF="$2"; shift ;;
    -o) OUT="$2"; shift ;;
    -s) SAMPLE="$2"; shift ;;
    -t) THREADS="$2"; shift ;;
    -h|--help) sed -n '2,29p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    -*) echo "Unknown option: $1" >&2; exit 2 ;;
    *)  break ;;
  esac
  shift
done
FASTQS=("$@")

[ -z "$PLATFORM" ] || [ -z "$REF" ] || [ -z "$OUT" ] && { echo "ERROR: -p, -f and -o are required, plus FASTQ args. See -h." >&2; exit 2; }
[ ${#FASTQS[@]} -ge 1 ] || { echo "ERROR: no FASTQ files given." >&2; exit 2; }
[ -e "$REF" ] || { echo "ERROR: reference not found: $REF" >&2; exit 1; }
for t in samtools; do command -v "$t" >/dev/null 2>&1 || { echo "ERROR: '$t' not found (conda activate amplicon-prelim)" >&2; exit 1; }; done
[ -z "$SAMPLE" ] && SAMPLE="$(basename "${OUT%.bam}")"
RG="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:${PLATFORM}"

# reference index
[ -f "${REF}.fai" ] || { echo ">> samtools faidx $REF"; samtools faidx "$REF"; }

echo ">> aligning ${#FASTQS[@]} FASTQ(s) [$PLATFORM] -> $OUT  (SM=$SAMPLE, threads=$THREADS)"
case "$PLATFORM" in
  illumina)
    command -v bwa >/dev/null 2>&1 || { echo "ERROR: bwa not found" >&2; exit 1; }
    [ ${#FASTQS[@]} -eq 2 ] || { echo "ERROR: illumina needs exactly 2 FASTQs (R1 R2), got ${#FASTQS[@]}." >&2; exit 2; }
    [ -f "${REF}.bwt" ] || { echo ">> bwa index $REF (one-time, slow)"; bwa index "$REF"; }
    bwa mem -t "$THREADS" -R "$RG" "$REF" "${FASTQS[@]}" \
      | samtools sort -@ "$THREADS" -o "$OUT" -
    ;;
  ont|pacbio)
    command -v minimap2 >/dev/null 2>&1 || { echo "ERROR: minimap2 not found" >&2; exit 1; }
    preset=$([ "$PLATFORM" = ont ] && echo map-ont || echo map-hifi)
    minimap2 -t "$THREADS" -ax "$preset" -R "$RG" "$REF" "${FASTQS[@]}" \
      | samtools sort -@ "$THREADS" -o "$OUT" -
    ;;
  *) echo "ERROR: -p must be illumina|ont|pacbio (got '$PLATFORM')" >&2; exit 2 ;;
esac

samtools index -@ "$THREADS" "$OUT"
echo ">> done: $OUT (+ .bai)"
samtools flagstat "$OUT" | sed 's/^/   /'
