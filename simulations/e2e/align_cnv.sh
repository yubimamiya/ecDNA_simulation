#!/usr/bin/env bash
# Align one case's simulated long reads and call copy number (bench_IW_intpsi end-to-end work, 2026-11-15).
#
#   e2e/align_cnv.sh READS_DIR [THREADS]
#
# READS_DIR is an emit_reads.py output (tumor.fastq.gz, normal.fastq.gz, footprint.bed, manifest.json).
# Writes into READS_DIR:
#   tumor.bam(.bai), normal.bam(.bai)   minimap2 -ax map-ont against the whole GRCh38 no-alt set, sorted
#                                        (copied back as soon as both exist; a rerun skips alignment)
#   cnvkit/tumor.cns, tumor.cnr          CNVkit, the matched normal as reference, bins over footprint.bed;
#                                        tumor.cns is CoRAL's --cn-seg; cnvkit/batch.log is kept even on failure
#   align_cnv.json                       versions, timings
# Work happens in $TMPDIR (node-local /tmp under Slurm). The FASTQs are deleted once both BAMs are
# in place (the BAMs keep every read, unmapped ones included).
set -euo pipefail
READS=$(readlink -f "$1"); THREADS=${2:-8}
ENV=${E2E_ALIGN_ENV:-/n/fs/yubi-iw/conda/envs/e2e-align}
REF=${E2E_REF:-/n/fs/yubi-iw/ref/GRCh38_no_alt.fa}
MMI=${E2E_MMI:-/n/fs/yubi-iw/ref/GRCh38_no_alt.map-ont.mmi}
CNVKIT=${E2E_CNVKIT_ENV:-/n/fs/yubi-iw/conda/envs/e2e-cnvkit}/bin/cnvkit.py  # own env: e2e-align resolved cnvkit 0.9.8, broken on pandas 2
export PATH=$ENV/bin:$PATH
[ -f "$READS/manifest.json" ] || { echo "$READS: no manifest.json (emit_reads not finished)"; exit 1; }
[ -f "$READS/align_cnv.json" ] && { echo "$READS: done already"; exit 0; }
WORK=$(mktemp -d "${TMPDIR:-/tmp}/e2e_align.XXXXXX"); trap 'rm -rf "$WORK"' EXIT
t0=$(date +%s)
if [ ! -f "$READS/normal.bam.bai" ] || [ ! -f "$READS/tumor.bam.bai" ]; then
  for s in tumor normal; do
    minimap2 -ax map-ont -t "$THREADS" "$MMI" "$READS/$s.fastq.gz" 2> "$WORK/$s.minimap2.log" \
      | samtools sort -@ 4 -m 2G -o "$WORK/$s.bam" -
    samtools index "$WORK/$s.bam"
  done
  for s in tumor normal; do cp "$WORK/$s.bam" "$WORK/$s.bam.bai" "$WORK/$s.minimap2.log" "$READS/"; done
  rm -f "$READS/tumor.fastq.gz" "$READS/normal.fastq.gz"
fi
t1=$(date +%s)
mkdir -p "$WORK/cnvkit" "$READS/cnvkit"
set +e
( cd "$WORK/cnvkit" && "$CNVKIT" batch "$READS/tumor.bam" --normal "$READS/normal.bam" -m wgs \
    --targets "$READS/footprint.bed" --target-avg-size 10000 --fasta "$REF" \
    --output-reference ref.cnn --output-dir . -p "$THREADS" > batch.log 2>&1 )
rc=$?
set -e
cp "$WORK/cnvkit/batch.log" "$READS/cnvkit/"
[ $rc -eq 0 ] || { echo "$READS: CNVkit failed (cnvkit/batch.log)"; exit 1; }
t2=$(date +%s)
cp "$WORK"/cnvkit/tumor.cns "$WORK"/cnvkit/tumor.cnr "$READS/cnvkit/"
cat > "$READS/align_cnv.json" <<EOF
{"minimap2": "$(minimap2 --version)", "samtools": "$(samtools --version | head -1)",
 "cnvkit": "$("$CNVKIT" version 2>/dev/null)", "reference": "$REF",
 "align_s": $((t1 - t0)), "cnvkit_s": $((t2 - t1)), "threads": $THREADS}
EOF
echo "$READS: aligned and CNVkit done"
