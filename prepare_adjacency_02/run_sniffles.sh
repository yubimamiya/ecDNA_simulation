#!/usr/bin/env bash
# Call SVs and breakends from a tumor BAM with Sniffles2 at default settings.
#
# Runpeng Luo (2026-08-14)
#
# Dependencies:
#   sniffles 2.8.0, samtools 1.24 (env_sniffles.yaml, env sniffles_env)
#
# Usage:
#   bash run_sniffles.sh <tumor_bam> <reference_fasta> <tandem_repeat_bed> <out_dir> [threads]
#           tumor_bam           # coordinate-sorted, indexed long-read tumor BAM
#           reference_fasta     # indexed reference FASTA matching the BAM
#           tandem_repeat_bed   # TRF tandem-repeat annotation BED for the same build
#           out_dir             # output directory, created if absent
#           threads             # optional, default 8
#
# Inputs
#   tumor_bam: ONT or HiFi alignments, .bai must be present
#   reference_fasta: README-recommended, required for DEL/INS sequence output
#   tandem_repeat_bed: README-recommended, suppresses repeat-driven fragmentation
# Parameters
#   No calling thresholds are set. Relevant defaults, for the record:
#     --mapq 20                  alignments below this MAPQ are ignored
#     --min-alignment-length 1000
#     --minsupport 3
#     --minsvlen ~50             tilde allows smaller if strongly supported
#     --cluster-merge-bnd 1000
#   --allow-overwrite and --output-rnames are output options, not filters.
# Outputs:
#   ${out_dir}/sniffles.vcf: SV calls; INFO/SUPPORT, STDEV_POS, RNAMES
#   ${out_dir}/sniffles.snf: candidate store for later multi-sample merging
#   ${out_dir}/sniffles.log: combined stdout/stderr
# Notes/References:
#   Smolka et al., Nat Biotechnol 2024. doi:10.1038/s41587-023-02024-y
#   INFO/STRAND is the strand balance of supporting reads, NOT junction orientation.
#   Breakend orientation is only in the VCF 4.2 bracket notation of the ALT column.
#   This runs germline mode, which applies no SV-size ceiling. The README documents
#   --mosaic for somatic/subclonal SVs, but mosaic mode discards non-BND calls longer
#   than --max-svlen-mosaic (default 50 kb) with FILTER=SVLEN_MAX_MOSAIC
#   (postprocessing.py:519). BND records are exempt. If subclonal sensitivity is
#   wanted, run --mosaic as a second pass rather than replacing this one.

set -euo pipefail

BAM=$1
REF=$2
TRF=$3
OUT=$4
THREADS=${5:-8}

mkdir -p "$OUT"

echo "[run_sniffles] bam=$BAM ref=$REF trf=$TRF out=$OUT threads=$THREADS"

sniffles \
    --input "$BAM" \
    --reference "$REF" \
    --tandem-repeats "$TRF" \
    --vcf "$OUT/sniffles.vcf" \
    --snf "$OUT/sniffles.snf" \
    --threads "$THREADS" \
    --allow-overwrite \
    --output-rnames \
    2>&1 | tee "$OUT/sniffles.log"

echo "[run_sniffles] done -> $OUT/sniffles.vcf"
