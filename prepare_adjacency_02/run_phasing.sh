#!/usr/bin/env bash
# Phase and haplotag a tumor-only long-read BAM with LongPhase-TO, for input to Severus.
#
# Runpeng Luo (2026-08-14)
#
# Dependencies:
#   longphase-to 1.0.0, samtools 1.24 (env_phasing.yaml, env phasing_env)
#   longphase-to is NOT on bioconda and must be built or pulled separately; see Notes.
#   Binary is located via $LONGPHASE_TO, defaulting to `longphase-to` on PATH.
#
# Usage:
#   bash run_phasing.sh <tumor_bam> <reference_fasta> <somatic_snv_vcf> <caller> <out_dir> [pon_dir] [threads]
#           tumor_bam         # coordinate-sorted, indexed ONT tumor BAM
#           reference_fasta   # indexed reference FASTA matching the BAM
#           somatic_snv_vcf   # tumor-only SNV calls from ClairS-TO or DeepSomatic
#           caller            # clairs_to_ss | clairs_to_ssrs | deepsomatic_to
#           out_dir           # output directory, created if absent
#           pon_dir           # optional dir holding the four ClairS-TO PoN VCFs
#           threads           # optional, default 8
#
# Inputs
#   tumor_bam: ONT only; LongPhase-TO v1.0.0 states "supports ONT data only"
#   somatic_snv_vcf: must come from the caller named in <caller>; the flag tells
#       LongPhase-TO how to interpret the FILTER/INFO fields
#   pon_dir: expects the four files listed in the LongPhase-TO README,
#       1000g-pon.sites.vcf.gz, CoLoRSdb.GRCh38.v1.1.0.deepvariant.glnexus.af-ge-0.001.vcf.gz,
#       dbsnp.b138.non-somatic.sites.vcf.gz, gnomad.r2.1.af-ge-0.001.sites.vcf.gz
# Parameters
#   phase runs at defaults; --caller is required, PoN files are README-recommended.
#   haplotag uses --tagSupplementary -q 10, the values the Severus README specifies for
#   longphase haplotagging. Supplementary alignments must be tagged because SV-supporting
#   reads are split; Severus reads them when given --use-supplementary-tag.
# Outputs:
#   ${out_dir}/phased.vcf: phased SNV VCF, pass to Severus as phasing_vcf
#   ${out_dir}/haplotagged.bam(.bai): HP/PS-tagged BAM, pass to Severus as tumor_bam
#   ${out_dir}/phasing.log: combined stdout/stderr
# Notes/References:
#   LongPhase-TO: https://github.com/CCU-Bioinformatics-Lab/longphase-to
#   Mainline LongPhase has no tumor-only mode; its README routes tumor-only somatic
#   phasing to longphase-to and tumor/normal pairs to longphase-s.
#   Install: the binary asset linked in the LongPhase-TO README 404s (the v1.0.0 release
#   carries no assets), so build from source instead:
#     git clone https://github.com/CCU-Bioinformatics-Lab/longphase-to.git
#     cd longphase-to && autoreconf -i && ./configure && make -j4
#   htslib and jemalloc are vendored, so no submodule init is needed. A Dockerfile is
#   also present in the repo.
#   Upstream SNV calling is a separate containerised step, e.g. ClairS-TO:
#     docker run hkubal/clairs-to:v0.3.0 /opt/bin/run_clairs_to \
#       --tumor_bam_fn tumor.bam --ref_fn ref.fa --threads 64 \
#       --platform ont_r10_dorado_sup_5khz_ssrs --output_dir out
#   PoN downloads: http://www.bio8.cs.hku.hk/clairs-to/databases/
#   Optional: `phase` also accepts --sv-file for SNP/SV co-phasing, and documents that
#   the SV VCF must come from Sniffles2 run with --output-rnames, which run_sniffles.sh
#   already sets.

set -euo pipefail

BAM=$1
REF=$2
SNV_VCF=$3
CALLER=$4
OUT=$5
PON_DIR=${6:-}
THREADS=${7:-8}

LONGPHASE_TO=${LONGPHASE_TO:-longphase-to}

mkdir -p "$OUT"

PON_OPT=()
if [[ -n "$PON_DIR" ]]; then
    PON_OPT+=(--pon-file "$PON_DIR/1000g-pon.sites.vcf.gz,$PON_DIR/CoLoRSdb.GRCh38.v1.1.0.deepvariant.glnexus.af-ge-0.001.vcf.gz")
    PON_OPT+=(--strict-pon-file "$PON_DIR/dbsnp.b138.non-somatic.sites.vcf.gz,$PON_DIR/gnomad.r2.1.af-ge-0.001.sites.vcf.gz")
fi

echo "[run_phasing] bam=$BAM ref=$REF snv=$SNV_VCF caller=$CALLER out=$OUT pon=${PON_DIR:-none} threads=$THREADS"

echo "[run_phasing] step 1/2 phase"
"$LONGPHASE_TO" phase \
    --snp-file "$SNV_VCF" \
    --bam-file "$BAM" \
    --reference "$REF" \
    --caller "$CALLER" \
    --threads "$THREADS" \
    --out-prefix "$OUT/phased" \
    ${PON_OPT[@]+"${PON_OPT[@]}"} \
    2>&1 | tee "$OUT/phasing.log"

echo "[run_phasing] step 2/2 haplotag"
"$LONGPHASE_TO" haplotag \
    --reference "$REF" \
    --snp-file "$OUT/phased.vcf" \
    --bam-file "$BAM" \
    --threads "$THREADS" \
    --tagSupplementary \
    --qualityThreshold 10 \
    --out-prefix "$OUT/haplotagged" \
    2>&1 | tee -a "$OUT/phasing.log"

samtools index -@ "$THREADS" "$OUT/haplotagged.bam"

echo "[run_phasing] done -> $OUT/haplotagged.bam + $OUT/phased.vcf"
