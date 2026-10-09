#!/usr/bin/env bash
# Call SVs and breakpoints from a tumor BAM with Severus at default settings.
#
# Runpeng Luo (2026-08-14)
#
# Dependencies:
#   severus 1.7, samtools 1.24 (env_severus.yaml, env severus_env)
#
# Usage:
#   bash run_severus.sh <tumor_bam> <vntr_bed> <out_dir> [threads] [phasing_vcf] [control_bam] [pon_tsv]
#           tumor_bam     # coordinate-sorted, indexed long-read tumor BAM
#           vntr_bed      # tandem-repeat BED for the same build
#           out_dir       # output directory, created if absent
#           threads       # optional, default 8
#           phasing_vcf   # optional phased SNP VCF, highly recommended
#           control_bam   # optional matched normal BAM, enables somatic calling
#           pon_tsv       # optional panel of normals, recommended for tumor-only
#
# Inputs
#   tumor_bam: ONT or HiFi alignments, .bai must be present; haplotagged is recommended
#   vntr_bed: "optional but highly recommended" per README; annotations for common
#       references ship in the Severus repo under vntrs/
#   phasing_vcf: "highly recommended"; matching phased VCF for a haplotagged BAM
#   pon_tsv: README tumor-only example uses --PON PoN_1000G_hg38.tsv.gz
# Parameters
#   No calling thresholds are set. Relevant defaults, for the record:
#     --min-support 3            parser maps 0 to 3
#     --min-mapq 10
#     --min-sv-size 50
#     --bp-cluster-size 50
#     --min-reference-flank 10000
#     --max-read-error 0.005
#     --vaf-thr 0.05
# Outputs:
#   ${out_dir}/*.vcf: SV calls; INFO/STRANDS is true breakpoint strandedness
#   ${out_dir}/breakpoints_double.csv: signed adjacencies as +chr1:pos|-chr2:pos,
#       with per-sample and per-haplotype PASS/FAIL, support, spanning_1, spanning_2
#   ${out_dir}/breakpoint_clusters.tsv, breakpoint_clusters_list.tsv: complex-SV clusters
#   ${out_dir}/plots/: interactive breakpoint graphs
#   ${out_dir}/severus.log: combined stdout/stderr
# Notes/References:
#   Keskus et al., Nat Biotechnol 2026. doi:10.1038/s41587-025-02618-8
#   Per the README, without --control-bam only germline variants are called; supply a
#   matched normal to get somatic separation.
#   --single-bp adds hanging breakpoints, i.e. junctions with one end unresolved. It is
#   off by default and is a distinct output class rather than a threshold change; add it
#   deliberately if one-sided breakends are wanted.

set -euo pipefail

BAM=$1
VNTR=$2
OUT=$3
THREADS=${4:-8}
PHASE_VCF=${5:-}
CONTROL_BAM=${6:-}
PON_TSV=${7:-}

mkdir -p "$OUT"

OPT=()
[[ -n "$PHASE_VCF" ]] && OPT+=(--phasing-vcf "$PHASE_VCF")
[[ -n "$CONTROL_BAM" ]] && OPT+=(--control-bam "$CONTROL_BAM")
[[ -n "$PON_TSV" ]] && OPT+=(--PON "$PON_TSV")

echo "[run_severus] bam=$BAM vntr=$VNTR out=$OUT threads=$THREADS phasing=${PHASE_VCF:-none} control=${CONTROL_BAM:-none} pon=${PON_TSV:-none}"

severus \
    --target-bam "$BAM" \
    --vntr-bed "$VNTR" \
    --out-dir "$OUT" \
    --threads "$THREADS" \
    ${OPT[@]+"${OPT[@]}"} \
    2>&1 | tee "$OUT/severus.log"

echo "[run_severus] done -> $OUT/breakpoints_double.csv"
