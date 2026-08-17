#!/usr/bin/env bash
# Call SVs and single breakends from a tumor BAM with GRIDSS2 at default settings.
#
# Runpeng Luo (2026-08-14)
#
# Dependencies:
#   gridss 2.13.2, openjdk, bwa, samtools 1.22.1 (env_gridss2.yaml, env gridss2_env)
#
# Usage:
#   bash run_gridss2.sh <tumor_bam> <reference_fasta> <exclude_list_bed> <out_dir> [threads] [jvmheap]
#           tumor_bam         # coordinate-sorted, indexed SHORT-READ tumor BAM
#           reference_fasta   # reference FASTA with .fai, .dict and a BWA index
#           exclude_list_bed  # ENCODE exclude list BED for the same build
#           out_dir           # output directory, created if absent
#           threads           # optional, default 8 (matches the gridss driver default)
#           jvmheap           # optional, default 30g (matches the gridss driver default)
#
# Inputs
#   tumor_bam: Illumina paired-end alignments; GRIDSS2 does not accept long reads
#   reference_fasta: BWA index (.amb .ann .bwt .pac .sa) must sit beside the FASTA
#   exclude_list_bed: QuickStart recommends the ENCODE exclude lists for human data,
#       ENCFF001TDO.bed for hg19 and ENCFF356LFX.bed for hg38; mirrored in the gridss
#       repo under example/
# Parameters
#   No configuration override is passed, so all calling thresholds are the packaged
#   defaults from gridss.properties. Relevant ones, for the record:
#     variantcalling.minScore 50.0
#     variantcalling.minReads 2
#     variantcalling.minSize 10
#     variantcalling.callBreakends true          single breakends are on by default
#     variantcalling.writeFiltered false
#     maxcoverage 50000
# Outputs:
#   ${out_dir}/gridss.vcf.gz: breakpoint and single-breakend calls, including BPNAMES/BENAMES
#       supporting read names and the records that failed FILTER. Recover the plain default
#       call set at any time with `bcftools view -f PASS`.
#   ${out_dir}/gridss_config.properties: the two overrides used, kept for provenance
#   ${out_dir}/assembly.bam: GRIDSS breakend assembly
#   ${out_dir}/work/: intermediate files
#   ${out_dir}/gridss.log: combined stdout/stderr
#   ${out_dir}/gridss2_MMDDYYYY/: flat copy of every small file worth transferring off the
#       cluster, under 1 MB total, stamped with the collection date. Copied rather than
#       moved: the VCF gates the `-s call` skip and *.tag_metrics gates the preprocess
#       skip, so relocating them would break resume. assembly.bam and *.sv.bam are
#       excluded, they stay put for `-s call`.
# Notes/References:
#   Cameron et al., Genome Biol 2021. doi:10.1186/s13059-021-02423-x
#   GRIDSS2 calls single breakends natively, which is the reason to include it here:
#   junctions with only one resolvable end are reported rather than absorbed.
#   The conda package sets $GRIDSS_JAR, so -j/--jar is not needed.
#   For somatic calling the QuickStart runs the normal and tumor BAMs jointly, normal
#   first, then filters with gridss_somatic_filter; this script is the tumor-only case.
#   If the BAM was aligned with bwa mem, --skipsoftcliprealignment cuts runtime without
#   changing calls.

set -euo pipefail

BAM=$1
REF=$2
EXCLUDE=$3
OUT=$4
THREADS=${5:-8}
JVMHEAP=${6:-30g}

mkdir -p "$OUT/work"

echo "[run_gridss2] bam=$BAM ref=$REF exclude=$EXCLUDE out=$OUT threads=$THREADS jvmheap=$JVMHEAP"

if [[ -f "$OUT/gridss.vcf.gz" ]]; then
    echo "[run_gridss2] $OUT/gridss.vcf.gz exists, skipping gridss"
else
    cat > "$OUT/gridss_config.properties" <<'EOF'
variantcalling.includeSupportingReadNames = true
variantcalling.writeFiltered = true
EOF
    gridss \
        --configuration "$OUT/gridss_config.properties" \
        --reference "$REF" \
        --output "$OUT/gridss.vcf.gz" \
        --assembly "$OUT/assembly.bam" \
        --workingdir "$OUT/work" \
        --blacklist "$EXCLUDE" \
        --threads "$THREADS" \
        --jvmheap "$JVMHEAP" \
        "$BAM" \
        2>&1 | tee "$OUT/gridss.log"
fi

RESULT="$OUT/gridss2_$(date +%m%d%Y)"
mkdir -p "$RESULT"
echo "[run_gridss2] collecting result set -> $RESULT"

shopt -s nullglob
for f in \
    "$OUT"/gridss.vcf.gz "$OUT"/gridss.vcf.gz.tbi "$OUT"/gridss.vcf.gz.idx "$OUT"/gridss.log \
    "$OUT"/gridss_config.properties \
    "$OUT"/work/gridss.full.*.log "$OUT"/work/gridss.timing.*.log \
    "$OUT"/work/*.gridss.working/*.coverage.blacklist.bed \
    "$OUT"/work/*.gridss.working/*_0.bed \
    "$OUT"/work/*.gridss.working/*_metrics \
    "$OUT"/work/*.gridss.working/*.computesamtags.changes.tsv ; do
    [[ -e "$f" ]] && cp -p "$f" "$RESULT/"
done
shopt -u nullglob

echo "[run_gridss2] result set: $(ls -1 "$RESULT" | wc -l | tr -d ' ') files, $(du -sh "$RESULT" | cut -f1)"
echo "[run_gridss2] done -> $OUT/gridss.vcf.gz"
