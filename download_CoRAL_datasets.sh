#!/usr/bin/env bash
#
# download_CoRAL_datasets.sh
# -----------------------------------------------------------------------------
# Download CoRAL (Zhu et al. 2024, Genome Research) validation data from NCBI
# BioProject PRJNA1110283, via the ENA mirror (.fastq.gz, resumable, no
# SRA-toolkit needed). Run on your Linux server.
#
#   Long read  = Oxford Nanopore PromethION  (CoRAL reconstruction input)
#   Short read = Illumina NextSeq 550 WGS     (AA baseline only -- NOT a CoRAL input;
#                                              CoRAL derives CN from the long reads)
#   NOTE: this BioProject is ONT only -- there is NO PacBio HiFi in it.
#
# CoRAL paper headline samples (good published reconstructions):
#   COLO320-DM  MYC ecDNA    -- most complex amplicon; flagship result (slowest, up to ~22h)
#   GBM39(EC)   EGFR ecDNA   -- clean canonical ecDNA; best single TEST CASE (fast)   <- default
#   PC3-DM      MYC ecDNA    -- intermediate complexity
#   *-HSR       (matched chromosomal-integration controls for the above)
#
# USAGE
#   ./download_CoRAL_datasets.sh [OPTIONS] [SAMPLE_OR_ACCESSION ...]
#
#   Positional args = run accessions (SRR…) or case-insensitive sample-name
#   substrings (e.g. GBM39, COLO320-DM, PC3). No args = the default test case.
#
# OPTIONS
#   -l, --list           list all runs (sample/platform/size) and exit
#   -a, --all            select all 12 runs (~500 GB)
#       --long           keep only long-read (ONT) runs from the selection
#       --short          keep only short-read (Illumina) runs from the selection
#   -o, --outdir DIR     output dir (default: ./datasets/CoRAL)
#   -y, --yes            skip the confirmation prompt
#   -h, --help           this help
#
# EXAMPLES
#   ./download_CoRAL_datasets.sh --list                 # see everything available
#   ./download_CoRAL_datasets.sh                        # default: GBM39 ecDNA long-read (~40 GB)
#   ./download_CoRAL_datasets.sh GBM39 --long           # all GBM39 long-read runs
#   ./download_CoRAL_datasets.sh COLO320-DM --long -y   # flagship MYC ecDNA, no prompt
#   ./download_CoRAL_datasets.sh SRR28996236            # one specific run
# -----------------------------------------------------------------------------
set -euo pipefail

PROJECT="PRJNA1110283"
ENA_API="https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS="run_accession,library_name,instrument_platform,library_strategy,read_count,fastq_bytes,fastq_ftp"

# Default single test case: GBM39 EGFR ecDNA, long-read. Using the F4 subclone
# run (~42 GB) rather than the deeper GBM39EC_LR (~80 GB) so the test is lighter.
DEFAULT_RUN="SRR28996233"   # GBM39EC-F4_LR

OUTDIR="${OUTDIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/datasets/CoRAL}"
DO_LIST=false; DO_ALL=false; ONLY_LONG=false; ONLY_SHORT=false; ASSUME_YES=false
PATTERNS=()

while [ $# -gt 0 ]; do
  case "$1" in
    -l|--list) DO_LIST=true ;;
    -a|--all)  DO_ALL=true ;;
    --long)    ONLY_LONG=true ;;
    --short)   ONLY_SHORT=true ;;
    -o|--outdir) OUTDIR="$2"; shift ;;
    -y|--yes)  ASSUME_YES=true ;;
    -h|--help) sed -n '2,45p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    -*) echo "Unknown option: $1" >&2; exit 2 ;;
    *)  PATTERNS+=("$1") ;;
  esac
  shift
done

command -v curl >/dev/null 2>&1 || { echo "ERROR: curl required." >&2; exit 1; }
DL=curl; command -v wget >/dev/null 2>&1 && DL=wget

echo ">> Fetching run metadata for ${PROJECT} from ENA ..." >&2
META="$(curl -fsSL "${ENA_API}?accession=${PROJECT}&result=read_run&fields=${FIELDS}&format=tsv" | awk 'NR>1')"

# --list : show everything and exit.
if [ "${DO_LIST}" = true ]; then
  printf "%-13s %-9s %-5s %-26s %s\n" "RUN" "PLATFORM" "STRAT" "LIBRARY" "SIZE(gz)"
  while IFS=$'\t' read -r run lib plat strat rc bytes ftp; do
    sz=$(echo "${bytes:-0}" | tr ';' '+' | bc 2>/dev/null || echo 0)
    printf "%-13s %-9s %-5s %-26s %.1f GB\n" "$run" "${plat:0:9}" "${strat:0:5}" "${lib:0:26}" "$(echo "scale=1;$sz/1000000000"|bc)"
  done <<< "${META}" | sort -k2
  exit 0
fi

# Build selection.
if [ "${DO_ALL}" = true ]; then
  SELECTED="${META}"
elif [ ${#PATTERNS[@]} -gt 0 ]; then
  pat="$(printf '%s\n' "${PATTERNS[@]}" | paste -sd'|' -)"
  SELECTED="$(echo "${META}" | grep -iE "${pat}" || true)"
else
  echo ">> No samples given; using default test case ${DEFAULT_RUN} (GBM39 EGFR ecDNA, long-read)." >&2
  SELECTED="$(echo "${META}" | grep -E "^${DEFAULT_RUN}\b" || true)"
fi

# Platform filters.
[ "${ONLY_LONG}"  = true ] && SELECTED="$(echo "${SELECTED}" | grep -i "OXFORD_NANOPORE" || true)"
[ "${ONLY_SHORT}" = true ] && SELECTED="$(echo "${SELECTED}" | grep -i "ILLUMINA" || true)"
[ -z "${SELECTED}" ] && { echo "ERROR: no runs matched. Try --list." >&2; exit 1; }

# Preview + total.
echo ""
printf "%-13s %-9s %-5s %-26s %s\n" "RUN" "PLATFORM" "STRAT" "LIBRARY" "SIZE(gz)"
total=0
while IFS=$'\t' read -r run lib plat strat rc bytes ftp; do
  sz=$(echo "${bytes:-0}" | tr ';' '+' | bc 2>/dev/null || echo 0); total=$((total+sz))
  printf "%-13s %-9s %-5s %-26s %.1f GB\n" "$run" "${plat:0:9}" "${strat:0:5}" "${lib:0:26}" "$(echo "scale=1;$sz/1000000000"|bc)"
done <<< "${SELECTED}"
printf ">> TOTAL: %.1f GB into %s\n" "$(echo "scale=1;$total/1000000000"|bc)" "${OUTDIR}"

if [ "${ASSUME_YES}" != true ]; then
  read -r -p ">> Proceed with download? [y/N] " ans
  case "$ans" in y|Y|yes) ;; *) echo "Aborted."; exit 0 ;; esac
fi

mkdir -p "${OUTDIR}"
while IFS=$'\t' read -r run lib plat strat rc bytes ftp; do
  dest="${OUTDIR}/${lib:-$run}"; mkdir -p "${dest}"
  echo ""; echo ">> [${run}] ${lib} (${plat}) -> ${dest}"
  [ -z "${ftp}" ] && { echo "   !! no ENA fastq link; fallback: prefetch ${run} && fasterq-dump --split-files ${run}"; continue; }
  IFS=';' read -ra urls <<< "${ftp}"
  for u in "${urls[@]}"; do
    url="https://${u}"
    if [ "$DL" = wget ]; then wget -c -q --show-progress -P "${dest}" "${url}"
    else curl -fL -C - -o "${dest}/$(basename "$u")" "${url}"; fi
  done
done <<< "${SELECTED}"

echo ""
echo ">> Done. Files in ${OUTDIR}"
echo ">> Next: align LR (scripts/align_nanopore_reads.sh or minimap2 -ax map-ont) -> sorted BAM;"
echo ">>       call CN from that LR BAM (scripts/call_cnvs.sh) -> CoRAL --cn-seg input."
