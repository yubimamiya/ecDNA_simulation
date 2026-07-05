#!/usr/bin/env bash
#
# download_AmpliconArchitect_datasets.sh
# -----------------------------------------------------------------------------
# Download AmpliconArchitect (Deshpande et al. 2019, Nat Commun) inputs from the
# ENA mirror (.fastq.gz, resumable, no SRA-toolkit). AA is a SHORT-READ tool.
# Run on your Linux server.
#
# Paper datasets:
#   SRR4009231       official validation sample (GBM39, short-read WGS, ~0.9 GB)  <- default
#   PRJNA338012      pan-cancer WGS, 117 samples (many TB -- select specific runs)
#   PRJNA506071      GBM39 glioblastoma PDX WGS/RNA-seq (42 runs)
#   TCGA (GDC/dbGaP) SNP6 CNV arrays -- CONTROLLED ACCESS, not scriptable
#
# USAGE
#   ./download_AmpliconArchitect_datasets.sh [OPTIONS] [ACCESSION ...]
#   Positional args = run accessions (SRR…). No args = default test sample.
#
# OPTIONS
#   -p, --project ACC    list+select all runs in a BioProject (e.g. PRJNA506071)
#   -l, --list           with --project: list its runs and exit
#   -r, --ref-repo GENOME  also download the AA reference data_repo needed to RUN AA.
#                          GENOME = GRCh38 | hg19 | GRCh37 | mm10 | GRCh38_viral
#                          (~1.1 GB; append _indexed e.g. GRCh38_indexed for ~4.3 GB)
#   -o, --outdir DIR     output dir (default: ./datasets/AmpliconArchitect)
#   -y, --yes            skip the confirmation prompt
#   -h, --help           this help
#
# EXAMPLES
#   ./download_AmpliconArchitect_datasets.sh                       # test sample only
#   ./download_AmpliconArchitect_datasets.sh -r GRCh38            # test sample + data_repo
#   ./download_AmpliconArchitect_datasets.sh -p PRJNA506071 -l    # list a cohort
#   ./download_AmpliconArchitect_datasets.sh SRR4009231 SRR...    # specific runs
# -----------------------------------------------------------------------------
set -euo pipefail

ENA_API="https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS="run_accession,library_name,instrument_platform,library_strategy,fastq_bytes,fastq_ftp"
REF_HOST="https://refs.ampliconrepository.org/data/module_support_files/AmpliconArchitect"
DEFAULT_RUN="SRR4009231"

OUTDIR="${OUTDIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/datasets/AmpliconArchitect}"
PROJECT=""; REF_REPO=""; DO_LIST=false; ASSUME_YES=false; RUNS=()

while [ $# -gt 0 ]; do
  case "$1" in
    -p|--project)  PROJECT="$2"; shift ;;
    -l|--list)     DO_LIST=true ;;
    -r|--ref-repo) REF_REPO="$2"; shift ;;
    -o|--outdir)   OUTDIR="$2"; shift ;;
    -y|--yes)      ASSUME_YES=true ;;
    -h|--help)     sed -n '2,40p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    -*) echo "Unknown option: $1" >&2; exit 2 ;;
    *)  RUNS+=("$1") ;;
  esac
  shift
done

command -v curl >/dev/null 2>&1 || { echo "ERROR: curl required." >&2; exit 1; }
DL=curl; command -v wget >/dev/null 2>&1 && DL=wget

# -------- reference data_repo --------
if [ -n "${REF_REPO}" ]; then
  mkdir -p "${OUTDIR}/data_repo"
  url="${REF_HOST}/${REF_REPO}.tar.gz"
  echo ">> Downloading AA data_repo: ${REF_REPO} (~1.1 GB) -> ${OUTDIR}/data_repo"
  if [ "$DL" = wget ]; then wget -c -P "${OUTDIR}/data_repo" "${url}"
  else curl -fL -C - -o "${OUTDIR}/data_repo/${REF_REPO}.tar.gz" "${url}"; fi
  tar -xzf "${OUTDIR}/data_repo/${REF_REPO}.tar.gz" -C "${OUTDIR}/data_repo"
  echo ">> Set:  export AA_DATA_REPO=${OUTDIR}/data_repo"
fi

# -------- metadata --------
if [ -n "${PROJECT}" ]; then
  echo ">> Fetching runs for ${PROJECT} from ENA ..." >&2
  META="$(curl -fsSL "${ENA_API}?accession=${PROJECT}&result=read_run&fields=${FIELDS}&format=tsv" | awk 'NR>1')"
  if [ "${DO_LIST}" = true ]; then
    printf "%-13s %-9s %-5s %-26s %s\n" "RUN" "PLATFORM" "STRAT" "LIBRARY" "SIZE(gz)"
    while IFS=$'\t' read -r run lib plat strat bytes ftp; do
      sz=$(echo "${bytes:-0}" | tr ';' '+' | bc 2>/dev/null || echo 0)
      printf "%-13s %-9s %-5s %-26s %.1f GB\n" "$run" "${plat:0:9}" "${strat:0:5}" "${lib:0:26}" "$(echo "scale=1;$sz/1000000000"|bc)"
    done <<< "${META}"
    exit 0
  fi
  SELECTED="${META}"
else
  # default or explicit run accessions
  [ ${#RUNS[@]} -eq 0 ] && { RUNS=("${DEFAULT_RUN}"); echo ">> No runs given; using default test sample ${DEFAULT_RUN} (GBM39)." >&2; }
  SELECTED=""
  for r in "${RUNS[@]}"; do
    row="$(curl -fsSL "${ENA_API}?accession=${r}&result=read_run&fields=${FIELDS}&format=tsv" | awk 'NR>1')"
    SELECTED="${SELECTED}${row}"$'\n'
  done
  SELECTED="$(echo "${SELECTED}" | sed '/^$/d')"
fi
[ -z "${SELECTED:-}" ] && { [ -n "${REF_REPO}" ] && exit 0; echo "ERROR: no runs found." >&2; exit 1; }

# Preview + total.
echo ""
printf "%-13s %-9s %-5s %-26s %s\n" "RUN" "PLATFORM" "STRAT" "LIBRARY" "SIZE(gz)"
total=0
while IFS=$'\t' read -r run lib plat strat bytes ftp; do
  sz=$(echo "${bytes:-0}" | tr ';' '+' | bc 2>/dev/null || echo 0); total=$((total+sz))
  printf "%-13s %-9s %-5s %-26s %.1f GB\n" "$run" "${plat:0:9}" "${strat:0:5}" "${lib:0:26}" "$(echo "scale=1;$sz/1000000000"|bc)"
done <<< "${SELECTED}"
printf ">> TOTAL: %.1f GB into %s\n" "$(echo "scale=1;$total/1000000000"|bc)" "${OUTDIR}"

if [ "${ASSUME_YES}" != true ]; then
  read -r -p ">> Proceed with download? [y/N] " ans
  case "$ans" in y|Y|yes) ;; *) echo "Aborted."; exit 0 ;; esac
fi

mkdir -p "${OUTDIR}"
while IFS=$'\t' read -r run lib plat strat bytes ftp; do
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
echo ">> Run AA (needs Mosek license + AA_DATA_REPO):"
echo ">>   AmpliconSuite-pipeline.py -s ${DEFAULT_RUN} --ref GRCh38 \\"
echo ">>     --fastqs <R1.fastq.gz> <R2.fastq.gz> --run_AA --run_AC -o out_dir -t 16"
echo ">> NOTE: TCGA CNV arrays are dbGaP-controlled -- request via GDC, not this script."
