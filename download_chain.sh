#!/usr/bin/env bash
#
# download_chain.sh
# -----------------------------------------------------------------------------
# Download UCSC liftOver chain file(s). Default: hg19 -> hg38 (for lifting the
# published (hg19) AmpliconArchitect amplicon intervals onto our hg38 BAF).
# Apply in Python with scripts/baf.py:liftover_intervals.
#
# USAGE
#   ./download_chain.sh [-o OUTDIR] [CHAIN ...]
#     CHAIN   one or more UCSC chain names (default: hg19ToHg38)
#             e.g. hg19ToHg38  hg38ToHg19  mm10ToMm39
#     -o      output dir (default: ./datasets/chains)
#     -h      help
# -----------------------------------------------------------------------------
set -euo pipefail

OUTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/datasets/chains"
CHAINS=()
while [ $# -gt 0 ]; do
  case "$1" in
    -o) OUTDIR="$2"; shift ;;
    -h|--help) sed -n '2,17p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    -*) echo "Unknown option: $1" >&2; exit 2 ;;
    *) CHAINS+=("$1") ;;
  esac
  shift
done
[ ${#CHAINS[@]} -gt 0 ] || CHAINS=(hg19ToHg38)

command -v curl >/dev/null 2>&1 || command -v wget >/dev/null 2>&1 || { echo "ERROR: need curl or wget." >&2; exit 1; }
mkdir -p "$OUTDIR"

for name in "${CHAINS[@]}"; do
  from="${name%%To*}"                       # hg19ToHg38 -> hg19 (source assembly = UCSC dir)
  file="${name}.over.chain.gz"
  url="https://hgdownload.soe.ucsc.edu/goldenPath/${from}/liftOver/${file}"
  echo ">> ${name}: ${url}"
  if command -v wget >/dev/null 2>&1; then wget -c -O "$OUTDIR/$file" "$url"
  else curl -fL -C - -o "$OUTDIR/$file" "$url"; fi
  echo "   -> $OUTDIR/$file"
done
echo ""
echo ">> Apply in Python:"
echo "     from baf import load_amplicon_intervals, liftover_intervals"
echo "     iv19 = load_amplicon_intervals('COLO320_amplicon.graph.txt')   # hg19"
echo "     iv38 = liftover_intervals(iv19, '$OUTDIR/hg19ToHg38.over.chain.gz')"
