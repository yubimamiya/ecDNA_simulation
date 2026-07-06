#!/usr/bin/env bash
#
# download_ground_truth.sh
# -----------------------------------------------------------------------------
# Download published AmpliconArchitect (AA) amplicon reconstructions to use as
# ground-truth amplicon intervals (which regions are in an amplicon + copy number).
#
# Source: figshare "AmpliconArchitect_reconstructions" (Deshpande et al. 2019) —
# one ~58 MB tarball with per-amplicon graph.txt / cycles.txt / SV-view images for
# 117 samples + replicates + 67 TCGA-CESC + re-analysed published lines (incl.
# COLO320-DM). Parse the intervals with scripts/baf.py:load_amplicon_intervals.
#
#   *** These coordinates are hg19/GRCh37. *** Our BAF analysis is hg38, so lift
#   the interval BED over before overlaying (see the liftOver note printed at the end).
#
# For a genome-MATCHED (hg38) ground truth, instead generate it by running CoRAL
# on the long-read BAM (or AA on the short-read BAM) — see ../README.md.
#
# USAGE
#   ./download_ground_truth.sh [-o OUTDIR] [--grep PATTERN]
#     -o OUTDIR      output dir (default: ./datasets/ground_truth)
#     --grep PAT     after extracting, list files matching PAT (e.g. COLO320)
#     -h             help
# -----------------------------------------------------------------------------
set -euo pipefail

URL="https://ndownloader.figshare.com/files/10689751"       # AmpliconArchitect_reconstructions.tar.gz (~58 MB, hg19)
TARBALL="AmpliconArchitect_reconstructions.tar.gz"
OUTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/datasets/ground_truth"
GREP="COLO320"

while [ $# -gt 0 ]; do
  case "$1" in
    -o) OUTDIR="$2"; shift ;;
    --grep) GREP="$2"; shift ;;
    -h|--help) sed -n '2,26p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "Unknown arg: $1" >&2; exit 2 ;;
  esac
  shift
done

command -v curl >/dev/null 2>&1 || command -v wget >/dev/null 2>&1 || { echo "ERROR: need curl or wget." >&2; exit 1; }
mkdir -p "$OUTDIR"

echo ">> downloading AA reconstructions (~58 MB, hg19) -> $OUTDIR"
if command -v wget >/dev/null 2>&1; then wget -c -O "$OUTDIR/$TARBALL" "$URL"
else curl -fL -C - -o "$OUTDIR/$TARBALL" "$URL"; fi

echo ">> extracting"
tar -xzf "$OUTDIR/$TARBALL" -C "$OUTDIR"

echo ""
echo ">> files matching '$GREP':"
find "$OUTDIR" -iname "*${GREP}*" | sed 's/^/   /' || true
echo ""
echo ">> graph.txt / cycles.txt found: $(find "$OUTDIR" \( -name '*graph*.txt' -o -name '*cycles*.txt' \) | wc -l | tr -d ' ')"
echo ""
echo ">> NOTE: coordinates are hg19. To overlay on hg38 BAF, liftOver the interval BED:"
echo "     # get chain once: wget https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
echo "     # convert an AA graph to BED, then:"
echo "     liftOver amplicon_hg19.bed hg19ToHg38.over.chain.gz amplicon_hg38.bed unmapped.bed"
echo ">> Then in a notebook:"
echo "     from baf import load_amplicon_intervals, plot_region"
echo "     iv = load_amplicon_intervals('amplicon_hg38.bed')"
echo "     plot_region(sr, 'chr8:127000000-129000000', intervals=iv)"
