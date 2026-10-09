#!/usr/bin/env python
# Plot the published CNVkit CN profiles of the COLO320 evaluation runs as 1D genome profiles.
#
# Runpeng Luo (2026-08-20)
#
# Dependencies:
#   cnplot (base env), pandas, matplotlib
#   region BED + chrom sizes from Universal-Genotyping-Pipeline/resources/data/
#
# Usage:
#   python plot_cnvkit_1d.py [out_dir]
#           out_dir   # default: data/COLO320/evaluation/cnvkit_plots/
#
# Inputs
#   data/COLO320/evaluation/<SAMPLE>/<modality>/<SRR>/cnv_profile.bed
#     published CNVkit segments (AA or CoRAL arm), column `cn` = linear total CN.
# Parameters
#   RUNS: one entry per plotted run, carrying its reference build and its CN source.
# Outputs:
#   COLO320-DM.cnvkit.pdf, COLO320-HSR.cnvkit.pdf : one page per run, a plot_cn-style
#   integer copy number band over a total-CN color legend.
# Notes/References:
#   Adapted from proj-copy_number_variation/hatchet-long-read/tmp/cnvkit_outputs/plot_cnvkit_1d.py.
#   Builds differ per run: aa_hg19 is hg19, the aa_hg38 and coral arms are GRCh38
#   (data/COLO320/README.md section 6). Each page is drawn on its own build's axis.
#   SRR28996238 is excluded: its cnv_profile.bed is a symlink to the COLO320-DM
#   consensus (the aa_hg38 Wu2019 short-read profile), not a profile called from
#   those reads (data/COLO320/evaluation/COLO320DM_mono/illumina/SRR28996238.md).
#   Clonality is labelled only where a source states it: COLO320DM is the polyclonal
#   Wu 2019 stock and COLO320DM_mono a monoclonal derivative (evaluation/README.md;
#   CoRAL Supplemental Table S3 row "COLO320-DM (mono)"); the other runs carry no
#   clonality label because no source states one.

import os
import sys

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cnplot import GenomeAxis, get_cn_cmap, plot_cnv_profile
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
EVAL = os.path.join(REPO, "data", "COLO320", "evaluation")
REF = "/Users/runpengluo/Research/proj-copy_number_variation/Universal-Genotyping-Pipeline/resources/data"
BUILD_REF = {
    "hg19": (
        os.path.join(REF, "hg19.regions.bed"),
        os.path.join(REF, "hg19.chrom.sizes"),
    ),
    "hg38": (
        os.path.join(REF, "hg38.regions.bed"),
        os.path.join(REF, "hg38.chrom.sizes"),
    ),
}

RUNS = [
    # (group, sample label, SRA run, technology, build, CN source, profile path)
    (
        "COLO320-DM",
        "COLO320-DM (polyclonal)",
        "SRR8236746",
        "Illumina HiSeq 53.1x",
        "hg38",
        "CNVkit via AA 1.3.r5",
        "COLO320DM/illumina/SRR8236746",
    ),
    (
        "COLO320-DM",
        "COLO320-DM (polyclonal)",
        "SRR28996228",
        "ONT PromethION 20.9x",
        "hg38",
        "CNVkit via CoRAL 2.2.0",
        "COLO320DM/ont/SRR28996228",
    ),
    (
        "COLO320-DM",
        "COLO320-DM (monoclonal)",
        "SRR28996237",
        "ONT PromethION 13.3x",
        "hg38",
        "CNVkit via CoRAL 2.2.0",
        "COLO320DM_mono/ont/SRR28996237",
    ),
    (
        "COLO320-DM",
        "COLO320-DM (Hung2021)",
        "SRR14763257",
        "Illumina 0.33x",
        "hg19",
        "CNVkit via AA",
        "COLO320DM_Hung2021/illumina/SRR14763257",
    ),
    (
        "COLO320-DM",
        "COLO320-DM (Hung2021)",
        "SRR12880625",
        "ONT 0.59x",
        "hg38",
        "CNVkit via CoRAL 2.2.0",
        "COLO320DM_Hung2021/ont/SRR12880625",
    ),
    (
        "COLO320-HSR",
        "COLO320-HSR",
        "SRR9157088",
        "Illumina 59.2x",
        "hg38",
        "CNVkit via AA 1.3.r5",
        "COLO320HSR/illumina/SRR9157088",
    ),
    (
        "COLO320-HSR",
        "COLO320-HSR",
        "SRR28996227",
        "ONT PromethION 11.2x",
        "hg38",
        "CNVkit via CoRAL 2.2.0",
        "COLO320HSR/ont/SRR28996227",
    ),
]

MAX_LEGEND_CN = 7


def clip_to_regions(seg, regions):
    """Intersect segments with region_bed, splitting each at region boundaries.

    CNVkit segments can span a whole chromosome (p+q arm); the genome axis draws
    per region (arm), so a segment must be clipped to each region it overlaps or
    it falls inside no single region and is dropped.
    """
    reg_by_chr = {c: g[["START", "END"]].to_numpy() for c, g in regions.groupby("#CHR")}
    rows = []
    for _, s in seg.iterrows():
        for r0, r1 in reg_by_chr.get(s["#CHR"], []):
            lo, hi = max(s["START"], r0), min(s["END"], r1)
            if lo < hi:
                d = s.to_dict()
                d["START"], d["END"] = int(lo), int(hi)
                rows.append(d)
    return pd.DataFrame(rows, columns=list(seg.columns))


def load_profile(path, regions):
    """Read a cnv_profile.bed, round linear CN to integer, clip to the region arms.

    Returns a frame with "#CHR", "START", "END", "cn" (int).
    """
    seg = pd.read_csv(path, sep="\t").rename(
        columns={"#chrom": "#CHR", "start": "START", "end": "END"}
    )
    seg = seg[["#CHR", "START", "END", "cn"]].copy()
    seg["cn"] = seg["cn"].astype(float).round().astype(int).clip(lower=0)
    return clip_to_regions(seg, regions)


def balanced_state(total):
    """Split a total CN into the balanced allele pair used for coloring."""
    return ((total + 1) // 2, total // 2)


def plot_intcn_profile(ax, seg, genome_axis, title, plot_chrname=True):
    """Draw CNVkit total CN as a plot_cn-style integer-CN band labeled by sample.

    CNVkit calls total CN only, so total ``t`` is shown as one tumor clone with a
    balanced allele split ``ceil(t/2)|floor(t/2)``; cnplot's allele-specific
    palette then renders CN 2 neutral, <2 as loss, >2 as gain. The single clone
    row label is "intCN".
    """
    prof = seg[["#CHR", "START", "END"]].copy()
    prof["cn_normal"] = "1|1"
    prof["cn_clone1"] = [f"{a}|{b}" for a, b in map(balanced_state, seg["cn"])]
    plot_cnv_profile(
        ax,
        prof,
        genome_axis,
        normal="normal",
        clones=["clone1"],
        ylabel=None,
        title=title,
        plot_chrname=plot_chrname,
        show_pi_viol=False,
        show_prop=False,
        show_mirror=False,
    )
    ax.set_yticklabels(["intCN"], fontsize=8, va="center")


def plot_tcn_legend(ax, pair_w=1.0, pair_h=0.6, fontsize=9):
    """Draw a total-CN swatch row matching the balanced-split coloring.

    cnplot's own legend labels allele states (a, b); these profiles carry total CN
    only, so each swatch is labeled by its total instead. Totals above
    ``MAX_LEGEND_CN`` share one color in the palette and one ">7" swatch here.
    """
    state_style, _ = get_cn_cmap()
    ax.axis("off")
    labels = [str(t) for t in range(MAX_LEGEND_CN + 1)] + [f">{MAX_LEGEND_CN}"]
    colors = [state_style[balanced_state(t)] for t in range(MAX_LEGEND_CN + 1)]
    colors.append(state_style["default"])
    for i, (label, color) in enumerate(zip(labels, colors)):
        x0 = i * (pair_w + 0.4 * pair_w)
        ax.add_patch(
            Rectangle((x0, 0.0), pair_w, pair_h, facecolor=color, edgecolor="black")
        )
        ax.text(
            x0 + pair_w / 2.0, -0.15, label, ha="center", va="top", fontsize=fontsize
        )
    ax.text(
        -0.4,
        pair_h / 2.0,
        "total CN",
        fontsize=fontsize + 1,
        fontweight="bold",
        ha="right",
        va="center",
    )
    content = (-4.0, len(labels) * 1.4 * pair_w)
    mid, span = sum(content) / 2.0, 30.0
    ax.set_xlim(mid - span / 2.0, mid + span / 2.0)
    ax.set_ylim(-0.9, pair_h + 0.2)


def main():
    out_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(EVAL, "cnvkit_plots")
    os.makedirs(out_dir, exist_ok=True)

    axes_cache, regions_cache = {}, {}
    for build, (region_bed, chrom_sizes) in BUILD_REF.items():
        axes_cache[build] = GenomeAxis(region_bed, chrom_sizes, collapse_gaps=True)
        regions_cache[build] = pd.read_csv(
            region_bed, sep="\t", header=None, names=["#CHR", "START", "END", "NAME"]
        )

    for group in ("COLO320-DM", "COLO320-HSR"):
        runs = [r for r in RUNS if r[0] == group]
        out_pdf = os.path.join(out_dir, f"{group}.cnvkit.pdf")
        print(f"{group}: {len(runs)} pages -> {out_pdf}")
        with PdfPages(out_pdf) as pdf:
            for _, sample, sra, tech, build, source, rel in runs:
                seg = load_profile(
                    os.path.join(EVAL, rel, "cnv_profile.bed"), regions_cache[build]
                )
                title = f"{sample} | {sra} | {tech} | {build} | {source}"
                fig, (ax, ax_leg) = plt.subplots(
                    2,
                    1,
                    figsize=(20, 2.4),
                    gridspec_kw={"height_ratios": [1.0, 0.35], "hspace": 0.45},
                )
                plot_intcn_profile(ax, seg, axes_cache[build], title=title)
                plot_tcn_legend(ax_leg)
                pdf.savefig(fig, bbox_inches="tight")
                plt.close(fig)
                print(f"  {sra}: {len(seg)} clipped segments, max CN {seg['cn'].max()}")
        print(f"wrote {out_pdf}")


if __name__ == "__main__":
    main()
