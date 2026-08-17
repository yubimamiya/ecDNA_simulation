#!/usr/bin/env python
"""Render the adjacency plots for COLO320 from the local GRIDSS2 run.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    numpy, pandas, matplotlib, cnplot (conda env: copytyping-env)

Usage:
    python demo_plot_adjacency.py [out_dir]
            out_dir    # where the parsed TSVs and PDFs are written

Inputs
    gridss_vcf: GRIDSS2 VCF for COLO320 short reads (SRR28996238)
    cnv_calls: AmpliconArchitect hg38 CNVkit segment calls, used as the read-depth track
    chrom_sizes: hg38 two-column chromosome sizes
Parameters
    BIN_SIZE: bin width in bp for rasterising the segment calls
Outputs:
    gridss2.adjacency.{sample}.tsv: one row per adjacency (adjacency-graph edges)
    gridss2.extremity.{sample}.tsv: one row per extremity (adjacency-graph nodes)
    gridss2.adjacency_1d.{sample}.pdf: RD / BAF rows over an aligned arc panel
    gridss2.adjacency_1d_chr8.{sample}.pdf: same, restricted to the chr8 MYC amplicon
    gridss2.adjacency_2d.{sample}.pdf: BAF vs RD bins with adjacencies as links
Notes/References:
    RD is real: CNVkit total copy number from the AA run, halved to a copy ratio.
    BAF is SIMULATED (seeded) -- no phased SNP calls exist for this sample yet, and
    the 2D panel needs a second axis. Every figure carrying it says so in its title.
"""

from __future__ import annotations

import logging
import os
import sys

import numpy as np
import pandas as pd

from plot_adjacency import (
    adjacency_weight_bounds,
    plot_adjacency_1d,
    plot_adjacency_2d,
)
from read_gridss import read_gridss, write_gridss

log = logging.getLogger(__name__)

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UGP_DATA = (
    "/Users/runpengluo/Research/proj-copy_number_variation/"
    "Universal-Genotyping-Pipeline/resources/data"
)

GRIDSS_VCF = os.path.join(REPO, "data/COLO320/my_run/gridss2_08162026/gridss.vcf.gz")
CNV_CALLS = os.path.join(REPO, "data/COLO320/aa_hg38/COLO320DM/COLO320DM_CNV_CALLS.bed")
CHROM_SIZES = os.path.join(UGP_DATA, "hg38.chrom.sizes")
REGION_BED = os.path.join(UGP_DATA, "hg38.regions.bed")

BIN_SIZE = 1_000_000
SEED = 0


def build_bbc(cnv_calls, chrom_sizes, bin_size=BIN_SIZE, seed=SEED):
    """Rasterise CNVkit segment calls into a HATCHet-style bin table.

    Args:
        cnv_calls: AA ``*_CNV_CALLS.bed`` path, columns chrom/start/end/caller/cn.
        chrom_sizes: Two-column chromosome-sizes path; sets the chromosome set.
        bin_size: Bin width in bp.
        seed: RNG seed for the simulated BAF column.

    Returns:
        DataFrame with "#CHR", "START", "END", "CN", "RD" (real) and "BAF" (simulated).
    """
    sizes = pd.read_csv(chrom_sizes, sep="\t", header=None, names=["#CHR", "LEN"])
    seg = pd.read_csv(
        cnv_calls, sep="\t", header=None, names=["#CHR", "START", "END", "CALLER", "CN"]
    )
    seg = seg[seg["#CHR"].isin(set(sizes["#CHR"]))]

    rows = []
    for chrom, length in zip(sizes["#CHR"], sizes["LEN"], strict=True):
        starts = np.arange(0, length, bin_size, dtype=np.int64)
        rows.append(
            pd.DataFrame(
                {
                    "#CHR": chrom,
                    "START": starts,
                    "END": np.minimum(starts + bin_size, length),
                }
            )
        )
    bbc = pd.concat(rows, ignore_index=True)

    # NB: coverage-weighted mean CN of every segment overlapping the bin.
    cn = np.full(len(bbc), np.nan)
    wsum = np.zeros(len(bbc))
    vsum = np.zeros(len(bbc))
    for chrom, grp in seg.groupby("#CHR", sort=False):
        hit = np.flatnonzero(bbc["#CHR"].to_numpy() == chrom)
        bs, be = bbc["START"].to_numpy()[hit], bbc["END"].to_numpy()[hit]
        for s, e, v in zip(grp["START"], grp["END"], grp["CN"], strict=True):
            ov = np.clip(np.minimum(be, e) - np.maximum(bs, s), 0, None)
            wsum[hit] += ov
            vsum[hit] += ov * v
    ok = wsum > 0
    cn[ok] = vsum[ok] / wsum[ok]

    bbc["CN"] = cn
    bbc["RD"] = cn / 2.0
    bbc = bbc[bbc["RD"].notna()].reset_index(drop=True)

    # NB: placeholder allelic signal; no phased SNPs exist for SRR28996238 yet.
    rng = np.random.default_rng(seed)
    total = np.clip(np.round(bbc["CN"].to_numpy()), 1, None)
    minor = rng.integers(0, np.maximum(total // 2, 1) + 1)
    baf = minor / total
    bbc["BAF"] = np.clip(baf + rng.normal(0, 0.03, len(bbc)), 0.0, 0.5)
    return bbc


def main(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    log.info("output directory %s", out_dir)

    bbc = build_bbc(CNV_CALLS, CHROM_SIZES)
    log.info(
        "%d bins of %d kb over %d chromosomes",
        len(bbc),
        BIN_SIZE // 1000,
        bbc["#CHR"].nunique(),
    )

    adj = read_gridss(GRIDSS_VCF, pass_only=True)
    sample_id = str(adj["SAMPLE"].iloc[0]).split(".")[0]
    adj_tsv, ext_tsv = write_gridss(adj, out_dir, sample_id=sample_id)

    # NB: one mapping from read count to opacity across all three figures.
    bounds = adjacency_weight_bounds(adj)

    def out(fig_type):
        return os.path.join(out_dir, f"gridss2.{fig_type}.{sample_id}.pdf")

    genome = out("adjacency_1d")
    plot_adjacency_1d(
        bbc,
        adj,
        CHROM_SIZES,
        genome,
        region_bed=REGION_BED,
        ycols=("RD", "BAF"),
        ylabels=("RD\n(CNVkit CN/2)", "BAF\n(simulated)"),
        ylims=((0.1, 200.0), (-0.02, 0.55)),
        hrefs=(1.0, 0.5),
        yscales=("log", "linear"),
        weight_bounds=bounds,
        title=f"COLO320DM {sample_id} - GRIDSS2 PASS adjacencies (BAF simulated)",
    )

    chr8 = bbc[bbc["#CHR"] == "chr8"]
    adj8 = adj[(adj["#CHR-1"] == "chr8") | (adj["#CHR-2"] == "chr8")]
    zoom = out("adjacency_1d_chr8")
    plot_adjacency_1d(
        chr8,
        adj8,
        CHROM_SIZES,
        zoom,
        region_bed=REGION_BED,
        ycols=("RD",),
        ylabels=("RD\n(CNVkit CN/2)",),
        ylims=((0.1, 200.0),),
        hrefs=(1.0,),
        yscales=("log",),
        weight_bounds=bounds,
        row_height=2.6,
        mb_ticks=True,
        mb_tick_step=10_000_000,
        title="COLO320DM chr8 MYC amplicon - GRIDSS2 PASS adjacencies",
    )

    scatter = out("adjacency_2d")
    plot_adjacency_2d(
        bbc,
        adj,
        scatter,
        xcol="BAF",
        ycol="RD",
        weight_bounds=bounds,
        xlim=(-0.02, 0.55),
        title="COLO320DM bins linked by GRIDSS2 adjacencies (BAF simulated)",
    )

    for path in (adj_tsv, ext_tsv, genome, zoom, scatter):
        log.info("wrote %s", path)


if __name__ == "__main__":
    logging.basicConfig(
        level=logging.INFO, format="%(levelname)s %(name)s: %(message)s"
    )
    default_out = os.path.join(REPO, "data/COLO320/my_run/gridss2_08162026_parsed")
    main(sys.argv[1] if len(sys.argv) > 1 else default_out)
