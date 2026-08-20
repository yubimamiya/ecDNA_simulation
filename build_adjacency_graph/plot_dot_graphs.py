#!/usr/bin/env python
"""Render the genome-versus-genome dot plots of an adjacency graph, bp and rank.

Author: Runpeng Luo (2026-08-18)

Dependencies:
    pandas, matplotlib, cnplot (conda env: copytyping-env)

Usage:
    python plot_dot_graphs.py <processed_dir> [prefix]
            processed_dir  # directory holding the two TSVs io_adjacency.py wrote
            prefix         # leading file-name token, default "gridss2"

Inputs
    {prefix}.adjacency.{sample}.tsv: the edge list, ADJACENCY_COLUMNS
    {prefix}.extremity.{sample}.tsv: the node list, EXTREMITY_COLUMNS
Parameters
    CHROM_SIZES: two-column hg38 chromosome sizes, also the axis chromosome order
    REGION_BED: arm whitelist restricting the drawn regions on the bp scale
Outputs:
    {prefix}.dot_graph_bp.{sample}.pdf: extremities at genomic coordinates
    {prefix}.dot_graph_rank.{sample}.pdf: one equal cell per inter-extremity
        stretch, so every junction is visible at any scale
Notes/References:
    Only the dot plots; the RD/BAF arc panels are demo_plot_adjacency.py.
    Reads the written tables rather than the VCF, so it reflects exactly the
    refined graph on disk. Panel semantics are documented on
    plot_adjacency.plot_dot_graph.
"""

from __future__ import annotations

import glob
import logging
import os
import sys

import pandas as pd

from plot_adjacency import plot_dot_graph

log = logging.getLogger(__name__)

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UGP_DATA = (
    "/Users/runpengluo/Research/proj-copy_number_variation/"
    "Universal-Genotyping-Pipeline/resources/data"
)
CHROM_SIZES = os.path.join(UGP_DATA, "hg38.chrom.sizes")
REGION_BED = os.path.join(UGP_DATA, "hg38.regions.bed")


def find_tables(processed_dir, prefix="gridss2"):
    """Locate the edge and node lists in a processed directory.

    Args:
        processed_dir: Directory io_adjacency.py wrote into.
        prefix: Leading file-name token, normally the caller.

    Returns:
        (sample_id, adjacency_path, extremity_path).

    Raises:
        FileNotFoundError: No adjacency table, or no matching extremity table.
    """
    hits = sorted(glob.glob(os.path.join(processed_dir, f"{prefix}.adjacency.*.tsv")))
    if not hits:
        raise FileNotFoundError(f"no {prefix}.adjacency.*.tsv under {processed_dir}")
    adj_path = hits[0]
    sample = os.path.basename(adj_path).split(".")[-2]
    ext_path = os.path.join(processed_dir, f"{prefix}.extremity.{sample}.tsv")
    if not os.path.exists(ext_path):
        raise FileNotFoundError(f"no extremity table {ext_path}")
    return sample, adj_path, ext_path


def plot_run(processed_dir, prefix="gridss2"):
    """Write both dot plots for one run.

    The per-extremity grid is switched off: a deep run partitions the axes ~8000
    times, denser than the page can resolve, so the grid washes the field grey.
    Chromosome bounds and the reference diagonals carry their own opacity and stay.

    Args:
        processed_dir: Directory holding the two TSVs; also the output directory.
        prefix: Leading file-name token, normally the caller.

    Returns:
        List of written paths.
    """
    sample, adj_path, ext_path = find_tables(processed_dir, prefix)
    adj = pd.read_csv(adj_path, sep="\t")
    ext = pd.read_csv(ext_path, sep="\t")
    log.info("%s: %d adjacencies, %d extremities", sample, len(adj), len(ext))

    scales = {
        "bp": {"scale": "bp", "region_bed": REGION_BED},
        "rank": {"scale": "rank"},
    }
    written = []
    for name, kwargs in scales.items():
        out = os.path.join(processed_dir, f"{prefix}.dot_graph_{name}.{sample}.pdf")
        plot_dot_graph(
            adj,
            CHROM_SIZES,
            out,
            ext_df=ext,
            # NB: the per-extremity grid is denser than the page can resolve.
            grid_alpha=0.0,
            title=f"{sample} - {prefix} adjacency graph ({name} scale)",
            **kwargs,
        )
        written.append(out)
        log.info("wrote %s", out)
    return written


if __name__ == "__main__":
    logging.basicConfig(
        level=logging.INFO, format="%(levelname)s %(name)s: %(message)s"
    )
    plot_run(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "gridss2")
