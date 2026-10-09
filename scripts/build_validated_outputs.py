#!/usr/bin/env python3
"""Assemble the per-sample validated call sets under one naming scheme.

Each COLO320 arm has two reconstructions worth keeping side by side: the GRIDSS2
call set from the short reads, filtered as documented below, and the CoRAL
reconstruction from the matched long reads. This writes both under
``processed/`` with one name pattern, plus the two dot plots for each, so a
downstream step never has to know which caller produced which directory layout.

Author: Runpeng Luo (2026-08-19)

Dependencies:
    python >= 3.10, pandas, matplotlib, cnplot

Usage:
    python scripts/build_validated_outputs.py [-g GRIDSS_ROOT] [-r ROOT] [-o OUT]
                                              [--no-plots] [-v]
            -g/--gridss-root  # dir holding gridss2_<SRR>_final/, default raw
            -r/--root         # validated-event root, default data/COLO320/evaluation
            -o/--out          # output directory, default processed
            --no-plots        # write the tables only
            -v/--verbose

Inputs
    <GRIDSS_ROOT>/gridss2_<SRR>_final/gridss2.{adjacency,extremity}.<SRR>.tsv
    <GRIDSS_ROOT>/gridss2_<SRR>_pass_only_final/gridss2.{adjacency,extremity}.<SRR>.tsv
        (build directories; both are deleted once <OUT> holds the copies, and the
         reader then falls back to <OUT>, so a rerun is idempotent without them)
    <ROOT>/*/*/<CORAL_SRR>/<CORAL_SRR>.hg38.{adjacencies,extremity}.tsv
Parameters
    ARMS fixes the sample id and the two accessions per arm
Outputs:
    <OUT>/<sample>_<sra>.<caller>.adjacency.tsv
    <OUT>/<sample>_<sra>.<caller>.extremity.tsv
    <OUT>/<sample>_<sra>.<caller>.bp_grid_2d.pdf
    <OUT>/<sample>_<sra>.<caller>.rank_grid_2d.pdf
    <OUT>/<sample>_<sra>.<caller>.genome_1d.pdf
    <OUT>/<sample>_<sra>.<caller>.segment_length_hist.pdf
    caller is "gridss2_noblacklist", "gridss2_noblacklist_pass_only" or "coral"
Notes/References:
    The GRIDSS2 tables are the recommended call set: called with no --blacklist,
    read at QUAL >= 500 with FILTER, min_as and min_ras all ignored, refined at
    min_span=50, then stripped of intra-chromosomal adjacencies spanning under
    1 kb. A PASS breakpoint already scores >= 500
    (``variantcalling.breakpointLowQuality``), so this is PASS minus the assembly
    criteria, which are the ones that reject amplicon junctions scoring in the
    thousands.

    The ``_pass_only`` variant is the same run read with ``pass_only=True``
    instead, i.e. GRIDSS2's own default call set, refined and floored identically.
    It is the control: it differs from the recommended set only in the read filter,
    so the two are directly comparable.

    The CoRAL tables are copied verbatim from the validated-event tree; the column
    schema is the same, only the file name differs there ("adjacencies").

    Four figures per caller: the two dot plots, a genome-wide 1D panel of extremity
    stems over adjacency arcs, and a log-binned histogram of the inter-extremity
    segment lengths. None of them reads coverage -- no RDR, no copy number, no BAF;
    the stems carry read support only and the segment lengths are distances between
    breakends.

    The histogram is masked by the same ``REGION_BED`` the bp dot plot uses, so no
    segment bridges a centromere, and it drops each region's two run-outs, whose
    length is set by where the mask ends rather than by the graph.

    No PNG is written -- the PDFs are the deliverable.
"""

from __future__ import annotations

import argparse
import logging
import shutil
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "build_adjacency_graph"))

from plot_adjacency import (  # noqa: E402
    plot_adjacency_genome_1d,
    plot_dot_graph,
    plot_segment_lengths,
)
from plot_dot_graphs import CHROM_SIZES, REGION_BED  # noqa: E402

log = logging.getLogger("build_validated_outputs")

DEFAULT_GRIDSS = REPO / "data" / "COLO320" / "raw"
DEFAULT_ROOT = REPO / "data" / "COLO320" / "evaluation"
DEFAULT_OUT = REPO / "data" / "COLO320" / "processed"

# Arm -> (sample id used in file names, GRIDSS2 illumina run, CoRAL ont run).
ARMS = (
    ("COLO320DM", "SRR8236746", "SRR28996228"),
    ("COLO320HSR", "SRR9157088", "SRR28996227"),
)

# GRIDSS2 read filter -> the build directory holding its tables. Both variants get
# the same downstream treatment (min_span=50, 1 kb intra-chromosomal floor), so the
# only difference between them is which records were read.
GRIDSS_VARIANTS = (
    ("gridss2_noblacklist", "gridss2_{srr}_final"),
    ("gridss2_noblacklist_pass_only", "gridss2_{srr}_pass_only_final"),
)

SCALES = {
    "bp_grid_2d": dict(scale="bp", region_bed=REGION_BED),
    "rank_grid_2d": dict(scale="rank"),
}


def gridss_tables(gridss_root, srr, build, out_dir=None, stem=None):
    """Locate one run's final GRIDSS2 tables.

    Prefers the build directory ``gridss2_<SRR>_final/``. When that has been
    cleaned away, falls back to the copy already in the output directory, so
    re-running to add a figure does not require rebuilding the call set.

    Args:
        gridss_root: Directory holding the build directories.
        srr: Run accession.
        build: Build-directory template, e.g. ``"gridss2_{srr}_final"``.
        out_dir: Output directory to fall back to.
        stem: ``<sample>_<sra>.<caller>`` of the fallback files.

    Returns:
        (adjacency_path, extremity_path).

    Raises:
        FileNotFoundError: Neither location holds the tables.
    """
    d = gridss_root / build.format(srr=srr)
    adj, ext = d / f"gridss2.adjacency.{srr}.tsv", d / f"gridss2.extremity.{srr}.tsv"
    if adj.exists() and ext.exists():
        return adj, ext
    if out_dir is not None and stem is not None:
        adj, ext = out_dir / f"{stem}.adjacency.tsv", out_dir / f"{stem}.extremity.tsv"
        if adj.exists() and ext.exists():
            log.info("%s: reusing the tables already in %s", srr, out_dir)
            return adj, ext
    raise FileNotFoundError(f"no GRIDSS2 tables for {srr} under {d} or {out_dir}")


def coral_tables(root, srr, ref="hg38"):
    """Locate one CoRAL run's tables in the validated-event tree.

    Args:
        root: Validated-event root.
        srr: CoRAL run accession.
        ref: Assembly token in the file names.

    Returns:
        (adjacency_path, extremity_path).

    Raises:
        FileNotFoundError: The run carries no tables.
    """
    hits = sorted(root.glob(f"*/*/{srr}/{srr}.{ref}.adjacencies.tsv"))
    if not hits:
        raise FileNotFoundError(f"no CoRAL adjacency table for {srr} under {root}")
    return hits[0], hits[0].parent / f"{srr}.{ref}.extremity.tsv"


def emit(stem, adj_path, ext_path, out_dir, plots=True):
    """Copy one caller's tables under the shared name and draw its two dot plots.

    Args:
        stem: ``<sample>_<sra>.<caller>``.
        adj_path: Source edge list.
        ext_path: Source node list.
        out_dir: Destination directory.
        plots: Draw the bp and rank dot plots.

    Returns:
        List of written paths.
    """
    written = []
    for kind, src in (("adjacency", adj_path), ("extremity", ext_path)):
        dst = out_dir / f"{stem}.{kind}.tsv"
        # NB: on a re-run the source may already be the destination.
        if Path(src).resolve() != dst.resolve():
            shutil.copyfile(src, dst)
        written.append(dst)

    if not plots:
        return written
    adj = pd.read_csv(adj_path, sep="\t")
    ext = pd.read_csv(ext_path, sep="\t")
    log.info("%s: %d adjacencies, %d extremities", stem, len(adj), len(ext))
    for name, kwargs in SCALES.items():
        out = out_dir / f"{stem}.{name}.pdf"
        plot_dot_graph(
            adj,
            CHROM_SIZES,
            str(out),
            ext_df=ext,
            grid_alpha=0.0,
            title=f"{stem} adjacency graph ({kwargs['scale']} scale)",
            **kwargs,
        )
        written.append(out)

    out = out_dir / f"{stem}.genome_1d.pdf"
    plot_adjacency_genome_1d(
        adj,
        CHROM_SIZES,
        str(out),
        ext_df=ext,
        region_bed=REGION_BED,
        title=f"{stem} adjacency graph (genome-wide)",
    )
    written.append(out)

    out = out_dir / f"{stem}.segment_length_hist.pdf"
    plot_segment_lengths(
        ext,
        CHROM_SIZES,
        str(out),
        region_bed=REGION_BED,
        title=f"{stem} segment lengths",
    )
    written.append(out)
    return written


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-g", "--gridss-root", type=Path, default=DEFAULT_GRIDSS)
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("-o", "--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--no-plots", action="store_true")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)
    args.out.mkdir(parents=True, exist_ok=True)

    written = []
    for sample, gridss_srr, coral_srr in ARMS:
        for caller, build in GRIDSS_VARIANTS:
            stem = f"{sample}_{gridss_srr}.{caller}"
            a, e = gridss_tables(args.gridss_root, gridss_srr, build, args.out, stem)
            written += emit(stem, a, e, args.out, plots=not args.no_plots)
        a, e = coral_tables(args.root, coral_srr)
        written += emit(
            f"{sample}_{coral_srr}.coral", a, e, args.out, plots=not args.no_plots
        )

    for p in written:
        print(p.resolve())


if __name__ == "__main__":
    main()
