"""
Plot bin signals against the universal adjacency table, with cnplot.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    numpy, pandas, matplotlib, cnplot (conda env: copytyping-env)

Usage:
    import pandas as pd
    from plot_adjacency import (
        adjacency_schematic_legend,
        plot_adjacency_1d,
        plot_adjacency_2d,
        plot_adjacency_genome_1d,
        plot_dot_graph,
        plot_segment_lengths,
        segment_lengths,
    )

    adj = pd.read_csv("gridss2.adjacency.SRR28996238.tsv", sep="\t")
    ext = pd.read_csv("gridss2.extremity.SRR28996238.tsv", sep="\t")
    plot_adjacency_1d(bbc, adj, "hg38.chrom.sizes", "adj_1d.pdf")
    plot_adjacency_2d(bbc, adj, "adj_2d.pdf")
    plot_adjacency_genome_1d(adj, "hg38.chrom.sizes", "adj_1d.pdf", ext_df=ext)
    plot_dot_graph(adj, "hg38.chrom.sizes", "adj_dot.pdf", ext_df=ext, scale="rank")
    plot_segment_lengths(ext, "hg38.chrom.sizes", "seg_hist.pdf", region_bed="arms.bed")
    adjacency_schematic_legend(ax, dot_boxes=False)   # the same key on any panel

Notes/References:
    Caller-agnostic: any read_{sv_caller} output conforming to
    schema.ADJACENCY_COLUMNS works, and no caller-native field is read.
    Each extremity is drawn at the midpoint of its [START, END) window, which is
    the homology interval the adjacency could be placed anywhere within.
    cnplot primitives draw onto an Axes the caller owns, so every panel here
    shares one GenomeAxis and therefore one x coordinate system.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from cnplot import (
    GenomeAxis,
    decorate_genome_axis,
    draw_chr_boundaries,
    plot_scatter_1d,
    plot_scatter_2d,
    read_chr_sizes,
)
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch
from matplotlib.path import Path

from schema import ADJACENCY_JOIN

log = logging.getLogger(__name__)

# Universal adjacency columns every plot here needs: the locus of both
# extremities. EID / AID are not read, so a subset or a renamed index is fine.
_ADJ_GEOMETRY = [
    c for c in ADJACENCY_JOIN if c.split("-")[0] in ("#CHR", "START", "END")
]

# Arc apex height as a fraction of the arc panel, mapped from extremity distance.
_H_MIN, _H_MAX = 0.18, 0.92

# One color per adjacency orientation. "-" is a segment tail, "+" a head, so
# "(-,+)" reads as "tail of side 1 joins head of side 2".
ORIENT_COLORS = {
    "(-,-)": "#ff7f0e",
    "(-,+)": "#d62728",
    "(+,-)": "#1f77b4",
    "(+,+)": "#2ca02c",
}
_UNKNOWN_ORIENT_COLOR = "#7f7f7f"

# Dot-plot ray heading per orientation pair, as (dx, dy); the same geometry
# _ray_directions produces. A reference join is exactly ("+", "-"), so a
# reference-like adjacency heads NE, parallel to the reference diagonal.
RAY_HEADINGS = {
    "(-,-)": (-1, 1),
    "(-,+)": (-1, -1),
    "(+,-)": (1, 1),
    "(+,+)": (1, -1),
}

# Legend schematic geometry, in box fractions: the two junctions sit off the
# diagonal at (LO, HI) and (HI, LO) so the mirrored pair is two marks, not one.
# NB: a mirrored pair always shares x + y, so the NW and SE headings run along
# that line and the two rays are collinear; the spread and ray length are set to
# leave a gap between them rather than one unbroken stroke.
_LEGEND_LO, _LEGEND_HI, _LEGEND_RAY = 0.25, 0.75, 0.20

# Segment-row schematic, in fractions of the box side (height) or of the row
# itself (everything else). The two segments are drawn 5'->3' as right-pointing
# arrows, so the tail of a segment is its left end and the head its right end,
# which is what ORIENT "-" and "+" select.
_SEG_ROW_H, _SEG_ROW_GAP = 0.50, 0.14
_SEG_ENDS = {"j": (0.04, 0.44), "k": (0.56, 0.96)}
# NB: arc height grows with the span it covers, so the (+,-) join, whose ends
# are adjacent, is a shallow hop rather than a spike as tall as the widest arc.
_SEG_Y, _SEG_ARC_H, _SEG_ARC_FLOOR = 0.26, 0.64, 0.34


def plot_adjacency_1d(
    bbc_df,
    adj_df,
    genome_size,
    out_file,
    region_bed=None,
    ycols=("RD", "BAF"),
    ylabels=None,
    ylims=None,
    hrefs=None,
    yscales=None,
    count_col="#NOV",
    color="black",
    color_by_orient=True,
    linewidth=1.0,
    alpha_min=0.08,
    log_weight=True,
    weight_bounds=None,
    arc_height_ratio=1.6,
    row_height=2.2,
    row_width=20.0,
    markersize=None,
    mb_ticks=False,
    mb_tick_step=50_000_000,
    collapse_gaps=False,
    title=None,
    dpi=150,
):
    """Plot genome-wide 1D bin signals with adjacency arcs on an aligned panel.

    Every panel is placed through one shared ``cnplot.GenomeAxis``, so the arc
    panel and the signal rows use the same x transform down to the base pair. The
    arcs hang from the top of their own axes directly below the last signal row,
    so an arc foot sits under the bin whose coordinate it marks.

    Arc geometry encodes two things. Opacity carries ``count_col`` (supporting
    fragments by default), min-max normalised onto ``[alpha_min, 1]`` so every
    arc is scaled by the same mapping; line width is constant. Apex height grows
    with the genomic distance between the two extremities, so local events stay
    flat and long-range / inter-chromosomal joins arch to the top of the panel.
    Color encodes the adjacency orientation, one of the four in ``ORIENT_COLORS``.

    Each extremity is drawn at the midpoint of its ``[START, END)`` window.

    Args:
        bbc_df: Bin table with "#CHR", "START", "END" and the columns in ``ycols``.
            Multi-sample frames must be pre-subset to one sample.
        adj_df: Universal adjacency table from any ``read_{sv_caller}``; needs
            "#CHR-i", "START-i", "END-i", ``count_col`` and, when
            ``color_by_orient``, "ORIENT-i". Rows whose extremities fall outside
            the plotted axis (unplaced contigs, excluded chromosomes, collapsed
            gaps) are dropped.
        genome_size: Path to a two-column chromosome-sizes file, e.g. hg38.chrom.sizes.
        out_file: Output image path. The extension picks the matplotlib format.
        region_bed: Optional whitelist BED restricting the drawn regions. ``None``
            draws full-length chromosomes with no gaps.
        ycols: Bin columns to draw, one signal row each, top to bottom.
        ylabels: Row labels, defaulting to ``ycols``.
        ylims: Per-row (low, high) limits; ``None`` entries autoscale.
        hrefs: Per-row horizontal reference line values; ``None`` entries draw none.
        yscales: Per-row matplotlib y scale, e.g. ``("log", "linear")``. Use "log"
            when one amplicon would otherwise flatten the rest of the genome;
            non-positive values are dropped from the log view.
        count_col: Adjacency column driving arc opacity.
        color: Arc color used when ``color_by_orient`` is False.
        color_by_orient: Color arcs by the ("ORIENT-1", "ORIENT-2") pair, one hue
            per adjacency orientation, instead of a single ``color``.
        linewidth: Arc line width in points, the same for every arc.
        alpha_min: Opacity floor, the eps of the ``[eps, 1]`` weight normalisation.
        log_weight: Normalise ``log1p(count)`` rather than the raw count. Read
            counts are heavy-tailed, so a linear map pins almost every arc at
            ``alpha_min``.
        weight_bounds: (low, high) weight bounds to normalise against, from
            ``adjacency_weight_bounds``. Pass the whole call set's bounds when
            drawing a subset so opacity means the same across panels; ``None``
            normalises against the adjacencies given here.
        arc_height_ratio: Arc panel height relative to one signal row.
        row_height: Height in inches of one signal row.
        row_width: Figure width in inches.
        markersize: Scatter marker size; ``None`` lets cnplot pick from bin count.
        mb_ticks: Tick intra-chromosome position in Mb instead of one tick per
            chromosome. Worth turning on for single-chromosome views.
        mb_tick_step: Spacing in bp between Mb ticks.
        collapse_gaps: Drop the space between ``region_bed`` regions, so the axis spans
            only the regions. Use when zooming onto a few intervals, such as a single
            amplicon, which would otherwise occupy a sliver of a whole-chromosome axis.
        title: Figure suptitle.
        dpi: Output resolution.

    Returns:
        matplotlib.figure.Figure, already saved to ``out_file``.

    Raises:
        KeyError: ``bbc_df`` is missing a column in ``ycols``, or ``adj_df`` is
            missing a universal column.
    """
    missing = [c for c in ycols if c not in bbc_df.columns]
    if missing:
        raise KeyError(f"bbc_df is missing {missing}")
    _require(adj_df, [count_col])

    axis = _build_axis(bbc_df, genome_size, region_bed, collapse_gaps=collapse_gaps)
    x1, x2, keep = _extremity_coords(adj_df, axis)
    log.info("1d: %d/%d adjacencies on axis", keep.sum(), len(adj_df))

    n_rows = len(ycols)
    fig = plt.figure(figsize=(row_width, row_height * (n_rows + arc_height_ratio)))
    gs = GridSpec(
        n_rows + 1,
        1,
        figure=fig,
        height_ratios=[1.0] * n_rows + [arc_height_ratio],
        hspace=0.12,
    )
    axes = [fig.add_subplot(gs[i]) for i in range(n_rows + 1)]
    ax_arc = axes[-1]

    for i, ycol in enumerate(ycols):
        plot_scatter_1d(
            axes[i],
            bbc_df,
            axis,
            ycol,
            ylabel=(ylabels[i] if ylabels else ycol),
            ylim=(ylims[i] if ylims else None),
            href=(hrefs[i] if hrefs else None),
            markersize=markersize,
            plot_chrname=False,
        )
        if yscales and yscales[i] == "log":
            _set_log_y(axes[i], bbc_df[ycol], ylims[i] if ylims else None)

    _draw_arcs(
        ax_arc,
        axis,
        adj_df[keep],
        x1[keep],
        x2[keep],
        count_col=count_col,
        color=color,
        color_by_orient=color_by_orient,
        linewidth=linewidth,
        alpha_min=alpha_min,
        log_weight=log_weight,
        weight_bounds=weight_bounds,
        mb_ticks=mb_ticks,
        mb_tick_step=mb_tick_step,
    )

    if title:
        fig.suptitle(title, fontweight="bold", y=0.995)
    fig.savefig(out_file, dpi=dpi, bbox_inches="tight")
    log.info("1d: wrote %s", out_file)
    return fig


def plot_adjacency_genome_1d(
    adj_df,
    genome_size,
    out_file,
    ext_df=None,
    region_bed=None,
    count_col="#NOV",
    color="black",
    color_by_orient=True,
    linewidth=1.0,
    alpha_min=0.08,
    log_weight=True,
    weight_bounds=None,
    arc_height_ratio=1.6,
    ext_height_ratio=0.55,
    ext_color="#3f3f46",
    count_bounds=None,
    schematic_legend=True,
    legend_dot_boxes=False,
    row_height=2.2,
    row_width=20.0,
    mb_ticks=False,
    mb_tick_step=50_000_000,
    title=None,
    dpi=150,
):
    """Plot the adjacency graph alone across the genome, with no bin signal rows.

    ``plot_adjacency_1d`` hangs its arcs under RD/BAF rows and therefore needs a
    bin table. This draws the same arc panel against the whole reference and, when
    an extremity table is given, a stem row above it marking every breakend. It is
    the graph on its own: nothing here is derived from coverage.

    Stem height carries ``count_col`` on a log scale, so a breakend supported by
    hundreds of fragments is visibly taller than one supported by three, and arcs
    keep the geometry ``plot_adjacency_1d`` uses -- opacity by support, apex height
    by genomic distance, color by orientation.

    Args:
        adj_df: Universal adjacency table from any ``read_{sv_caller}``.
        genome_size: Path to a two-column chromosome-sizes file.
        out_file: Output image path; the extension picks the format.
        ext_df: Universal extremity table. ``None`` draws the arc panel only.
        region_bed: Optional whitelist BED restricting the drawn regions.
        count_col: Column driving arc opacity and stem height.
        color: Arc color used when ``color_by_orient`` is False.
        color_by_orient: Color arcs by the ("ORIENT-1", "ORIENT-2") pair.
        linewidth: Arc line width in points.
        alpha_min: Opacity floor of the weight normalisation.
        log_weight: Normalise ``log1p(count)`` rather than the raw count.
        weight_bounds: (low, high) bounds to normalise opacity against.
        arc_height_ratio: Arc panel height relative to one nominal row.
        ext_height_ratio: Extremity panel height relative to one nominal row.
        ext_color: Stem color.
        count_bounds: (low, high) raw ``count_col`` bounds; the high end is the
            count drawn at full height. Pass the same pair to every panel of a
            figure set so a stem means the same height in each; ``None``
            normalises against the extremities given here, which makes heights
            relative to this file alone.
        schematic_legend: Key the four orientation pairs under the arc panel with
            ``adjacency_schematic_legend``, the same key the dot plots carry, and
            drop the small colour key from the arc panel's right edge.
        legend_dot_boxes: Include the dot-plot miniatures in that key. Off by
            default: this figure draws arcs, not rays, so the ray row would key a
            geometry it never draws.
        row_height: Height in inches of one nominal row.
        row_width: Figure width in inches.
        mb_ticks: Tick intra-chromosome position in Mb instead of per chromosome.
        mb_tick_step: Spacing in bp between Mb ticks.
        title: Figure suptitle.
        dpi: Output resolution.

    Returns:
        matplotlib.figure.Figure, already saved to ``out_file``.

    Raises:
        KeyError: ``adj_df`` or ``ext_df`` is missing a universal column.
    """
    _require(adj_df, [count_col])

    # NB: () keeps every chromosome; GenomeAxis reads None as chrX/chrY/chrM.
    axis = GenomeAxis(region_bed, genome_size, excluded_chroms=(), collapse_gaps=False)
    x1, x2, keep = _extremity_coords(adj_df, axis)
    log.info("genome 1d: %d/%d adjacencies on axis", keep.sum(), len(adj_df))

    rows = (
        [ext_height_ratio, arc_height_ratio]
        if ext_df is not None
        else [arc_height_ratio]
    )
    fig = plt.figure(figsize=(row_width, row_height * sum(rows)))
    gs = GridSpec(len(rows), 1, figure=fig, height_ratios=rows, hspace=0.12)
    axes = [fig.add_subplot(gs[i]) for i in range(len(rows))]
    ax_arc = axes[-1]

    if ext_df is not None:
        missing = [
            c for c in ("#CHR", "START", "END", count_col) if c not in ext_df.columns
        ]
        if missing:
            raise KeyError(f"ext_df is missing {missing}")
        _draw_extremity_stems(
            axes[0],
            axis,
            ext_df,
            count_col=count_col,
            color=ext_color,
            count_bounds=count_bounds,
        )

    _draw_arcs(
        ax_arc,
        axis,
        adj_df[keep],
        x1[keep],
        x2[keep],
        count_col=count_col,
        color=color,
        color_by_orient=color_by_orient,
        linewidth=linewidth,
        alpha_min=alpha_min,
        log_weight=log_weight,
        weight_bounds=weight_bounds,
        mb_ticks=mb_ticks,
        mb_tick_step=mb_tick_step,
        orient_legend=not schematic_legend,
    )
    if schematic_legend:
        adjacency_schematic_legend(
            ax_arc, color_by_orient, linewidth, dot_boxes=legend_dot_boxes
        )

    if title:
        fig.suptitle(title, fontweight="bold", y=0.995)
    fig.savefig(out_file, dpi=dpi, bbox_inches="tight")
    log.info("genome 1d: wrote %s", out_file)
    return fig


def _draw_extremity_stems(ax, axis, ext_df, count_col, color, count_bounds=None):
    """Draw one stem per extremity, height carrying ``count_col`` on a log scale.

    Height is ``log1p(count)`` divided by ``log1p(count_bounds[1])``, so a
    full-height stem is the busiest breakend of the bound and a stem at half
    height carries roughly the square root of its support, not half of it. Read
    counts are heavy-tailed; a linear map would pin almost every stem at zero.
    """
    sites = pd.DataFrame(
        {
            "#CHR": ext_df["#CHR"].astype(str),
            "START": ext_df["START"],
            "END": ext_df["END"],
        }
    )
    x = axis.build_coordinates(sites).positions
    on = np.isfinite(x)
    counts = np.clip(
        np.nan_to_num(
            pd.to_numeric(ext_df[count_col], errors="coerce").to_numpy(dtype="float64")
        ),
        0.0,
        None,
    )
    hi = count_bounds[1] if count_bounds else (counts[on].max() if on.any() else 0.0)
    top = np.log1p(max(hi, 1e-9))
    h = np.clip(np.log1p(counts) / top, 0.0, 1.0)
    log.info("genome 1d: %d/%d extremities on axis", int(on.sum()), len(ext_df))

    ax.vlines(x[on], 0.0, h[on], color=color, linewidth=0.6, alpha=0.75)
    ax.set_ylim(0.0, 1.05)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.set_ylabel(f"extremity\n(log {count_col})", fontsize=11, fontweight="bold")
    draw_chr_boundaries(ax, axis, alpha=0.3)
    ax.set_xlim(axis.ch_coords[0], axis.chr_end)
    ax.set_xticks([])


def segment_lengths(ext_df, genome_size, region_bed=None, include_edges=False):
    """Distance between consecutive extremities, within the whitelisted regions.

    The extremity table partitions the genome; the pieces between neighbouring
    breakends are the segments the adjacency graph resolves. ``region_bed`` masks
    the comparison: extremities outside it are dropped and no segment is allowed to
    bridge a masked stretch, so a centromere never appears as one 3 Mb segment.

    Args:
        ext_df: Universal extremity table; needs "#CHR", "START", "END".
        genome_size: Path to a two-column chromosome-sizes file, used when
            ``region_bed`` is None and to order the output.
        region_bed: Whitelist BED. ``None`` treats each whole chromosome as one
            region.
        include_edges: Keep the two run-outs of each region, from its start to the
            first extremity and from the last to its end. Off by default: their
            length is set by where the mask ends rather than by the graph, so they
            would bias any summary of it.

    Returns:
        DataFrame with "#CHR", "START", "END", "LENGTH", "REGION" and "IS_EDGE",
        one row per segment, in reference order.

    Raises:
        KeyError: ``ext_df`` is missing a required column.
    """
    missing = [c for c in ("#CHR", "START", "END") if c not in ext_df.columns]
    if missing:
        raise KeyError(f"ext_df is missing {missing}")

    regions = _read_regions(genome_size, region_bed)
    mids = pd.DataFrame(
        {
            "#CHR": ext_df["#CHR"].astype(str),
            "MID": _midpoints(ext_df["START"], ext_df["END"]),
        }
    ).dropna(subset=["MID"])
    by_chrom = {c: np.sort(g["MID"].to_numpy()) for c, g in mids.groupby("#CHR")}

    rows = []
    for chrom, start, end, name in regions:
        pos = by_chrom.get(chrom, np.empty(0))
        inside = np.unique(pos[(pos >= start) & (pos < end)])
        bounds = np.concatenate([[start], inside, [end]]).astype("int64")
        for k in range(len(bounds) - 1):
            edge = k == 0 or k == len(bounds) - 2
            if edge and not include_edges:
                continue
            rows.append(
                (
                    chrom,
                    int(bounds[k]),
                    int(bounds[k + 1]),
                    int(bounds[k + 1] - bounds[k]),
                    name,
                    edge,
                )
            )

    out = pd.DataFrame(
        rows, columns=["#CHR", "START", "END", "LENGTH", "REGION", "IS_EDGE"]
    )
    log.info(
        "segments: %d over %d regions from %d extremities",
        len(out),
        len(regions),
        len(mids),
    )
    return out


def plot_segment_lengths(
    ext_df,
    genome_size,
    out_file,
    region_bed=None,
    include_edges=False,
    bins=40,
    orientation="horizontal",
    color="#2a78d6",
    median_color="#eb6834",
    quartiles=True,
    figsize=(6.4, 5.6),
    title=None,
    dpi=150,
):
    """Histogram the length of every inter-extremity segment.

    Bins are log-spaced, because segment lengths run from tens of bases inside an
    amplicon to tens of megabases between them and linear bins would put almost
    every segment in the first one.

    Drawn horizontally by default -- length on y, count on x -- so the length axis
    reads the same way round as it does on the genome panels and the median is an
    ``hlines`` across the bars. ``orientation="vertical"`` gives the conventional
    layout with length on x and the median as a vertical line.

    Args:
        ext_df: Universal extremity table; needs "#CHR", "START", "END".
        genome_size: Path to a two-column chromosome-sizes file.
        out_file: Output image path; the extension picks the format.
        region_bed: Whitelist BED masking the comparison. ``None`` uses whole
            chromosomes.
        include_edges: Keep each region's two run-outs; see ``segment_lengths``.
        bins: Number of log-spaced bins.
        orientation: "horizontal" (length on y) or "vertical" (length on x).
        color: Bar color.
        median_color: Color of the median and quartile lines.
        quartiles: Also mark the 25th and 75th percentiles, dashed and fainter.
        figsize: Figure size in inches.
        title: Figure title.
        dpi: Output resolution.

    Returns:
        matplotlib.figure.Figure, already saved to ``out_file``.

    Raises:
        KeyError: ``ext_df`` is missing a required column.
        ValueError: No segment survived the mask, or ``orientation`` is neither
            "horizontal" nor "vertical".
    """
    if orientation not in ("horizontal", "vertical"):
        raise ValueError(
            f"orientation must be horizontal or vertical, not {orientation!r}"
        )
    seg = segment_lengths(ext_df, genome_size, region_bed, include_edges)
    if seg.empty:
        raise ValueError("no segments to plot; check region_bed against ext_df")

    lengths = np.clip(seg["LENGTH"].to_numpy(dtype="float64"), 1.0, None)
    edges = np.logspace(np.log10(lengths.min()), np.log10(lengths.max()), int(bins) + 1)
    counts, _ = np.histogram(lengths, bins=edges)
    p25, med, p75 = (float(np.percentile(lengths, q)) for q in (25, 50, 75))

    fig, ax = plt.subplots(figsize=figsize)
    horizontal = orientation == "horizontal"
    widths = np.diff(edges)
    if horizontal:
        ax.barh(
            edges[:-1],
            counts,
            height=widths,
            align="edge",
            color=color,
            edgecolor="white",
            linewidth=0.3,
        )
        ax.set_yscale("log")
        ax.set_ylabel("segment length (bp)", fontsize=11, fontweight="bold")
        ax.set_xlabel("segments", fontsize=11, fontweight="bold")
        mark = ax.axhline
    else:
        ax.bar(
            edges[:-1],
            counts,
            width=widths,
            align="edge",
            color=color,
            edgecolor="white",
            linewidth=0.3,
        )
        ax.set_xscale("log")
        ax.set_xlabel("segment length (bp)", fontsize=11, fontweight="bold")
        ax.set_ylabel("segments", fontsize=11, fontweight="bold")
        mark = ax.axvline
    mark(
        med,
        color=median_color,
        linewidth=1.8,
        zorder=3,
        label=f"median {med:,.0f} bp (n={len(lengths)})",
    )
    if quartiles:
        for q, name in ((p25, "p25"), (p75, "p75")):
            mark(
                q,
                color=median_color,
                linewidth=1.0,
                linestyle="--",
                alpha=0.6,
                zorder=3,
                label=f"{name} {q:,.0f} bp",
            )

    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(fontsize=8.5, frameon=False, loc="best")
    if title:
        ax.set_title(title, fontweight="bold", fontsize=11)
    fig.tight_layout()
    fig.savefig(out_file, dpi=dpi, bbox_inches="tight")
    log.info(
        "segment lengths: %d segments, median %.0f bp -> %s",
        len(lengths),
        med,
        out_file,
    )
    return fig


def _read_regions(genome_size, region_bed):
    """Whitelisted intervals as (chrom, start, end, name), in reference order.

    ``region_bed`` None yields one region per chromosome, so the same code path
    serves the unmasked case.
    """
    sizes = read_chr_sizes(genome_size)
    if region_bed is None:
        return [(c, 0, int(sizes[c]), c) for c in sizes]

    bed = pd.read_csv(region_bed, sep="\t", header=None, comment="#", dtype=str)
    order = {c: i for i, c in enumerate(sizes)}
    rows = []
    for r in bed.itertuples(index=False):
        chrom = str(r[0])
        if chrom not in order:
            continue
        name = str(r[3]) if len(r) > 3 else chrom
        rows.append((chrom, int(r[1]), int(r[2]), name))
    rows.sort(key=lambda t: (order[t[0]], t[1]))
    return rows


def plot_adjacency_2d(
    bbc_df,
    adj_df,
    out_file,
    xcol="BAF",
    ycol="RD",
    count_col="#NOV",
    color="black",
    color_by_orient=True,
    linewidth=1.5,
    alpha_min=0.08,
    log_weight=True,
    weight_bounds=None,
    hue=None,
    palette=None,
    xlim=None,
    ylim=None,
    markersize=None,
    title=None,
    dpi=150,
):
    """Plot bins in ``(xcol, ycol)`` space with each adjacency drawn as a link.

    Each extremity is snapped, by the midpoint of its ``[START, END)`` window, to
    the bin containing it, so an adjacency becomes a straight segment between the
    two dots its extremities land in. Links whose two extremities fall in the same
    bin are dropped, since they carry no direction in this space.

    Args:
        bbc_df: Bin table with "#CHR", "START", "END", ``xcol`` and ``ycol``.
        adj_df: Universal adjacency table from any ``read_{sv_caller}``.
        out_file: Output image path.
        xcol: Bin column on the x axis, typically "BAF".
        ycol: Bin column on the y axis, typically "RD" or a fractional copy number.
        count_col: Adjacency column driving link opacity.
        color: Link color used when ``color_by_orient`` is False.
        color_by_orient: Color links by the ("ORIENT-1", "ORIENT-2") pair, one hue
            per adjacency orientation, instead of a single ``color``.
        linewidth: Link line width in points, the same for every link.
        alpha_min: Opacity floor, the eps of the ``[eps, 1]`` weight normalisation.
        log_weight: Normalise ``log1p(count)`` rather than the raw count.
        weight_bounds: (low, high) weight bounds to normalise against; ``None``
            normalises against the linked adjacencies only.
        hue: Bin column coloring the scatter, e.g. "CLUSTER".
        palette: Color map for ``hue``.
        xlim: (low, high) x limits; ``None`` autoscales.
        ylim: (low, high) y limits; ``None`` autoscales.
        markersize: Scatter marker size.
        title: Figure title.
        dpi: Output resolution.

    Returns:
        matplotlib.figure.Figure, already saved to ``out_file``.

    Raises:
        KeyError: ``bbc_df`` is missing ``xcol`` or ``ycol``, or ``adj_df`` is
            missing a universal column.
    """
    missing = [c for c in (xcol, ycol) if c not in bbc_df.columns]
    if missing:
        raise KeyError(f"bbc_df is missing {missing}")
    _require(adj_df, [count_col])

    obs = bbc_df.copy()
    if "SAMPLE" not in obs.columns:
        obs["SAMPLE"] = "sample"

    grid = plot_scatter_2d(
        obs,
        xcol,
        ycol,
        hue=hue,
        palette=palette,
        markersize=markersize,
        xlim=xlim,
        ylim=ylim,
        title=title,
        refline_x=0.5 if xcol == "BAF" else None,
    )
    ax = grid.ax_joint

    mid = {i: (adj_df[f"START-{i}"] + adj_df[f"END-{i}"]) // 2 for i in (1, 2)}
    b1 = _assign_bins(adj_df["#CHR-1"], mid[1], obs)
    b2 = _assign_bins(adj_df["#CHR-2"], mid[2], obs)
    keep = (b1 >= 0) & (b2 >= 0) & (b1 != b2)
    log.info("2d: %d/%d adjacencies linked", keep.sum(), len(adj_df))

    sub = adj_df[keep]
    xv, yv = obs[xcol].to_numpy(), obs[ycol].to_numpy()
    alphas = _scale_alphas(sub[count_col], alpha_min, log_weight, weight_bounds)
    colors = _arc_colors(sub, color, color_by_orient)
    i1s, i2s = b1[keep], b2[keep]
    for i in np.argsort(alphas):
        ax.plot(
            [xv[i1s[i]], xv[i2s[i]]],
            [yv[i1s[i]], yv[i2s[i]]],
            color=colors[i],
            linewidth=linewidth,
            alpha=alphas[i],
            zorder=1,
            solid_capstyle="round",
        )

    # NB: clear the JointGrid's right marginal axes before the legend starts.
    _add_orient_legend(ax, color_by_orient, linewidth, x_anchor=1.28)
    grid.figure.savefig(out_file, dpi=dpi, bbox_inches="tight")
    log.info("2d: wrote %s", out_file)
    return grid.figure


def plot_dot_graph(
    adj_df,
    genome_size,
    out_file,
    ext_df=None,
    scale="rank",
    region_bed=None,
    collapse_gaps=True,
    excluded_chroms=None,
    count_col="#NOV",
    color="black",
    color_by_orient=True,
    linewidth=1.2,
    alpha_min=0.08,
    log_weight=True,
    weight_bounds=None,
    ray_max_frac=0.012,
    ray_min_frac=0.004,
    rank_min_cells=4,
    grid_alpha=0.15,
    diag_alpha=0.5,
    figsize=9.0,
    title=None,
    dpi=150,
):
    """Plot the adjacency graph as a genome-versus-genome dot plot.

    Both axes carry the reference in chromosome order, so a point ``(x, y)`` reads
    "locus x is joined to locus y". The reference genome joins every position to
    the next, which is the main diagonal, drawn dashed once per chromosome -- there
    is no reference adjacency between the end of one chromosome and the start of
    the next. Every novel adjacency is therefore an off-diagonal mark, and its
    distance from the diagonal is the size of the event.

    Both axes are gridded at every extremity and at each chromosome bound, so the
    genome is partitioned into the segments the adjacency graph actually resolves.

    An adjacency is drawn as a ray from its junction point, marked with a dot at
    the foot so the heading is unambiguous. The heading encodes the orientation
    pair, ``dx = +1`` when ``ORIENT-1`` is "+" and ``dy = +1`` when ``ORIENT-2`` is
    "-":

        (+,-)  NE  deletion-like, parallel to the reference diagonal
        (-,+)  SW  duplication-like, antiparallel to it
        (+,+)  SE  inversion, head to head
        (-,-)  NW  inversion, tail to tail

    A reference join is exactly ("+", "-"), which is why the reference-like pair is
    the one that runs parallel to the diagonal. Ray length is bounded by the
    distance to the next partition line in that heading, so a ray stays inside the
    cell it points into, then floored at ``ray_min_frac`` so a ray inside a 50 bp
    cell is still visible -- that floor is the one case where a ray overspills its
    cell. Color repeats the orientation pair as hue, opacity carries ``count_col``,
    and line width is constant, matching the arc panels.

    Every adjacency is drawn twice, mirrored across the diagonal, so the plot is
    symmetric and can be read from either axis. A foldback, whose two extremities
    are one node, lands on the diagonal itself and is told apart only by its SE/NW
    heading; the AA COLO320DM reconstruction has 30 of them.

    Args:
        adj_df: Universal adjacency table from any ``read_{sv_caller}``; needs
            "#CHR-i", "START-i", "END-i", "ORIENT-i" and ``count_col``.
        genome_size: Path to a two-column chromosome-sizes file, which also sets
            the chromosome order of both axes.
        out_file: Output image path. The extension picks the matplotlib format.
        ext_df: Extremity table partitioning the axes. ``None`` derives the
            partition from ``adj_df``'s own extremities, which differs only when
            the two tables were filtered apart.
        scale: "rank", the default, gives every inter-extremity stretch one cell
            of equal width; "bp" places extremities at their genomic coordinate
            through a ``cnplot.GenomeAxis``. Amplicon breakpoints sit within a few
            Mb of a 3 Gb genome, so "bp" needs ``region_bed`` to be readable while
            "rank" shows every junction at any scale, which is why it is the
            default.
        region_bed: Optional whitelist BED restricting the drawn regions. "bp"
            scale only; ``None`` draws full-length chromosomes.
        collapse_gaps: Remove the stretches ``region_bed`` does not cover, which
            is what makes it a zoom. "bp" scale only.
        excluded_chroms: Chromosomes to drop. ``None`` keeps every chromosome in
            ``genome_size``, including those carrying no adjacency at all, so the
            axes are the whole reference and two samples are comparable. Note this
            overrides cnplot's own default of dropping chrX / chrY / chrM.
        count_col: Adjacency column driving ray opacity.
        color: Ray color used when ``color_by_orient`` is False.
        color_by_orient: Color rays by the ("ORIENT-1", "ORIENT-2") pair.
        linewidth: Ray line width in points, the same for every ray.
        alpha_min: Opacity floor, the eps of the ``[eps, 1]`` weight normalisation.
        log_weight: Normalise ``log1p(count)`` rather than the raw count.
        weight_bounds: (low, high) weight bounds from ``adjacency_weight_bounds``.
            Pass the whole call set's bounds so opacity means the same here as in
            the 1D and 2D panels.
        ray_max_frac: Ray length ceiling, as a fraction of the axis span.
        ray_min_frac: Ray length floor, as a fraction of the axis span.
        rank_min_cells: Least width, in cells, of one chromosome block on the rank
            scale. A chromosome carrying no adjacency is otherwise one cell wide
            and its tick label collides with its neighbours'. The padding lands on
            the block's two edge cells, so stretches between extremities keep unit
            width. "rank" scale only.
        grid_alpha: Opacity of the per-extremity grid lines.
        diag_alpha: Opacity of the dashed reference diagonals.
        figsize: Figure side in inches. The figure is square, since the axes are
            equal-aspect -- otherwise the +/-1 ray slopes stop reading as 45
            degrees.
        title: Figure title.
        dpi: Output resolution.

    Returns:
        matplotlib.figure.Figure, already saved to ``out_file``.

    Raises:
        KeyError: ``adj_df`` is missing a universal column.
        ValueError: ``scale`` is not "bp" or "rank".
    """
    _require(adj_df, [count_col, "ORIENT-1", "ORIENT-2"])
    if scale not in ("bp", "rank"):
        raise ValueError(f"scale must be 'bp' or 'rank', not {scale!r}")

    model = _dot_axis(
        adj_df,
        ext_df,
        genome_size,
        scale,
        region_bed,
        collapse_gaps,
        excluded_chroms,
        rank_min_cells,
    )
    log.info(
        "dot: %d/%d adjacencies on axis, %d partition lines over %d chromosomes",
        model.keep.sum(),
        len(adj_df),
        len(model.partition),
        len(model.blocks),
    )

    sub = adj_df[model.keep]
    x1, x2 = model.x1[model.keep], model.x2[model.keep]
    alphas = _scale_alphas(sub[count_col], alpha_min, log_weight, weight_bounds)
    colors = _arc_colors(sub, color, color_by_orient)
    span = model.hi - model.lo
    bounds = (ray_min_frac * span, ray_max_frac * span)

    fig, ax = plt.subplots(figsize=(figsize, figsize))
    _draw_dot_grid(ax, model, grid_alpha, diag_alpha)
    for mirror in (False, True):
        xs, ys = (x2, x1) if mirror else (x1, x2)
        dx, dy = _ray_directions(sub, mirror)
        length = _ray_lengths(xs, ys, dx, dy, model, bounds)
        # NB: faintest first, so the strongest edges are not buried by weak ones.
        for i in np.argsort(alphas):
            ax.plot(
                [xs[i], xs[i] + length[i] * dx[i]],
                [ys[i], ys[i] + length[i] * dy[i]],
                color=colors[i],
                linewidth=linewidth,
                alpha=alphas[i],
                marker="o",
                markevery=[0],
                markersize=linewidth * 1.8,
                solid_capstyle="round",
                zorder=2,
            )

    _decorate_dot_axes(ax, model, scale)
    adjacency_schematic_legend(ax, color_by_orient, linewidth)
    if title:
        ax.set_title(title, fontweight="bold")
    fig.savefig(out_file, dpi=dpi, bbox_inches="tight")
    log.info("dot: wrote %s", out_file)
    return fig


# ---- axis and coordinate helpers ---- #


def _build_axis(bbc_df, genome_size, region_bed, collapse_gaps=False):
    """Build a GenomeAxis limited to the chromosomes present in ``bbc_df``.

    Args:
        bbc_df: Bin table whose chromosomes the axis is restricted to.
        genome_size: Path to a two-column chromosome-sizes file.
        region_bed: Optional whitelist BED restricting the drawn regions.
        collapse_gaps: Drop the space between whitelisted regions, so the axis spans
            only the regions themselves. Keep False for a genome-wide view, where true
            genomic spacing is what makes distances comparable; set True to zoom onto a
            few intervals, where the gaps would otherwise leave the data in slivers.

    Returns:
        The axis.
    """
    keep = set(bbc_df["#CHR"].astype(str))
    excluded = [c for c in read_chr_sizes(genome_size) if c not in keep]
    return GenomeAxis(
        region_bed, genome_size, excluded_chroms=excluded, collapse_gaps=collapse_gaps
    )


def _require(adj_df, extra=()):
    """Raise if the frame is missing a universal column this module reads."""
    missing = [c for c in [*_ADJ_GEOMETRY, *extra] if c not in adj_df.columns]
    if missing:
        raise KeyError(f"adj_df is missing universal columns {missing}")


def _extremity_coords(adj_df, axis):
    """Map both extremities of every adjacency onto the genome axis.

    Each extremity is placed at the midpoint of its ``[START, END)`` confidence
    window. Returns (x1, x2, keep), where ``keep`` marks adjacencies whose two
    extremities both landed on a drawn segment.
    """
    x = []
    for i in (1, 2):
        sites = pd.DataFrame(
            {
                "#CHR": adj_df[f"#CHR-{i}"].astype(str),
                "START": adj_df[f"START-{i}"],
                "END": adj_df[f"END-{i}"],
            }
        )
        x.append(axis.build_coordinates(sites).positions)
    return x[0], x[1], np.isfinite(x[0]) & np.isfinite(x[1])


@dataclass(frozen=True)
class _DotAxis:
    """Where every extremity and every grid line sits on a genome-versus-genome axis.

    One model serves both scales, so the drawing code never branches on ``scale``.

    Attributes:
        x1: (n,) axis coordinate of each adjacency's side-1 extremity, NaN off axis.
        x2: (n,) the same for side 2.
        keep: (n,) bool, adjacencies whose two extremities both landed on the axis.
        partition: Sorted grid-line coordinates, extremities plus chromosome bounds.
        blocks: (low, high) axis extent of each chromosome, in axis order.
        labels: Chromosome names aligned to ``blocks``.
        lo: Left/bottom axis limit.
        hi: Right/top axis limit.
    """

    x1: np.ndarray
    x2: np.ndarray
    keep: np.ndarray
    partition: np.ndarray
    blocks: list
    labels: list
    lo: float
    hi: float

    @property
    def ticks(self):
        """Chromosome midpoints, for one tick per chromosome on either axis."""
        return [(low + high) / 2 for low, high in self.blocks]


def _dot_axis(
    adj_df,
    ext_df,
    genome_size,
    scale,
    region_bed,
    collapse_gaps,
    excluded_chroms,
    min_cells,
):
    """Build the dot-plot coordinate model for either scale."""
    sites = _extremity_sites(adj_df, ext_df)
    if scale == "bp":
        return _bp_dot_axis(
            adj_df, sites, genome_size, region_bed, collapse_gaps, excluded_chroms
        )
    return _rank_dot_axis(adj_df, sites, genome_size, excluded_chroms, min_cells)


def _extremity_sites(adj_df, ext_df):
    """Return the distinct extremity loci the axes are partitioned by.

    Falling back to the adjacency table's own sides keeps the function usable
    without an extremity table; the two agree except where they were filtered
    apart.
    """
    if ext_df is not None:
        sites = ext_df[["#CHR", "START", "END"]].copy()
    else:
        sites = pd.concat(
            [
                adj_df[[f"#CHR-{i}", f"START-{i}", f"END-{i}"]].set_axis(
                    ["#CHR", "START", "END"], axis=1
                )
                for i in (1, 2)
            ],
            ignore_index=True,
        )
    sites["#CHR"] = sites["#CHR"].astype(str)
    sites = sites.dropna(subset=["START", "END"])
    return sites.drop_duplicates().reset_index(drop=True)


def _bp_dot_axis(adj_df, sites, genome_size, region_bed, collapse_gaps, excluded):
    """Coordinate model on true genomic spacing, through a ``cnplot.GenomeAxis``.

    ``_build_axis`` cannot be reused: it takes its chromosome set from a bin table,
    which this plot does not have, and it keeps cnplot's default of dropping the
    sex and mitochondrial chromosomes, which this plot does not want.
    """
    # NB: () keeps every chromosome; GenomeAxis reads None as chrX/chrY/chrM.
    axis = GenomeAxis(
        region_bed,
        genome_size,
        excluded_chroms=excluded or (),
        collapse_gaps=collapse_gaps,
    )
    x1, x2, keep = _extremity_coords(adj_df, axis)
    lines = axis.build_coordinates(sites).positions
    edges = np.asarray(axis.ch_coords, dtype=float)
    partition = np.unique(np.concatenate([lines[np.isfinite(lines)], edges]))
    blocks = [(edges[i], edges[i + 1]) for i in range(len(axis.chrs))]
    return _DotAxis(
        x1,
        x2,
        keep,
        partition,
        blocks,
        list(axis.xlab_chrs),
        float(edges[0]),
        float(axis.chr_end),
    )


def _rank_dot_axis(adj_df, sites, genome_size, excluded, min_cells):
    """Coordinate model on the extremity partition, one unit-width cell per stretch.

    A chromosome carrying ``n`` extremities occupies ``n + 1`` cells, so every
    junction is visible whatever its size in base pairs. A chromosome too sparse to
    fill ``min_cells`` is widened to it, and the extra width goes to its two edge
    cells alone: every stretch *between* two extremities keeps unit width, so the
    invariant that makes the axis readable survives and only the run-out to the
    chromosome bound is stretched. It only ever fires for ``n <= min_cells - 2``.

    Extremities are keyed by ``(#CHR, midpoint)``, computed the same way on both
    tables, so the join back to the adjacency sides is exact by construction.
    """
    drop = {str(c) for c in (excluded or ())}
    mids = pd.DataFrame(
        {"#CHR": sites["#CHR"], "MID": _midpoints(sites["START"], sites["END"])}
    )
    by_chrom = {c: np.unique(g["MID"]) for c, g in mids.groupby("#CHR", sort=False)}

    coord, blocks, labels, offset = {}, [], [], 0.0
    empty = np.empty(0, dtype=np.int64)
    for chrom in read_chr_sizes(genome_size):
        if chrom in drop:
            continue
        positions = by_chrom.get(chrom, empty)
        width = max(len(positions) + 1, min_cells)
        pad = (width - len(positions) - 1) / 2
        blocks.append((offset, offset + width))
        for k, pos in enumerate(positions):
            coord[(chrom, int(pos))] = offset + pad + 1 + k
        labels.append(chrom)
        offset += width

    x = []
    for i in (1, 2):
        chroms = adj_df[f"#CHR-{i}"].astype(str)
        pos = _midpoints(adj_df[f"START-{i}"], adj_df[f"END-{i}"])
        x.append(
            np.array(
                [
                    coord.get((c, int(p)), np.nan) if pd.notna(p) else np.nan
                    for c, p in zip(chroms, pos, strict=True)
                ],
                dtype=float,
            )
        )

    edges = np.asarray([e for block in blocks for e in block], dtype=float)
    lines = np.fromiter(coord.values(), dtype=float, count=len(coord))
    return _DotAxis(
        x[0],
        x[1],
        np.isfinite(x[0]) & np.isfinite(x[1]),
        np.unique(np.concatenate([lines, edges])),
        blocks,
        labels,
        0.0,
        offset,
    )


def _midpoints(start, end):
    """Integer midpoint of each ``[START, END)`` window, NA-safe."""
    total = pd.to_numeric(start, errors="coerce") + pd.to_numeric(end, errors="coerce")
    return total // 2


def _assign_bins(chroms, positions, bbc_df):
    """Return the ``bbc_df`` row index containing each site, or -1 if none does."""
    out = np.full(len(chroms), -1, dtype=np.int64)
    order = np.arange(len(bbc_df))
    for chrom, grp in bbc_df.groupby("#CHR", sort=False):
        hit = np.asarray(chroms.astype(str) == str(chrom))
        if not hit.any():
            continue
        idx = order[bbc_df["#CHR"].to_numpy() == chrom]
        starts, ends = grp["START"].to_numpy(), grp["END"].to_numpy()
        srt = np.argsort(starts)
        starts, ends, idx = starts[srt], ends[srt], idx[srt]
        pos = np.asarray(positions)[hit]
        j = np.searchsorted(starts, pos, side="right") - 1
        ok = (j >= 0) & (pos < ends[np.clip(j, 0, len(ends) - 1)])
        placed = np.where(ok, idx[np.clip(j, 0, len(idx) - 1)], -1)
        out[hit] = placed
    return out


# ---- arc drawing ---- #


def adjacency_weight_bounds(adj_df, count_col="#NOV", log_weight=True):
    """Return the (low, high) weight bounds of a full adjacency set.

    Pass the result as ``weight_bounds`` to every panel so a given read count maps
    to the same opacity everywhere, instead of being renormalised per subset.

    Args:
        adj_df: Universal adjacency table from any ``read_{sv_caller}``.
        count_col: Column holding the supporting fragment count.
        log_weight: Must match the ``log_weight`` used when plotting.

    Returns:
        (low, high) floats in the transformed weight space.
    """
    v = _weights(adj_df[count_col], log_weight)
    return float(np.nanmin(v)), float(np.nanmax(v))


def _weights(counts, log_weight):
    """Coerce a count column to floats, optionally on a log1p scale."""
    c = pd.to_numeric(counts, errors="coerce").fillna(0).to_numpy(dtype=float)
    c = np.clip(c, 0.0, None)
    return np.log1p(c) if log_weight else c


def _scale_alphas(counts, alpha_min, log_weight=True, bounds=None):
    """Min-max normalise edge weights onto ``[alpha_min, 1]``.

    Passing ``bounds`` from a superset of the edges keeps the mapping identical
    across panels, so an arc's opacity means the same thing in every figure.
    """
    v = _weights(counts, log_weight)
    lo, hi = bounds if bounds is not None else (v.min(initial=0.0), v.max(initial=0.0))
    if hi <= lo:
        return np.full(len(v), 1.0)
    frac = np.clip((v - lo) / (hi - lo), 0.0, 1.0)
    return alpha_min + (1.0 - alpha_min) * frac


def _arc_colors(adj_df, color, color_by_orient):
    """Return a per-adjacency color list.

    ``color`` may be a single matplotlib color or a mapping from ``AID`` to a color,
    which lets a caller color arcs by any per-adjacency attribute. A mapping is looked
    up row by row, so it survives the row filtering each panel does; rows it does not
    name fall back to ``_UNKNOWN_ORIENT_COLOR``. A mapping takes precedence over
    ``color_by_orient``.

    Args:
        adj_df: Adjacency rows to color, already filtered to the plotted axis.
        color: A color, or a dict keyed by ``AID``.
        color_by_orient: Color by the (ORIENT-1, ORIENT-2) pair instead.

    Returns:
        One color per row, in row order.
    """
    if isinstance(color, dict):
        return [color.get(a, _UNKNOWN_ORIENT_COLOR) for a in adj_df["AID"]]
    if not color_by_orient or not {"ORIENT-1", "ORIENT-2"} <= set(adj_df.columns):
        return [color] * len(adj_df)
    pair = (
        "("
        + adj_df["ORIENT-1"].astype(str)
        + ","
        + adj_df["ORIENT-2"].astype(str)
        + ")"
    )
    return [ORIENT_COLORS.get(o, _UNKNOWN_ORIENT_COLOR) for o in pair]


def _set_log_y(ax, values, ylim):
    """Switch a row to a log y scale, keeping the limits inside the positive range."""
    v = pd.to_numeric(values, errors="coerce")
    pos = v[v > 0]
    if pos.empty:
        return
    ax.set_yscale("log")
    low = (
        pos.min() * 0.5 if ylim is None or ylim[0] is None or ylim[0] <= 0 else ylim[0]
    )
    high = pos.max() * 2.0 if ylim is None or ylim[1] is None else ylim[1]
    ax.set_ylim(low, high)


def _draw_arcs(
    ax,
    axis,
    adj_df,
    x1,
    x2,
    count_col,
    color,
    color_by_orient,
    linewidth,
    alpha_min,
    log_weight,
    weight_bounds,
    mb_ticks=False,
    mb_tick_step=50_000_000,
    orient_legend=True,
):
    """Draw one downward cubic-Bezier arc per adjacency on a bare genome axes.

    The arc panel spans y in [0, 1] with the baseline at the top, so arc feet
    align with the bins in the rows above and deeper arcs read as longer joins.
    Every arc has the same line width; supporting read count is carried by opacity.
    """
    alphas = _scale_alphas(adj_df[count_col], alpha_min, log_weight, weight_bounds)
    colors = _arc_colors(adj_df, color, color_by_orient)

    span = np.abs(x2 - x1)
    total = max(axis.chr_end - axis.ch_coords[0], 1.0)
    # NB: log span so local joins stay flat and translocations arch full height.
    frac = np.log10(np.clip(span, 1.0, None)) / np.log10(total)
    heights = _H_MIN + (_H_MAX - _H_MIN) * np.clip(frac, 0.0, 1.0)

    # NB: faintest first, so the strongest edges are not buried by weak ones.
    for i in np.argsort(alphas):
        path = Path(
            [
                (x1[i], 1.0),
                (x1[i], 1.0 - heights[i]),
                (x2[i], 1.0 - heights[i]),
                (x2[i], 1.0),
            ],
            [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4],
        )
        ax.add_patch(
            PathPatch(
                path,
                facecolor="none",
                edgecolor=colors[i],
                linewidth=linewidth,
                alpha=alphas[i],
            )
        )

    ax.set_ylim(0.0, 1.0)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.set_ylabel("adjacency", fontsize=12, fontweight="bold")

    draw_chr_boundaries(ax, axis, alpha=0.3)
    decorate_genome_axis(ax, axis, plot_chrname=not mb_ticks)
    if mb_ticks:
        _draw_mb_ticks(ax, axis, mb_tick_step)
    if orient_legend:
        _add_orient_legend(ax, color_by_orient, linewidth)


# ---- dot plot drawing ---- #


def _ray_directions(adj_df, mirror=False):
    """Return the (dx, dy) heading of each adjacency's ray, each entry +1 or -1.

    ``dx`` is +1 when ``ORIENT-1`` is "+" and ``dy`` is +1 when ``ORIENT-2`` is
    "-", which is exactly the reference join, so a reference-like adjacency heads
    NE along the diagonal. On the mirrored copy the two sides swap roles, and a
    reference join then heads SW -- still along the diagonal, so the picture stays
    symmetric.
    """
    o1 = adj_df["ORIENT-1"].astype(str).to_numpy()
    o2 = adj_df["ORIENT-2"].astype(str).to_numpy()
    if mirror:
        o1, o2 = o2, o1
    return np.where(o1 == "+", 1.0, -1.0), np.where(o2 == "-", 1.0, -1.0)


def _ray_lengths(xs, ys, dx, dy, model, bounds):
    """Length of each ray: room to the next partition line, clipped to ``bounds``.

    Both axes constrain it, so a ray stays inside the cell it points into. The
    floor is the one exception: an extremity pair a few bases apart would otherwise
    draw a ray shorter than the line width.
    """
    room = np.minimum(
        _room(xs, dx, model.partition, model.lo, model.hi),
        _room(ys, dy, model.partition, model.lo, model.hi),
    )
    return np.clip(room, *bounds)


def _room(coords, direction, partition, lo, hi):
    """Distance from each coordinate to the next partition line along ``direction``."""
    n = len(partition)
    ahead = np.searchsorted(partition, coords, side="right")
    behind = np.searchsorted(partition, coords, side="left") - 1
    to_next = np.where(ahead < n, partition[np.clip(ahead, 0, n - 1)], hi) - coords
    to_prev = coords - np.where(behind >= 0, partition[np.clip(behind, 0, n - 1)], lo)
    return np.clip(np.where(direction > 0, to_next, to_prev), 0.0, None)


def _draw_dot_grid(ax, model, grid_alpha, diag_alpha):
    """Grid both axes at every extremity, then chromosome bounds and the diagonals.

    One dashed diagonal per chromosome, not one across the genome: the diagonal is
    the reference adjacency chain, and no reference adjacency joins the end of one
    chromosome to the start of the next.
    """
    edges = np.unique([e for block in model.blocks for e in block])
    inner = np.setdiff1d(model.partition, edges)
    for draw in (ax.vlines, ax.hlines):
        draw(
            inner,
            model.lo,
            model.hi,
            colors="0.55",
            linewidth=0.4,
            alpha=grid_alpha,
            zorder=0,
        )
        draw(
            edges,
            model.lo,
            model.hi,
            colors="0.35",
            linewidth=0.9,
            alpha=0.6,
            zorder=1,
        )
    for low, high in model.blocks:
        ax.plot(
            [low, high],
            [low, high],
            linestyle="--",
            linewidth=0.9,
            color="0.45",
            alpha=diag_alpha,
            zorder=1,
        )


def _segment_end(name, orient):
    """x of the end an adjacency attaches to, in segment-row fractions.

    Args:
        name: "j" for the segment on the x axis, "k" for the one on the y axis.
        orient: "-" for the tail of the segment, "+" for its head.

    Returns:
        The x coordinate of that end.
    """
    tail, head = _SEG_ENDS[name]
    return head if orient == "+" else tail


def _draw_segment_pair(sub, orient_pair, color, linewidth):
    """Draw the adjacency as two segments joined by an arc, under one legend box.

    Each segment is a right-pointing arrow, so its tail is the left end and its
    head the right end. The arc leaves each segment at the end its own
    orientation names, which is the adjacency ``orient_pair`` written out.
    """
    for name in ("j", "k"):
        x0, x1 = _SEG_ENDS[name]
        sub.annotate(
            "",
            xy=(x1, _SEG_Y),
            xytext=(x0, _SEG_Y),
            arrowprops={
                "arrowstyle": "-|>,head_width=0.16,head_length=0.34",
                "color": "0.25",
                "linewidth": linewidth * 0.7,
                "shrinkA": 0,
                "shrinkB": 0,
            },
        )
    xa = _segment_end("j", orient_pair[1])
    xb = _segment_end("k", orient_pair[3])
    span = abs(xb - xa)
    top = _SEG_Y + _SEG_ARC_H * (_SEG_ARC_FLOOR + (1.0 - _SEG_ARC_FLOOR) * span)
    sub.add_patch(
        PathPatch(
            Path(
                [(xa, _SEG_Y), (xa, top), (xb, top), (xb, _SEG_Y)],
                [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4],
            ),
            edgecolor=color,
            facecolor="none",
            linewidth=linewidth,
            capstyle="round",
        )
    )


def adjacency_schematic_legend(
    ax,
    color_by_orient=True,
    linewidth=1.2,
    dot_boxes=True,
    box=0.10,
    gap=0.05,
    y_anchor=-0.12,
):
    """Key the four orientation pairs as schematics rather than as text.

    Panel-independent, so every figure drawing adjacencies keys them the same way
    and in the same four ``ORIENT_COLORS``. ``dot_boxes`` selects how much of the
    key applies: the dot plot keys a ray heading and wants both rows, while the
    arc panels draw no ray and want the segment row alone.

    The segment row is the adjacency as two segments, each a right-pointing arrow
    whose tail is its left end and head its right end, with an arc leaving each at
    the end its own orientation names.

    The dot-box row above it is a miniature of the dot plot: the dashed reference
    diagonal and both copies of one adjacency, so a mark is matched to its key by
    shape instead of by decoding a "(+,-)" string. Both copies, because that plot
    draws every adjacency twice, once per axis it is read from, at ``(x, y)`` and
    ``(y, x)``; the second heading is the first with the two sides swapped, which
    is ``RAY_HEADINGS`` of the reversed pair. For "(-,-)" and "(+,+)" that leaves
    the heading unchanged and the two rays run parallel; for "(-,+)" and "(+,-)"
    they oppose.

    The label is the adjacency as schema.py defines it -- an unordered pair of
    (extremity, orientation), written with j for the extremity on the x axis and k
    for the one on the y axis. Unordered means swapping an extremity together with
    its own orientation names the same adjacency, which is what the mirrored copy
    across the diagonal draws; the four pairs stay distinct because each
    orientation stays attached to its own extremity.

    Args:
        ax: Axes the legend is anchored outside of.
        color_by_orient: False draws nothing, matching the single-color mode.
        linewidth: Ray width in the schematics, floored so a hairline stays legible.
        dot_boxes: Draw the dot-plot miniatures above the segment row. Off for a
            panel that draws arcs rather than rays.
        box: Side of one schematic, as a fraction of the axes WIDTH. Its height
            is derived from the axes aspect so the schematic stays square on a
            wide, short arc panel as well as on the square dot plot.
        gap: Room between two boxes, as a fraction of the axes width.
        y_anchor: Top of the row, in axes fractions. Negative, since the row sits
            below the axes and has to clear the ticks and the x label.
    """
    if not color_by_orient:
        return
    # NB: an inset rectangle is in axes fractions, so a square on screen needs the
    # vertical extents scaled by the axes width-to-height ratio.
    pos = ax.get_position()
    fig_w, fig_h = ax.figure.get_size_inches()
    box_h = box * (pos.width * fig_w) / (pos.height * fig_h)

    x0 = 0.5 - (4 * box + 3 * gap) / 2
    label_y = y_anchor - (box_h if dot_boxes else box_h * _SEG_ROW_H) / 2
    ax.text(
        x0 - 0.03,
        label_y,
        r"$\mathbf{\{j^{\sigma},k^{\sigma'}\}}$",
        transform=ax.transAxes,
        ha="right",
        va="center",
        fontsize=9,
    )
    width = max(linewidth, 1.6)
    dot_h = box_h if dot_boxes else 0.0
    for i, (pair, col) in enumerate(ORIENT_COLORS.items()):
        left = x0 + i * (box + gap)
        if dot_boxes:
            sub = ax.inset_axes([left, y_anchor - box_h, box, box_h])
            sub.set_xlim(0.0, 1.0)
            sub.set_ylim(0.0, 1.0)
            sub.set_aspect("equal")
            sub.set_xticks([])
            sub.set_yticks([])
            for spine in sub.spines.values():
                spine.set_color("0.6")
                spine.set_linewidth(0.8)
            sub.plot(
                [0, 1], [0, 1], linestyle="--", linewidth=0.8, color="0.45", alpha=0.5
            )
            mirrored = f"({pair[3]},{pair[1]})"
            for (px, py), heading in (
                ((_LEGEND_LO, _LEGEND_HI), RAY_HEADINGS[pair]),
                ((_LEGEND_HI, _LEGEND_LO), RAY_HEADINGS[mirrored]),
            ):
                dx, dy = heading
                sub.plot(
                    [px, px + _LEGEND_RAY * dx],
                    [py, py + _LEGEND_RAY * dy],
                    color=col,
                    linewidth=width,
                    marker="o",
                    markevery=[0],
                    markersize=width * 1.8,
                    solid_capstyle="round",
                )
        row_h = box_h * _SEG_ROW_H
        seg = ax.inset_axes(
            [left, y_anchor - dot_h - box_h * _SEG_ROW_GAP - row_h, box, row_h]
        )
        seg.set_xlim(0.0, 1.0)
        seg.set_ylim(0.0, 1.0)
        seg.set_xticks([])
        seg.set_yticks([])
        seg.patch.set_alpha(0.0)
        for spine in seg.spines.values():
            spine.set_visible(False)
        _draw_segment_pair(seg, pair, col, width)
        seg.text(
            0.5,
            -0.10,
            rf"$\{{j^{{{pair[1]}}},\,k^{{{pair[3]}}}\}}$",
            transform=seg.transAxes,
            ha="center",
            va="top",
            fontsize=9,
        )


def _decorate_dot_axes(ax, model, scale):
    """Label both axes with chromosome ticks and lock the aspect ratio.

    Implemented here rather than through ``decorate_genome_axis``, which decorates
    only x in cnplot 0.1.0 and knows nothing of the rank scale.
    """
    label = "reference position" if scale == "bp" else "extremity partition"
    ax.set_xlim(model.lo, model.hi)
    ax.set_ylim(model.lo, model.hi)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks(model.ticks)
    ax.set_xticklabels(model.labels, rotation=60, fontsize=8)
    ax.set_yticks(model.ticks)
    ax.set_yticklabels(model.labels, fontsize=8)
    ax.tick_params(length=2)
    ax.set_xlabel(label, fontsize=11, fontweight="bold")
    ax.set_ylabel(label, fontsize=11, fontweight="bold")


def _draw_mb_ticks(ax, axis, step):
    """Tick intra-chromosome position in Mb, with chromosome names below the axis.

    Implemented here rather than through ``decorate_genome_axis`` so the module
    works with cnplot 0.1.0, which has no ``mb_ticks`` mode.
    """
    # NB: integer Mb collapses to repeated labels once the step drops below 1 Mb, which
    # is the regime a zoomed amplicon view runs in, so the precision follows the step.
    decimals = int(np.clip(np.ceil(-np.log10(step / 1e6)) + 1, 0, 3))
    ticks, labels = [], []
    for seg in axis.segments:
        first = int(np.ceil(seg.raw_start / step) * step)
        for raw in range(first, int(seg.raw_end), int(step)):
            ticks.append(raw + (seg.axis_start - seg.raw_start))
            labels.append(f"{raw / 1e6:.{decimals}f}")
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, rotation=60, fontsize=7)
    for x, name in zip(axis.xtick_chrs, axis.xlab_chrs, strict=True):
        ax.text(
            x,
            -0.22,
            name,
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="top",
            fontsize=9,
            fontweight="bold",
        )


def _add_orient_legend(ax, color_by_orient, linewidth, x_anchor=1.005):
    """Key the four orientation colors, outside the right spine so no arc is covered.

    Edge weight is deliberately absent: it reads off the arcs as opacity and a
    swatch legend for it would only compete with the color key. The 2D panel needs
    a wider offset to clear the JointGrid's marginal axes.
    """
    if not color_by_orient:
        return
    handles = [
        Line2D([], [], color=col, linewidth=max(linewidth, 2.0), label=key)
        for key, col in ORIENT_COLORS.items()
    ]
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(x_anchor, 1.0),
        borderaxespad=0,
        fontsize=8,
        frameon=False,
    )
