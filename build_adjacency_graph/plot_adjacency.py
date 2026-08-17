"""
Plot bin signals against the universal adjacency table, with cnplot.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    numpy, pandas, matplotlib, cnplot (conda env: copytyping-env)

Usage:
    import pandas as pd
    from plot_adjacency import plot_adjacency_1d, plot_adjacency_2d

    adj = pd.read_csv("gridss2.adjacency.SRR28996238.tsv", sep="\t")
    plot_adjacency_1d(bbc, adj, "hg38.chrom.sizes", "adj_1d.pdf")
    plot_adjacency_2d(bbc, adj, "adj_2d.pdf")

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

    axis = _build_axis(bbc_df, genome_size, region_bed)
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


# ---- axis and coordinate helpers ---- #


def _build_axis(bbc_df, genome_size, region_bed):
    """Build a GenomeAxis limited to the chromosomes present in ``bbc_df``."""
    keep = set(bbc_df["#CHR"].astype(str))
    excluded = [c for c in read_chr_sizes(genome_size) if c not in keep]
    return GenomeAxis(
        region_bed, genome_size, excluded_chroms=excluded, collapse_gaps=False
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
    """Return a per-adjacency color list, keyed by the (ORIENT-1, ORIENT-2) pair."""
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
    # NB: log span so intra-chromosomal joins stay flat and translocations arch full height.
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
    _add_orient_legend(ax, color_by_orient, linewidth)


def _draw_mb_ticks(ax, axis, step):
    """Tick intra-chromosome position in Mb, with chromosome names below the axis.

    Implemented here rather than through ``decorate_genome_axis`` so the module
    works with cnplot 0.1.0, which has no ``mb_ticks`` mode.
    """
    ticks, labels = [], []
    for seg in axis.segments:
        first = int(np.ceil(seg.raw_start / step) * step)
        for raw in range(first, int(seg.raw_end), int(step)):
            ticks.append(raw + (seg.axis_start - seg.raw_start))
            labels.append(f"{raw / 1e6:.0f}")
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
