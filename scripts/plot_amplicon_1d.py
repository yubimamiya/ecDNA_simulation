"""
One-page-per-structure 1D genome views of an amplicon against UGP RDR/BAF/AF.

Author: Runpeng Luo (2026-09-03)

Dependencies:
    matplotlib, numpy, pandas

Usage:
    from plot_amplicon_1d import write_structure_pdf
    write_structure_pdf(path, structures, key, segments, edges, bb, genotypes, sample)

Inputs
    structures: interval frame (read_amplicon_structures output, or the
        annotated form) carrying #CHR, START, END and the grouping columns.
    segments/edges: read_sequence_edges / read_breakpoint_edges output, keyed by
        the same ARM as `structures`.
    bb: read_ugp_outputs.load_bb output.
    genotypes: read_ugp_outputs.load_genotyped_snps output, the het and
        hom-ALT calls of `snp_dir/`, not the caller's `snp_dir/raw/`.
Parameters
    pad: bp of flank drawn either side of every interval, default 2 Mb.
Outputs
    A multi-page PDF, one page per group of `structures`.
Notes/References:
    Universal-Genotyping-Pipeline docs/reference.md#final-bins.

    Each page is a broken x-axis: one column per locus, where a locus is the
    union of the structure's intervals on one chromosome after padding, merged
    where the padded spans touch. Column widths track locus spans, so a 700 bp
    interval and a 1.6 Mb interval are drawn at the same bp scale only within a
    page, never across pages.

    Five rows, top to bottom: the amplicon's adjacencies; the arm's own
    sequence-edge copy number, labelled as that arm's inferred CN, with its
    discordant breakpoints; UGP bin log2 RDR; UGP bin BAF; per-SNP reference
    allele fraction.

    The bin BAF is `Ballele / Tallele` as the pipeline phased it, one point per
    bin, unmirrored. A mirror would only reflect each point about 0.5 and make
    every panel look symmetric by construction; where the phase actually flips,
    `switchprobs` in `bb.tsv.gz` records it. The SNP row is likewise unmirrored:
    REF-AF is defined against the reference allele, and its two bands are the
    genotypes themselves - het near 0.5, hom-ALT at 0.

    RDR is shown as log2 so that a loss and the matching gain are the same
    distance from the 0 line, on axis limits fixed across every page.

    The adjacency row draws one arc per `discordant` edge, joining the two
    vertices it actually connects rather than marking them separately. Arcs live
    on a figure-wide overlay, so an edge between two columns bows exactly like
    one inside a single column and an inter-chromosomal junction is legible as a
    junction. `concordant` edges are omitted: they are the reference joins at
    segment bounds and carry no rearrangement. Arc width and opacity track the
    edge's `PredictedCopyCount`/`PredictedCN` on a log scale, so a
    near-zero-CN edge stays visible but faint; `min_edge_cn` drops them outright.

    An edge with one vertex outside every drawn locus becomes a dashed stub
    labelled with the partner chromosome, because a feature's panels come from
    that feature's intervals while its edges come from the whole amplicon. A
    `source` edge, which AA writes from the vertex `chr:-1` for copy-number flux
    entering the amplicon from an unreconstructed partner, is drawn as a dotted
    riser at its real vertex; CoRAL emits none.

    An edge whose two vertices share a chromosome and an orientation is a
    foldback, AA's representation of a breakage-fusion-bridge junction, and is
    coloured apart. When the two vertices are identical the arc collapses, so it
    is drawn as a narrow teardrop rather than a zero-width line.

    Bins flagged `is_loh` carry a stamped BAF rather than a measured one:
    `detect_loh_tumor_cell_line` writes B = 0 and A = T into a bin that holds no
    het SNP at all, so its BAF is 0 by assumption. Those points are drawn as
    open markers on the shaded span, never as filled ones, so the row shows the
    stored value without letting it read as a measured allele imbalance of 1.
    A genotyped SNP inside such a span is still drawn in full, since its allele
    fraction is what the LOH call was made against.

    An interval narrower than `MIN_SPAN_FRACTION` of its panel is shaded at that
    minimum width so a sub-kb segment stays visible; the dotted vertical lines
    always mark its true bounds.
"""

from __future__ import annotations

import logging

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Patch
from matplotlib.path import Path
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import FuncFormatter, MaxNLocator

log = logging.getLogger(__name__)

PAD = 2_000_000
LOH_COLOR = "#f2d7d5"
SPAN_COLOR = "#aed6f1"
MIN_SPAN_FRACTION = 0.004
BREAK_COLOR = "#c0392b"
INTRA_COLOR = "#34495e"
FOLDBACK_COLOR = "#8e44ad"
INTER_COLOR = "#16a085"
OFFPANEL_COLOR = "#95a5a6"
SOURCE_COLOR = "#7f8c8d"
STAMPED_COLOR = "#cd6155"
SEG_COLOR = "#2c3e50"
RDR_COLOR = "#4c72b0"
BAF_COLOR = "#4c72b0"
SNP_COLOR = "#dd8452"
ROW_HEIGHTS = (0.95, 1.0, 1.0, 1.0, 1.0)
LOG2_RDR_LIMITS = (-2.2, 8.7)


def row_labels(arm):
    """The five row labels of a page, naming the arm that inferred the CN."""
    return (
        "amplicon adjacencies",
        f"{arm}'s inferred CN",
        "UGP bin log2 RDR",
        "UGP bin BAF",
        "per-SNP REF-AF",
    )


def write_structure_pdf(
    path,
    structures,
    key,
    segments,
    edges,
    bb,
    genotypes,
    sample,
    pad=PAD,
    min_edge_cn=0.0,
    title_fn=None,
    verbose=False,
):
    """Draw one page per structure into a multi-page PDF.

    Args:
        path: Output PDF path.
        structures: Interval frame with #CHR, START, END and the `key` columns.
        key: Columns identifying one page, e.g. ["ARM", "FEATURE_ID"].
        segments: {arm: sequence-edge frame} from read_sequence_edges.
        edges: {arm: breakpoint-edge frame} from read_breakpoint_edges.
        bb: Bin table from read_ugp_outputs.load_bb.
        genotypes: Genotyped-SNP table from read_ugp_outputs.load_genotyped_snps.
        sample: UGP `SAMPLE` naming which matrix columns to read.
        pad: bp of flank drawn either side of every interval.
        min_edge_cn: Drop discordant edges below this predicted copy number.
        title_fn: Called with the page's interval frame; returns the title. The
            default names the arm, the amplicon and the structure.
        verbose: Log one line per page.

    Returns:
        The number of pages written.
    """
    title_fn = title_fn or _default_title
    pages = 0
    with PdfPages(path) as pdf:
        for _, group in structures.groupby(list(key), sort=True):
            arm = group["ARM"].iloc[0]
            amplicon = group["AMPLICON"].iloc[0]
            fig = _draw_page(
                group,
                segments[arm][segments[arm].AMPLICON == amplicon],
                edges[arm][edges[arm].AMPLICON == amplicon],
                bb,
                genotypes,
                sample,
                pad,
                title_fn(group),
                min_edge_cn,
            )
            pdf.savefig(fig)
            plt.close(fig)
            pages += 1
            if verbose:
                log.info("page %d: %s", pages, title_fn(group))
    if verbose:
        log.info("wrote %d pages to %s", pages, path)
    return pages


def build_loci(intervals, pad=PAD):
    """Merge the padded intervals of one structure into drawable loci.

    Args:
        intervals: Frame with #CHR, START, END.
        pad: bp of flank added either side before merging.

    Returns:
        List of (chrom, start, end, [(interval_start, interval_end), ...]),
        ordered by chromosome then position; starts are clipped at 0.
    """
    loci = []
    for chrom, group in intervals.groupby("#CHR", sort=False):
        spans = sorted(zip(group.START, group.END))
        current_start, current_end, members = None, None, []
        for start, end in spans:
            low, high = max(0, start - pad), end + pad
            if current_start is None or low > current_end:
                if current_start is not None:
                    loci.append((chrom, current_start, current_end, members))
                current_start, current_end, members = low, high, [(start, end)]
            else:
                current_end = max(current_end, high)
                members.append((start, end))
        loci.append((chrom, current_start, current_end, members))
    return sorted(loci, key=lambda locus: (_chrom_rank(locus[0]), locus[1]))


def _default_title(group):
    arm = group["ARM"].iloc[0]
    sample = group["SAMPLE"].iloc[0]
    amplicon = group["AMPLICON"].iloc[0]
    label = group["FEATURE_ID"].iloc[0] if "FEATURE_ID" in group.columns else amplicon
    klass = group["CLASS"].iloc[0] if "CLASS" in group.columns else "amplicon hull"
    span = (group.END - group.START).sum() / 1e6
    chroms = ",".join(sorted(set(group["#CHR"]), key=_chrom_rank))
    return (
        f"{arm}  |  {sample}  |  {amplicon}  |  {label}  [{klass}]\n"
        f"{len(group)} intervals, {span:.2f} Mb, {chroms}  (GRCh38)"
    )


def _draw_page(
    intervals, segments, edges, bb, genotypes, sample, pad, title, min_edge_cn=0.0
):
    loci = build_loci(intervals, pad=pad)
    widths = [max(end - start, 1) for _, start, end, _ in loci]
    width = max(8.0, 2.0 + 2.6 * len(loci))
    fig, axes = plt.subplots(
        len(ROW_HEIGHTS),
        len(loci),
        figsize=(width, 9.6),
        gridspec_kw={
            "width_ratios": widths,
            "height_ratios": list(ROW_HEIGHTS),
            "wspace": 0.07,
            "hspace": 0.16,
        },
        squeeze=False,
    )
    for column, (chrom, start, end, members) in enumerate(loci):
        _draw_locus(
            axes[1:, column],
            chrom,
            start,
            end,
            members,
            segments,
            edges,
            bb,
            genotypes,
            sample,
        )
        _prepare_adjacency_axis(axes[0, column], chrom, start, end, members, edges)
        axes[0, column].set_title(
            f"{chrom}:{start / 1e6:,.2f}-{end / 1e6:,.2f} Mb", fontsize=8
        )
        if column:
            for ax in axes[:, column]:
                ax.tick_params(labelleft=False)
    for row, label in enumerate(row_labels(intervals["ARM"].iloc[0])):
        axes[row, 0].set_ylabel(label, fontsize=8)
    fig.suptitle(title, fontsize=10, y=0.985)
    columns = 2 if width < 10 else (3 if width < 15 else 4)
    fig.legend(
        handles=_legend_handles(),
        loc="lower center",
        ncol=columns,
        fontsize=7 if width < 10 else 8,
        frameon=False,
        bbox_to_anchor=(0.5, 0.0),
    )
    fig.subplots_adjust(
        left=0.95 / width,
        right=1 - 0.12 / width,
        top=0.885,
        bottom=0.055 + 0.021 * np.ceil(len(_legend_handles()) / columns),
    )
    _draw_adjacencies(fig, axes[0], loci, edges, min_edge_cn)
    return fig


def _prepare_adjacency_axis(ax, chrom, start, end, members, edges):
    """Set up one column of the adjacency row and mark its junction anchors."""
    floor = MIN_SPAN_FRACTION * (end - start)
    for member_start, member_end in members:
        middle = (member_start + member_end) / 2
        half = max(member_end - member_start, floor) / 2
        ax.axvspan(
            middle - half, middle + half, color=SPAN_COLOR, alpha=0.8, zorder=1, lw=0
        )
    ax.axhline(0, color="#566573", lw=0.8, zorder=2)
    for position, _ in _anchors_on(edges, chrom, start, end):
        ax.plot([position], [0], marker="|", ms=5, color="#566573", zorder=3)
    for _, row in edges[edges.EDGE_TYPE == "source"].iterrows():
        for chrom_key, pos_key in (("#CHR-1", "POS-1"), ("#CHR-2", "POS-2")):
            position = row[pos_key]
            if row[chrom_key] != chrom or not start <= position < end:
                continue
            ax.plot(
                [position, position],
                [0.0, 0.5],
                color=SOURCE_COLOR,
                lw=0.9,
                ls=":",
                zorder=3,
            )
            ax.plot(
                [position],
                [0.5],
                marker="o",
                ms=3,
                mfc="none",
                mec=SOURCE_COLOR,
                mew=0.9,
                zorder=3,
            )
    ax.set_xlim(start, end)
    ax.set_ylim(-0.08, 1.12)
    ax.set_yticks([])
    ax.tick_params(labelbottom=False, labelsize=7)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_visible(False)


def _anchors_on(edges, chrom, start, end):
    """Yield (position, row) for every discordant endpoint inside a locus."""
    for _, row in edges[edges.EDGE_TYPE == "discordant"].iterrows():
        for chrom_key, pos_key in (("#CHR-1", "POS-1"), ("#CHR-2", "POS-2")):
            if row[chrom_key] == chrom and start <= row[pos_key] < end:
                yield row[pos_key], row


def _locate(loci, chrom, position):
    """Index of the locus holding chrom:position, or None."""
    for index, (locus_chrom, start, end, _) in enumerate(loci):
        if locus_chrom == chrom and start <= position < end:
            return index
    return None


def _edge_style(row, max_cn):
    """Colour, linewidth and alpha for one discordant edge."""
    if row["#CHR-1"] != row["#CHR-2"]:
        color = INTER_COLOR
    elif row["ORIENT-1"] == row["ORIENT-2"]:
        color = FOLDBACK_COLOR
    else:
        color = INTRA_COLOR
    weight = np.log10(max(row["CN"], 1e-3) + 1) / np.log10(max_cn + 1)
    return color, 0.5 + 2.6 * max(weight, 0.0), 0.35 + 0.55 * max(weight, 0.0)


def _draw_adjacencies(fig, adjacency_axes, loci, edges, min_edge_cn):
    """Draw every discordant edge as an arc over the adjacency row.

    Arcs live on a figure-wide overlay so an edge joining two columns is drawn
    with the same bow as one inside a single column.
    """
    discordant = edges[(edges.EDGE_TYPE == "discordant") & (edges.CN >= min_edge_cn)]
    if discordant.empty:
        return
    overlay = fig.add_axes((0, 0, 1, 1), facecolor="none", zorder=5)
    overlay.set_xlim(0, 1)
    overlay.set_ylim(0, 1)
    overlay.axis("off")
    to_figure = fig.transFigure.inverted()
    boxes = [ax.get_position() for ax in adjacency_axes]
    baseline = boxes[0].y0
    band = boxes[0].y1 - boxes[0].y0
    full_width = boxes[-1].x1 - boxes[0].x0
    max_cn = max(discordant.CN.max(), 1e-3)

    def to_fx(column, position):
        point = adjacency_axes[column].transData.transform((position, 0))
        return float(to_figure.transform(point)[0])

    for _, row in discordant.iterrows():
        left = _locate(loci, row["#CHR-1"], row["POS-1"])
        right = _locate(loci, row["#CHR-2"], row["POS-2"])
        color, linewidth, alpha = _edge_style(row, max_cn)
        if left is None and right is None:
            continue
        if left is None or right is None:
            column = right if left is None else left
            position = row["POS-2"] if left is None else row["POS-1"]
            partner = row["#CHR-1"] if left is None else row["#CHR-2"]
            _draw_offpanel_stub(
                overlay, to_fx(column, position), baseline, band, partner
            )
            continue
        x1, x2 = to_fx(left, row["POS-1"]), to_fx(right, row["POS-2"])
        _draw_arc(overlay, x1, x2, baseline, band, full_width, color, linewidth, alpha)


def _draw_arc(overlay, x1, x2, baseline, band, full_width, color, linewidth, alpha):
    """One cubic-Bezier arc between two figure-x anchors on the baseline."""
    reach = abs(x2 - x1) / full_width if full_width else 0.0
    if reach < 1e-6:
        # NB: a foldback joins one vertex to itself; draw it as a narrow teardrop.
        half = 0.0035
        x1, x2 = x1 - half, x2 + half
        reach = 0.12
    height = baseline + band * min(0.98, 0.25 + 0.75 * reach)
    path = Path(
        [(x1, baseline), (x1, height), (x2, height), (x2, baseline)],
        [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4],
    )
    overlay.add_patch(
        PathPatch(
            path,
            fill=False,
            edgecolor=color,
            lw=linewidth,
            alpha=alpha,
            capstyle="round",
        )
    )


def _draw_offpanel_stub(overlay, x, baseline, band, partner):
    """Mark an adjacency whose partner vertex lies outside every drawn locus."""
    overlay.plot(
        [x, x],
        [baseline, baseline + band * 0.34],
        color=OFFPANEL_COLOR,
        lw=0.9,
        ls="--",
    )
    overlay.text(
        x,
        baseline + band * 0.38,
        partner.removeprefix("chr"),
        fontsize=5.5,
        color=OFFPANEL_COLOR,
        ha="center",
        va="bottom",
        rotation=90,
    )


def _legend_handles():
    return [
        Line2D([], [], color=INTRA_COLOR, lw=1.8, label="adjacency, intra-chromosomal"),
        Line2D(
            [],
            [],
            color=FOLDBACK_COLOR,
            lw=1.8,
            label="adjacency, foldback",
        ),
        Line2D([], [], color=INTER_COLOR, lw=1.8, label="adjacency, inter-chrom"),
        Line2D(
            [],
            [],
            color=OFFPANEL_COLOR,
            lw=1.0,
            ls="--",
            label="adjacency, partner off-panel",
        ),
        Line2D(
            [],
            [],
            color=SOURCE_COLOR,
            lw=1.0,
            ls=":",
            label="source edge (amplicon flux)",
        ),
        Patch(facecolor=SPAN_COLOR, label="structure interval"),
        Patch(facecolor=LOH_COLOR, label="clonal-LOH bin"),
        Line2D(
            [],
            [],
            color=STAMPED_COLOR,
            marker="o",
            ls="none",
            ms=4.5,
            mfc="none",
            label="BAF stamped at 0 (LOH)",
        ),
        Line2D([], [], color=SEG_COLOR, lw=2.2, label="inferred segment CN"),
        Line2D([], [], color=BREAK_COLOR, lw=1.0, label="discordant breakpoint"),
        Line2D(
            [],
            [],
            color=SNP_COLOR,
            marker="o",
            ls="none",
            ms=4,
            label="genotyped SNP (het + hom-ALT)",
        ),
    ]


def _draw_locus(
    column_axes, chrom, start, end, members, segments, edges, bb, genotypes, sample
):
    seg_ax, rdr_ax, baf_ax, snp_ax = column_axes
    bins = bb[(bb["#CHR"] == chrom) & (bb.END > start) & (bb.START < end)]
    site = genotypes[
        (genotypes["#CHR"] == chrom)
        & (genotypes.POS0 >= start)
        & (genotypes.POS0 < end)
    ]
    seg = segments[
        (segments["#CHR"] == chrom) & (segments.END > start) & (segments.START < end)
    ]

    for ax in column_axes:
        for _, row in bins[bins.is_loh].iterrows():
            ax.axvspan(row.START, row.END, color=LOH_COLOR, zorder=0, lw=0)
        for member_start, member_end in members:
            ax.axvspan(
                member_start, member_end, color=SPAN_COLOR, alpha=0.8, zorder=1, lw=0
            )
            for bound in (member_start, member_end):
                ax.axvline(bound, color="#21618c", lw=0.7, ls=":", zorder=2)
        ax.set_xlim(start, end)
        ax.tick_params(labelsize=7)
        ax.margins(x=0)

    if len(seg):
        seg_ax.hlines(seg.CN, seg.START, seg.END, color=SEG_COLOR, lw=2.2, zorder=3)
    breaks = edges[edges.EDGE_TYPE == "discordant"]
    positions = np.concatenate(
        [
            breaks.loc[breaks["#CHR-1"] == chrom, "POS-1"].to_numpy(),
            breaks.loc[breaks["#CHR-2"] == chrom, "POS-2"].to_numpy(),
        ]
    )
    positions = positions[(positions >= start) & (positions < end)]
    for position in positions:
        seg_ax.axvline(position, color=BREAK_COLOR, lw=0.5, alpha=0.55, zorder=2)
    seg_ax.set_yscale("log")
    seg_ax.set_ylim(0.7, max(400.0, seg.CN.max() * 1.4 if len(seg) else 400.0))

    if len(bins):
        rdr = bins[f"RDR_{sample}"].to_numpy()
        log2_rdr = np.where(rdr > 0, np.log2(np.where(rdr > 0, rdr, 1.0)), np.nan)
        rdr_ax.hlines(log2_rdr, bins.START, bins.END, color=RDR_COLOR, lw=1.8, zorder=3)
    rdr_ax.axhline(0, color="grey", lw=0.7, ls="--", zorder=1)
    rdr_ax.set_ylim(*LOG2_RDR_LIMITS)

    stamped = bins[bins.is_loh]
    if len(stamped):
        baf_ax.scatter(
            (stamped.START + stamped.END) / 2,
            stamped[f"BAF_{sample}"],
            s=11,
            facecolors="none",
            edgecolors=STAMPED_COLOR,
            linewidths=0.55,
            alpha=0.75,
            zorder=2,
        )
    usable = bins[~bins.is_loh & (bins[f"T_{sample}"] > 0)]
    if len(usable):
        mid = (usable.START + usable.END) / 2
        baf = usable[f"BAF_{sample}"]
        baf_ax.scatter(mid, baf, s=7, color=BAF_COLOR, alpha=0.8, zorder=3, lw=0)
    if len(site):
        snp_ax.scatter(
            site.POS0, site.REF_AF, s=4, color=SNP_COLOR, alpha=0.5, zorder=3, lw=0
        )
    for ax in (baf_ax, snp_ax):
        ax.axhline(0.5, color="grey", lw=0.7, ls="--", zorder=1)
        ax.set_ylim(-0.03, 1.03)

    snp_ax.xaxis.set_major_locator(MaxNLocator(4))
    snp_ax.xaxis.set_major_formatter(
        FuncFormatter(lambda value, _: f"{value / 1e6:,.2f}")
    )
    snp_ax.set_xlabel("Mb", fontsize=8)
    for ax in (seg_ax, rdr_ax, baf_ax):
        ax.tick_params(labelbottom=False)

    if not len(bins):
        rdr_ax.text(
            0.5,
            0.5,
            "no UGP bin",
            ha="center",
            va="center",
            fontsize=8,
            color="#c0392b",
            transform=rdr_ax.transAxes,
        )


def _chrom_rank(chrom):
    name = chrom.removeprefix("chr")
    return (0, int(name)) if name.isdigit() else (1, name)
