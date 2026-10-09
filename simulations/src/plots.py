"""L6: the clone-tree page, the per-clone CNP pages, and the RDR/BAF panels.

The RDR/BAF panels are not a new plotter: they call the same
build_adjacency_graph/plot_adjacency.py functions that draw real GRIDSS2 output over
cnplot primitives, so a simulated run and a real run produce the same figure and can be
compared by eye. The one thing the simulator adds is the colouring: arcs carry their
ground-truth origin clone, with a single reserved hue for a junction present in more than
one clone, which is information no real dataset has.

Author: Runpeng Luo (2026-10-08)

Dependencies:
    python >= 3.10, numpy, pandas, matplotlib, cnplot, plot_adjacency

Notes/References:
    plot_adjacency_1d places every signal row and the arc panel on one shared
    cnplot.GenomeAxis, so an arc foot sits under the bin whose coordinate it marks; arc
    opacity carries the supporting-fragment count and apex height grows with the genomic
    distance between the two extremities.
    RDR is normalised against the matched normal by library share, the same quantity
    HATCHet's RDR is (Zaccaria & Raphael, Nat Commun 11:4301, 2020,
    doi:10.1038/s41467-020-17967-y).
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

ADJ_DIR = Path(__file__).resolve().parents[2] / "build_adjacency_graph"

SHARED_COLOR = "#444444"
ECDNA_COLOR = "#d62728"


def _import_plotters():
    """Import plot_adjacency and matplotlib, or return None when unavailable."""
    if str(ADJ_DIR) not in sys.path:
        sys.path.insert(0, str(ADJ_DIR))
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages

        import plot_adjacency

        return plt, PdfPages, plot_adjacency
    except ImportError as error:
        log.warning("plots: %s, plotting skipped", error)
        return None


def coarse_bins(cfg, grid, counts, mixture) -> pd.DataFrame:
    """Aggregate the 1 kb observations onto the plotting grid.

    BAF is never folded to the minor fraction: the simulated B count is taken under the
    latent phase indicator, so its scatter between beta and 1 - beta across phase blocks
    is exactly the structure an allele-specific caller must resolve.

    Args:
        cfg: Parsed config; reads l6_plots.cnp_bin_size.
        grid: The L0 grid.
        counts: The L4 counts.
        mixture: The L3 mixture, for the true copy numbers drawn alongside.

    Returns:
        One row per plotting bin with #CHR, START, END, RDR, BAF, CN_A, CN_B, CN.
    """
    step = int(cfg["l6_plots"]["cnp_bin_size"])
    key = grid.bin_chrom.astype(np.int64) * (10**12) + grid.bin_start // step
    _, index = np.unique(key, return_inverse=True)
    size = index.max() + 1

    def total(values):
        return np.bincount(index, weights=values, minlength=size)

    reads = {item.name: total(item.reads) for item in counts.samples}
    normal = reads["normal"]
    tumor = next(item.name for item in counts.samples if item.sample_type == "tumor")
    share_t = reads[tumor] / max(reads[tumor].sum(), 1)
    share_n = normal / max(normal.sum(), 1)
    rdr = np.divide(share_t, share_n, out=np.full(size, np.nan), where=share_n > 0)

    site_index = index[grid.snp_bin]
    columns = {item.name: position for position, item in enumerate(counts.samples)}
    tcol, bcol = columns[tumor], columns[tumor]
    site_total = np.bincount(
        site_index,
        weights=counts.samples[tcol].snp_total.astype(float),
        minlength=size,
    )
    site_b = np.bincount(
        site_index, weights=counts.samples[bcol].snp_b.astype(float), minlength=size
    )
    # NB: never folded to the minor fraction. The B count is taken under the latent phase
    # indicator, so the scatter around beta and 1-beta across phase blocks is the signal
    # an allele-specific caller has to resolve; folding would discard it.
    baf = np.divide(site_b, site_total, out=np.full(size, np.nan), where=site_total > 0)

    sample = mixture.tumor_samples()[0]
    counts_bin = np.bincount(index, minlength=size).astype(float)
    cn_a = total(sample.cn[0]) / np.maximum(counts_bin, 1)
    cn_b = total(sample.cn[1]) / np.maximum(counts_bin, 1)

    first = np.zeros(size, dtype=np.int64)
    np.minimum.at(first, index, grid.bin_start)
    last = np.zeros(size, dtype=np.int64)
    np.maximum.at(last, index, grid.bin_end)
    chrom = np.zeros(size, dtype=np.int64)
    np.maximum.at(chrom, index, grid.bin_chrom.astype(np.int64))

    return pd.DataFrame(
        {
            "#CHR": np.asarray(grid.chroms)[chrom],
            "START": first,
            "END": last,
            "RDR": rdr,
            "BAF": baf,
            "CN_A": np.minimum(cn_a, cn_b),
            "CN_B": np.maximum(cn_a, cn_b),
            "CN": cn_a + cn_b,
        }
    )


def arc_colors(cfg, counts, clone_set) -> dict:
    """AID to colour, by the ground-truth origin clone of each adjacency.

    Args:
        cfg: Parsed config; reads l6_plots.arc_color_by.
        counts: The L4 counts, for adjacency_clone.
        clone_set: The L1 clone set, fixing the clone order and so the palette order.

    Returns:
        AID to a matplotlib colour, or an empty dict when colouring by orientation.
    """
    if str(cfg["l6_plots"]["arc_color_by"]) != "clone":
        return {}
    try:
        from cnplot import get_categorical_cmap

        palette = get_categorical_cmap(list(clone_set.clones))
    except (ImportError, TypeError):
        palette = {}
    fallback = ["#1f77b4", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b", "#17becf"]
    for position, cid in enumerate(clone_set.clones):
        palette.setdefault(cid, fallback[position % len(fallback)])

    out = {}
    for row in counts.adjacency_clone.to_dict("records"):
        if row["N_CLONES"] > 1:
            out[row["AID"]] = SHARED_COLOR
        elif row["IS_ECDNA"]:
            out[row["AID"]] = ECDNA_COLOR
        else:
            out[row["AID"]] = palette.get(row["ORIGIN_CLONE"], SHARED_COLOR)
    return out


def plot_rdr_baf(
    cfg, grid, counts, mixture, clone_set, genome_size, region_bed, outdir
):
    """Write the genome-wide RDR/BAF page and the (BAF, RDR) scatter.

    Args:
        cfg: Parsed config.
        grid: The L0 grid.
        counts: The L4 counts.
        mixture: The L3 mixture.
        clone_set: The L1 clone set.
        genome_size: Chromosome-sizes file the genome axis is built from.
        region_bed: Whitelist BED restricting the drawn regions.
        outdir: Directory to write into.

    Returns:
        The written paths.
    """
    imported = _import_plotters()
    if imported is None:
        return []
    plt, _, plot_adjacency = imported
    block = cfg["l6_plots"]
    bins = coarse_bins(cfg, grid, counts, mixture)
    colors = arc_colors(cfg, counts, clone_set)
    written = []

    if bool(block["rdr_baf_1d"]):
        path = outdir / "rdr_baf_1d.pdf"
        figure = plot_adjacency.plot_adjacency_1d(
            bins,
            counts.adjacency,
            str(genome_size),
            str(path),
            region_bed=str(region_bed) if region_bed else None,
            ycols=("RDR", "BAF"),
            ylabels=("RDR", "BAF"),
            ylims=(None, (0.0, 1.0)),
            hrefs=(1.0, 0.5),
            yscales=(str(block["rdr_yscale"]), "linear"),
            count_col=str(block["arc_count_col"]),
            color=colors or "black",
            color_by_orient=not colors,
            log_weight=bool(block["arc_log_weight"]),
            title="simulated RDR and unfolded BAF, arcs coloured by ground-truth clone",
        )
        plt.close(figure)
        written.append(path)

    if bool(block["rdr_baf_2d"]):
        path = outdir / "rdr_baf_2d.pdf"
        figure = plot_adjacency.plot_adjacency_2d(
            bins,
            counts.adjacency,
            str(path),
            xcol="BAF",
            ycol="RDR",
            count_col=str(block["arc_count_col"]),
            color=colors or "black",
            color_by_orient=not colors,
            log_weight=bool(block["arc_log_weight"]),
            title="simulated BAF against RDR, adjacencies as links",
        )
        plt.close(figure)
        written.append(path)
    return written


def _tick_step(span: int) -> int:
    """A round tick spacing giving roughly eight ticks across `span` base pairs."""
    target = max(span / 8.0, 1.0)
    power = 10 ** int(np.floor(np.log10(target)))
    for factor in (1, 2, 5, 10):
        if factor * power >= target:
            return int(factor * power)
    return int(10 * power)


def _mean_burden(mixture, sid: str) -> float:
    """Mean phi_s over the tumor samples, the observable ecDNA burden."""
    samples = mixture.tumor_samples()
    if not samples:
        return float("nan")
    return sum(sample.burden.get(sid, 0.0) for sample in samples) / len(samples)


def ecdna_insertions(clone_set, species, mixture) -> dict:
    """The branch each ecDNA species first appears on.

    A species is carried by a set of clones, so its insertion is the edge into any
    carrier whose parent is not itself a carrier. That is well defined whatever the
    carrier set looks like, including a species gained twice independently.

    Args:
        clone_set: The L1 clone set.
        species: The L2 species.
        mixture: The L3 mixture, for the per-clone copy numbers.

    Returns:
        Child clone id to the species ids gained on the edge into it.
    """
    out: dict = {}
    for item in species:
        per_clone = mixture.psi.get(item.sid, {})
        carriers = {cid for cid, value in per_clone.items() if value > 0}
        for cid in carriers:
            parent = clone_set.clones[cid].parent
            if parent not in carriers:
                out.setdefault(cid, []).append(item.sid)
    return out


def event_label(event, chroms) -> str:
    """One event as `chr:start-end:a+2|b-1`.

    Args:
        event: An L1 Event.
        chroms: Chromosome names, indexed by the event's chromosome index.

    Returns:
        The label; a balanced event names its type in place of the deltas, since it
        changes no copy number.
    """
    if event.chrom < 0:
        span = "genome"
    else:
        span = f"{chroms[event.chrom]}:{event.start / 1e6:.1f}-{event.end / 1e6:.1f}Mb"
    parts = []
    if event.delta_a:
        parts.append(f"a{event.delta_a:+d}")
    if event.delta_b:
        parts.append(f"b{event.delta_b:+d}")
    return f"{span}:{'|'.join(parts) if parts else event.etype}"


def plot_clone_tree(cfg, grid, clone_set, species, mixture, outdir):
    """Write the clone tree, root at the top, edges labelled with their ordered events.

    Args:
        cfg: Parsed config; reads the l6_plots block.
        grid: The L0 grid, for chromosome names in the labels.
        clone_set: The L1 clone set.
        species: The L2 species, whose operation sequence is listed in the footer.
        mixture: The L3 mixture, for the ecDNA-positive clone set and psi.
        outdir: Directory to write into.

    Returns:
        The written paths.
    """
    imported = _import_plotters()
    if imported is None:
        return []
    plt, _, _ = imported
    block = cfg["l6_plots"]

    column = [0.0]
    depth_of: dict[str, int] = {}
    pos_of: dict[str, float] = {}

    def place(cid: str, depth: int) -> float:
        depth_of[cid] = depth
        children = clone_set.clones[cid].children
        if not children:
            pos_of[cid] = column[0]
            column[0] += 1.0
        else:
            pos_of[cid] = float(np.mean([place(c, depth + 1) for c in children]))
        return pos_of[cid]

    place(clone_set.root, 0)
    leaves = max(column[0], 1.0)
    levels = max(depth_of.values()) + 1
    figure, axis = plt.subplots(
        figsize=(max(float(block["figure_width"]), 4.5 * leaves), 2.6 * levels + 1.6)
    )
    inserted = ecdna_insertions(clone_set, species, mixture)

    for cid, clone in clone_set.clones.items():
        if clone.parent is None:
            continue
        x0, y0 = pos_of[clone.parent], depth_of[clone.parent]
        x1, y1 = pos_of[cid], depth_of[cid]
        axis.plot([x0, x1], [y0, y1], color="0.45", linewidth=1.4, zorder=1)
        gained = inserted.get(cid, [])
        label = (
            "+ ecDNA " + ", ".join(gained)
            if gained
            else f"{len(clone.events)} CNA/SV events"
        )
        # NB: biased toward the parent so the box clears the child's own label.
        axis.text(
            x0 + 0.42 * (x1 - x0),
            y0 + 0.42 * (y1 - y0),
            label,
            fontsize=7.5,
            family="monospace",
            va="center",
            ha="center",
            color=ECDNA_COLOR if gained else "0.35",
            bbox={
                "facecolor": "white",
                "edgecolor": ECDNA_COLOR if gained else "0.75",
                "pad": 2.5,
            },
            zorder=3,
        )

    for cid in clone_set.clones:
        array = clone_set.cn[cid]
        axis.scatter([pos_of[cid]], [depth_of[cid]], s=360, color="#1f77b4", zorder=4)
        lines = [
            cid,
            f"ploidy {array.sum(axis=0).mean():.2f}",
            f"LOH {100 * (array.min(axis=0) == 0).mean():.1f}%",
        ]
        if cid in mixture.positive:
            lines.append(
                "ecDNA "
                + ", ".join(
                    f"{item.sid} x{mixture.psi.get(item.sid, {}).get(cid, 0.0):.0f}"
                    for item in species
                    if mixture.psi.get(item.sid, {}).get(cid, 0.0) > 0
                )
            )
        axis.text(
            pos_of[cid],
            depth_of[cid] - 0.10,
            "\n".join(lines),
            fontsize=7,
            family="monospace",
            ha="center",
            va="bottom",
            color=ECDNA_COLOR if cid in mixture.positive else "black",
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 1.0},
            zorder=5,
        )

    if species:
        footer = [
            f"ecDNA {item.sid} ({item.origin}, {len(item.segments)} segments, "
            f"phi={_mean_burden(mixture, item.sid):.1f}): {','.join(item.events)}"
            for item in species
        ]
        axis.text(
            0.0,
            -0.02,
            "\n".join(footer),
            transform=axis.transAxes,
            fontsize=6.5,
            family="monospace",
            color=ECDNA_COLOR,
            ha="left",
            va="top",
        )

    axis.set_xlim(-0.85, leaves - 0.15)
    axis.set_ylim(levels - 0.35, -0.6)
    axis.axis("off")
    axis.set_title(
        "clone tree: ecDNA gains on edges, every CNA and SV event in truth/events.tsv"
    )
    path = outdir / "clone_tree.pdf"
    figure.savefig(path, bbox_inches="tight")
    plt.close(figure)
    return [path]


def plot_clone_cnp(
    cfg, grid, clone_set, species, mixture, genome_size, region_bed, outdir
):
    """Write one page carrying every clone's allele-specific profile as a stacked CNP.

    Args:
        cfg: Parsed config.
        grid: The L0 grid.
        clone_set: The L1 clone set.
        species: The L2 species, whose footprint is shaded.
        mixture: The L3 mixture, for the clone proportions shown beside each row.
        genome_size: Chromosome-sizes file the genome axis is built from.
        region_bed: Whitelist BED restricting the drawn regions.
        outdir: Directory to write into.

    Returns:
        The written paths.
    """
    imported = _import_plotters()
    if imported is None:
        return []
    plt, _, _ = imported
    try:
        from cnplot import GenomeAxis, plot_cnv_profile
    except ImportError as error:
        log.warning("plots: cnplot unavailable (%s), CNP page skipped", error)
        return []

    block = cfg["l6_plots"]
    axis_model = GenomeAxis(
        str(region_bed) if region_bed else None,
        str(genome_size),
        excluded_chroms=tuple(
            name for name in ("chrX", "chrY", "chrM") if name not in grid.chroms
        ),
    )
    first, last = _segment_bounds(cfg, grid, clone_set)
    frame = pd.DataFrame(
        {
            "#CHR": np.asarray(grid.chroms)[grid.bin_chrom[first]],
            "START": grid.bin_start[first],
            "END": grid.bin_end[last - 1],
        }
    )
    sample = mixture.tumor_samples()[0]
    for cid, array in clone_set.cn.items():
        a = [
            int(np.rint(array[0, lo:hi].mean()))
            for lo, hi in zip(first, last, strict=True)
        ]
        b = [
            int(np.rint(array[1, lo:hi].mean()))
            for lo, hi in zip(first, last, strict=True)
        ]
        frame[f"cn_{cid}"] = [f"{x}|{y}" for x, y in zip(a, b, strict=True)]
        frame[f"u_{cid}"] = sample.u.get(cid, 0.0)

    figure, (axis, legend) = plt.subplots(
        2,
        1,
        figsize=(
            float(block["figure_width"]) * 1.9,
            float(block["figure_height"]) * 1.0,
        ),
        gridspec_kw={"height_ratios": [9, 1], "hspace": 0.30},
    )
    plot_cnv_profile(
        axis,
        frame,
        axis_model,
        ax_leg=legend,
        normal=clone_set.root,
        show_prop=True,
        title="clone chromosomal copy number; ecDNA footprint marked above",
    )
    # NB: the stacked rectangles cover any shading, so the footprint is marked above them.
    footprint = _ecdna_regions(grid, species)
    if not footprint.empty:
        marks = axis_model.build_coordinates(footprint).positions
        marks = marks[np.isfinite(marks)]
        if marks.size:
            axis.scatter(
                marks,
                np.full(marks.size, 1.015),
                transform=axis.get_xaxis_transform(),
                marker="v",
                s=46,
                color=ECDNA_COLOR,
                clip_on=False,
                zorder=6,
            )
    path = outdir / "clone_cnp.pdf"
    figure.savefig(path, bbox_inches="tight")
    plt.close(figure)
    return [path]


def _segment_bounds(cfg, grid, clone_set):
    """Bin bounds of the clone-CNA change points, the resolution the CNP is drawn at."""
    cuts = np.zeros(grid.nbins, dtype=bool)
    cuts[0] = True
    cuts[1:] |= grid.bin_region[1:] != grid.bin_region[:-1]
    for array in clone_set.cn.values():
        cuts[1:] |= np.any(array[:, 1:] != array[:, :-1], axis=0)
    first = np.flatnonzero(cuts).astype(np.int64)
    return first, np.append(first[1:], grid.nbins)


def _ecdna_regions(grid, species) -> pd.DataFrame:
    """Reference intervals every ecDNA species draws from, as a region table."""
    rows = []
    for item in species:
        for lo, hi in item.intervals:
            rows.append(
                {
                    "#CHR": grid.chroms[grid.bin_chrom[lo]],
                    "START": int(grid.bin_start[lo]),
                    "END": int(grid.bin_end[hi - 1]),
                    "NAME": item.sid,
                }
            )
    return pd.DataFrame(rows, columns=["#CHR", "START", "END", "NAME"])


def _amplicon_frame(cfg, grid, species_item, counts, mixture, pad):
    """Bins over one species' intervals, with CN, RDR and BAF at a plotting step.

    Args:
        cfg: Parsed config.
        grid: The L0 grid.
        species_item: The species whose intervals define the window.
        counts: The L4 counts.
        mixture: The L3 mixture.
        pad: Flanking bp kept on each side of every interval.

    Returns:
        (frame, regions, step): the per-bin table, the padded intervals as
        (chrom, start, end), and the plotting bin size in bp.
    """
    bin_size = int(cfg["bin_size"])
    regions, parts = [], []
    for lo, hi in species_item.intervals:
        chrom = grid.chroms[grid.bin_chrom[lo]]
        regions.append(
            (
                chrom,
                max(int(grid.bin_start[lo]) - pad, 0),
                int(grid.bin_end[hi - 1]) + pad,
            )
        )
        parts.append(
            np.arange(
                max(lo - pad // bin_size, 0), min(hi + pad // bin_size, grid.nbins)
            )
        )
    index = np.concatenate(parts)
    step = max(bin_size, (index.size * bin_size) // 400 // bin_size * bin_size)
    key = (
        grid.bin_chrom[index].astype(np.int64) * 10**12 + grid.bin_start[index] // step
    )
    _, local = np.unique(key, return_inverse=True)
    size = local.max() + 1
    heads = np.unique(local, return_index=True)[1]
    occupancy = np.maximum(np.bincount(local, minlength=size), 1)

    sample = mixture.tumor_samples()[0]
    tumor = next(
        position
        for position, item in enumerate(counts.samples)
        if item.sample_type == "tumor"
    )
    frame = pd.DataFrame(
        {
            "#CHR": np.asarray(grid.chroms)[grid.bin_chrom[index][heads]],
            "START": np.minimum.reduceat(grid.bin_start[index], heads),
            "CN": np.bincount(
                local, weights=sample.total_cn[index].astype(float), minlength=size
            )
            / occupancy,
            "RDR": np.bincount(
                local,
                weights=np.nan_to_num(counts.rdr[index, 0].astype(float)),
                minlength=size,
            )
            / occupancy,
        }
    )
    frame["END"] = frame["START"] + step

    # NB: BAF is pooled over the het sites of each plotting bin and never folded.
    inside = np.isin(grid.snp_bin, index)
    baf = np.full(size, np.nan)
    if inside.any():
        lookup = {
            int(b): int(local_id) for b, local_id in zip(index, local, strict=True)
        }
        slot = np.array([lookup[int(b)] for b in grid.snp_bin[inside]])
        total = np.bincount(
            slot,
            weights=counts.samples[tumor].snp_total[inside].astype(float),
            minlength=size,
        )
        b_count = np.bincount(
            slot,
            weights=counts.samples[tumor].snp_b[inside].astype(float),
            minlength=size,
        )
        baf = np.divide(b_count, total, out=np.full(size, np.nan), where=total > 0)
    frame["BAF"] = baf
    return frame, regions, step


def _draw_topology(ax, axis_model, grid, species_item, bin_size):
    """Draw the walk as blocks at their reference position, joined in traversal order.

    The arrangement is CoRAL's cycles figure: each traversed segment is a block at its
    own genomic coordinates and consecutive blocks are joined by a connector, so the
    picture is the topology rather than a copy-number track. One row per step keeps
    repeated segments distinguishable, which a single-row layout cannot do.

    Args:
        ax: Axes to draw on.
        axis_model: The shared GenomeAxis.
        grid: The L0 grid.
        species_item: The species to draw.
        bin_size: Grid bin size in bp.
    """
    from matplotlib.patches import Rectangle

    steps = species_item.walk.steps
    frame = pd.DataFrame(
        {
            "#CHR": [grid.chroms[grid.bin_chrom[step.lo]] for step in steps],
            "START": [int(grid.bin_start[step.lo]) for step in steps],
            "END": [int(grid.bin_end[step.hi - 1]) for step in steps],
        }
    )
    coords = axis_model.build_coordinates(frame)
    lows, highs = coords.starts, coords.ends
    count = len(steps)
    for position, step in enumerate(steps):
        low, high = lows[position], highs[position]
        if not (np.isfinite(low) and np.isfinite(high)):
            continue
        ax.add_patch(
            Rectangle(
                (low, count - position - 0.78),
                max(high - low, 1.0),
                0.56,
                facecolor="#fae6cd",
                edgecolor="0.4",
                linewidth=0.7,
                zorder=3,
            )
        )
        forward = step.strand == 1
        ax.annotate(
            "",
            xy=(high if forward else low, count - position - 0.50),
            xytext=(low if forward else high, count - position - 0.50),
            arrowprops={"arrowstyle": "-|>", "color": "0.25", "lw": 0.8},
            zorder=4,
        )
    for position in range(count):
        here, there = steps[position], steps[(position + 1) % count]
        exit_x = highs[position] if here.strand == 1 else lows[position]
        nxt = (position + 1) % count
        entry_x = lows[nxt] if there.strand == 1 else highs[nxt]
        if not (np.isfinite(exit_x) and np.isfinite(entry_x)):
            continue
        y0 = count - position - 0.50
        y1 = count - nxt - 0.50
        mid = y0 - 0.5 if position + 1 < count else y0 - 0.5
        wrap = position + 1 == count
        ax.plot(
            [exit_x, exit_x, entry_x, entry_x],
            [y0, mid, mid, y1],
            color="#1f5fbf",
            linewidth=1.0,
            linestyle=":" if wrap else "-",
            zorder=2,
        )
    ax.set_ylim(-0.4, count + 0.1)
    ax.set_yticks([])
    ax.set_ylabel("topology", fontsize=9)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)


def plot_ecdna_structures(cfg, grid, species, mixture, counts, genome_size, outdir):
    """Write one page per ecDNA species: topology, junctions, CN, RDR and BAF.

    Five tracks on one shared axis, restricted to the reference intervals that species
    draws on so the structure is legible rather than a spike on a genome-wide plot. The
    topology track is the arrangement CoRAL's cycles figure uses.

    Args:
        cfg: Parsed config.
        grid: The L0 grid.
        species: The L2 species.
        mixture: The L3 mixture.
        counts: The L4 counts.
        genome_size: Chromosome-sizes file the genome axis is built from.
        outdir: Directory to write into.

    Returns:
        The written paths.
    """
    imported = _import_plotters()
    if imported is None or not species:
        return []
    plt, PdfPages, plot_adjacency = imported
    try:
        from cnplot import GenomeAxis, plot_scatter_1d, read_chr_sizes
    except ImportError as error:
        log.warning("plots: cnplot unavailable (%s), structure pages skipped", error)
        return []
    import tempfile

    block = cfg["l6_plots"]
    bin_size = int(cfg["bin_size"])
    pad = max(int(block.get("ecdna_flank", 50_000)), bin_size)
    owner = {
        row["AID"]: str(row["SPECIES"])
        for row in counts.adjacency_clone.to_dict("records")
    }
    bounds = (
        plot_adjacency.adjacency_weight_bounds(
            counts.adjacency, str(block["arc_count_col"]), bool(block["arc_log_weight"])
        )
        if len(counts.adjacency)
        else None
    )
    rows = [
        ("CN", "mixture CN", None, 2.0),
        ("RDR", "RDR", None, 1.0),
        ("BAF", "BAF", (0.0, 1.0), 0.5),
    ]
    path = outdir / "ecdna_structures.pdf"

    with PdfPages(path) as pdf, tempfile.TemporaryDirectory() as scratch:
        scratch = Path(scratch)
        for item in species:
            frame, regions, step = _amplicon_frame(
                cfg, grid, item, counts, mixture, pad
            )
            bed = scratch / f"{item.sid}.bed"
            bed.write_text(
                "\n".join(f"{c}\t{a}\t{b}\t{item.sid}" for c, a, b in regions) + "\n"
            )
            keep = set(frame["#CHR"].astype(str))
            axis_model = GenomeAxis(
                str(bed),
                str(genome_size),
                excluded_chroms=[
                    c for c in read_chr_sizes(str(genome_size)) if c not in keep
                ],
                collapse_gaps=True,
            )
            mine = counts.adjacency[
                counts.adjacency["AID"].map(lambda a: item.sid in owner.get(a, ""))
            ]
            topology_height = max(1.8, 0.26 * len(item.walk.steps))
            figure, axes = plt.subplots(
                5,
                1,
                figsize=(float(block["figure_width"]) * 1.5, topology_height + 7.4),
                sharex=True,
                gridspec_kw={
                    "height_ratios": [topology_height, 1.9, 1.5, 1.5, 1.5],
                    "hspace": 0.12,
                },
            )
            _draw_topology(axes[0], axis_model, grid, item, bin_size)

            x1, x2, valid = plot_adjacency._extremity_coords(mine, axis_model)
            plot_adjacency._draw_arcs(
                axes[1],
                axis_model,
                mine[valid],
                x1[valid],
                x2[valid],
                str(block["arc_count_col"]),
                "black",
                True,
                1.1,
                0.12,
                bool(block["arc_log_weight"]),
                bounds,
                orient_legend=True,
            )
            axes[1].set_ylabel("adjacency", fontsize=9)

            for pane, (column, label, ylim, href) in zip(axes[2:], rows, strict=True):
                plot_scatter_1d(
                    pane,
                    frame,
                    axis_model,
                    ycol=column,
                    ylabel=label,
                    ylim=ylim,
                    href=href,
                    markersize=12,
                    plot_chrname=False,
                    show_legend=False,
                )
            plot_adjacency._draw_mb_ticks(
                axes[-1], axis_model, _tick_step(sum(b - a for _, a, b in regions))
            )
            psi = mixture.psi.get(item.sid, {})
            carried = ", ".join(f"{c} x{v:.0f}" for c, v in psi.items() if v > 0)
            figure.suptitle(
                f"{item.sid}: {item.origin}, {len(item.segments)} segments, "
                f"{len(item.walk.steps)} steps, {len(mine)} junctions  |  "
                f"abundance phi={_mean_burden(mixture, item.sid):.1f} copies per cell "
                f"of the sample; psi per clone: {carried}",
                fontsize=10,
            )
            pdf.savefig(figure, bbox_inches="tight")
            plt.close(figure)
    log.info("plots: %d ecDNA structure pages", len(species))
    return [path]


def build_plots(cfg, grid, clone_set, species, mixture, counts, aux, outdir):
    """Write every requested figure.

    Args:
        cfg: Parsed config; reads the l6_plots block.
        grid: The L0 grid.
        clone_set: The L1 clone set.
        species: The L2 species.
        mixture: The L3 mixture.
        counts: The L4 counts.
        aux: Resolved aux file paths, for the genome axis.
        outdir: Run output root.

    Returns:
        Every written path.
    """
    plots = outdir / "plots"
    plots.mkdir(parents=True, exist_ok=True)
    block = cfg["l6_plots"]
    written: list[Path] = []
    if bool(block["clone_tree"]):
        written += plot_clone_tree(cfg, grid, clone_set, species, mixture, plots)
    if bool(block["clone_cnp_pages"]):
        written += plot_clone_cnp(
            cfg,
            grid,
            clone_set,
            species,
            mixture,
            aux.genome_size,
            aux.region_bed,
            plots,
        )
    if bool(block.get("ecdna_structures", True)):
        written += plot_ecdna_structures(
            cfg, grid, species, mixture, counts, aux.genome_size, plots
        )
    written += plot_rdr_baf(
        cfg, grid, counts, mixture, clone_set, aux.genome_size, aux.region_bed, plots
    )
    log.info("plots: %d figures", len(written))
    return written
