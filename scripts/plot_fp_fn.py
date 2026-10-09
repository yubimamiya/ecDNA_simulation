#!/usr/bin/env python3
"""Plot the false-negative / false-positive trade-off of the GRIDSS2 quality rules.

``tune_gridss2_filter.py`` scores every rule against the matched CoRAL run. Two
numbers matter and pull in opposite directions: the CoRAL adjacencies no call
agrees with (FN), and the calls inside CoRAL's own amplicon intervals that no
CoRAL adjacency agrees with (FP). This draws one against the other so the rule is
chosen from the curve.

Author: Runpeng Luo (2026-08-19)

Dependencies:
    python >= 3.10, pandas, matplotlib

Usage:
    python scripts/plot_fp_fn.py [-i SWEEP [SWEEP ...]] [-o OUT] [--genome] [-v]
            -i/--sweeps   # filter_sweep.<SRR>.tsv files, default both no-blacklist runs
            -o/--out      # output PDF, default data/COLO320/raw/eval_vs_validated/fp_fn.pdf
            --genome      # use the genome-wide unmatched count instead of the footprint one
            -v/--verbose

Inputs
    filter_sweep.<SRR>.tsv   one row per rule, from tune_gridss2_filter.py
Parameters
    genome: FP_GENOME counts every unmatched call anywhere. It is reported for
        completeness but is not a false-positive rate -- CoRAL asserts nothing
        outside its amplicons, so a call there cannot disagree with it.
Outputs:
    the PDF, and a PNG beside it for quick viewing
Notes/References:
    FP is a proxy, not a count of errors. CoRAL is a different BioSample on a
    different platform and reconstructs amplicons only, so a call it does not
    share may be a real junction it never had the chance to see. The axis is
    labelled to say so.

    One panel per sample rather than two series on shared axes: the samples have
    different CoRAL denominators (63 and 74 adjacencies), so a shared y would
    invite comparing counts that are not comparable.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

REPO = Path(__file__).resolve().parents[1]

log = logging.getLogger("plot_fp_fn")

MY_RUN = REPO / "data" / "COLO320" / "raw"
DEFAULT_SWEEPS = (
    MY_RUN / "gridss2_SRR8236746_noblacklist_processed" / "filter_sweep.SRR8236746.tsv",
    MY_RUN / "gridss2_SRR9157088_noblacklist_processed" / "filter_sweep.SRR9157088.tsv",
)
DEFAULT_OUT = MY_RUN / "eval_vs_validated" / "fp_fn.pdf"

# Categorical slots 1 and 2, used for the two rule families and never cycled.
FAMILY_STYLE = {
    "QUAL only": {"color": "#2a78d6", "marker": "o"},
    "PASS or QUAL": {"color": "#eb6834", "marker": "s"},
}
PASS_STYLE = {"color": "#3f3f46", "marker": "D"}

INK = "#27272a"
MUTED = "#71717a"
GRID = "#e4e4e7"


def family(rule):
    """Which rule family a row belongs to."""
    if rule == "PASS":
        return "PASS"
    return "PASS or QUAL" if rule.startswith("PASS|") else "QUAL only"


def draw(ax, df, fp_col, title, fp_label):
    """Draw one sample's trade-off curve.

    Args:
        ax: Target axes.
        df: That sample's sweep rows.
        fp_col: Column holding the false-positive proxy.
        title: Panel title.
        fp_label: x-axis label.
    """
    ax.set_axisbelow(True)
    ax.grid(True, color=GRID, linewidth=0.6)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color(MUTED)

    df = df.assign(FAMILY=df["RULE"].map(family))
    for name, style in FAMILY_STYLE.items():
        sub = df[df["FAMILY"] == name].sort_values("QUAL", ascending=False)
        if sub.empty:
            continue
        # NB: the line is the threshold sweep in order, not a fit.
        ax.plot(
            sub[fp_col],
            sub["FN"],
            "-",
            color=style["color"],
            linewidth=2,
            marker=style["marker"],
            markersize=8,
            markeredgecolor="white",
            markeredgewidth=1.5,
            label=name,
            zorder=3,
        )
        # NB: thresholds crowd where FN is flat, so offsets alternate side to side.
        for i, (_, r) in enumerate(sub.iterrows()):
            dx, ha = (-7, "right") if i % 2 else (7, "left")
            ax.annotate(
                str(int(r["QUAL"])),
                (r[fp_col], r["FN"]),
                textcoords="offset points",
                xytext=(dx, 8),
                ha=ha,
                fontsize=7.5,
                color=MUTED,
            )

    base = df[df["FAMILY"] == "PASS"]
    if not base.empty:
        b = base.iloc[0]
        ax.plot(
            b[fp_col],
            b["FN"],
            PASS_STYLE["marker"],
            color=PASS_STYLE["color"],
            markersize=9,
            markeredgecolor="white",
            markeredgewidth=1.5,
            label="PASS (previous default)",
            zorder=4,
        )

    n_coral = int(df["N_CORAL_ADJ"].iloc[0])
    ax.set_xscale("log")
    # NB: FN is a count of junctions; fractional ticks would be meaningless.
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_ylim(df["FN"].min() - 0.8, df["FN"].max() + 1.2)
    ax.set_xlabel(fp_label, fontsize=9, color=INK)
    ax.set_ylabel(f"FN: CoRAL adjacencies missed (of {n_coral})", fontsize=9, color=INK)
    ax.set_title(title, fontsize=11, color=INK, pad=10)
    ax.tick_params(colors=MUTED, labelsize=8)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument(
        "-i", "--sweeps", type=Path, nargs="+", default=list(DEFAULT_SWEEPS)
    )
    parser.add_argument("-o", "--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--genome", action="store_true")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)

    fp_col = "FP_GENOME" if args.genome else "FP_FOOTPRINT"
    fp_label = (
        "FP proxy: unmatched GRIDSS2 adjacencies, genome-wide (log)"
        if args.genome
        else "FP proxy: unmatched GRIDSS2 adjacencies inside CoRAL amplicons (log)"
    )

    frames = [(p, pd.read_csv(p, sep="\t")) for p in args.sweeps]
    fig, axes = plt.subplots(1, len(frames), figsize=(6.2 * len(frames), 5.0))
    axes = [axes] if len(frames) == 1 else list(axes)

    for ax, (path, df) in zip(axes, frames, strict=True):
        missing = [c for c in ("FN", fp_col) if c not in df.columns]
        if missing:
            raise KeyError(f"{path} lacks {missing}; rerun tune_gridss2_filter.py")
        draw(ax, df, fp_col, str(df["SRR"].iloc[0]), fp_label)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        frameon=False,
        fontsize=8.5,
        labelcolor=INK,
        loc="upper center",
        ncol=len(labels),
        bbox_to_anchor=(0.5, 0.93),
    )
    fig.suptitle(
        "GRIDSS2 quality rules: missed CoRAL junctions against unmatched calls",
        fontsize=12.5,
        color=INK,
        y=0.99,
    )
    fig.text(
        0.5,
        0.015,
        "Point labels are the QUAL threshold. Lower-left is better. FP is a proxy: "
        "CoRAL is a different sample on a different platform, so an unmatched call "
        "is not necessarily an error.",
        ha="center",
        fontsize=8,
        color=MUTED,
        wrap=True,
    )
    fig.tight_layout(rect=(0, 0.05, 1, 0.90))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, bbox_inches="tight")
    png = args.out.with_suffix(".png")
    fig.savefig(png, dpi=170, bbox_inches="tight")
    plt.close(fig)
    print(args.out.resolve())
    print(png.resolve())


if __name__ == "__main__":
    main()
