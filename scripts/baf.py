"""
baf.py -- load SNP VCFs and plot genome-wide B-allele frequency (BAF).

Importable helpers for a notebook. The VCFs are expected to carry FORMAT/AD
(per-allele read depth), as written by genotype_snps.sh.

Typical notebook use:

    import sys; sys.path.append("scripts")
    from baf import load_vcf_to_df, plot_baf, baf_summary

    sr = load_vcf_to_df("snps_SR")          # dir of per-chrom vcf.gz
    lr = load_vcf_to_df("snps_LR")
    fig, axes = plot_baf({"short reads": sr, "long reads": lr},
                         genome="hg38", min_dp=10, title="COLO320-DM")

    # is there allele signal in the amplicon?
    baf_summary(sr, region="chr8:127000000-129000000")   # -> {'n':..., 'mean_abs_dev':...}

Style follows hatchet plot_1d2d.plot_1d (absolute positions, chr boundaries +
labels, dotted 0.5 line).
"""
from __future__ import annotations

import glob
import gzip
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# --------------------------------------------------------------------------- #
# chromosome ordering
# --------------------------------------------------------------------------- #
def chrom_order(genome: str = "hg38") -> list[str]:
    """Canonical chromosome list (with 'chr' prefix) for a genome build."""
    n = 19 if genome == "mm10" else 22
    return ["chr" + c for c in [str(i) for i in range(1, n + 1)] + ["X", "Y"]]


# --------------------------------------------------------------------------- #
# load
# --------------------------------------------------------------------------- #
def _resolve(path: str) -> list[str]:
    if os.path.isdir(path):
        return sorted(glob.glob(os.path.join(path, "*.vcf.gz")))
    hits = sorted(glob.glob(path))
    return hits if hits else [path]


def _read_one_vcf(f: str) -> pd.DataFrame:
    """Parse a (bgzipped) single-sample VCF into CHROM/POS/GT/AD columns with pandas."""
    opn = gzip.open if f.endswith(".gz") else open
    with opn(f, "rt") as fh:                       # count '##' header lines to skip
        skip = 0
        for line in fh:
            if line.startswith("##"):
                skip += 1
            else:
                break                              # this is the '#CHROM ...' header row
    df = pd.read_csv(f, sep="\t", skiprows=skip, dtype=str,
                     compression="gzip" if f.endswith(".gz") else None)
    df = df.rename(columns={"#CHROM": "chrom", "POS": "pos"})
    empty_cols = ["chrom", "pos", "gt", "ref_ad", "alt_ad"]
    if df.empty:                                   # header only, no SNPs on this chrom
        return pd.DataFrame(columns=empty_cols)
    sample = df.columns[9]                         # first sample column (after FORMAT)
    keys = df["FORMAT"].iloc[0].split(":")         # FORMAT is constant across rows
    vals = df[sample].str.split(":", expand=True)
    out = pd.DataFrame({"chrom": df["chrom"], "pos": df["pos"].astype(int)})
    out["gt"] = vals[keys.index("GT")] if "GT" in keys else pd.NA
    if "AD" not in keys:
        raise ValueError(f"{f}: no AD field in FORMAT ({':'.join(keys)}); re-run genotype_snps.sh")
    ad = vals[keys.index("AD")].str.split(",", expand=True)
    out["ref_ad"] = pd.to_numeric(ad[0], errors="coerce")
    out["alt_ad"] = pd.to_numeric(ad[1], errors="coerce")
    return out


def load_vcf_to_df(path: str, region: str | None = None, min_dp: int = 0) -> pd.DataFrame:
    """
    Load one or more single-sample VCFs into a DataFrame with pandas (no bcftools).

    path      : a single .vcf.gz, a glob, or a directory of per-chrom .vcf.gz.
    region    : optional 'chr:start-end' restriction.
    min_dp    : drop sites with total AD depth < min_dp.

    Returns columns: chrom, pos, gt, ref_ad, alt_ad, dp, baf  (baf = alt/(ref+alt)).
    """
    cols = ["chrom", "pos", "gt", "ref_ad", "alt_ad", "dp", "baf"]
    files = _resolve(path)
    if not files or (len(files) == 1 and not os.path.exists(files[0])):
        raise FileNotFoundError(
            f"no VCF found for '{path}'. Pass an ABSOLUTE path (starts with '/', e.g. "
            f"'/n/fs/.../snps'), pointing to a .vcf.gz, a glob, or the genotype_snps output dir."
        )
    frames = [_read_one_vcf(f) for f in files]
    frames = [d for d in frames if not d.empty]
    if not frames:
        return pd.DataFrame(columns=cols)
    df = pd.concat(frames, ignore_index=True).dropna(subset=["ref_ad", "alt_ad"])
    df["dp"] = (df["ref_ad"] + df["alt_ad"]).astype(int)
    df = df[df["dp"] >= max(1, min_dp)].copy()
    df["baf"] = df["alt_ad"] / df["dp"]
    if region:
        chrom, rng = region.split(":")
        s, e = (int(x) for x in rng.split("-"))
        df = df[(df["chrom"] == chrom) & (df["pos"] >= s) & (df["pos"] <= e)]
    return df[cols].reset_index(drop=True)


# --------------------------------------------------------------------------- #
# absolute genome coordinates
# --------------------------------------------------------------------------- #
def add_abs_positions(df: pd.DataFrame, genome: str = "hg38", gap: int = int(20e6)):
    """Add 'abs_pos' column; return (df, chrom_bounds, label_midpoints, labels, genome_end)."""
    order = chrom_order(genome)
    present = [c for c in order if c in set(df["chrom"])]
    df = df.copy()
    df["abs_pos"] = 0
    offset, bounds, mids, labels = 0, [0], [], []
    for c in present:
        m = df["chrom"] == c
        cmax = int(df.loc[m, "pos"].max())
        df.loc[m, "abs_pos"] = df.loc[m, "pos"] + offset
        mids.append(offset + cmax / 2)
        labels.append(c.replace("chr", ""))
        offset += cmax + gap
        bounds.append(offset)
    return df, bounds, mids, labels, offset


# --------------------------------------------------------------------------- #
# allele-signal summary
# --------------------------------------------------------------------------- #
def baf_summary(df: pd.DataFrame, region: str | None = None, min_dp: int = 10) -> dict:
    """
    Quantify allelic imbalance. region = 'chr:start-end' to restrict (else whole df).
    Returns {'n': #het sites, 'mean_abs_dev': mean |BAF-0.5|, 'median_dp': ...}.
    Neutral regions ~0.02-0.05; a clear imbalance (amplicon) is typically >~0.10.
    """
    d = df[df["dp"] >= min_dp]
    if region:
        chrom, rng = region.split(":")
        s, e = (int(x) for x in rng.split("-"))
        d = d[(d["chrom"] == chrom) & (d["pos"] >= s) & (d["pos"] <= e)]
    if d.empty:
        return {"n": 0, "mean_abs_dev": float("nan"), "median_dp": float("nan")}
    return {"n": int(len(d)),
            "mean_abs_dev": float((d["baf"] - 0.5).abs().mean()),
            "median_dp": float(d["dp"].median())}


# --------------------------------------------------------------------------- #
# plot
# --------------------------------------------------------------------------- #
def _plot_track(ax, df, genome, min_dp, mirror, max_points, title):
    df = df[df["dp"] >= min_dp]
    n = len(df)
    if max_points and n > max_points:
        df = df.sample(max_points, random_state=0)
    y = np.minimum(df["baf"], 1 - df["baf"]) if mirror else df["baf"]
    df, bounds, mids, labels, end = add_abs_positions(df, genome)

    present = [c for c in chrom_order(genome) if c in set(df["chrom"])]
    palette = {c: ("#3b6fb0" if i % 2 == 0 else "#c0432b") for i, c in enumerate(present)}
    colors = df["chrom"].map(palette).fillna("#666666")

    ax.scatter(df["abs_pos"], y, s=3, c=colors, edgecolors="none", rasterized=True, alpha=0.5)
    ax.hlines(0.5, 0, end, colors="grey", linestyles=":", linewidth=0.8)
    for b in bounds:
        ax.axvline(b, color="k", linewidth=0.5)
    ax.set_xlim(0, end)
    ax.set_ylim(-0.02, 0.52 if mirror else 1.02)
    ax.set_xticks(mids)
    ax.set_xticklabels(labels, rotation=60, fontsize=7)
    ax.set_ylabel("minor BAF" if mirror else "BAF")
    ax.set_title(f"{title}   (n={n:,} het sites, DP≥{min_dp})", fontsize=9)


def plot_baf(tracks, genome: str = "hg38", min_dp: int = 10, mirror: bool = False,
             max_points: int = 300000, region: str | None = None,
             title: str | None = None, out: str | None = None, axes=None):
    """
    Genome-wide BAF scatter, one stacked track per entry in ``tracks``.

    tracks : dict {label: df_or_path}. A value may be a DataFrame (from
             load_vcf_to_df) OR a VCF path/dir/glob (loaded here, honouring region).
    out    : if given, save the figure there (.png/.pdf).
    axes   : optional pre-made axes array (len == len(tracks)) for custom layouts.

    Returns (fig, axes). In a notebook the figure displays inline.
    """
    items = list(tracks.items())
    loaded = []
    for label, val in items:
        df = val if isinstance(val, pd.DataFrame) else load_vcf_to_df(val, region=region)
        loaded.append((label, df))

    if axes is None:
        fig, axes = plt.subplots(len(loaded), 1, figsize=(14, 2.6 * len(loaded) + 0.6),
                                 sharex=True, squeeze=False)
        axes = axes[:, 0]
    else:
        fig = axes[0].figure

    for ax, (label, df) in zip(axes, loaded):
        if df.empty:
            ax.set_title(f"{label}: no sites")
            continue
        _plot_track(ax, df, genome, min_dp, mirror, max_points, label)
    axes[-1].set_xlabel("chromosome")
    if title:
        fig.suptitle(title)
    fig.tight_layout()
    if out:
        fig.savefig(out, dpi=150)
    return fig, axes
