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
# ground-truth amplicon intervals (AA / CoRAL reconstructions)
# --------------------------------------------------------------------------- #
def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def _parse_intervals(lines: list[str]) -> list[tuple]:
    rows = []
    if any(l.startswith("SequenceEdge") or l.startswith("sequence\t") for l in lines):
        for l in lines:                                     # AA/CoRAL graph.txt
            if l.startswith("sequence\t"):
                f = l.split("\t")
                a, b = f[1], f[2]                           # chrX:start-  chrX:end+
                chrom = a.split(":")[0]
                start = int(a.split(":")[1].rstrip("+-"))
                end = int(b.split(":")[1].rstrip("+-"))
                rows.append((chrom, start, end, _num(f[3]) if len(f) > 3 else float("nan"), None))
    elif any(l.startswith("Segment\t") for l in lines):
        for l in lines:                                     # AA/CoRAL cycles.txt
            if l.startswith("Segment\t"):
                f = l.split("\t")
                rows.append((f[2], int(f[3]), int(f[4]), float("nan"), None))
    else:
        for l in lines:                                     # BED (converted_cycles / plain)
            if not l.strip() or l.startswith(("#", "track", "browser")):
                continue
            f = l.split("\t")
            if len(f) < 3:
                continue
            cn = _num(f[6]) if len(f) >= 7 else (_num(f[-1]) if len(f) > 3 else float("nan"))
            cyc = f[4] if len(f) >= 5 else None
            rows.append((f[0], int(f[1]), int(f[2]), cn, cyc))
    return rows


def load_amplicon_intervals(path) -> pd.DataFrame:
    """
    Load amplified genomic intervals (the amplicon 'ground truth') from one or more
    AmpliconArchitect / CoRAL reconstructions. Auto-detects per file:
      - *_graph.txt   : 'sequence' edges  -> interval + PredictedCN
      - *_cycles.txt  : 'Segment' lines   -> interval (CN = NaN)
      - *.bed         : converted_cycles.bed (col7 = copy count) or plain BED

    path : a single file, a glob (e.g. 'COLO320DM_hg19_amplicon*_graph.txt'), or a
           list of paths. A sample often has several amplicons — pass a glob to load
           them all at once; each interval keeps a 'source' column (the file it came from).

    Returns DataFrame[chrom, start, end, cn, cycle_id, source], sorted by position.
    NOTE: reconstruction coords may be hg19 — liftOver to hg38 before overlaying.
    """
    if isinstance(path, (list, tuple)):
        files = [f for p in path for f in (glob.glob(p) or [p])]
    elif os.path.isdir(path):
        files = sorted(glob.glob(os.path.join(path, "*graph.txt"))) or \
                sorted(glob.glob(os.path.join(path, "*.bed")))
    else:
        files = glob.glob(path) if any(c in path for c in "*?[") else [path]
    files = list(dict.fromkeys(files))                      # dedupe, keep order
    if not files:
        raise FileNotFoundError(f"no reconstruction files matched '{path}'")
    frames = []
    for f in files:
        with open(f) as fh:
            d = pd.DataFrame(_parse_intervals(fh.read().splitlines()),
                             columns=["chrom", "start", "end", "cn", "cycle_id"])
        d["source"] = os.path.basename(f)
        frames.append(d)
    df = pd.concat(frames, ignore_index=True)
    return df.sort_values(["chrom", "start"]).reset_index(drop=True)


def _liftover_obj(chain, from_db, to_db):
    try:
        from pyliftover import LiftOver
    except ImportError as e:
        raise ImportError("liftover needs pyliftover: pip install pyliftover") from e
    if chain:
        opener = gzip.open if chain.endswith(".gz") else open
        with opener(chain, "rb") as fh:              # pyliftover reads the chain in binary
            return LiftOver(fh)
    return LiftOver(from_db, to_db)


def liftover_intervals(intervals: pd.DataFrame, chain: str | None = None,
                       from_db: str = "hg19", to_db: str = "hg38",
                       drop_unmapped: bool = True) -> pd.DataFrame:
    """
    LiftOver an intervals DataFrame (chrom,start,end[,cn,cycle_id,source]) between
    builds with pyliftover (pure Python, no external binary). Preserves cn/cycle_id/source.

    chain : path to a UCSC .over.chain(.gz) (e.g. from download_chain.sh). If None,
            pyliftover auto-downloads for (from_db, to_db).
    Intervals whose ends fail to map, or map to different chromosomes, are dropped
    (or kept with NaN coords if drop_unmapped=False).
    """
    lo = _liftover_obj(chain, from_db, to_db)

    def _map(chrom, pos):
        hit = lo.convert_coordinate(chrom, int(pos))
        return (hit[0][0], hit[0][1]) if hit else (None, None)

    rows = []
    for _, iv in intervals.iterrows():
        c1, p1 = _map(iv["chrom"], iv["start"])
        c2, p2 = _map(iv["chrom"], iv["end"])
        ok = c1 is not None and c1 == c2
        if not ok:
            if not drop_unmapped:
                rows.append((iv["chrom"], np.nan, np.nan, iv.get("cn"), iv.get("cycle_id"), iv.get("source")))
            continue
        s, e = sorted((p1, p2))
        rows.append((c1, int(s), int(e), iv.get("cn"), iv.get("cycle_id"), iv.get("source")))
    out = pd.DataFrame(rows, columns=["chrom", "start", "end", "cn", "cycle_id", "source"])
    n_in, n_out = len(intervals), len(out.dropna(subset=["start"]))
    if n_out < n_in:
        print(f">> liftover: {n_out}/{n_in} intervals mapped ({n_in - n_out} dropped)")
    return out


def liftover_breakpoints(breakpoints: pd.DataFrame, chain: str | None = None,
                         from_db: str = "hg19", to_db: str = "hg38",
                         drop_unmapped: bool = True) -> pd.DataFrame:
    """LiftOver breakpoint endpoints (from load_breakpoints) between builds; both ends must map."""
    lo = _liftover_obj(chain, from_db, to_db)

    def _map(chrom, pos):
        hit = lo.convert_coordinate(chrom, int(pos))
        return (hit[0][0], hit[0][1]) if hit else (None, None)

    rows = []
    for _, bp in breakpoints.iterrows():
        c1, p1 = _map(bp["chrom1"], bp["pos1"])
        c2, p2 = _map(bp["chrom2"], bp["pos2"])
        if c1 is None or c2 is None:
            if not drop_unmapped:
                rows.append((bp["chrom1"], np.nan, bp["strand1"], bp["chrom2"], np.nan, bp["strand2"],
                             bp["type"], bp.get("cn"), bp.get("support"), bp.get("source")))
            continue
        rows.append((c1, p1, bp["strand1"], c2, p2, bp["strand2"],
                     bp["type"], bp.get("cn"), bp.get("support"), bp.get("source")))
    out = pd.DataFrame(rows, columns=["chrom1", "pos1", "strand1", "chrom2", "pos2", "strand2",
                                      "type", "cn", "support", "source"])
    n_in, n_out = len(breakpoints), len(out.dropna(subset=["pos1"]))
    if n_out < n_in:
        print(f">> liftover: {n_out}/{n_in} breakpoints mapped ({n_in - n_out} dropped)")
    return out


def interval_baf_summary(baf_df: pd.DataFrame, intervals: pd.DataFrame, min_dp: int = 10) -> pd.DataFrame:
    """Per-amplicon-interval table: size, CN, #hets, mean |BAF-0.5|, median DP."""
    d = baf_df[baf_df["dp"] >= min_dp]
    out = []
    for _, iv in intervals.iterrows():
        s = d[(d["chrom"] == iv["chrom"]) & (d["pos"] >= iv["start"]) & (d["pos"] <= iv["end"])]
        out.append({
            "chrom": iv["chrom"], "start": int(iv["start"]), "end": int(iv["end"]),
            "size": int(iv["end"] - iv["start"]), "cn": iv.get("cn", float("nan")),
            "n_hets": int(len(s)),
            "mean_abs_dev": float((s["baf"] - 0.5).abs().mean()) if len(s) else float("nan"),
            "median_dp": float(s["dp"].median()) if len(s) else float("nan"),
        })
    return pd.DataFrame(out)


def load_breakpoints(path) -> pd.DataFrame:
    """
    Parse breakpoint (SV) edges from AA/CoRAL *_graph.txt. Each edge joins two
    genomic endpoints. path may be a file, glob, or list (same rules as
    load_amplicon_intervals).

    Returns DataFrame[chrom1,pos1,strand1, chrom2,pos2,strand2, type, cn, support, source].
      type = 'discordant' (rearrangement / the interesting joins) or 'concordant'
             (reference-adjacent).
    """
    if isinstance(path, (list, tuple)):
        files = [f for p in path for f in (glob.glob(p) or [p])]
    elif os.path.isdir(path):
        files = sorted(glob.glob(os.path.join(path, "*graph.txt")))
    else:
        files = glob.glob(path) if any(c in path for c in "*?[") else [path]
    files = list(dict.fromkeys(files))
    if not files:
        raise FileNotFoundError(f"no graph.txt matched '{path}'")

    def _end(tok):                                   # 'chr6:39758781-' -> (chrom,pos,strand)
        chrom, rest = tok.split(":")
        return chrom, int(rest[:-1]), rest[-1]

    rows = []
    for fpath in files:
        with open(fpath) as fh:
            for l in fh:
                if l.startswith(("concordant\t", "discordant\t")):
                    f = l.rstrip("\n").split("\t")
                    a, b = f[1].split("->")
                    c1, p1, s1 = _end(a)
                    c2, p2, s2 = _end(b)
                    rows.append((c1, p1, s1, c2, p2, s2, f[0],
                                 _num(f[2]) if len(f) > 2 else float("nan"),
                                 _num(f[3]) if len(f) > 3 else float("nan"),
                                 os.path.basename(fpath)))
    return pd.DataFrame(rows, columns=["chrom1", "pos1", "strand1", "chrom2", "pos2", "strand2",
                                       "type", "cn", "support", "source"])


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
def _plot_track(ax, df, genome, min_dp, mirror, max_points, title, intervals=None, color_by="chrom"):
    df = df[df["dp"] >= min_dp]
    n = len(df)
    if max_points and n > max_points:
        df = df.sample(max_points, random_state=0)
    y = np.minimum(df["baf"], 1 - df["baf"]) if mirror else df["baf"]
    df, bounds, mids, labels, end = add_abs_positions(df, genome)

    present = [c for c in chrom_order(genome) if c in set(df["chrom"])]
    if color_by in ("genotype", "gt"):                       # colour by het vs hom-alt
        flag = df["gt"].map(_is_het)
        colors = flag.map({True: "#3b6fb0", False: "#c0432b"}).fillna("#999999")
        ax.scatter([], [], s=12, c="#3b6fb0", label="het")
        ax.scatter([], [], s=12, c="#c0432b", label="hom-alt")
        ax.legend(loc="upper right", fontsize=7, markerscale=1.5, framealpha=0.9)
    else:                                                    # alternate colour per chromosome
        palette = {c: ("#3b6fb0" if i % 2 == 0 else "#c0432b") for i, c in enumerate(present)}
        colors = df["chrom"].map(palette).fillna("#666666")

    # shade ground-truth amplicon intervals behind the points
    if intervals is not None and len(intervals):
        offset = {c: bounds[i] for i, c in enumerate(present)}
        for _, iv in intervals.iterrows():
            if iv["chrom"] in offset:
                o = offset[iv["chrom"]]
                ax.axvspan(o + iv["start"], o + iv["end"], color="gold", alpha=0.30, lw=0, zorder=0)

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
             max_points: int = 300000, region: str | None = None, intervals=None,
             color_by: str = "chrom", title: str | None = None, out: str | None = None, axes=None):
    """
    Genome-wide BAF scatter, one stacked track per entry in ``tracks``.

    tracks    : dict {label: df_or_path}. A value may be a DataFrame (from
                load_vcf_to_df) OR a VCF path/dir/glob (loaded here, honouring region).
    intervals : optional DataFrame from load_amplicon_intervals -> shaded (gold) behind points.
    color_by  : "chrom" (default, alternating per chromosome) or "genotype"
                (blue = het, red = hom-alt, from the 'gt' column).
    out       : if given, save the figure there (.png/.pdf).
    axes      : optional pre-made axes array (len == len(tracks)) for custom layouts.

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
        _plot_track(ax, df, genome, min_dp, mirror, max_points, label,
                    intervals=intervals, color_by=color_by)
    axes[-1].set_xlabel("chromosome")
    if title:
        fig.suptitle(title)
    fig.tight_layout()
    if out:
        fig.savefig(out, dpi=150)
    return fig, axes


def plot_region(baf_df: pd.DataFrame, region: str, intervals=None, min_dp: int = 10,
                mirror: bool = False, ax=None, title: str | None = None, out: str | None = None):
    """
    Zoom BAF plot for one region ('chr:start-end'), with ground-truth amplicon
    intervals shaded (gold). x-axis in Mb. Returns (fig, ax).
    """
    from matplotlib.ticker import FuncFormatter
    chrom, rng = region.split(":")
    s, e = (int(x) for x in rng.split("-"))
    d = baf_df[(baf_df["chrom"] == chrom) & (baf_df["pos"] >= s) &
               (baf_df["pos"] <= e) & (baf_df["dp"] >= min_dp)]
    y = np.minimum(d["baf"], 1 - d["baf"]) if mirror else d["baf"]

    if ax is None:
        fig, ax = plt.subplots(figsize=(12, 3))
    else:
        fig = ax.figure

    if intervals is not None and len(intervals):
        for _, iv in intervals.iterrows():
            if iv["chrom"] == chrom and iv["end"] >= s and iv["start"] <= e:
                ax.axvspan(max(iv["start"], s), min(iv["end"], e), color="gold", alpha=0.30, lw=0, zorder=0)

    ax.scatter(d["pos"], y, s=6, c="#3b6fb0", edgecolors="none", alpha=0.6)
    ax.hlines(0.5, s, e, colors="grey", linestyles=":", linewidth=0.8)
    ax.set_xlim(s, e)
    ax.set_ylim(-0.02, 0.52 if mirror else 1.02)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x/1e6:.1f}"))
    ax.set_xlabel(f"{chrom} position (Mb)")
    ax.set_ylabel("minor BAF" if mirror else "BAF")
    ax.set_title(title or f"{region}   (n={len(d):,} hets, DP≥{min_dp})", fontsize=9)
    fig.tight_layout()
    if out:
        fig.savefig(out, dpi=150)
    return fig, ax


def _is_het(gt) -> bool | None:
    """Classify a VCF genotype string: True=het, False=hom, None=missing/unknown."""
    if gt is None or (isinstance(gt, float) and np.isnan(gt)) or gt in (".", "./.", ".|."):
        return None
    a = str(gt).replace("|", "/").split("/")
    if len(a) < 2 or "." in a:
        return None
    return a[0] != a[1]


def plot_baf_hist(df: pd.DataFrame, region: str | None = None, min_dp: int = 10,
                  bins: int = 50, title: str | None = None, out: str | None = None, axes=None):
    """
    Two-panel BAF histogram split by genotype: homozygous (left) vs heterozygous (right).
    x-range fixed to BAF [0,1] with a dashed line at 0.5. Uses the 'gt' column.

    Returns (fig, axes). In the amplicon, allele-imbalanced sites get called hom and
    pile near BAF 1 (left panel); balanced hets stay centred at 0.5 (right panel).
    """
    d = df[df["dp"] >= min_dp]
    if region:
        chrom, rng = region.split(":")
        s, e = (int(x) for x in rng.split("-"))
        d = d[(d["chrom"] == chrom) & (d["pos"] >= s) & (d["pos"] <= e)]
    flag = d["gt"].map(_is_het)
    hom, het = d[flag == False], d[flag == True]      # noqa: E712 (need element-wise)

    if axes is None:
        fig, axes = plt.subplots(1, 2, figsize=(10, 3.2))
    else:
        fig = axes[0].figure
    for ax, sub, name, color in [(axes[0], hom, "homozygous", "#c0432b"),
                                 (axes[1], het, "heterozygous", "#3b6fb0")]:
        ax.hist(sub["baf"], bins=bins, range=(0, 1), color=color, edgecolor="white", linewidth=0.3)
        ax.axvline(0.5, linestyle="--", color="k", linewidth=1)
        ax.set_xlim(0, 1)
        ax.set_xlabel("BAF")
        ax.set_title(f"{name}  (n={len(sub):,})", fontsize=9)
    axes[0].set_ylabel("count")
    if title:
        fig.suptitle(title)
    fig.tight_layout()
    if out:
        fig.savefig(out, dpi=150)
    return fig, axes


def _inside_any(pos, segs):
    """Boolean array: is each pos within any (start,end) segment?"""
    m = np.zeros(len(pos), dtype=bool)
    for _, iv in segs.iterrows():
        m |= (pos >= iv["start"]) & (pos <= iv["end"])
    return m


def plot_amplicon(baf_df: pd.DataFrame, intervals: pd.DataFrame, breakpoints=None,
                  min_dp: int = 10, pad: float = 0.1, mirror: bool = False,
                  title: str | None = None, out: str | None = None):
    """
    One figure for a single amplicon (pass the intervals of ONE amplicon, e.g.
    iv[iv.source == 'COLO320DM_hg19_amplicon3_graph.txt']). Amplicons are often
    multi-chromosomal (ecDNA stitches segments from several chromosomes), so this
    draws ONE PANEL PER CHROMOSOME present in the amplicon:

      - SNPs inside an amplicon segment are highlighted (blue); others greyed.
      - amplicon segments shaded gold.
      - intra-chromosomal breakpoint arcs drawn on top (red = discordant/SV,
        grey = concordant); inter-chromosomal breakpoints are annotated in the title.

    Returns (fig, axes).
    """
    from matplotlib.patches import Arc
    from matplotlib.ticker import FuncFormatter
    chroms = [c for c in chrom_order("hg38") if c in set(intervals["chrom"])]
    d0 = baf_df[baf_df["dp"] >= min_dp]

    fig, axes = plt.subplots(len(chroms), 1, figsize=(12, 2.4 * len(chroms) + 0.5), squeeze=False)
    axes = axes[:, 0]
    inter = 0
    for ax, chrom in zip(axes, chroms):
        segs = intervals[intervals["chrom"] == chrom]
        s0, e0 = int(segs["start"].min()), int(segs["end"].max())
        span = max(e0 - s0, 1)
        s, e = s0 - int(span * pad), e0 + int(span * pad)
        d = d0[(d0["chrom"] == chrom) & (d0["pos"] >= s) & (d0["pos"] <= e)].copy()
        y = np.minimum(d["baf"], 1 - d["baf"]) if mirror else d["baf"]
        inside = _inside_any(d["pos"].to_numpy(), segs)

        for _, iv in segs.iterrows():
            ax.axvspan(iv["start"], iv["end"], color="gold", alpha=0.25, lw=0, zorder=0)
        ax.scatter(d["pos"][~inside], y[~inside], s=6, c="#bbbbbb", edgecolors="none", alpha=0.5, zorder=1)
        ax.scatter(d["pos"][inside], y[inside], s=8, c="#3b6fb0", edgecolors="none", alpha=0.7, zorder=2)
        ax.hlines(0.5, s, e, colors="grey", linestyles=":", linewidth=0.8)

        if breakpoints is not None and len(breakpoints):
            top = 1.0
            for _, bp in breakpoints.iterrows():
                same = bp["chrom1"] == chrom and bp["chrom2"] == chrom
                if not same:
                    if bp["chrom1"] == chrom or bp["chrom2"] == chrom:
                        inter += 1
                    continue
                x1, x2 = bp["pos1"], bp["pos2"]
                if max(x1, x2) < s or min(x1, x2) > e:
                    continue
                cx, w = (x1 + x2) / 2, abs(x2 - x1)
                col = "#c0432b" if bp["type"] == "discordant" else "#999999"
                ax.add_patch(Arc((cx, top), width=w, height=0.55,
                                 theta1=0, theta2=180, color=col,
                                 lw=1.2 if bp["type"] == "discordant" else 0.7, zorder=3))
        ax.set_xlim(s, e)
        ax.set_ylim(-0.02, 1.35)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x/1e6:.1f}"))
        ax.set_ylabel("BAF")
        ax.set_title(f"{chrom}  ({len(segs)} segs, {int(inside.sum())} hets in amplicon)", fontsize=9)
    axes[-1].set_xlabel("position (Mb)")
    ttl = title or "amplicon"
    if inter:
        ttl += f"   (+{inter} inter-chromosomal breakpoint ends not drawn)"
    fig.suptitle(ttl)
    fig.tight_layout()
    if out:
        fig.savefig(out, dpi=150)
    return fig, axes
