"""
Overlap amplicon intervals with UGP het SNPs and bb bins, and summarise RDR/BAF.

Author: Runpeng Luo (2026-09-03)

Dependencies:
    numpy, pandas

Usage:
    from overlap_amplicon_alleles import annotate_intervals, aggregate_intervals

Inputs
    intervals: any frame carrying #CHR, START, END in 0-based half-open
        coordinates, plus the columns that name the structure.
    bb: read_ugp_outputs.load_bb output for one min_snp_reads setting.
    snps: read_ugp_outputs.load_snps output, the per-SNP grid.
    sample: the UGP `SAMPLE` whose matrix columns to read.
Outputs
    One row per input interval (annotate_intervals), or one row per structure
    or structure-by-chromosome (aggregate_intervals).
Notes/References:
    Universal-Genotyping-Pipeline docs/reference.md#final-bins.

    Two BAF summaries are reported because the pipeline's B allele is phased.
    BAF_PHASED pools B over T directly and is only interpretable inside a run of
    low `switchprobs`; across a phase switch the two haplotypes swap and the
    pooled value collapses toward 0.5. BAF_MIRRORED pools the smaller of the two
    counts per bin, which is invariant to phase switching but is biased upward
    at low depth because sampling noise alone pushes the minimum below T/2.

    Bins flagged `is_loh` carry a stamped BAF of 0 rather than a measured one
    and are excluded from every BAF statistic; their share of the interval is
    reported as FRAC_LOH_BP so a fully-LOH structure is visible as such.

    RDR is averaged over the bp each bin contributes to the interval, so a bin
    straddling an interval bound counts only for its overlapping part.

    BIN_COVERAGE is the share of the interval any bb bin reaches. It is below 1
    wherever the interval leaves the pipeline's own territory: a chromosome arm
    outside `region_bed`, a blacklisted span subtracted from `aux/segment.bed`,
    or a stretch the adaptive binning dropped for too few read starts. A
    structure with a low BIN_COVERAGE has an RDR and a BAF measured on a
    fraction of itself.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)


def annotate_intervals(intervals, bb, snps, sample, verbose=False):
    """Attach het-SNP counts and bb-bin RDR/BAF summaries to each interval.

    Args:
        intervals: Frame with #CHR, START, END (0-based half-open) and any
            columns identifying the structure; they are carried through.
        bb: Bin table from read_ugp_outputs.load_bb.
        snps: Per-SNP table from read_ugp_outputs.load_snps.
        sample: UGP `SAMPLE` naming which matrix columns to read.
        verbose: Log the interval count and the bp covered.

    Returns:
        `intervals` with the columns of _interval_stats appended.

    Raises:
        KeyError: `sample` has no matrix columns in bb or snps.
    """
    for frame, name in ((bb, "bb"), (snps, "snps")):
        if f"T_{sample}" not in frame.columns:
            raise KeyError(f"{name} has no columns for sample {sample!r}")
    bb_index = _chrom_index(bb, "START")
    snp_index = _chrom_index(snps, "POS0")
    stats = [
        _interval_stats(
            chrom, int(start), int(end), bb, bb_index, snps, snp_index, sample
        )
        for chrom, start, end in intervals[["#CHR", "START", "END"]].to_numpy()
    ]
    out = pd.concat([intervals.reset_index(drop=True), pd.DataFrame(stats)], axis=1)
    if verbose:
        log.info(
            "annotated %d intervals, %.2f Mb, %d het SNPs",
            len(out),
            out["LENGTH"].sum() / 1e6,
            int(out["N_HET_SNPS"].sum()),
        )
    return out


def aggregate_intervals(annotated, by, verbose=False):
    """Pool annotated intervals into one row per group.

    Args:
        annotated: annotate_intervals output.
        by: Column names to group on, e.g. ["ARM", "FEATURE_ID"] for a whole
            structure or that plus "#CHR" for its per-chromosome breakdown.
        verbose: Log the group count.

    Returns:
        One row per group with the interval count, chromosomes touched, spanned
        and bin-covered bp, het-SNP counts and density, LOH share, and the RDR
        and BAF summaries pooled over the group.
    """
    rows = []
    for key, group in annotated.groupby(list(by), sort=False):
        key = key if isinstance(key, tuple) else (key,)
        row = dict(zip(by, key))
        row.update(_pool(group))
        rows.append(row)
    out = pd.DataFrame(rows)
    if verbose:
        log.info(
            "aggregated %d intervals into %d groups by %s", len(annotated), len(out), by
        )
    return out


def _chrom_index(frame, start_col):
    """Map each chromosome to its (row slice, sorted start positions)."""
    index = {}
    for chrom, group in frame.groupby("#CHR", sort=False):
        starts = group[start_col].to_numpy()
        order = np.argsort(starts, kind="stable")
        index[chrom] = (group.index.to_numpy()[order], starts[order])
    return index


def _interval_stats(chrom, start, end, bb, bb_index, snps, snp_index, sample):
    length = end - start
    stats = {"LENGTH": length}

    snp_rows = _select(snp_index, chrom, snps, "POS0", start, end, point=True)
    total = snp_rows[f"T_{sample}"].to_numpy() if len(snp_rows) else np.zeros(0)
    b_allele = snp_rows[f"B_{sample}"].to_numpy() if len(snp_rows) else np.zeros(0)
    covered = total > 0
    stats["N_HET_SNPS"] = len(snp_rows)
    stats["N_HET_SNPS_COVERED"] = int(covered.sum())
    stats["SNP_PER_MB"] = len(snp_rows) / (length / 1e6) if length else np.nan
    stats["SNP_READS"] = int(total.sum())
    stats["SNP_BAF_PHASED"] = (
        float(b_allele.sum() / total.sum()) if total.sum() else np.nan
    )
    minor = np.minimum(b_allele, total - b_allele)
    stats["SNP_BAF_MIRRORED"] = (
        float(minor.sum() / total.sum()) if total.sum() else np.nan
    )

    bins = _select(bb_index, chrom, bb, "START", start, end)
    if bins.empty:
        stats.update(
            {
                "N_BINS": 0,
                "BIN_BP": 0,
                "BIN_COVERAGE": 0.0,
                "FRAC_LOH_BP": np.nan,
                "RDR_MEAN": np.nan,
                "RDR_MEDIAN": np.nan,
                "BAF_PHASED": np.nan,
                "BAF_MIRRORED": np.nan,
                "N_BINS_BAF": 0,
            }
        )
        return stats
    overlap = np.minimum(bins["END"].to_numpy(), end) - np.maximum(
        bins["START"].to_numpy(), start
    )
    rdr = bins[f"RDR_{sample}"].to_numpy()
    is_loh = (
        bins["is_loh"].to_numpy()
        if "is_loh" in bins.columns
        else np.zeros(len(bins), bool)
    )
    stats["N_BINS"] = len(bins)
    stats["BIN_BP"] = int(overlap.sum())
    stats["BIN_COVERAGE"] = float(overlap.sum() / length) if length else np.nan
    stats["FRAC_LOH_BP"] = float(overlap[is_loh].sum() / overlap.sum())
    stats["RDR_MEAN"] = float(np.average(rdr, weights=overlap))
    stats["RDR_MEDIAN"] = float(_weighted_median(rdr, overlap))

    usable = ~is_loh & (bins[f"T_{sample}"].to_numpy() > 0)
    stats["N_BINS_BAF"] = int(usable.sum())
    if usable.any():
        b_bin = bins.loc[usable, f"B_{sample}"].to_numpy()
        t_bin = bins.loc[usable, f"T_{sample}"].to_numpy()
        stats["BAF_PHASED"] = float(b_bin.sum() / t_bin.sum())
        stats["BAF_MIRRORED"] = float(
            np.minimum(b_bin, t_bin - b_bin).sum() / t_bin.sum()
        )
    else:
        stats["BAF_PHASED"] = np.nan
        stats["BAF_MIRRORED"] = np.nan
    return stats


def _select(index, chrom, frame, start_col, start, end, point=False):
    """Rows of `frame` on `chrom` overlapping [start, end)."""
    if chrom not in index:
        return frame.iloc[0:0]
    positions, starts = index[chrom]
    # NB: bins are non-overlapping, so one row before the first start can reach in.
    lo = max(int(np.searchsorted(starts, start, side="right")) - (0 if point else 1), 0)
    hi = int(np.searchsorted(starts, end, side="left"))
    if hi <= lo:
        return frame.iloc[0:0]
    rows = frame.loc[positions[lo:hi]]
    if point:
        return rows[(rows[start_col] >= start) & (rows[start_col] < end)]
    return rows[(rows["END"] > start) & (rows[start_col] < end)]


def _weighted_median(values, weights):
    order = np.argsort(values, kind="stable")
    values, weights = values[order], weights[order]
    cumulative = np.cumsum(weights)
    return values[np.searchsorted(cumulative, cumulative[-1] / 2.0)]


def _pool(group):
    span = group["LENGTH"].to_numpy()
    bin_bp = group["BIN_BP"].to_numpy()
    row = {
        "N_INTERVALS": len(group),
        "CHROMS": ",".join(sorted(set(group["#CHR"]), key=_chrom_rank)),
        "SPAN_BP": int(span.sum()),
        "BIN_BP": int(bin_bp.sum()),
        "N_BINS": int(group["N_BINS"].sum()),
        "BIN_COVERAGE": (float(bin_bp.sum() / span.sum()) if span.sum() else np.nan),
        "N_HET_SNPS": int(group["N_HET_SNPS"].sum()),
        "N_HET_SNPS_COVERED": int(group["N_HET_SNPS_COVERED"].sum()),
        "SNP_PER_MB": group["N_HET_SNPS"].sum() / (span.sum() / 1e6)
        if span.sum()
        else np.nan,
        "N_BINS_BAF": int(group["N_BINS_BAF"].sum()),
    }
    loh_bp = np.nansum(group["FRAC_LOH_BP"].to_numpy() * bin_bp)
    row["FRAC_LOH_BP"] = float(loh_bp / bin_bp.sum()) if bin_bp.sum() else np.nan
    rdr = group["RDR_MEAN"].to_numpy()
    keep = ~np.isnan(rdr) & (bin_bp > 0)
    row["RDR_MEAN"] = (
        float(np.average(rdr[keep], weights=bin_bp[keep])) if keep.any() else np.nan
    )
    row["RDR_MAX"] = float(np.nanmax(rdr)) if keep.any() else np.nan
    snp_reads = group["SNP_READS"].to_numpy()
    row["SNP_READS"] = int(snp_reads.sum())
    for name in ("SNP_BAF_PHASED", "SNP_BAF_MIRRORED"):
        values = group[name].to_numpy()
        keep = ~np.isnan(values) & (snp_reads > 0)
        row[name] = (
            float(np.average(values[keep], weights=snp_reads[keep]))
            if keep.any()
            else np.nan
        )
    bins_baf = group["N_BINS_BAF"].to_numpy()
    for name in ("BAF_PHASED", "BAF_MIRRORED"):
        values = group[name].to_numpy()
        keep = ~np.isnan(values) & (bins_baf > 0)
        row[name] = (
            float(np.average(values[keep], weights=bins_baf[keep]))
            if keep.any()
            else np.nan
        )
    return row


def _chrom_rank(chrom):
    name = chrom.removeprefix("chr")
    return (0, int(name)) if name.isdigit() else (1, name)
