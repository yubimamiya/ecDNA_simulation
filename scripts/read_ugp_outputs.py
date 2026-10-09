"""
Load Universal-Genotyping-Pipeline bulk outputs into pandas frames.

Author: Runpeng Luo (2026-09-03)

Dependencies:
    numpy, pandas

Usage:
    from read_ugp_outputs import list_msr, load_bb, load_snps, load_sample_ids

Inputs
    ugp_dir: <out_dir>/<sample_id> of a `bulk_genotyping` run, holding
        allele/, bb/, aux/, qc/.
Outputs
    DataFrames whose row axis is the pipeline's own TSV, with each `.npz`
    matrix column joined on as <MATRIX>_<SAMPLE>.
Notes/References:
    Universal-Genotyping-Pipeline, raphael-group.
      docs/reference.md#final-bins gives the file-by-file specification.

    The matrices are bins x samples in `sample_ids.tsv` order, one column per
    bulk dataset. `bb.rdr.npz` carries a column only for the tumor datasets.

    Coordinates are 0-based half-open throughout: `START`/`END` in bb.tsv.gz and
    window.tsv.gz, and `POS0` in snp.tsv.gz (`POS` is the 1-based VCF position).

    `is_loh` marks a bin or SNP inside a clonal-LOH region called from the
    collapse in het-SNP density under `detect_loh_tumor_cell_line`. Those bins
    are binned on read starts alone and carry a stamped BAF of 0, not a measured
    one, so any allele-balance statistic must exclude them.

    `load_genotyped_snps` reads a different set from `load_snps`: the post-
    `post_genotype_snps_bulk` bi-allelic SNPs at `snp_dir/chr{chrname}.vcf.gz`,
    which is what phasing consumes, rather than the caller's own output under
    `snp_dir/raw/`. It carries het (`0/1`) and hom-ALT (`1/1`) calls; the caller
    emits no record at a hom-REF site, which `phase/germline_snp_statistics.tsv`
    confirms with `hom_ref` = 0 on every chromosome. `load_snps` instead returns
    only the phased het SNPs, with their per-sample allele counts.

    `PHASE` is 0 when the B allele is ALT and 1 when it is REF; `switchprobs` is
    the probability that the phase flips at the bin bound, so B-allele counts may
    only be pooled inside a run of low switch probability.
"""

from __future__ import annotations

import glob
import logging
import os

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

_BB_MATRICES = ("rdr", "Aallele", "Ballele", "Tallele", "depth", "rdcount")
_SNP_MATRICES = ("Aallele", "Ballele", "Tallele")


def list_msr(ugp_dir, assay="bulk"):
    """List the min_snp_reads settings the run wrote a bb set for.

    Args:
        ugp_dir: The run's <out_dir>/<sample_id>.
        assay: Sub-directory under each MSR directory.

    Returns:
        Sorted list of min_snp_reads integers.
    """
    msrs = []
    for path in glob.glob(os.path.join(ugp_dir, "bb", "MSR*", assay, "bb.tsv.gz")):
        msrs.append(
            int(
                os.path.basename(os.path.dirname(os.path.dirname(path))).removeprefix(
                    "MSR"
                )
            )
        )
    return sorted(msrs)


def load_sample_ids(ugp_dir, assay="bulk", msr=None):
    """Read a `sample_ids.tsv`, the column axis of the matrices beside it.

    Args:
        ugp_dir: The run's <out_dir>/<sample_id>.
        assay: Sub-directory under the bb directory.
        msr: min_snp_reads whose bb set to read; None reads allele/.

    Returns:
        DataFrame with one row per matrix column, in column order.
    """
    if msr is None:
        path = os.path.join(ugp_dir, "allele", "sample_ids.tsv")
    else:
        path = os.path.join(ugp_dir, "bb", f"MSR{msr}", assay, "sample_ids.tsv")
    return pd.read_csv(path, sep="\t")


def load_bb(ugp_dir, msr, assay="bulk", verbose=False):
    """Load one MSR bb set: annotations plus every matrix, one column per sample.

    Args:
        ugp_dir: The run's <out_dir>/<sample_id>.
        msr: min_snp_reads of the bb set to load.
        assay: Sub-directory under the MSR directory.
        verbose: Log the bin count and the samples joined on.

    Returns:
        bb.tsv.gz with, per sample, RDR/A/B/T/DEPTH/RDCOUNT columns suffixed by
        the sample name, and BAF = B / T left NaN where T is 0. Bins flagged
        `is_loh` keep their stamped BAF; mask them before using it.

    Raises:
        FileNotFoundError: No bb.tsv.gz for that msr.
    """
    bb_dir = os.path.join(ugp_dir, "bb", f"MSR{msr}", assay)
    table_path = os.path.join(bb_dir, "bb.tsv.gz")
    if not os.path.exists(table_path):
        raise FileNotFoundError(f"no bb.tsv.gz at {bb_dir}")
    bb = pd.read_csv(table_path, sep="\t")
    samples = load_sample_ids(ugp_dir, assay=assay, msr=msr)["SAMPLE"].tolist()
    for name in _BB_MATRICES:
        matrix = np.load(os.path.join(bb_dir, f"bb.{name}.npz"))["mat"]
        # NB: bb.rdr.npz holds the tumor columns only, right-aligned on samples.
        columns = samples[-matrix.shape[1] :]
        for index, sample in enumerate(columns):
            bb[f"{name.upper().replace('ALLELE', '')}_{sample}"] = matrix[:, index]
    for sample in samples:
        total = bb.get(f"T_{sample}")
        if total is not None:
            bb[f"BAF_{sample}"] = np.where(total > 0, bb[f"B_{sample}"] / total, np.nan)
    if verbose:
        log.info("loaded MSR%d %s: %d bins, samples %s", msr, assay, len(bb), samples)
    return bb


def load_snps(ugp_dir, assay="bulk", verbose=False):
    """Load the per-SNP grid: every phased het SNP that landed in a window.

    Args:
        ugp_dir: The run's <out_dir>/<sample_id>.
        assay: Sub-directory under bb/unit/.
        verbose: Log the SNP count and the samples joined on.

    Returns:
        bb/unit/<assay>/snp.tsv.gz with, per sample, A/B/T counts and
        BAF = B / T, NaN where T is 0.

    Raises:
        FileNotFoundError: No snp.tsv.gz under bb/unit/<assay>/.
    """
    unit_dir = os.path.join(ugp_dir, "bb", "unit", assay)
    table_path = os.path.join(unit_dir, "snp.tsv.gz")
    if not os.path.exists(table_path):
        raise FileNotFoundError(f"no snp.tsv.gz at {unit_dir}")
    snps = pd.read_csv(table_path, sep="\t")
    samples = pd.read_csv(os.path.join(unit_dir, "sample_ids.tsv"), sep="\t")[
        "SAMPLE"
    ].tolist()
    for name in _SNP_MATRICES:
        matrix = np.load(os.path.join(unit_dir, f"snp.{name}.npz"))["mat"]
        for index, sample in enumerate(samples[-matrix.shape[1] :]):
            snps[f"{name.upper().replace('ALLELE', '')}_{sample}"] = matrix[:, index]
    for sample in samples:
        total = snps.get(f"T_{sample}")
        if total is not None:
            snps[f"BAF_{sample}"] = np.where(
                total > 0, snps[f"B_{sample}"] / total, np.nan
            )
    if verbose:
        log.info("loaded unit %s: %d SNPs, samples %s", assay, len(snps), samples)
    return snps


def load_genotyped_snps(ugp_dir, chromosomes=None, verbose=False):
    """Load the genotyped bi-allelic SNPs with their reference allele fraction.

    Args:
        ugp_dir: The run's <out_dir>/<sample_id>.
        chromosomes: Contigs to read; None reads every `snp_dir/chr*.vcf.gz`.
        verbose: Log the record count and the genotype breakdown.

    Returns:
        DataFrame with #CHR, POS (1-based), POS0, GT, DP, AD_ALT, AD_REF and
        REF_AF = AD_REF / DP, one row per genotyped site. Sites are het (`0/1`)
        or hom-ALT (`1/1`); `snp_dir/` holds no hom-REF record.

    Raises:
        FileNotFoundError: No chr*.vcf.gz directly under snp_dir.
    """
    snp_dir = os.path.join(ugp_dir, "snps")
    if chromosomes is None:
        paths = sorted(glob.glob(os.path.join(snp_dir, "chr*.vcf.gz")))
    else:
        paths = [os.path.join(snp_dir, f"{chrom}.vcf.gz") for chrom in chromosomes]
    paths = [path for path in paths if os.path.exists(path)]
    if not paths:
        raise FileNotFoundError(f"no chr*.vcf.gz under {snp_dir}")
    frames = [
        pd.read_csv(
            path,
            sep="\t",
            comment="#",
            header=None,
            usecols=[0, 1, 7, 9],
            names=["#CHR", "POS", "INFO", "GT"],
            dtype={"#CHR": "category", "POS": "int64", "INFO": "str", "GT": "category"},
        )
        for path in paths
    ]
    snps = pd.concat(frames, ignore_index=True)
    # NB: the INFO AD is the ALT depth and DP is REF+ALT, per the file's own header.
    fields = snps.INFO.str.extract(r"AD=(\d+);DP=(\d+)")
    snps["AD_ALT"] = fields[0].astype("int32")
    snps["DP"] = fields[1].astype("int32")
    snps["AD_REF"] = (snps.DP - snps.AD_ALT).astype("int32")
    snps["REF_AF"] = np.where(snps.DP > 0, snps.AD_REF / snps.DP, np.nan)
    snps["POS0"] = snps.POS - 1
    snps = snps.drop(columns=["INFO"])
    if verbose:
        log.info(
            "loaded %d genotyped SNPs over %d contigs: %s",
            len(snps),
            len(paths),
            snps.GT.value_counts().to_dict(),
        )
    return snps
