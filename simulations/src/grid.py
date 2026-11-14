"""L0: the masked bin grid, het-SNP placement, and one global A/B phasing.

The grid is built inside the `region_bed` whitelist, not outside an exclusion mask, and
the A/B label is assigned here once for the whole run: it is a property of the germline
genome, so every clone and every ecDNA species reuses it. That single decision is what
AmpliconArchitect and ecSimulator have no way to express.

Author: Runpeng Luo (2026-10-08)

Dependencies:
    python >= 3.10, numpy, pandas; pysam only when a panel VCF is given

Notes/References:
    Germline step after MASCoTE's HumanGenome.buildHaplotypes
    (third_party/MASCoTE/src/Genomics.py), which inserts germline SNPs into two
    haplotypes at a given SNP ratio; here the two haplotypes are labelled A and B and
    only het sites are kept, since hom sites carry no allelic signal.
    Phase blocks and the per-site switch error follow the HATCHet phasing model
    (Zaccaria & Raphael, Nat Commun 11:4301, 2020, doi:10.1038/s41467-020-17967-y); the
    latent indicator is what makes recovering the phase an inference problem.
    region_bed is the whitelist convention of build_adjacency_graph/plot_adjacency.py
    (_read_regions) and of the Universal-Genotyping-Pipeline's window.tsv.gz:region_id.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from io_utils import layer_rng

log = logging.getLogger(__name__)


@dataclass
class Grid:
    """The observation grid and the germline truth defined on it.

    Attributes:
        chroms: Chromosome names, in reference order.
        bin_chrom: Chromosome index per bin.
        bin_start: Bin start coordinate, 0-based.
        bin_end: Bin end coordinate, exclusive.
        bin_region: Whitelist region index per bin.
        regions: Region names, indexed by bin_region.
        chrom_bins: Chromosome name to its (first, last+1) bin index.
        region_bins: Whitelist region index to its (first, last+1) bin index.
        snp_bin: Bin index of each het site.
        snp_pos: 1-based position of each het site.
        snp_alt_hap: 1 when the ALT allele sits on haplotype B, 0 when on A.
        snp_block: Phase-block index of each het site.
        snp_xi: Observed phase orientation, +1 or -1, after switch errors.
    """

    chroms: list[str]
    bin_chrom: np.ndarray
    bin_start: np.ndarray
    bin_end: np.ndarray
    bin_region: np.ndarray
    regions: list[str]
    chrom_bins: dict[str, tuple[int, int]]
    region_bins: dict[int, tuple[int, int]]
    snp_bin: np.ndarray
    snp_pos: np.ndarray
    snp_alt_hap: np.ndarray
    snp_block: np.ndarray
    snp_xi: np.ndarray

    @property
    def nbins(self) -> int:
        """Number of retained bins."""
        return int(self.bin_start.size)

    @property
    def nsnps(self) -> int:
        """Number of het sites placed."""
        return int(self.snp_pos.size)


def read_genome_size(path: Path, chromosomes: list[str]) -> dict[str, int]:
    """Read a two-column chromosome-sizes file, keeping the requested chromosomes.

    Args:
        path: samtools .fai or a .genome / .sizes table.
        chromosomes: Names to keep, in the order they should be simulated.

    Returns:
        Chromosome name to length.

    Raises:
        KeyError: a requested chromosome is absent from the file.
    """
    table = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], dtype={0: str})
    sizes = dict(zip(table[0], table[1].astype(int), strict=True))
    missing = [name for name in chromosomes if name not in sizes]
    if missing:
        raise KeyError(f"{path}: missing {', '.join(missing)}")
    return {name: sizes[name] for name in chromosomes}


def read_regions(
    path: Path | None, sizes: dict[str, int]
) -> list[tuple[str, int, int, str]]:
    """Read the whitelist BED, or fall back to whole chromosomes.

    Args:
        path: BED of regions the grid covers; a 4th column is used as the region name.
        sizes: Chromosome name to length, defining both the filter and the order.

    Returns:
        (chrom, start, end, name) in reference order.
    """
    if path is None:
        return [(name, 0, length, name) for name, length in sizes.items()]
    bed = pd.read_csv(path, sep="\t", header=None, comment="#", dtype=str)
    order = {name: index for index, name in enumerate(sizes)}
    rows = []
    for row in bed.itertuples(index=False):
        chrom = str(row[0])
        if chrom not in order:
            continue
        start, end = int(row[1]), min(int(row[2]), sizes[chrom])
        name = str(row[3]) if len(row) > 3 else chrom
        if end > start:
            rows.append((chrom, start, end, name))
    rows.sort(key=lambda item: (order[item[0]], item[1]))
    return rows


def _tile(
    regions: list[tuple[str, int, int, str]], sizes: dict[str, int], bin_size: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, list[str]]:
    """Tile whitelist regions into bins, dropping any trailing partial bin."""
    chrom_index = {name: index for index, name in enumerate(sizes)}
    names: list[str] = []
    chrom_parts, start_parts, region_parts = [], [], []
    for chrom, start, end, name in regions:
        first = -(-start // bin_size) * bin_size
        count = (end - first) // bin_size
        if count <= 0:
            continue
        starts = first + np.arange(count, dtype=np.int64) * bin_size
        start_parts.append(starts)
        chrom_parts.append(np.full(count, chrom_index[chrom], dtype=np.int16))
        region_parts.append(np.full(count, len(names), dtype=np.int32))
        names.append(name)
    bin_chrom = np.concatenate(chrom_parts)
    bin_start = np.concatenate(start_parts)
    bin_region = np.concatenate(region_parts)
    return bin_chrom, bin_start, bin_start + bin_size, bin_region, names


def _mappability_keep(
    path: Path, chroms: list[str], bin_chrom, bin_start, bin_end, threshold: float
) -> np.ndarray:
    """Boolean keep-mask from a 4-column mappability BED, by maximum overlap."""
    bed = pd.read_csv(
        path, sep="\t", header=None, comment="#", names=["chrom", "start", "end", "map"]
    )
    keep = np.ones(bin_start.size, dtype=bool)
    for index, name in enumerate(chroms):
        rows = bed[bed.chrom == name]
        if rows.empty:
            continue
        here = np.flatnonzero(bin_chrom == index)
        if here.size == 0:
            continue
        slot = np.searchsorted(rows.start.to_numpy(), bin_start[here], side="right") - 1
        valid = slot >= 0
        scores = np.full(here.size, np.nan)
        ends = rows.end.to_numpy()[slot[valid]]
        inside = bin_end[here][valid] <= ends
        picked = rows["map"].to_numpy()[slot[valid]]
        scores[np.flatnonzero(valid)[inside]] = picked[inside]
        keep[here] = ~(scores < threshold)
    return keep


def _panel_sites(path: Path, chroms: list[str], af_min: float) -> dict[str, np.ndarray]:
    """Common bi-allelic SNV positions per chromosome, 1-based, from a panel VCF."""
    import pysam

    sites: dict[str, list[int]] = {name: [] for name in chroms}
    with pysam.VariantFile(str(path)) as handle:
        for record in handle.fetch():
            if record.chrom not in sites or len(record.alts or ()) != 1:
                continue
            if len(record.ref) != 1 or len(record.alts[0]) != 1:
                continue
            freq = record.info.get("AF")
            value = float(freq[0]) if isinstance(freq, tuple) else float(freq or 0.0)
            if min(value, 1.0 - value) < af_min:
                continue
            sites[record.chrom].append(record.pos)
    return {name: np.asarray(values, dtype=np.int64) for name, values in sites.items()}


def build_grid(
    cfg: dict,
    genome_size: Path,
    region_bed: Path | None,
    mappability_bed: Path | None = None,
    snp_vcf: Path | None = None,
    rng: np.random.Generator | None = None,
) -> Grid:
    """Build the grid, place het sites on it, and phase them.

    Args:
        cfg: Parsed config; reads the globals and the l0_grid block.
        genome_size: Two-column chromosome-sizes file.
        region_bed: Whitelist BED the grid is built inside.
        mappability_bed: 4-column BED of mappability scores, or None to skip the filter.
        snp_vcf: Panel VCF the het sites are drawn from, or None to use het_snp_rate.
        rng: Source of randomness.

    Returns:
        The grid and its germline truth.
    """
    rng = rng or layer_rng(cfg, "grid")
    block = cfg["l0_grid"]
    bin_size = int(cfg["bin_size"])
    sizes = read_genome_size(genome_size, list(cfg["chromosomes"]))
    chroms = list(sizes)

    whitelist = region_bed if block.get("restrict_to_regions", True) else None
    regions = read_regions(whitelist, sizes)
    bin_chrom, bin_start, bin_end, bin_region, names = _tile(regions, sizes, bin_size)
    log.info("grid: %d regions, %d bins of %d bp", len(names), bin_start.size, bin_size)

    if mappability_bed is not None:
        keep = _mappability_keep(
            mappability_bed,
            chroms,
            bin_chrom,
            bin_start,
            bin_end,
            float(block["min_mappability"]),
        )
        log.info("grid: mappability filter drops %d bins", int((~keep).sum()))
        bin_chrom, bin_start, bin_end, bin_region = (
            bin_chrom[keep],
            bin_start[keep],
            bin_end[keep],
            bin_region[keep],
        )
    else:
        log.info("grid: no mappability bed, min_mappability not applied")

    chrom_bins: dict[str, tuple[int, int]] = {}
    for index, name in enumerate(chroms):
        here = np.flatnonzero(bin_chrom == index)
        if here.size:
            chrom_bins[name] = (int(here[0]), int(here[-1]) + 1)
    region_bins: dict[int, tuple[int, int]] = {}
    for index in range(len(names)):
        here = np.flatnonzero(bin_region == index)
        if here.size:
            region_bins[index] = (int(here[0]), int(here[-1]) + 1)

    snp_bin, snp_pos = _place_snps(
        block, bin_size, bin_start, bin_chrom, chroms, snp_vcf, rng
    )
    snp_alt_hap, snp_block, snp_xi = _phase(
        block, bin_start, bin_chrom, snp_bin, bin_size, rng
    )
    log.info(
        "grid: %d het sites, %d phase blocks",
        snp_pos.size,
        snp_block.max(initial=-1) + 1,
    )

    return Grid(
        chroms=chroms,
        bin_chrom=bin_chrom,
        bin_start=bin_start,
        bin_end=bin_end,
        bin_region=bin_region,
        regions=names,
        chrom_bins=chrom_bins,
        region_bins=region_bins,
        snp_bin=snp_bin,
        snp_pos=snp_pos,
        snp_alt_hap=snp_alt_hap,
        snp_block=snp_block,
        snp_xi=snp_xi,
    )


def _place_snps(block, bin_size, bin_start, bin_chrom, chroms, snp_vcf, rng):
    """Het sites per bin, from the panel when given and from het_snp_rate otherwise."""
    per_bin = int(block["snps_per_bin"])
    if snp_vcf is not None:
        sites = _panel_sites(snp_vcf, chroms, float(block["panel_af_min"]))
        bins, positions = [], []
        for index, name in enumerate(chroms):
            candidates = sites.get(name)
            if candidates is None or candidates.size == 0:
                continue
            here = np.flatnonzero(bin_chrom == index)
            slot = np.searchsorted(bin_start[here], candidates - 1, side="right") - 1
            valid = (slot >= 0) & (candidates - 1 < bin_start[here][slot] + bin_size)
            chosen_bin = here[slot[valid]]
            chosen_pos = candidates[valid]
            order = np.lexsort((chosen_pos, chosen_bin))
            chosen_bin, chosen_pos = chosen_bin[order], chosen_pos[order]
            rank = np.ones(chosen_bin.size, dtype=np.int64)
            if chosen_bin.size:
                boundary = np.flatnonzero(np.diff(chosen_bin)) + 1
                starts = np.concatenate(([0], boundary))
                offsets = np.arange(chosen_bin.size) - np.repeat(
                    starts, np.diff(np.concatenate((starts, [chosen_bin.size])))
                )
                rank = offsets
            keep = rank < per_bin
            bins.append(chosen_bin[keep])
            positions.append(chosen_pos[keep])
        return np.concatenate(bins), np.concatenate(positions)

    # NB: Binomial(bin_size, rate) leaves some bins with no site, which is realistic.
    counts = rng.binomial(bin_size, float(block["het_snp_rate"]), size=bin_start.size)
    counts = np.minimum(counts, per_bin)
    snp_bin = np.repeat(np.arange(bin_start.size, dtype=np.int64), counts)
    offset = rng.integers(0, bin_size, size=snp_bin.size)
    return snp_bin, bin_start[snp_bin] + offset + 1


def _phase(block, bin_start, bin_chrom, snp_bin, bin_size, rng):
    """True ALT haplotype per site, its phase block, and the observed orientation."""
    length = max(int(block["phase_block_length"]), bin_size)
    raw = bin_start[snp_bin] // length
    chrom = bin_chrom[snp_bin].astype(np.int64)
    key = chrom * (int(raw.max(initial=0)) + 1) + raw
    _, snp_block = np.unique(key, return_inverse=True)

    alt_hap = rng.integers(0, 2, size=snp_bin.size).astype(np.int8)
    # NB: orientation is constant inside a block, independent between blocks.
    block_sign = rng.integers(0, 2, size=snp_block.max(initial=-1) + 1) * 2 - 1
    xi = block_sign[snp_block].astype(np.int8)
    flip = rng.random(snp_bin.size) < float(block["switch_error_rate"])
    xi[flip] *= -1
    return alt_hap, snp_block.astype(np.int32), xi
