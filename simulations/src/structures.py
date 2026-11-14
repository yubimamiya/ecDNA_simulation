"""L2: allele-labelled circular ecDNA walks, ported from ecSimulator.

Each species is one circular walk over reference segments, exactly as in ecSimulator,
with one addition: every step carries a haplotype, so a novel junction gets an RCK
Phasing in {AA, AB, BA, BB} and a haplotype-crossing join becomes a thing a caller can
be asked to find. Without that label an allele-specific caller and a total-copy-number
caller see identical data, which is why `p_cross` is a first-class parameter.

Author: Runpeng Luo (2026-10-08)

Dependencies:
    python >= 3.10, numpy, pandas

Notes/References:
    Ported, not imported, from third_party/ecSimulator/src/ecSim_sv_gen.py: the interval
    size partition (compute_interval_sizes), rejection sampling of reference intervals
    (select_interval_regions), uniform breakpoint assignment (assign_bps) and the
    rearrangement loop (conduct_EC_SV) with its run selection, size guards and
    del / dup / inv / trans / foldback probabilities. Porting is necessary because that
    module is script-style with module-level state and the haplotype label has to thread
    through its gInterval.
    Origin modes and defaults: third_party/ecSimulator/src/default_config.yaml.
    Zhu et al. Genome Res 34:1344 (2024), doi:10.1101/gr.279131.124, "Simulation
    benchmarks", is the benchmark these parameters reproduce.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass, field, replace

import numpy as np
import pandas as pd

from genome import Step, Walk, novel_multiset
from io_utils import layer_rng

log = logging.getLogger(__name__)


@dataclass
class Species:
    """One ecDNA species.

    Attributes:
        sid: Species identifier.
        origin: Origin mode the structure was generated under.
        walk: The circular, haplotype-labelled walk.
        intervals: Reference intervals, as (first bin, last+1) before breakpoints.
        segments: Reference segments after breakpoints, same encoding.
        num_breakpoints: Breakpoints assigned inside the intervals.
        events: The rearrangement operations applied, in the order ecSimulator's loop
            accepted them.
    """

    sid: str
    origin: str
    walk: Walk
    intervals: list[tuple[int, int]] = field(default_factory=list)
    segments: list[tuple[int, int]] = field(default_factory=list)
    num_breakpoints: int = 0
    events: list[str] = field(default_factory=list)


def read_blacklist(paths, chroms, bin_chrom, bin_start, bin_end) -> np.ndarray:
    """Boolean per-bin mask of blacklisted bins.

    Args:
        paths: BED files of excluded regions, e.g. ecSimulator's GRCh38_centromere.bed
            and GRCh38_wgMapabilityExcludable.bed.
        chroms: Chromosome names, indexing bin_chrom.
        bin_chrom: Chromosome index per bin.
        bin_start: Bin start coordinate.
        bin_end: Bin end coordinate.

    Returns:
        True where a bin overlaps any excluded region.
    """
    mask = np.zeros(bin_start.size, dtype=bool)
    order = {name: index for index, name in enumerate(chroms)}
    for path in paths or ():
        bed = pd.read_csv(path, sep="\t", header=None, comment="#", dtype=str)
        for row in bed.itertuples(index=False):
            index = order.get(str(row[0]))
            if index is None:
                continue
            start, end = int(row[1]), int(row[2])
            here = bin_chrom == index
            mask |= here & (bin_start < end) & (bin_end > start)
    if mask.any():
        log.info("structures: blacklist masks %d bins", int(mask.sum()))
    return mask


def interval_sizes(
    count: int, target: int, minimum: int, maximum: int, rng: np.random.Generator
) -> list[int]:
    """Partition a target size into `count` interval sizes by repeated uniform cuts.

    Args:
        count: Number of intervals.
        target: Total size to partition, in the same unit as the bounds.
        minimum: Smallest allowed interval.
        maximum: Largest allowed interval.
        rng: Source of randomness.

    Returns:
        `count` sizes summing to at least `target`.
    """
    sizes: list[int] = []
    remaining = target
    for _ in range(count - 1):
        if remaining - minimum < 2 * minimum:
            # NB: ecSimulator grows the target rather than failing.
            remaining += 3 * minimum
        location = int(rng.integers(minimum, max(remaining - minimum, minimum + 1)))
        size = min(location, remaining - location)
        size = min(size, maximum)
        sizes.append(size)
        remaining -= size
    sizes.append(max(remaining, minimum))
    return sizes


def select_intervals(
    sizes, grid, blacklist, used, same_chrom, oncogene, rng, attempts=2000
):
    """Rejection-sample non-overlapping reference intervals of the given sizes.

    Args:
        sizes: Interval sizes in bins.
        grid: The L0 grid.
        blacklist: Per-bin exclusion mask.
        used: Set of bin indices already consumed by another species.
        same_chrom: Confine every interval of this species to one chromosome.
        oncogene: Per-bin boolean of oncogene overlap, or None to skip the requirement.
        rng: Source of randomness.
        attempts: Draws before giving up on one interval.

    Returns:
        (first bin, last+1) per accepted interval, sorted; shorter than `sizes` when a
        draw could not be placed.
    """
    regions = list(grid.region_bins.items())
    weights = np.array([stop - start for _, (start, stop) in regions], dtype=np.float64)
    weights /= weights.sum()
    chosen: list[tuple[int, int]] = []
    locked: set[int] = set()
    fixed_chrom: int | None = None

    for size in sizes:
        for _ in range(attempts):
            pick = int(rng.choice(len(regions), p=weights))
            region, (start, stop) = regions[pick]
            chrom = int(grid.bin_chrom[start])
            if same_chrom and fixed_chrom is not None and chrom != fixed_chrom:
                continue
            if stop - start <= size:
                continue
            first = int(rng.integers(start, stop - size))
            last = first + size
            span = range(first, last)
            if blacklist[first:last].any():
                continue
            if any(bin_id in used or bin_id in locked for bin_id in span):
                continue
            if oncogene is not None and not oncogene[first:last].any():
                continue
            chosen.append((first, last))
            locked.update(span)
            fixed_chrom = chrom
            break
        else:
            log.warning("structures: could not place an interval of %d bins", size)
    return sorted(chosen)


def select_nested_intervals(sizes, parent, rng, attempts=2000):
    """Sample non-overlapping intervals that lie inside a parent species' intervals.

    A nested species (Decoil's sense) uses a subset of another species' reference
    sequence, so every interval is drawn inside one of `parent`. It needs no blacklist,
    N-run or chromosome check: the parent intervals already passed them.

    Args:
        sizes: Interval sizes in bins.
        parent: (first bin, last+1) intervals of the enclosing species.
        rng: Source of randomness.
        attempts: Draws before giving up on one interval.

    Returns:
        (first bin, last+1) per accepted interval, sorted; shorter than `sizes` when a
        draw could not be placed.
    """
    chosen: list[tuple[int, int]] = []
    locked: set[int] = set()
    for size in sizes:
        hosts = [(start, stop) for start, stop in parent if stop - start > size]
        if not hosts:
            log.warning(
                "structures: no parent interval holds a nested interval of %d bins", size
            )
            continue
        for _ in range(attempts):
            start, stop = hosts[int(rng.integers(0, len(hosts)))]
            first = int(rng.integers(start, stop - size))
            last = first + size
            if any(bin_id in locked for bin_id in range(first, last)):
                continue
            chosen.append((first, last))
            locked.update(range(first, last))
            break
        else:
            log.warning("structures: could not place a nested interval of %d bins", size)
    return sorted(chosen)


def assign_breakpoints(intervals, count, min_bins, rng) -> list[tuple[int, int]]:
    """Cut intervals at uniform positions into reference segments.

    Args:
        intervals: (first bin, last+1) per interval.
        count: Number of breakpoints to place.
        min_bins: Smallest piece a breakpoint may create, in bins.
        rng: Source of randomness.

    Returns:
        The resulting segments, in reference order.
    """
    segments = list(intervals)
    placed = 0
    guard = 0
    while placed < count and guard < 100 * (count + 1):
        guard += 1
        sizes = np.array([stop - start for start, stop in segments])
        total = int(sizes.sum())
        if total <= 2 * min_bins:
            break
        offset = int(rng.integers(min_bins, total - min_bins))
        bounds = np.concatenate(([0], np.cumsum(sizes)))
        index = int(np.searchsorted(bounds, offset, side="right") - 1)
        inner = offset - int(bounds[index])
        start, stop = segments[index]
        if inner < min_bins or (stop - start) - inner < min_bins:
            continue
        segments[index : index + 1] = [(start, start + inner), (start + inner, stop)]
        placed += 1
    return segments


def rearrange(steps, num_breakpoints, block, rng, log_ops=None) -> list[Step]:
    """ecSimulator's rearrangement loop over a circular run of steps.

    Args:
        steps: The initial walk.
        num_breakpoints: Drives the iteration count, ceil(n / 2).
        block: The l2_structures config block.
        rng: Source of randomness.
        log_ops: Optional list the accepted operations are appended to, in order.

    Returns:
        The rearranged walk.
    """
    ops = log_ops if log_ops is not None else []
    probs = block["sv_probs"]
    current = list(steps)
    unique_start = len({(step.lo, step.hi) for step in current})
    if unique_start <= 1:
        return current
    original = float(sum(step.nbins for step in current))

    done = 0
    while done < int(math.ceil(num_breakpoints / 2.0)):
        size = len(current)
        length = float(sum(step.nbins for step in current))
        difference = length - original
        mean_run = int(math.ceil(math.log2(max(size, 2))))

        start = int(rng.integers(0, size))
        run = min(int(rng.poisson(max(mean_run - 1, 0))) + 1, size)
        end = (start + run) % size
        if start == end:
            continue
        doubled = current + current
        manip = doubled[start : start + run]
        rest = doubled[start + run : size + start]
        manip_length = float(sum(step.nbins for step in manip))
        unique_now = len({(step.lo, step.hi) for step in current})

        deletable = (
            rng.random() < probs["del"]
            and (manip_length - difference) / original
            < float(block["del_max_run_mass"])
            and unique_now / unique_start > float(block["del_min_unique_retention"])
            and len(manip) / size <= float(block["del_max_run_fraction"])
        )
        if deletable:
            current = rest
            ops.append(f"del({len(manip)})")
            done += 1
            continue

        translocate = duplicate = invert = False
        if rng.random() < probs["fback"]:
            duplicate = invert = True
        else:
            translocate = rng.random() < probs["trans"]
            duplicate = rng.random() < probs["dup"] and (
                length + manip_length
            ) / original < float(block["dup_max_length_factor"])
            invert = rng.random() < probs["inv"]

        applied = []
        if invert:
            manip = [step.flipped() for step in reversed(manip)]
            applied.append("inv")
            done += 1
        if translocate:
            current = rest + manip if duplicate else rest
            if duplicate:
                done += 1
            point = int(rng.integers(0, len(current) + 1))
            current = current[:point] + manip + current[point:]
            applied.append("trans")
            done += 1
        elif duplicate:
            current = current[:end] + manip + current[end:]
            applied.append("dup")
            done += 1
        else:
            current = rest + manip
        if duplicate and "dup" not in applied:
            applied.append("dup")
        if applied:
            label = "fback" if {"dup", "inv"} <= set(applied) else "+".join(applied)
            ops.append(f"{label}({len(manip)})")
    return current


def label_haplotypes(steps, haplotypes, p_cross, rng, start=None) -> list[Step]:
    """Assign a haplotype to every step, flipping at a junction with probability p_cross.

    Args:
        steps: The walk.
        haplotypes: Haplotype labels.
        p_cross: Probability a junction crosses to the other haplotype.
        rng: Source of randomness.
        start: Haplotype of the first step, or None to draw it.

    Returns:
        The same walk with haplotypes assigned.
    """
    current = int(rng.integers(0, len(haplotypes)))
    if start is not None:
        # NB: the draw above still happens, so fixing the start leaves the stream unchanged.
        current = haplotypes.index(start)
    out = []
    for index, step in enumerate(steps):
        if index and rng.random() < p_cross:
            current = (current + 1) % len(haplotypes)
        out.append(replace(step, hap=haplotypes[current]))
    return out


def inherit_haplotypes(
    steps, segments, intervals, haplotypes, p_cross, rng, start=None
) -> list[Step]:
    """Assign one haplotype per source interval; every copy of a segment inherits it.

    The molecule is cut from one haplotype per reference interval, switching with
    probability p_cross where the original walk passes from one interval to the next.
    A duplication, inversion or fold-back copies a segment together with its SNPs, so
    each step takes the haplotype of the original segment it copies, and a junction
    keeps one phasing however often the walk traverses it. label_haplotypes instead
    draws every step afresh, which gives copies of one junction different phasings and
    fold-backs that join the two haplotypes: neither arises from one physical join.

    Args:
        steps: The rearranged walk; each step's hap is the index (as a string) of the
            original segment it copies, as build_structures tags them.
        segments: The original segments, in walk order.
        intervals: The reference intervals the segments were cut from.
        haplotypes: Haplotype labels.
        p_cross: Probability the haplotype switches between consecutive intervals.
        rng: Source of randomness.
        start: Haplotype of the first segment, or None to draw it.

    Returns:
        The same walk with haplotypes assigned.
    """
    current = int(rng.integers(0, len(haplotypes)))
    if start is not None:
        current = haplotypes.index(start)
    # NB: the same draws label_haplotypes makes on this walk, so the random stream (every
    # later species, clone and count) is unchanged and only the haplotypes differ.
    draws = [rng.random() for _ in range(len(steps) - 1)]
    interval_of = [
        next(i for i, (first, last) in enumerate(intervals) if first <= lo and hi <= last)
        for lo, hi in segments
    ]
    labels, join = [], 0
    for index, owner in enumerate(interval_of):
        if index and owner != interval_of[index - 1]:
            # NB: a walk with fewer steps than interval joins has lost whole intervals;
            # the joins past its draws keep the haplotype.
            if join < len(draws) and draws[join] < p_cross:
                current = (current + 1) % len(haplotypes)
            join += 1
        labels.append(haplotypes[current])
    return [replace(step, hap=labels[int(step.hap)]) for step in steps]


def per_species(block: dict, key: str, index: int, default=None):
    """One species' value of an l2_structures key that may be a scalar or a per-species list.

    Args:
        block: The l2_structures block.
        key: target_size, nest_size_fraction or num_breakpoints.
        index: 0-based species index.
        default: Value when the key is absent.

    Returns:
        The scalar itself, or entry `index` of the list.

    Raises:
        ValueError: the list is shorter than num_species.
    """
    value = block.get(key, default)
    if not isinstance(value, list):
        return value
    if len(value) < int(block["num_species"]):
        raise ValueError(
            f"l2_structures.{key} has {len(value)} entries for {block['num_species']} species"
        )
    return value[index]


def build_structures(
    cfg: dict,
    grid,
    blacklist_beds=None,
    oncogene_bed=None,
    rng: np.random.Generator | None = None,
) -> list[Species]:
    """Generate every ecDNA species.

    Args:
        cfg: Parsed config; reads the globals and the l2_structures block.
        grid: The L0 grid.
        blacklist_beds: BED files of excluded regions, or None.
        oncogene_bed: BED of oncogene intervals, or None.
        rng: Source of randomness.

    Returns:
        One Species per requested species, skipping any whose intervals could not be
        placed.

    Raises:
        ValueError: require_oncogene_overlap is set without an oncogene BED.
    """
    rng = rng or layer_rng(cfg, "structures")
    block = cfg["l2_structures"]
    bin_size = int(cfg["bin_size"])
    haplotypes = tuple(cfg["haplotypes"])
    origin = str(block["origin"])

    blacklist = read_blacklist(
        blacklist_beds, grid.chroms, grid.bin_chrom, grid.bin_start, grid.bin_end
    )
    oncogene = None
    if block["require_oncogene_overlap"]:
        if oncogene_bed is None:
            raise ValueError(
                "require_oncogene_overlap is set but no oncogene bed given"
            )
        # NB: read_blacklist marks overlap, which is exactly the requirement here.
        oncogene = read_blacklist(
            [oncogene_bed], grid.chroms, grid.bin_chrom, grid.bin_start, grid.bin_end
        )

    count = int(block["num_intervals"])
    if origin == "chromothripsis":
        count = 10
    elif origin in ("two-foldback", "bfb"):
        count = 1

    # NB: .get keeps configs written before nesting existed valid and unchanged.
    nest = bool(block.get("nest_species", False))
    used: set[int] = set()
    species: list[Species] = []
    for index in range(int(block["num_species"])):
        nested = nest and bool(species)
        # NB: target_size, nest_size_fraction and num_breakpoints may be per-species lists;
        # a scalar gives every species the same value, with the same draws as before.
        size = int(per_species(block, "target_size", index))
        target = size
        if nested:
            target = int(target * float(per_species(block, "nest_size_fraction", index, 0.5)))
        sizes_bp = interval_sizes(
            count,
            target,
            int(block["min_interval_size"]),
            int(block["max_interval_size"]),
            rng,
        )
        sizes = [max(1, size // bin_size) for size in sizes_bp]
        if nested:
            intervals = select_nested_intervals(sizes, species[0].intervals, rng)
        else:
            intervals = select_intervals(
                sizes,
                grid,
                blacklist,
                used,
                bool(block["same_chromosome"]),
                oncogene,
                rng,
            )
        if not intervals:
            log.warning(
                "structures: species %d placed no intervals, skipped", index + 1
            )
            continue
        if not block["allow_interval_reuse"]:
            for first, last in intervals:
                used.update(range(first, last))

        setting = per_species(block, "num_breakpoints", index)
        if setting == "auto":
            ceiling = max(1, -(-size // int(block["mean_segment_size"])))
            num_bp = max(0, int(rng.integers(1, ceiling + 1)) - len(intervals))
        else:
            num_bp = int(setting)
        segments = assign_breakpoints(
            intervals, num_bp, max(1, int(block["min_segment_size"]) // bin_size), rng
        )

        # NB: .get keeps configs written before hap_labels existed on per_step labels.
        inherit = str(block.get("hap_labels", "per_step")) == "inherit"
        steps = [
            Step(first, last, str(k) if inherit else haplotypes[0], 1)
            for k, (first, last) in enumerate(segments)
        ]
        if origin == "two-foldback":
            steps = steps + [step.flipped() for step in reversed(steps)]
        ops: list[str] = []
        steps = rearrange(steps, max(num_bp, 2), block, rng, log_ops=ops)
        start = None
        if nested and block.get("nest_same_haplotype", False):
            start = species[0].walk.steps[0].hap
        if inherit:
            steps = inherit_haplotypes(
                steps, segments, intervals, haplotypes, float(block["p_cross"]), rng, start=start
            )
        else:
            steps = label_haplotypes(
                steps, haplotypes, float(block["p_cross"]), rng, start=start
            )

        sid = f"ecdna{index + 1}"
        walk = Walk(sid, steps, circular=True)
        species.append(
            Species(
                sid=sid,
                origin=origin,
                walk=walk,
                intervals=intervals,
                segments=segments,
                num_breakpoints=num_bp,
                events=ops,
            )
        )
        novel = novel_multiset([walk], grid.bin_chrom)
        crossing = sum(1 for (left, right) in novel if left[2] != right[2])
        log.info(
            "structures: %s origin=%s %d intervals, %d segments, %d steps, "
            "%.2f Mb, %d novel junctions (%d haplotype-crossing)",
            sid,
            origin,
            len(intervals),
            len(segments),
            len(steps),
            walk.nbins * bin_size / 1e6,
            len(novel),
            crossing,
        )
    return species
