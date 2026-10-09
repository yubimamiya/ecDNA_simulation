"""Walk-based genome representation: oriented haplotype steps, SV operators, adjacencies.

One object underlies every layer: a genome is a multiset of walks over oriented,
haplotype-labelled reference intervals. Segment copy number is the multiplicity of an
interval in the walk multiset and an adjacency is a consecutive pair, so copy-number
balance at every non-telomere extremity holds by construction rather than by constraint.
This is ecSimulator's one architectural idea, lifted out of its amplicon-only setting and
given a haplotype label.

Author: Runpeng Luo (2026-10-08)

Dependencies:
    python >= 3.10, numpy

Notes/References:
    Walk-to-truth derivation ported from third_party/ecSimulator/src/ecSim_sv_gen.py
    (conduct_EC_SV) and third_party/ecSimulator/src/ecSim_IO.py (write_bpg_file), which
    derive segment copy number and adjacency class from the final walk the same way.
    Extremity convention matches build_adjacency_graph/schema.py ORIENT-i, CoRAL's
    Node(chr, pos, Strand) and RCK's Segment: "-" at the low coordinate, "+" at the high.
    Phasing labels in {AA, AB, BA, BB} are RCK's
    (third_party/RCK/rck/core/structures.py, Phasing).
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, replace

import numpy as np

log = logging.getLogger(__name__)

# Extremity side of a bin: "-" is its low-coordinate end, "+" its high-coordinate end.
LOW = "-"
HIGH = "+"


@dataclass(frozen=True)
class Step:
    """One oriented traversal of a contiguous run of reference bins on one haplotype.

    Attributes:
        lo: First bin index, inclusive, in the global grid index space.
        hi: One past the last bin index.
        hap: Haplotype label, "A" or "B".
        strand: +1 for reference orientation, -1 for reverse complement.
    """

    lo: int
    hi: int
    hap: str
    strand: int

    @property
    def nbins(self) -> int:
        """Number of grid bins the step spans."""
        return self.hi - self.lo

    def flipped(self) -> Step:
        """The same interval traversed in the opposite orientation."""
        return replace(self, strand=-self.strand)

    def head(self) -> tuple[int, str]:
        """Entry extremity: the bin and side the walk arrives at."""
        return (self.lo, LOW) if self.strand == 1 else (self.hi - 1, HIGH)

    def tail(self) -> tuple[int, str]:
        """Exit extremity: the bin and side the walk leaves from."""
        return (self.hi - 1, HIGH) if self.strand == 1 else (self.lo, LOW)


@dataclass
class Walk:
    """An ordered list of steps, closed into a cycle when circular.

    Attributes:
        wid: Identifier, unique within the genome that holds it.
        steps: Traversal order.
        circular: True for an ecDNA species, False for a derivative chromosome.
    """

    wid: str
    steps: list[Step]
    circular: bool = False

    @property
    def nbins(self) -> int:
        """Total bins traversed, counting multiplicity."""
        return sum(step.nbins for step in self.steps)

    def copy(self) -> Walk:
        """A new walk with the same steps; steps themselves are immutable."""
        return Walk(self.wid, list(self.steps), self.circular)


def revcomp(steps: list[Step]) -> list[Step]:
    """Reverse-complement a run of steps.

    Args:
        steps: Traversal to invert.

    Returns:
        The run traversed backwards with every strand flipped.
    """
    return [step.flipped() for step in reversed(steps)]


def split(steps: list[Step], pos: int) -> tuple[list[Step], list[Step]]:
    """Cut a traversal at a bin offset, splitting the straddling step if needed.

    Args:
        steps: Traversal to cut.
        pos: Offset in bins from the start of the traversal.

    Returns:
        The part before `pos` and the part from `pos` on.
    """
    left: list[Step] = []
    seen = 0
    for index, step in enumerate(steps):
        if seen + step.nbins <= pos:
            left.append(step)
            seen += step.nbins
            continue
        if seen == pos:
            return left, list(steps[index:])
        # NB: offsets are measured along the traversal, so a -1 step splits from its high end.
        cut = pos - seen
        if step.strand == 1:
            first = replace(step, hi=step.lo + cut)
            second = replace(step, lo=step.lo + cut)
        else:
            first = replace(step, lo=step.hi - cut)
            second = replace(step, hi=step.hi - cut)
        return left + [first], [second] + list(steps[index + 1 :])
    return left, []


def cut(
    steps: list[Step], lo: int, hi: int
) -> tuple[list[Step], list[Step], list[Step]]:
    """Split a traversal into the parts before, inside and after a bin range.

    Args:
        steps: Traversal to cut.
        lo: Start offset in bins, inclusive.
        hi: End offset in bins, exclusive.

    Returns:
        Prefix, the run in [lo, hi), and suffix.
    """
    prefix, rest = split(steps, lo)
    middle, suffix = split(rest, hi - lo)
    return prefix, middle, suffix


def cn_per_bin(
    walks: list[Walk], nbins: int, haplotypes: tuple[str, ...]
) -> np.ndarray:
    """Count how often each bin is traversed, per haplotype.

    Args:
        walks: Every walk of one genome.
        nbins: Size of the grid.
        haplotypes: Haplotype labels, indexing the first axis of the result.

    Returns:
        Array of shape (len(haplotypes), nbins), int32.
    """
    counts = np.zeros((len(haplotypes), nbins), dtype=np.int32)
    index = {hap: i for i, hap in enumerate(haplotypes)}
    for walk in walks:
        for step in walk.steps:
            counts[index[step.hap], step.lo : step.hi] += 1
    return counts


def phasing(hap1: str, hap2: str) -> str:
    """RCK Phasing label of an adjacency joining two haplotype-specific extremities."""
    return f"{hap1}{hap2}"


def canonical(
    left: tuple[int, str, str], right: tuple[int, str, str]
) -> tuple[tuple[int, str, str], tuple[int, str, str]]:
    """Order an extremity pair so the same adjacency always hashes the same way.

    Args:
        left: (bin, side, haplotype) of one end.
        right: (bin, side, haplotype) of the other end.

    Returns:
        The pair sorted on (bin, side, haplotype).
    """
    return (left, right) if left <= right else (right, left)


def is_reference(
    left: tuple[int, str, str], right: tuple[int, str, str], bin_chrom: np.ndarray
) -> bool:
    """Whether an extremity pair is a reference adjacency.

    Args:
        left: Canonically first (bin, side, haplotype).
        right: Canonically second (bin, side, haplotype).
        bin_chrom: Chromosome index per bin.

    Returns:
        True when the two extremities are consecutive bins of one chromosome on one
        haplotype, joined high-to-low.
    """
    (lbin, lside, lhap), (rbin, rside, rhap) = left, right
    return (
        lhap == rhap
        and bin_chrom[lbin] == bin_chrom[rbin]
        and lside == HIGH
        and rside == LOW
        and rbin == lbin + 1
    )


def walk_adjacencies(
    walk: Walk,
) -> list[tuple[tuple[int, str, str], tuple[int, str, str]]]:
    """Every consecutive extremity pair around a walk.

    Args:
        walk: Walk to read off.

    Returns:
        Canonically ordered extremity pairs, one per junction, with repeats kept so the
        caller can count multiplicities.
    """
    pairs = []
    steps = walk.steps
    if len(steps) < 2 and not walk.circular:
        return pairs
    stop = len(steps) if walk.circular else len(steps) - 1
    for index in range(stop):
        here = steps[index]
        there = steps[(index + 1) % len(steps)]
        tail_bin, tail_side = here.tail()
        head_bin, head_side = there.head()
        pairs.append(
            canonical((tail_bin, tail_side, here.hap), (head_bin, head_side, there.hap))
        )
    return pairs


def novel_multiset(walks: list[Walk], bin_chrom: np.ndarray) -> dict:
    """A genome's novel junctions with their multiplicities.

    Args:
        walks: Every walk of one genome.
        bin_chrom: Chromosome index per bin.

    Returns:
        Canonical extremity pair to multiplicity, reference joins excluded.
    """
    novel: dict = {}
    for walk in walks:
        for pair in walk_adjacencies(walk):
            if is_reference(*pair, bin_chrom):
                continue
            novel[pair] = novel.get(pair, 0) + 1
    return novel


def reference_per_junction(
    walks: list[Walk],
    nbins: int,
    haplotypes: tuple[str, ...],
    bin_chrom: np.ndarray,
) -> np.ndarray:
    """Multiplicity of every reference adjacency, per haplotype.

    Entry [h, b] is how often the genome traverses the reference junction between bin
    `b` and bin `b + 1` on haplotype `h`. A step spanning two or more bins traverses
    every junction inside it, and two consecutive steps that happen to be
    reference-contiguous contribute one more; both are counted, so the result is the
    reference continuation support an extremity's #REF column reports.

    Args:
        walks: Every walk of one genome.
        nbins: Size of the grid.
        haplotypes: Haplotype labels, indexing the first axis.
        bin_chrom: Chromosome index per bin.

    Returns:
        Array of shape (len(haplotypes), nbins), int32. The last column of each
        chromosome is meaningless and stays zero.
    """
    index = {hap: i for i, hap in enumerate(haplotypes)}
    counts = np.zeros((len(haplotypes), nbins), dtype=np.int32)
    for walk in walks:
        for step in walk.steps:
            if step.nbins >= 2:
                counts[index[step.hap], step.lo : step.hi - 1] += 1
        for pair in walk_adjacencies(walk):
            if is_reference(*pair, bin_chrom):
                counts[index[pair[0][2]], pair[0][0]] += 1
    return counts
