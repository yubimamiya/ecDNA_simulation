"""L2b: the common refinement of every clone-CNA and ecDNA breakpoint boundary.

All clone CNAs and all ecDNA breakpoints are placed on one grid, so "ecDNA overlaps a
CNA" and "ecDNA overlaps another ecDNA" need no special handling: every walk indexes the
same bins and overlap falls out of shared indices. This layer only records where the
boundaries are. The segmentation is truth, never input: observations are emitted on the
bins, so a segmenter stays a thing under test.

Author: Runpeng Luo (2026-10-08)

Dependencies:
    python >= 3.10, numpy

Notes/References:
    The segment-versus-fragment distinction is RCK's
    (third_party/RCK/docs/Segments.md, "Segments vs fragments"): input copy numbers live
    on large fragments, which are then refined into smaller segments so that every novel
    adjacency involves a segment extremity. `rck-scnt-process refine` is the inverse
    operation, merging consecutive entries with equal copy numbers.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np

log = logging.getLogger(__name__)


@dataclass
class Segmentation:
    """The common refinement.

    Attributes:
        seg_of_bin: Segment index per bin.
        seg_first: First bin of each segment.
        seg_last: One past the last bin of each segment.
    """

    seg_of_bin: np.ndarray
    seg_first: np.ndarray
    seg_last: np.ndarray

    @property
    def nseg(self) -> int:
        """Number of segments."""
        return int(self.seg_first.size)

    def lengths(self, bin_start: np.ndarray, bin_end: np.ndarray) -> np.ndarray:
        """Segment lengths in bp.

        Args:
            bin_start: Bin start coordinates.
            bin_end: Bin end coordinates.

        Returns:
            Length of each segment, float64.
        """
        return (bin_end[self.seg_last - 1] - bin_start[self.seg_first]).astype(
            np.float64
        )


def build_segments(cfg: dict, grid, clone_set, species) -> Segmentation:
    """Cut the grid at the union of every event boundary.

    Args:
        cfg: Parsed config; reads the l2b_segments block.
        grid: The L0 grid.
        clone_set: The L1 clone set, for clone CN change points.
        species: The L2 species, for ecDNA step boundaries.

    Returns:
        The refined segmentation.
    """
    nbins = grid.nbins
    cuts = np.zeros(nbins, dtype=bool)

    # NB: a region boundary is always a cut; bins of different regions are not contiguous.
    cuts[0] = True
    cuts[1:] |= grid.bin_region[1:] != grid.bin_region[:-1]

    for array in clone_set.cn.values():
        cuts[1:] |= np.any(array[:, 1:] != array[:, :-1], axis=0)

    for item in species:
        for step in item.walk.steps:
            cuts[step.lo] = True
            if step.hi < nbins:
                cuts[step.hi] = True

    minimum = max(1, int(cfg["l2b_segments"]["min_segment_bins"]))
    if minimum > 1:
        boundaries = np.flatnonzero(cuts)
        starts = list(boundaries)
        kept = [starts[0]]
        for start in starts[1:]:
            is_region_start = (
                start == 0 or grid.bin_region[start] != grid.bin_region[start - 1]
            )
            if is_region_start or start - kept[-1] >= minimum:
                kept.append(start)
        cuts[:] = False
        cuts[np.asarray(kept)] = True

    seg_of_bin = np.cumsum(cuts, dtype=np.int32) - 1
    seg_first = np.flatnonzero(cuts).astype(np.int64)
    seg_last = np.append(seg_first[1:], nbins)
    log.info(
        "segments: %d segments, median %d bins, min %d, max %d",
        seg_first.size,
        int(np.median(seg_last - seg_first)),
        int((seg_last - seg_first).min()),
        int((seg_last - seg_first).max()),
    )
    return Segmentation(seg_of_bin, seg_first, seg_last)
