"""Run-time assertions on the generated truth.

These are cheap and they catch most bugs, so they run on every simulation rather than
only in tests. Several of the design's invariants hold by construction in the walk
representation and are asserted here anyway, because "by construction" is a claim about
the code and this is what checks it.

Author: Runpeng Luo (2026-10-08)

Dependencies:
    python >= 3.10, numpy

Notes/References:
    The invariant list is simulator_design.md Part B.5. Node copy-number balance is the
    hard constraint CoRAL imposes during estimation
    (third_party/CoRAL/coral/breakpoint/breakpoint_graph.py), extremity exclusivity is
    RCK's generalized infinite-sites assumption, and irreversible LOH is the standard
    restriction that a lost haplotype is never regained.
"""

from __future__ import annotations

import logging

import numpy as np

from emit_counts import expected_overhang, read_length_model
from genome import novel_multiset

log = logging.getLogger(__name__)


def check_node_balance(cfg, grid, clone_set) -> list[str]:
    """Check that no extremity carries more adjacency copies than the locus has.

    Args:
        cfg: Parsed config.
        grid: The L0 grid.
        clone_set: The L1 clone set.

    Returns:
        One message per violation, empty when the invariant holds.
    """
    haplotypes = tuple(cfg["haplotypes"])
    index = {hap: position for position, hap in enumerate(haplotypes)}
    problems = []
    for cid, cn in clone_set.cn.items():
        degree = np.zeros_like(cn, dtype=np.int64)
        reference = clone_set.reference[cid]
        for (left, right), value in clone_set.novel[cid].items():
            for bin_id, _, hap in (left, right):
                degree[index[hap], bin_id] += value
        # NB: reference continuation on both sides of a bin, plus novel junctions at it.
        support = np.zeros_like(degree)
        support[:, :-1] += reference[:, :-1]
        support[:, 1:] += reference[:, :-1]
        support += degree
        excess = support - 2 * cn
        bad = int((excess > 0).sum())
        if bad:
            problems.append(f"{cid}: {bad} extremities with adjacency copies above CN")
    return problems


def check_infinite_sites(grid, clone_set, species, span: int) -> list[str]:
    """Check extremity exclusivity across every clone and every species.

    Args:
        grid: The L0 grid, for the chromosome index each bin belongs to.
        clone_set: The L1 clone set.
        species: The L2 species.
        span: Neighbour bins an extremity also blocks.

    Returns:
        Up to five messages, one per violation.
    """
    owners: dict[int, set] = {}
    problems = []
    for cid, table in clone_set.novel.items():
        for left, right in table:
            for bin_id, _, _ in (left, right):
                owners.setdefault(bin_id, set()).add(("clone", cid))
    for item in species:
        for left, right in novel_multiset([item.walk], grid.bin_chrom):
            for bin_id, _, _ in (left, right):
                owners.setdefault(bin_id, set()).add(("ecdna", item.sid))
    taken = sorted(owners)
    for position, bin_id in enumerate(taken[1:], start=1):
        previous = taken[position - 1]
        if bin_id - previous <= span and owners[bin_id] != owners[previous]:
            problems.append(
                f"extremity loci {previous} and {bin_id} are within {span} bins "
                f"and belong to different events"
            )
    return problems[:5]


def check_loh_irreversible(clone_set) -> list[str]:
    """Check that a haplotype lost in a parent stays lost in every child.

    Args:
        clone_set: The L1 clone set.

    Returns:
        One message per violation.
    """
    problems = []
    for cid, clone in clone_set.clones.items():
        if clone.parent is None:
            continue
        parent = clone_set.cn[clone.parent]
        child = clone_set.cn[cid]
        regained = int(((parent == 0) & (child > 0)).sum())
        if regained:
            problems.append(
                f"{cid}: {regained} bins regain a haplotype lost in {clone.parent}"
            )
    return problems


def check_path_support(cfg, mixture, counts) -> list[str]:
    """Check that one instance of a path is never expected more often than a junction.

    The comparison is per path instance, not per path shape, and that distinction is not
    pedantic. A path's shape multiplicity can exceed the multiplicity of a junction it
    uses: when a foldback puts a window and its own reverse complement both into the
    walk, the two overlapping windows are observationally identical, so they share one
    canonical key, yet they share a junction. Summed over instances a path shape can
    therefore be expected slightly more often than its rarest junction. What must hold,
    and what is checked, is that a single instance is expected no more often, because
    only fragments longer than the path's span plus both anchors contribute.

    Args:
        cfg: Parsed config; reads the l4_counts block.
        mixture: The L3 mixture.
        counts: The L4 counts, for theta_bp.

    Returns:
        Up to five messages, one per violation.
    """
    block = cfg["l4_counts"]
    bin_size = float(cfg["bin_size"])
    anchor = float(block["min_anchor"])
    frag_rate = float(block["gamma_frag"])
    lengths = read_length_model(cfg, np.random.default_rng(0))

    problems = []
    for sample in mixture.tumor_samples():
        for key in sample.paths:
            interior = sum(hi - lo for lo, hi, _, _ in key[1:-1]) * bin_size
            rate = frag_rate * expected_overhang(lengths, interior + 2 * anchor)
            if rate > counts.theta_bp * (1 + 1e-9):
                problems.append(
                    f"{sample.name}: a path spanning {interior:.0f} bp has rate "
                    f"{rate:.5f}, above the single-junction rate {counts.theta_bp:.5f}"
                )
    return problems[:5]


def check_mass(cfg, mixture, counts) -> list[str]:
    """Check that realised nucleotide mass matches gamma times the mixture content.

    Args:
        cfg: Parsed config.
        mixture: The L3 mixture.
        counts: The L4 counts.

    Returns:
        One message per sample whose mass is off by more than 2 percent.
    """
    bin_size = float(cfg["bin_size"])
    problems = []
    for sample, emitted in zip(mixture.samples, counts.samples, strict=True):
        content = float(sample.total_cn.sum()) * bin_size
        expected = emitted.gamma * content
        realised = float(emitted.depth.sum()) * bin_size
        if expected <= 0:
            continue
        error = abs(realised - expected) / expected
        if error > 0.02:
            problems.append(
                f"{emitted.name}: nucleotide mass off by {100 * error:.2f} percent"
            )
    return problems


def run_checks(
    cfg, grid, clone_set, species, mixture, counts, strict: bool = False
) -> list[str]:
    """Run every assertion and report.

    Args:
        cfg: Parsed config.
        grid: The L0 grid.
        clone_set: The L1 clone set.
        species: The L2 species.
        mixture: The L3 mixture.
        counts: The L4 counts.
        strict: Raise instead of warning when something fails.

    Returns:
        Every problem message, empty when all checks pass.

    Raises:
        AssertionError: strict is set and at least one check failed.
    """
    span = int(cfg["l1_clones"]["is_neighbour_bins"])
    problems: list[str] = []
    problems += check_node_balance(cfg, grid, clone_set)
    problems += check_loh_irreversible(clone_set)
    problems += check_infinite_sites(grid, clone_set, species, span)
    problems += check_path_support(cfg, mixture, counts)
    problems += check_mass(cfg, mixture, counts)
    if problems:
        for message in problems:
            log.warning("check failed: %s", message)
        if strict:
            raise AssertionError(f"{len(problems)} checks failed")
    else:
        log.info("checks: balance, LOH, infinite sites, path support and mass all pass")
    return problems
