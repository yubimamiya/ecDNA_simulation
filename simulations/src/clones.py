"""L1: the clone phylogeny and the somatic events accumulated along its branches.

A clone genome is a multiset of linear walks, one per derivative chromosome copy, so
every event is an edit on a walk and the allele-specific copy-number profile and the
novel adjacencies are read back off the walks instead of being tracked. Two constraints
therefore hold for free rather than by repair: copy-number balance at every non-telomere
extremity, and irreversible LOH, because a locus at copy number zero has no step left for
any later event to duplicate.

Author: Runpeng Luo (2026-10-08)

Dependencies:
    python >= 3.10, numpy

Notes/References:
    Tree from MASCoTE's Evolution.RandomTree.buildRandom
    (third_party/MASCoTE/src/Evolution.py), a uniform labelled tree decoded from a random
    Prufer sequence and rooted at the normal clone.
    Event classes and their random within-branch order from MASCoTE's Mutation.mutate /
    Mutation.mutation (third_party/MASCoTE/src/Mutation.py): WGD, whole-chromosome loss,
    chromosome-arm gain or loss, and focal gain or loss with a Gaussian length. MASCoTE
    takes fixed clonal and subclonal event counts; the Poisson rate matrix here
    generalises that, and the balanced events (inversion, translocation, foldback) come
    from ecSimulator's SV set (third_party/ecSimulator/src/ecSim_sv_gen.py, conduct_EC_SV)
    because MASCoTE emits only tandem duplications and deletions.
    Extremity exclusivity is RCK's generalized infinite-sites constraint
    (Aganezov & Raphael, Genome Res 30:1274, 2020, doi:10.1101/gr.256701.119).
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np

from genome import (
    Step,
    Walk,
    cn_per_bin,
    cut,
    novel_multiset,
    reference_per_junction,
    revcomp,
    walk_adjacencies,
)
from io_utils import layer_rng

log = logging.getLogger(__name__)

NORMAL_CLONE = "normal"

# Events that remove sequence, that add it, and that only rearrange it.
LOSS_EVENTS = ("whole_chrom_loss", "arm_loss", "focal_loss")
GAIN_EVENTS = ("arm_gain", "focal_gain", "foldback")
BALANCED_EVENTS = ("inversion", "translocation")

# Copy-number change an event of each class makes over its own span, per affected
# haplotype. Balanced events rearrange without changing copy number.
EVENT_DELTA = {
    "whole_chrom_loss": -1,
    "arm_loss": -1,
    "focal_loss": -1,
    "arm_gain": +1,
    "focal_gain": +1,
    "foldback": +1,
    "inversion": 0,
    "translocation": 0,
    "wgd": +1,
}


@dataclass
class Event:
    """One somatic event, as applied to one clone's genome.

    Attributes:
        eid: Identifier, unique in the run.
        etype: Event class, a row of the rate matrix.
        clone: Clone whose branch carries the event.
        branch_class: "trunk", "internal" or "leaf".
        order: Position in the random order the branch's events were applied in.
        chrom: Chromosome index of the affected run's first step.
        start: Reference start coordinate of the affected run.
        end: Reference end coordinate of the affected run.
        hap: Haplotype the event acted on, or "." for whole-genome events.
        nbins: Size of the affected run in bins.
        delta_a: Copy-number change this event makes to haplotype A over its span.
        delta_b: Copy-number change this event makes to haplotype B.
    """

    eid: str
    etype: str
    clone: str
    branch_class: str
    order: int
    chrom: int
    start: int
    end: int
    hap: str
    nbins: int
    delta_a: int = 0
    delta_b: int = 0


@dataclass
class Clone:
    """One node of the phylogeny with its genome.

    Attributes:
        cid: Clone identifier.
        parent: Parent clone id, or None for the normal root.
        branch_length: Branch length into this clone.
        branch_class: Class of that branch, "" for the root.
        children: Child clone ids.
        walks: Derivative chromosomes.
        events: Events applied on the branch into this clone, in applied order.
    """

    cid: str
    parent: str | None
    branch_length: float = 0.0
    branch_class: str = ""
    children: list[str] = field(default_factory=list)
    walks: list[Walk] = field(default_factory=list)
    events: list[Event] = field(default_factory=list)


@dataclass
class CloneSet:
    """The phylogeny, its clone genomes and the events that produced them.

    Attributes:
        clones: Clone id to clone, insertion-ordered from the root.
        root: Root clone id.
        events: Every event in the run.
        cn: Clone id to an array of shape (2, nbins) of haplotype copy numbers.
        novel: Clone id to its novel adjacency multiset.
        reference: Clone id to an array of shape (2, nbins) of reference junction
            multiplicities, as reference_per_junction defines them.
    """

    clones: dict[str, Clone]
    root: str
    events: list[Event]
    cn: dict[str, np.ndarray]
    novel: dict[str, dict]
    reference: dict[str, dict]

    def tumor_ids(self) -> list[str]:
        """Clone ids other than the normal root, in tree order."""
        return [cid for cid in self.clones if cid != self.root]

    def descendants(self, cid: str) -> set[str]:
        """`cid` and every clone below it."""
        out = {cid}
        for child in self.clones[cid].children:
            out |= self.descendants(child)
        return out

    def depth(self, cid: str) -> int:
        """Number of edges from the root to `cid`."""
        steps = 0
        node = self.clones[cid]
        while node.parent is not None:
            steps += 1
            node = self.clones[node.parent]
        return steps

    def newick(self) -> str:
        """The tree in Newick, with branch lengths."""

        def render(cid: str) -> str:
            node = self.clones[cid]
            inner = (
                "(" + ",".join(render(child) for child in node.children) + ")"
                if node.children
                else ""
            )
            return f"{inner}{cid}:{node.branch_length:.6f}"

        return render(self.root) + ";"


def prufer_tree(num_clones: int, rng: np.random.Generator) -> dict[int, int | None]:
    """Decode a uniform labelled tree from a random Prufer sequence, rooted at 0.

    Args:
        num_clones: Number of nodes, including the normal root.
        rng: Source of randomness.

    Returns:
        Node index to parent index, with None for node 0.
    """
    if num_clones <= 1:
        return {0: None}
    if num_clones == 2:
        return {0: None, 1: 0}
    sequence = rng.integers(0, num_clones, size=num_clones - 2)
    degree = np.ones(num_clones, dtype=np.int64)
    for node in sequence:
        degree[node] += 1
    edges: list[tuple[int, int]] = []
    pointer = 0
    leaf = 0
    degree_work = degree.copy()
    for node in sequence:
        if pointer == 0:
            leaf = int(np.flatnonzero(degree_work == 1)[0])
        edges.append((leaf, int(node)))
        degree_work[leaf] -= 1
        degree_work[node] -= 1
        if degree_work[node] == 1 and node < leaf:
            leaf = int(node)
            pointer = 1
        else:
            pointer = 0
    rest = np.flatnonzero(degree_work == 1)
    edges.append((int(rest[0]), int(rest[1])))

    neighbours: dict[int, list[int]] = {i: [] for i in range(num_clones)}
    for left, right in edges:
        neighbours[left].append(right)
        neighbours[right].append(left)
    parent: dict[int, int | None] = {0: None}
    stack = [0]
    while stack:
        node = stack.pop()
        for other in neighbours[node]:
            if other not in parent:
                parent[other] = node
                stack.append(other)
    return parent


def _germline_walks(grid, haplotypes: tuple[str, ...]) -> list[Walk]:
    """One linear walk per chromosome per haplotype, the normal diploid genome."""
    walks = []
    for name, (first, last) in grid.chrom_bins.items():
        for hap in haplotypes:
            walks.append(Walk(f"{name}:{hap}", [Step(first, last, hap, 1)]))
    return walks


def _blocked(used: set[int], bins: list[int], span: int) -> bool:
    """Whether any locus, widened by `span` bins, is already taken."""
    return any(
        offset in used
        for locus in bins
        for offset in range(locus - span, locus + span + 1)
    )


def _take(used: set[int], bins: list[int], span: int) -> None:
    """Mark loci and their neighbourhoods as taken."""
    for locus in bins:
        used.update(range(locus - span, locus + span + 1))


def _new_loci(walk: Walk) -> list[int]:
    """Bin indices of every junction extremity of a walk."""
    out: list[int] = []
    for left, right in walk_adjacencies(walk):
        out.extend((left[0], right[0]))
    return out


def _pick_walk(walks: list[Walk], rng, min_bins: int = 1) -> int | None:
    """Index of a walk long enough to edit, weighted by its length."""
    lengths = np.array([walk.nbins for walk in walks], dtype=np.float64)
    lengths[lengths < min_bins] = 0.0
    total = lengths.sum()
    if total <= 0:
        return None
    return int(rng.choice(len(walks), p=lengths / total))


def _focal_span(block, bin_size: int, rng) -> int:
    """Focal event length in bins, Gaussian and truncated below."""
    size = rng.normal(float(block["focal_size_mean"]), float(block["focal_size_sd"]))
    size = max(size, float(block["focal_size_min"]))
    return max(1, int(round(size / bin_size)))


def _apply(etype, walks, block, bin_size, rng):
    """Attempt one event, returning the edited walks and the affected run, or None."""
    if etype == "wgd":
        extra = [
            Walk(f"{walk.wid}#d", list(walk.steps), walk.circular) for walk in walks
        ]
        return walks + extra, None

    if etype == "whole_chrom_loss":
        index = _pick_walk(walks, rng)
        if index is None:
            return None
        return walks[:index] + walks[index + 1 :], list(walks[index].steps)

    index = _pick_walk(walks, rng, min_bins=2)
    if index is None:
        return None
    walk = walks[index]
    length = walk.nbins

    if etype in ("arm_gain", "arm_loss"):
        half = length // 2
        lo, hi = (0, half) if rng.random() < 0.5 else (half, length)
    else:
        span = min(_focal_span(block, bin_size, rng), length - 1)
        lo = int(rng.integers(0, length - span))
        hi = lo + span
    if hi <= lo:
        return None

    prefix, middle, suffix = cut(walk.steps, lo, hi)
    if not middle:
        return None

    if etype in ("arm_loss", "focal_loss"):
        steps = prefix + suffix
    elif etype in ("arm_gain", "focal_gain"):
        steps = prefix + middle + middle + suffix
    elif etype == "foldback":
        steps = prefix + middle + revcomp(middle) + suffix
    elif etype == "inversion":
        steps = prefix + revcomp(middle) + suffix
    elif etype == "translocation":
        others = [i for i in range(len(walks)) if i != index]
        if not others:
            return None
        # NB: p_cross is realised by preferring a destination on the other haplotype,
        # which makes the junction's RCK Phasing AB or BA with no relabelling.
        cross = rng.random() < float(block["p_cross"])
        hap = middle[0].hap
        same = [i for i in others if walks[i].steps and walks[i].steps[0].hap == hap]
        other = [i for i in others if walks[i].steps and walks[i].steps[0].hap != hap]
        pool = other if cross and other else (same or others)
        target = int(rng.choice(pool))
        donor = Walk(walk.wid, prefix + suffix, walk.circular)
        host = walks[target]
        point = int(rng.integers(0, len(host.steps) + 1))
        moved = Walk(
            host.wid, host.steps[:point] + middle + host.steps[point:], host.circular
        )
        out = list(walks)
        out[index], out[target] = donor, moved
        return out, middle
    else:
        raise ValueError(f"unknown event type {etype}")

    out = list(walks)
    out[index] = Walk(walk.wid, steps, walk.circular)
    return out, middle


def _delta(etype: str, step, haplotype: str, haplotypes) -> int:
    """Copy-number change an event makes to one haplotype over its span.

    Args:
        etype: Event class.
        step: First affected step, or None for a whole-genome event.
        haplotype: Haplotype to report.
        haplotypes: Every haplotype label.

    Returns:
        The signed change, zero when this haplotype is untouched.
    """
    change = EVENT_DELTA.get(etype, 0)
    if change == 0:
        return 0
    if etype == "wgd":
        return change
    return change if step is not None and step.hap == haplotype else 0


def build_clones(cfg: dict, grid, rng: np.random.Generator | None = None) -> CloneSet:
    """Draw the phylogeny, apply its events, and read back CNPs and adjacencies.

    Args:
        cfg: Parsed config; reads the globals and the l1_clones block.
        grid: The L0 grid.
        rng: Source of randomness.

    Returns:
        The clone set with per-clone copy numbers and adjacency multisets.

    Raises:
        ValueError: the rate matrix names a branch class not in `branch_classes`.
    """
    rng = rng or layer_rng(cfg, "clones")
    block = cfg["l1_clones"]
    haplotypes = tuple(cfg["haplotypes"])
    bin_size = int(cfg["bin_size"])
    span = int(block["is_neighbour_bins"])
    enforce = bool(block["enforce_generalized_is"])
    max_copy = int(block["cna_max_copy"])
    attempts = int(block["max_event_attempts"])
    classes = list(block["branch_classes"])
    rates = block["event_rate_matrix"]
    for etype, row in rates.items():
        if len(row) != len(classes):
            raise ValueError(
                f"rate matrix row {etype} has {len(row)} of {len(classes)}"
            )
    if not block.get("loh_irreversible", True):
        log.warning(
            "loh_irreversible is false but the walk representation enforces it anyway"
        )

    num_clones = int(block["num_clones"])
    parents = prufer_tree(num_clones, rng)
    names = {0: NORMAL_CLONE, **{i: f"clone{i}" for i in range(1, num_clones)}}
    clones = {
        names[node]: Clone(
            cid=names[node],
            parent=None if parents[node] is None else names[parents[node]],
        )
        for node in sorted(parents)
    }
    for clone in clones.values():
        if clone.parent is not None:
            clones[clone.parent].children.append(clone.cid)

    edges = [cid for cid in clones if clones[cid].parent is not None]
    if edges:
        # NB: scaled to mean 1 so a rate-matrix entry reads as events per average branch.
        lengths = len(edges) * rng.dirichlet(
            [float(block["branch_length_dirichlet_alpha"])] * len(edges)
        )
        for cid, value in zip(edges, lengths, strict=True):
            clones[cid].branch_length = float(value)
    for cid in edges:
        node = clones[cid]
        if node.parent == NORMAL_CLONE:
            node.branch_class = "trunk"
        elif not node.children:
            node.branch_class = "leaf"
        else:
            node.branch_class = "internal"

    clones[NORMAL_CLONE].walks = _germline_walks(grid, haplotypes)
    used: set[int] = set()
    events: list[Event] = []
    counter = 0

    order = [NORMAL_CLONE]
    while order:
        cid = order.pop(0)
        node = clones[cid]
        order.extend(node.children)
        if node.parent is None:
            continue
        node.walks = [walk.copy() for walk in clones[node.parent].walks]
        column = classes.index(node.branch_class)
        plan: list[str] = []
        for etype, row in rates.items():
            count = rng.poisson(float(row[column]) * node.branch_length)
            plan.extend([etype] * int(count))
        rng.shuffle(plan)

        for position, etype in enumerate(plan):
            for _ in range(attempts):
                outcome = _apply(etype, node.walks, block, bin_size, rng)
                if outcome is None:
                    continue
                candidate, affected = outcome
                loci = (
                    [locus for walk in candidate for locus in _new_loci(walk)]
                    if enforce
                    else []
                )
                fresh = sorted(set(loci) - used) if enforce else []
                if enforce and _blocked(used, fresh, span):
                    continue
                if etype in GAIN_EVENTS or etype == "wgd":
                    counts = cn_per_bin(candidate, grid.nbins, haplotypes)
                    if counts.max(initial=0) > max_copy:
                        continue
                if enforce:
                    _take(used, fresh, span)
                node.walks = candidate
                counter += 1
                first = affected[0] if affected else None
                last = affected[-1] if affected else None
                events.append(
                    Event(
                        eid=f"ev{counter:05d}",
                        etype=etype,
                        clone=cid,
                        branch_class=node.branch_class,
                        order=position,
                        chrom=int(grid.bin_chrom[first.lo]) if first else -1,
                        start=int(grid.bin_start[first.lo]) if first else -1,
                        end=int(grid.bin_end[last.hi - 1]) if last else -1,
                        hap=first.hap if first else ".",
                        nbins=sum(step.nbins for step in affected) if affected else 0,
                        delta_a=_delta(etype, first, "A", haplotypes),
                        delta_b=_delta(etype, first, "B", haplotypes),
                    )
                )
                node.events.append(events[-1])
                break

        log.info(
            "clone %s (%s, t=%.3f): %d of %d events, %d walks",
            cid,
            node.branch_class,
            node.branch_length,
            len(node.events),
            len(plan),
            len(node.walks),
        )

    cn, novel, reference = {}, {}, {}
    for cid, node in clones.items():
        cn[cid] = cn_per_bin(node.walks, grid.nbins, haplotypes)
        novel[cid] = novel_multiset(node.walks, grid.bin_chrom)
        reference[cid] = reference_per_junction(
            node.walks, grid.nbins, haplotypes, grid.bin_chrom
        )
    log.info(
        "clones: %d events total, %d distinct novel adjacencies",
        len(events),
        len({key for table in novel.values() for key in table}),
    )
    return CloneSet(clones, NORMAL_CLONE, events, cn, novel, reference)
