"""L4: bin read counts, het-SNP allele counts, adjacency support and path support.

The point of emitting counts rather than reads is that a simulator which produces
(nucleotide mass per segment, spanning fragments per adjacency, support per path) can
drive CoRAL's copy-number estimator and its cycle-decomposition MILP without simulating
a single read, which turns a run from hours into seconds. Two emissions are offered for
bin counts: a point process that spends a fixed library budget, which is the default and
the realistic one, and the Gaussian CoRAL itself fits, for runs whose purpose is to drive
that estimator.

Author: Runpeng Luo (2026-10-08)

Dependencies:
    python >= 3.10, numpy, pandas

Notes/References:
    Sequence-edge and breakpoint-edge likelihoods are CoRAL's
    (third_party/CoRAL/coral/breakpoint/breakpoint_graph.py, compute_cn_lr):
    Normal(mean = var = theta * CN * len) per sequence edge and Poisson(theta * CN) per
    breakpoint edge, with theta the diploid coverage. Zhu et al. Genome Res 34:1344
    (2024), doi:10.1101/gr.279131.124.
    Het-SNP emission is HATCHet's: Poisson site depth and a beta-binomial B-allele count
    with a latent phase indicator. Zaccaria & Raphael, Nat Commun 11:4301 (2020),
    doi:10.1038/s41467-020-17967-y.
    The fixed-budget form is a multinomial point process whose Poisson rate is mixed over
    a Gamma, giving the negative binomial; the beta-binomial is the beta-mixed binomial.
    MacKay, Information Theory, Inference, and Learning Algorithms, Ch. 23 (Poisson,
    gamma, beta, Dirichlet) and Ch. 3 (beta-binomial predictive).
    Table columns are build_adjacency_graph/schema.py, so a simulated table is the same
    object a GRIDSS2 run produces.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Optional

import numpy as np
import pandas as pd
from scipy.special import ndtri

log = logging.getLogger(__name__)

# Quantile grid the read-length expectations are evaluated on. A grid rather than a
# Monte-Carlo sample so theta_bp and pi_phase are exact functions of the parameters.
_QUANTILES = 20_001


@dataclass
class SampleCounts:
    """Per-sample observations.

    Attributes:
        name: Sample name.
        sample_type: "tumor" or "normal".
        gamma: Expected depth per copy per base, derived from the library budget.
        reads: Reads per bin.
        depth: Mean depth per bin.
        snp_total: Total allele count per het site.
        snp_b: B-allele count per het site, under the observed phase orientation.
    """

    name: str
    sample_type: str
    gamma: float
    reads: np.ndarray
    depth: np.ndarray
    snp_total: np.ndarray
    snp_b: np.ndarray


@dataclass
class Counts:
    """Everything L4 emits.

    Attributes:
        samples: One SampleCounts per emitted sample, the matched normal first.
        rdr: Library-size normalised RDR per bin, tumor samples only, (nbins, ntumor).
        adjacency: Adjacency table in schema.ADJACENCY_COLUMNS order.
        extremity: Extremity table in schema.EXTREMITY_COLUMNS order.
        path: Path table in schema.PATH_COLUMNS order.
        adjacency_allele: Allele-split novel support per adjacency.
        adjacency_clone: Ground-truth clone origin per adjacency.
        theta_bp: Expected junction-spanning fragments per copy.
        pi_phase: Probability a spanning fragment is phase-informative.
        adjacency_allele_ends: Phased novel support per adjacency end, in the observed phase
            frame of each end's block (obs/adjacency_allele_ends.tsv).
    """

    samples: list[SampleCounts]
    rdr: np.ndarray
    adjacency: pd.DataFrame
    extremity: pd.DataFrame
    path: pd.DataFrame
    adjacency_allele: pd.DataFrame
    adjacency_clone: pd.DataFrame
    theta_bp: float
    pi_phase: float
    aid_of_key: dict = field(default_factory=dict)
    adjacency_allele_ends: Optional[pd.DataFrame] = None


def read_length_model(cfg: dict, rng: np.random.Generator | None = None) -> np.ndarray:
    """Read lengths as a deterministic quantile grid of the configured model.

    A grid, not a sample, so every expectation taken from it is an exact function of the
    parameters and two callers always agree.

    Args:
        cfg: Parsed config; reads the globals and the l4_counts block.
        rng: Unused; accepted so callers can pass their generator.

    Returns:
        Equally spaced quantiles of the read-length distribution.
    """
    del rng
    block = cfg["l4_counts"]
    if str(cfg["read_type"]) == "short":
        # NB: for paired-end data the fragment, not the read, is what spans a junction.
        return np.full(_QUANTILES, float(block["short_fragment_mean"]))
    mean = float(block["read_length_mean"])
    n50 = max(float(block["read_length_n50"]), mean * 1.000001)
    # NB: for a lognormal, mean = exp(mu + s^2/2) and the length-weighted median N50
    # is exp(mu + s^2), so N50/mean pins s.
    sigma = float(np.sqrt(2.0 * np.log(n50 / mean)))
    mu = float(np.log(mean) - 0.5 * sigma**2)
    probability = (np.arange(_QUANTILES) + 0.5) / _QUANTILES
    return np.exp(mu + sigma * ndtri(probability))


def expected_overhang(lengths: np.ndarray, span: float) -> float:
    """E[(L - span)_+], the fragment length left over after covering `span`."""
    return float(np.maximum(lengths - span, 0.0).mean())


def _negbinomial(mean: np.ndarray, phi: float, rng) -> np.ndarray:
    """Gamma-Poisson draws with Var = mean * (1 + phi * mean)."""
    if phi <= 0:
        return rng.poisson(mean)
    # NB: numpy's (n, p) parameterisation gives Var = mean / p, so p = 1/(1+phi*mean).
    prob = 1.0 / (1.0 + phi * np.maximum(mean, 0.0))
    return rng.negative_binomial(1.0 / phi, prob)


def _coverage_bias(block, sample, rng) -> np.ndarray:
    """A spatially correlated multiplicative coverage bias, one value per bin.

    Real coverage bias is a smooth wave in GC content, replication timing and
    mappability, with a correlation length of tens to hundreds of kb. That matters more
    than its marginal size: an i.i.d. per-bin bias shrinks as 1/sqrt(n) when bins are
    aggregated and so is invisible at the scale anyone plots or segments at, while a
    correlated one survives. The field is white noise smoothed with a Gaussian kernel and
    renormalised so the marginal sd is `sigma` whatever the correlation length.

    Args:
        block: The l4_counts config block.
        sample: The L3 sample, for the grid size.
        rng: Source of randomness.

    Returns:
        Positive multipliers, one per bin, with median near 1.
    """
    size = sample.cn.shape[1]
    sigma = float(block["sigma"])
    length = float(block.get("bias_correlation_length", 0) or 0)
    noise = rng.standard_normal(size)
    if length > 0:
        width = max(length / float(block.get("_bin_size", 1000)), 1.0)
        radius = int(np.ceil(3 * width))
        offsets = np.arange(-radius, radius + 1)
        kernel = np.exp(-0.5 * (offsets / width) ** 2)
        kernel /= np.sqrt((kernel**2).sum())
        # NB: unit-L2 kernel keeps the marginal sd at 1 through the convolution.
        noise = np.convolve(noise, kernel, mode="same")
    return np.exp(sigma * noise)


def _bin_reads(cfg, sample, lengths, rng) -> tuple[float, np.ndarray]:
    """Reads per bin for one sample, and the gamma the budget implies."""
    block = dict(cfg["l4_counts"], _bin_size=cfg["bin_size"])
    bin_size = float(cfg["bin_size"])
    total_cn = sample.total_cn
    mass = total_cn * bin_size
    budget = float(
        block["normal_library_size"] or block["library_size"]
        if sample.sample_type == "normal"
        else block["library_size"]
    )
    mean_length = float(lengths.mean())
    gamma = budget * mean_length / max(mass.sum(), 1.0)

    bias = _coverage_bias(block, sample, rng)
    weight = bias * mass
    total_weight = weight.sum()
    if total_weight <= 0:
        return gamma, np.zeros(mass.size, dtype=np.int64)
    weight = weight / total_weight

    if str(block["depth_model"]) == "normal":
        expected = gamma * mass / mean_length
        reads = rng.normal(expected, np.sqrt(np.maximum(expected, 0.0)))
        reads = np.maximum(np.rint(reads), 0).astype(np.int64)
    else:
        reads = _negbinomial(budget * weight, float(block["nb_dispersion"]), rng)
    if bool(block["renormalise_to_budget"]) and reads.sum() > 0:
        reads = np.rint(reads * budget / reads.sum()).astype(np.int64)
    return gamma, reads


def _snp_counts(cfg, grid, sample, depth, rng) -> tuple[np.ndarray, np.ndarray]:
    """Het-site total and B-allele counts under the latent phase orientation."""
    tau = float(cfg["l4_counts"]["bb_precision"])
    beta = sample.baf[grid.snp_bin]
    beta = np.where(np.isfinite(beta), beta, 0.0)
    # NB: xi is latent, so the reported B count is the A-haplotype count where xi = -1.
    probability = np.where(grid.snp_xi > 0, beta, 1.0 - beta)
    probability = np.clip(probability, 1e-6, 1 - 1e-6)
    total = rng.poisson(np.maximum(depth[grid.snp_bin], 0.0))
    fraction = rng.beta(probability * tau, (1.0 - probability) * tau)
    return total, rng.binomial(total, fraction)


def _extremity_id(grid, bin_id: int, side: str) -> tuple[str, int, int, int]:
    """(EID, #CHR index, START, END) of an extremity, as a 1 bp window."""
    if side == "+":
        position = int(grid.bin_end[bin_id]) - 1
    else:
        position = int(grid.bin_start[bin_id])
    chrom = grid.chroms[grid.bin_chrom[bin_id]]
    return (
        f"{chrom}:{position}{side}",
        int(grid.bin_chrom[bin_id]),
        position,
        position + 1,
    )


def _collapse(novel: dict) -> dict:
    """Drop haplotype labels, keeping the per-phasing breakdown a caller cannot see."""
    out: dict = {}
    for (left, right), value in novel.items():
        key = (left[0], left[1], right[0], right[1])
        entry = out.setdefault(key, {"total": 0.0, "phase": {}})
        entry["total"] += value
        label = (left[2], right[2])
        entry["phase"][label] = entry["phase"].get(label, 0.0) + value
    return out


def build_counts(cfg: dict, grid, clone_set, species, mixture, rng=None) -> Counts:
    """Emit every observation table.

    Args:
        cfg: Parsed config; reads the globals and the l4_counts block.
        grid: The L0 grid.
        clone_set: The L1 clone set, for the ground-truth clone origin of each adjacency.
        species: The L2 species, for the ecDNA attribution of each adjacency.
        mixture: The L3 mixture.
        rng: Source of randomness.

    Returns:
        The emitted counts and tables.
    """
    rng = rng or np.random.default_rng(cfg["random_seed"] + 4)
    block = cfg["l4_counts"]
    lengths = read_length_model(cfg, rng)
    anchor = float(block["min_anchor"])
    frag_rate = float(block["gamma_frag"])

    theta_bp = block["theta_bp"]
    theta_bp = (
        float(theta_bp)
        if theta_bp is not None
        else frag_rate * expected_overhang(lengths, 2 * anchor)
    )

    pi_phase = block["pi_phase"]
    if pi_phase is None:
        density = grid.nsnps / max(float(grid.nbins * cfg["bin_size"]), 1.0)
        pi_phase = float(
            1.0 - np.exp(-density * expected_overhang(lengths, 2 * anchor))
        )
    pi_phase = float(np.clip(pi_phase, 0.0, 1.0))
    log.info("counts: theta_bp %.4f, pi_phase %.4f", theta_bp, pi_phase)

    samples: list[SampleCounts] = []
    for sample in mixture.samples:
        gamma, reads = _bin_reads(cfg, sample, lengths, rng)
        depth = reads * float(lengths.mean()) / float(cfg["bin_size"])
        total, bcount = _snp_counts(cfg, grid, sample, depth, rng)
        samples.append(
            SampleCounts(
                sample.name, sample.sample_type, gamma, reads, depth, total, bcount
            )
        )
        log.info(
            "counts: %s gamma %.3f, %.3g reads, mean depth %.2f, mean site depth %.2f",
            sample.name,
            gamma,
            float(reads.sum()),
            float(depth.mean()),
            float(total.mean()),
        )

    normal = next(item for item in samples if item.sample_type == "normal")
    normal_share = normal.reads / max(normal.reads.sum(), 1)
    tumors = [item for item in samples if item.sample_type == "tumor"]
    rdr = np.zeros((grid.nbins, len(tumors)), dtype=np.float32)
    for index, item in enumerate(tumors):
        share = item.reads / max(item.reads.sum(), 1)
        rdr[:, index] = np.divide(
            share,
            normal_share,
            out=np.full(share.shape, np.nan),
            where=normal_share > 0,
        )

    primary = mixture.tumor_samples()[0]
    collapsed = _collapse(primary.novel)
    adjacency, extremity, allele, aid_of_key = _adjacency_tables(
        cfg, grid, primary, collapsed, theta_bp, pi_phase, rng
    )
    path = _path_table(cfg, grid, primary, frag_rate, anchor, lengths, rng)
    clone_table = _clone_table(grid, clone_set, collapsed, aid_of_key, mixture, species)
    # NB: a separate generator, so every table above is the same as without the per-end table.
    ends = _allele_end_table(cfg, grid, adjacency, allele, collapsed, aid_of_key,
                             np.random.default_rng(cfg["random_seed"] + 41))
    log.info(
        "counts: %d novel adjacencies, %d extremities, %d paths",
        len(adjacency),
        len(extremity),
        len(path),
    )
    return Counts(
        samples=samples,
        rdr=rdr,
        adjacency=adjacency,
        extremity=extremity,
        path=path,
        adjacency_allele=allele,
        adjacency_allele_ends=ends,
        adjacency_clone=clone_table,
        theta_bp=theta_bp,
        pi_phase=pi_phase,
        aid_of_key=aid_of_key,
    )


def _block_signs(cfg, grid) -> dict:
    """Observed phase orientation per phase block, keyed (chromosome index, block index on the
    phase_block_length grid): the majority xi of the block's het sites (switch errors are rare)."""
    length = max(int(cfg["l0_grid"]["phase_block_length"]), int(cfg["bin_size"]))
    raw = grid.bin_start[grid.snp_bin] // length
    chrom = grid.bin_chrom[grid.snp_bin]
    signs: dict = {}
    for c, r, xi in zip(chrom.tolist(), raw.tolist(), grid.snp_xi.tolist()):
        signs[(c, r)] = signs.get((c, r), 0) + int(xi)
    return {key: (1 if total >= 0 else -1) for key, total in signs.items()}, length


def _allele_end_table(cfg, grid, adjacency, allele, collapsed, aid_of_key, rng) -> pd.DataFrame:
    """Phased junction reads per junction end, in the observed phase frame of that end's block.

    The read model of ``_adjacency_tables``: an informative read reports the haplotype of the het
    site it covers at one end. A read of haplotype h came from end 1 for a phasing (h, x), from
    end 2 for (x, h), and from either end, equally, for (h, h). Each phased read of
    ``adjacency_allele`` is assigned to an end with these weights, and its haplotype is reported
    in the observed frame of the phase block holding that end (swapped where the block's
    orientation is -1), as a haplotagger working per phase block would report it. Reads at an end
    whose block has no het site cannot be tagged and are not counted."""
    haplotypes = tuple(cfg["haplotypes"])
    signs, length = _block_signs(cfg, grid)
    key_of = {aid: key for key, aid in aid_of_key.items()}
    split = allele.set_index("AID")
    rows = []
    for record in adjacency.to_dict("records"):
        aid = record["AID"]
        bin1, side1, bin2, side2 = key_of[aid]
        phase = collapsed[key_of[aid]]["phase"]
        counts = {(end, hap): 0 for end in (1, 2) for hap in haplotypes}
        for index, hap in enumerate(haplotypes):
            n = int(split.at[aid, "#NOV_" + hap])
            w1 = sum((1.0 if r != hap else 0.5) * v for (l, r), v in phase.items() if l == hap)
            w2 = sum((1.0 if l != hap else 0.5) * v for (l, r), v in phase.items() if r == hap)
            if n == 0 or w1 + w2 <= 0:
                continue
            on1 = int(rng.binomial(n, w1 / (w1 + w2)))
            counts[(1, hap)] += on1
            counts[(2, hap)] += n - on1
        row = {"AID": aid}
        for end, bin_id in ((1, bin1), (2, bin2)):
            block_key = (int(grid.bin_chrom[bin_id]), int(grid.bin_start[bin_id]) // length)
            sign = signs.get(block_key)
            a, b = counts[(end, haplotypes[0])], counts[(end, haplotypes[1])]
            if sign is None:
                a = b = 0
            elif sign < 0:
                a, b = b, a
            row["EID-{e}".format(e=end)] = record["EID-{e}".format(e=end)]
            row["#NOV_A-{e}".format(e=end)] = a
            row["#NOV_B-{e}".format(e=end)] = b
        rows.append(row)
    return pd.DataFrame(rows, columns=["AID", "EID-1", "#NOV_A-1", "#NOV_B-1", "EID-2", "#NOV_A-2", "#NOV_B-2"])


def _adjacency_tables(cfg, grid, sample, collapsed, theta_bp, pi_phase, rng):
    """The adjacency, extremity and allele-sidecar tables for one sample."""
    haplotypes = tuple(cfg["haplotypes"])
    keys = sorted(collapsed)
    novel_counts = rng.poisson(
        [theta_bp * collapsed[key]["total"] for key in keys]
    ).astype(np.int64)

    rows, allele_rows = [], []
    aid_of_key: dict = {}
    incident: dict = {}
    for index, key in enumerate(keys):
        bin1, side1, bin2, side2 = key
        aid = f"sim{index + 1:05d}"
        aid_of_key[key] = aid
        eid1, chrom1, start1, end1 = _extremity_id(grid, bin1, side1)
        eid2, chrom2, start2, end2 = _extremity_id(grid, bin2, side2)
        rows.append(
            {
                "AID": aid,
                "EID-1": eid1,
                "#CHR-1": grid.chroms[chrom1],
                "START-1": start1,
                "END-1": end1,
                "ORIENT-1": side1,
                "EID-2": eid2,
                "#CHR-2": grid.chroms[chrom2],
                "START-2": start2,
                "END-2": end2,
                "ORIENT-2": side2,
                "#NOV": int(novel_counts[index]),
            }
        )
        incident.setdefault((bin1, side1), []).append(index)
        incident.setdefault((bin2, side2), []).append(index)

        phase = collapsed[key]["phase"]
        total = sum(phase.values())
        share = {hap: 0.0 for hap in haplotypes}
        for (left, right), value in phase.items():
            # NB: an informative fragment reports the haplotype of the SNP it covers, so a
            # crossing junction reports either end's haplotype with equal probability.
            if left == right:
                share[left] += value
            else:
                share[left] += 0.5 * value
                share[right] += 0.5 * value
        weights = (
            [pi_phase * share[hap] / total for hap in haplotypes]
            if total
            else [0.0] * len(haplotypes)
        )
        weights.append(max(1.0 - sum(weights), 0.0))
        split = rng.multinomial(int(novel_counts[index]), weights)
        allele_rows.append(
            {
                "AID": aid,
                "#NOV_A": int(split[0]),
                "#NOV_B": int(split[1]),
                "#NOV_U": int(split[-1]),
            }
        )

    ext_rows = []
    for (bin_id, side), members in sorted(incident.items()):
        junction = bin_id if side == "+" else bin_id - 1
        reference = (
            float(sample.ref[:, junction].sum())
            if 0 <= junction < sample.ref.shape[1]
            else 0.0
        )
        ref_count = int(rng.poisson(theta_bp * reference))
        nov_count = int(sum(novel_counts[i] for i in members))
        eid, chrom, start, end = _extremity_id(grid, bin_id, side)
        denominator = ref_count + nov_count
        ext_rows.append(
            {
                "EID": eid,
                "#CHR": grid.chroms[chrom],
                "START": start,
                "END": end,
                "POS0": start,
                "#REF": ref_count,
                "#NOV": nov_count,
                "VAF": (nov_count / denominator) if denominator else np.nan,
            }
        )

    adjacency = pd.DataFrame(rows)
    extremity = pd.DataFrame(ext_rows)
    allele = pd.DataFrame(allele_rows)
    if not bool(cfg["l4_counts"]["emit_unphased_counts"]) and not allele.empty:
        allele = allele.drop(columns=["#NOV_U"])
    return adjacency, extremity, allele, aid_of_key


def _path_table(cfg, grid, sample, frag_rate, anchor, lengths, rng):
    """The path table: fragments traversing a whole run of adjacencies."""
    bin_size = float(cfg["bin_size"])
    rows = []
    for index, (key, weight) in enumerate(sorted(sample.paths.items())):
        interior = sum((hi - lo) for lo, hi, _, _ in key[1:-1]) * bin_size
        rate = frag_rate * expected_overhang(lengths, interior + 2 * anchor)
        count = int(rng.poisson(rate * weight))
        steps = []
        for lo, hi, _, strand in key:
            first, second = ("-", "+") if strand == 1 else ("+", "-")
            low_eid, _, _, _ = _extremity_id(grid, lo, "-")
            high_eid, _, _, _ = _extremity_id(grid, hi - 1, "+")
            order = (low_eid, high_eid) if strand == 1 else (high_eid, low_eid)
            steps.append(f"{order[0]}@{first}")
            steps.append(f"{order[1]}@{second}")
        rows.append(
            {
                "PID": f"path{index + 1:05d}",
                "PATH": ",".join(steps),
                "NSTEP": len(steps),
                "#NOV": count,
            }
        )
    return pd.DataFrame(rows, columns=["PID", "PATH", "NSTEP", "#NOV"])


def _clone_table(grid, clone_set, collapsed, aid_of_key, mixture, species):
    """Ground-truth clone origin of every observed adjacency."""
    carriers: dict = {}
    for cid, table in clone_set.novel.items():
        for left, right in table:
            key = (left[0], left[1], right[0], right[1])
            carriers.setdefault(key, set()).add(cid)
    from genome import novel_multiset

    owners: dict = {}
    for item in species:
        for left, right in novel_multiset([item.walk], grid.bin_chrom):
            key = (left[0], left[1], right[0], right[1])
            owners.setdefault(key, set()).add(item.sid)
    rows = []
    for key, aid in aid_of_key.items():
        clones = sorted(carriers.get(key, set()), key=clone_set.depth)
        origin = clones[0] if clones else "ecdna"
        phases = collapsed[key]["phase"]
        label = max(phases, key=phases.get)
        is_ecdna = not clones
        rows.append(
            {
                "AID": aid,
                "ORIGIN_CLONE": origin,
                "SHARED_CLONES": ",".join(clones) if clones else ".",
                "N_CLONES": len(clones),
                "PHASING": f"{label[0]}{label[1]}",
                "IS_ECDNA": is_ecdna,
                "SPECIES": ",".join(sorted(owners.get(key, set()))) or ".",
            }
        )
    return pd.DataFrame(
        rows,
        columns=[
            "AID",
            "ORIGIN_CLONE",
            "SHARED_CLONES",
            "N_CLONES",
            "PHASING",
            "IS_ECDNA",
            "SPECIES",
        ],
    )
