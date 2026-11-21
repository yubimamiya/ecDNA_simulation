"""L3: clone and ecDNA proportions, and the mixture multiplicity M(x).

Everything a sample observes is `m_G` composed with a mixture and then an emission, so
this layer is where the cell-level truth becomes a bulk quantity. It also applies the
genome-length correction: `u` is a fraction of cells, but reads come from genomes, and a
clone with a doubled genome contributes twice the reads at the same cell fraction.
Without that correction a fixed read budget misattributes depth whenever clone ploidies
differ, which is the one thing neither AmpliconArchitect nor CoRAL models.

Author: Runpeng Luo (2026-10-08)

Dependencies:
    python >= 3.10, numpy

Notes/References:
    The length correction v_k = u_k L_k / sum u L' is MASCoTE's
    (third_party/MASCoTE/src/MixBAMs.py, computeLengths and computeMixing), introduced
    with HATCHet in Zaccaria & Raphael, Nat Commun 11:4301 (2020),
    doi:10.1038/s41467-020-17967-y.
    Per-cell ecDNA counts are over-dispersed because ecDNA segregates randomly at
    mitosis: Lange et al. Nat Genet 54:1527 (2022), doi:10.1038/s41588-022-01177-x.
    Multi-junction paths are RCK's molecule adjacency groups
    (third_party/RCK/docs/AdjacencyGroups.md, third_party/RCK/rck/utils/adj/long_reads.py,
    infer_labeling_constraints): the novel adjacencies one long read spans must all be
    realised in a single clone.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np

from genome import cn_per_bin, is_reference, novel_multiset, reference_per_junction
from io_utils import layer_rng

log = logging.getLogger(__name__)


@dataclass
class Sample:
    """One emitted sample: its composition and its mixture multiplicities.

    Attributes:
        name: Sample name.
        sample_type: "tumor" or "normal".
        u: Clone id to cell fraction.
        v: Clone id to read fraction after the length correction.
        cn: Array (2, nbins) of mixture haplotype copy number.
        ref: Array (2, nbins) of mixture reference junction multiplicity.
        novel: Canonical extremity pair to mixture multiplicity.
        paths: Canonical path to mixture multiplicity.
        burden: Species id to phi_s, the mean copies of that species per cell of this
            sample. This is the only ecDNA quantity bulk depth constrains.
    """

    name: str
    sample_type: str
    u: dict[str, float]
    v: dict[str, float]
    cn: np.ndarray
    ref: np.ndarray
    novel: dict = field(default_factory=dict)
    paths: dict = field(default_factory=dict)
    burden: dict = field(default_factory=dict)

    @property
    def total_cn(self) -> np.ndarray:
        """Mixture total copy number per bin."""
        return self.cn.sum(axis=0)

    @property
    def baf(self) -> np.ndarray:
        """Mixture B-allele fraction in copy-number space, NaN where total CN is zero."""
        total = self.total_cn
        return np.divide(
            self.cn[1], total, out=np.full(total.shape, np.nan), where=total > 0
        )


@dataclass
class Mixture:
    """Every sample plus the ecDNA abundances they share.

    Attributes:
        samples: Emitted samples, the matched normal first.
        psi: Species id to a clone id to expected copies of that species in a cell of
            that clone. Zero for ecDNA-negative clones.
        u_ecdna: Species id to its share of the ecDNA pool.
        positive: Clone ids carrying ecDNA.
        lengths: Clone id to genome length in bp.
    """

    samples: list[Sample]
    psi: dict[str, float]
    u_ecdna: dict[str, float]
    positive: list[str]
    lengths: dict[str, float]

    def tumor_samples(self) -> list[Sample]:
        """Samples that are not the matched normal."""
        return [sample for sample in self.samples if sample.sample_type == "tumor"]


def _path_key(steps) -> tuple:
    """Canonical key for a path, identifying it with its reverse complement."""
    forward = tuple((s.lo, s.hi, s.hap, s.strand) for s in steps)
    reverse = tuple((s.lo, s.hi, s.hap, -s.strand) for s in reversed(steps))
    return min(forward, reverse)


def enumerate_paths(walk, bin_chrom, max_junctions: int) -> dict:
    """Count every short run of consecutive steps that crosses a novel junction.

    Args:
        walk: Walk to slide along.
        bin_chrom: Chromosome index per bin.
        max_junctions: Longest adjacency run to enumerate.

    Returns:
        Canonical path key to its multiplicity in this walk.
    """
    steps = walk.steps
    size = len(steps)
    if size < 2:
        return {}
    out: dict = {}
    stop = size if walk.circular else size - 1
    for junctions in range(1, max_junctions + 1):
        for start in range(stop):
            if not walk.circular and start + junctions >= size:
                continue
            run = [steps[(start + offset) % size] for offset in range(junctions + 1)]
            has_novel = False
            for left, right in zip(run, run[1:], strict=False):
                tail, head = left.tail(), right.head()
                pair = (
                    ((*tail, left.hap), (*head, right.hap))
                    if (*tail, left.hap) <= (*head, right.hap)
                    else ((*head, right.hap), (*tail, left.hap))
                )
                if not is_reference(*pair, bin_chrom):
                    has_novel = True
                    break
            if not has_novel:
                continue
            key = _path_key(run)
            out[key] = out.get(key, 0) + 1
    return out


def _accumulate(target: dict, source: dict, weight: float) -> None:
    """Add a weighted multiset into an accumulator."""
    for key, value in source.items():
        target[key] = target.get(key, 0.0) + weight * value


def _abundance(block, sids, shares, positive, carrier_u, rng) -> dict:
    """Per-species, per-clone ecDNA copy number, under the configured abundance mode.

    Bulk depth constrains only `phi_s = sum_k u_k * psi_{s,k}`: the ecDNA-positive cell
    fraction and the copies each such cell carries enter as a product, so one of them has
    to be pinned by choice rather than by data. `per_positive_cell` pins the biological
    quantity and lets the observable float with the clone proportions; `per_sample` pins
    the observable and lets the latent per-cell count float. Sweeping one while holding
    the other is the only way to tell which of the two a method is actually recovering.

    Args:
        block: The l3_mixture config block.
        sids: Species ids.
        shares: u_ecdna over species, aligned with sids.
        positive: Clone ids carrying ecDNA.
        carrier_u: Clone id to cell fraction in the sample the burden is normalised
            against, which is the first tumor sample.
        rng: Source of randomness, for per-cell sampling.

    Returns:
        Species id to clone id to expected copies per cell of that clone.

    Raises:
        ValueError: an unknown abundance_mode, or per_sample without ecdna_burden.
    """
    mode = str(block.get("abundance_mode", "per_positive_cell"))
    if not sids or not positive:
        return {sid: {} for sid in sids}

    shared = _clone_weights(block.get("ecdna_clone_weights"), positive)
    overrides = _per_species_weights(block, sids)
    weights_of = {
        sid: shared if override is None else _clone_weights(override, positive)
        for sid, override in zip(sids, overrides, strict=True)
    }

    def scale_for(weights: dict) -> float:
        mean_weight = float(np.mean([weights[cid] for cid in positive])) or 1.0
        if mode == "per_positive_cell":
            # NB: scaled so a clone of average weight carries exactly num_ecdna_units copies.
            return float(block["num_ecdna_units"]) / mean_weight
        if mode == "per_sample":
            target = block.get("ecdna_burden")
            if target is None:
                raise ValueError("abundance_mode per_sample needs ecdna_burden")
            # NB: normalised against the realised carrier mass of the first tumor sample, so
            # the target is exact there and approximate in any further sample whose clone
            # proportions differ. With per-species weights each species is normalised on its
            # own weights, so its bulk copies stay ecdna_burden x its share.
            denominator = sum(carrier_u.get(cid, 0.0) * weights[cid] for cid in positive)
            return float(target) / denominator if denominator > 0 else 0.0
        raise ValueError(f"unknown abundance_mode {mode}")

    # NB: without overrides every species has the shared weights and one scale, computed as
    # before, so psi is bit-identical to runs made before ecdna_clone_weights_per_species.
    scale_shared = scale_for(shared)
    psi = {
        sid: {
            cid: (scale_shared if weights_of[sid] is shared else scale_for(weights_of[sid]))
            * float(share)
            * weights_of[sid][cid]
            for cid in positive
        }
        for sid, share in zip(sids, shares, strict=True)
    }

    if block["per_cell_sampling"]:
        cells = int(block["num_cells"])
        dispersion = float(block["per_cell_dispersion"])
        for sid in sids:
            for cid in positive:
                mean = psi[sid][cid]
                if mean <= 0:
                    continue
                prob = 1.0 / (1.0 + mean / dispersion)
                psi[sid][cid] = float(
                    rng.negative_binomial(dispersion, prob, size=cells).mean()
                )

    if _integer_psi(block):
        # NB: RCK models a clone as one integer karyotype, and writers._clone_cn_with_ecdna
        # folds round(psi) into it (truth/rck/). Rounding here, before the burden is formed,
        # makes the reads (phi = sum_k u_k psi_k), the clone karyotypes and the truth tables
        # carry the same psi. A carrier keeps at least one copy, so rounding never removes a
        # species from a clone. Draws nothing, so every other stream is unchanged.
        psi = {
            sid: {
                cid: float(max(1, int(np.rint(value)))) if value > 0 else 0.0
                for cid, value in per_clone.items()
            }
            for sid, per_clone in psi.items()
        }
    return psi


def _clone_weights(given, positive) -> dict:
    """Relative psi per ecDNA-positive clone: `given` in clone order, missing entries 1.0;
    None is equal weights."""
    if given is None:
        return {cid: 1.0 for cid in positive}
    weights = {
        cid: float(value)
        for cid, value in zip(positive, list(given)[: len(positive)], strict=False)
    }
    for cid in positive:
        weights.setdefault(cid, 1.0)
    return weights


def _per_species_weights(block, sids) -> list:
    """l3_mixture.ecdna_clone_weights_per_species, one entry per species (None = the shared
    ecdna_clone_weights). Absent or null gives None for every species.

    Raises:
        ValueError: not a list, or shorter than the species built.
    """
    given = block.get("ecdna_clone_weights_per_species")
    if given is None:
        return [None] * len(sids)
    if not isinstance(given, list) or len(given) < len(sids):
        raise ValueError(
            "l3_mixture.ecdna_clone_weights_per_species must be a list with one entry per species "
            f"({len(sids)}), got {given!r}"
        )
    return list(given[: len(sids)])


def _integer_psi(block) -> bool:
    """l3_mixture.integer_psi: absent or false keeps psi real-valued (the default)."""
    value = block.get("integer_psi", False)
    if not isinstance(value, bool):
        raise ValueError(f"l3_mixture.integer_psi must be true or false, got {value!r}")
    return value


def build_mixture(cfg: dict, grid, clone_set, species, rng=None) -> Mixture:
    """Draw proportions and build M(x) for every sample.

    Args:
        cfg: Parsed config; reads the globals, l3_mixture and l4_counts.max_path_junctions.
        grid: The L0 grid.
        clone_set: The L1 clone set.
        species: The L2 species.
        rng: Source of randomness.

    Returns:
        The mixture.

    Raises:
        ValueError: clone_proportions is given with the wrong shape.
    """
    rng = rng or layer_rng(cfg, "mixture")
    block = cfg["l3_mixture"]
    haplotypes = tuple(cfg["haplotypes"])
    nbins = grid.nbins
    bin_size = int(cfg["bin_size"])
    root = clone_set.root
    tumors = clone_set.tumor_ids()

    lengths = {
        cid: float(array.sum()) * bin_size for cid, array in clone_set.cn.items()
    }

    sids = [item.sid for item in species]
    if block["ecdna_proportions"] is None:
        shares = np.full(len(sids), 1.0 / len(sids)) if sids else np.zeros(0)
    else:
        shares = np.asarray(block["ecdna_proportions"], dtype=np.float64)
        shares = shares[: len(sids)] / shares[: len(sids)].sum()
    positive = (
        [f"clone{index}" for index in block["ecdna_positive_clones"]]
        if block["ecdna_positive_clones"]
        else list(tumors)
    )
    positive = [cid for cid in positive if cid in clone_set.clones]
    u_ecdna = {sid: float(share) for sid, share in zip(sids, shares, strict=True)}

    species_cn = {
        item.sid: cn_per_bin([item.walk], nbins, haplotypes) for item in species
    }
    species_ref = {
        item.sid: reference_per_junction([item.walk], nbins, haplotypes, grid.bin_chrom)
        for item in species
    }
    species_novel = {
        item.sid: novel_multiset([item.walk], grid.bin_chrom) for item in species
    }
    max_junctions = int(cfg["l4_counts"]["max_path_junctions"])
    species_paths = {
        item.sid: enumerate_paths(item.walk, grid.bin_chrom, max_junctions)
        for item in species
    }
    clone_paths = {
        cid: {
            key: value
            for walk in clone.walks
            for key, value in enumerate_paths(
                walk, grid.bin_chrom, max_junctions
            ).items()
        }
        for cid, clone in clone_set.clones.items()
    }

    proportions = _draw_proportions(block, root, tumors, rng)
    psi = _abundance(
        block, sids, shares, positive, proportions[0] if proportions else {}, rng
    )
    samples: list[Sample] = []
    for index, weights in enumerate([{root: 1.0}] + proportions):
        is_normal = index == 0
        name = "normal" if is_normal else f"tumor{index}"
        cn = np.zeros((len(haplotypes), nbins), dtype=np.float64)
        ref = np.zeros((len(haplotypes), nbins), dtype=np.float64)
        novel: dict = {}
        paths: dict = {}
        for cid, share in weights.items():
            if share <= 0:
                continue
            cn += share * clone_set.cn[cid]
            ref += share * clone_set.reference[cid]
            _accumulate(novel, clone_set.novel[cid], share)
            _accumulate(paths, clone_paths[cid], share)
        burden = {
            sid: 0.0
            if is_normal
            else sum(weights.get(cid, 0.0) * psi[sid].get(cid, 0.0) for cid in positive)
            for sid in sids
        }
        for sid in sids:
            weight = burden[sid]
            if weight <= 0:
                continue
            cn += weight * species_cn[sid]
            ref += weight * species_ref[sid]
            _accumulate(novel, species_novel[sid], weight)
            _accumulate(paths, species_paths[sid], weight)

        total = sum(share * lengths[cid] for cid, share in weights.items())
        total += sum(
            burden[sid] * float(species_cn[sid].sum()) * bin_size for sid in sids
        )
        if bool(block["length_correction"]) and total > 0:
            read_share = {
                cid: share * lengths[cid] / total for cid, share in weights.items()
            }
        else:
            read_share = dict(weights)
        samples.append(
            Sample(
                name,
                "normal" if is_normal else "tumor",
                dict(weights),
                read_share,
                cn,
                ref,
                novel,
                paths,
                burden,
            )
        )
        log.info(
            "mixture: %s u=%s mean CN %.3f, %d novel adjacencies, %d paths",
            name,
            ", ".join(
                f"{cid}={share:.3f}" for cid, share in weights.items() if share > 0
            ),
            float(cn.sum(axis=0).mean()),
            len(novel),
            len(paths),
        )
        if burden:
            log.info(
                "mixture: %s ecDNA burden phi=%s (copies per cell of the sample)",
                name,
                ", ".join(f"{sid}={value:.2f}" for sid, value in burden.items()),
            )
    for sid in sids:
        log.info(
            "mixture: %s psi=%s",
            sid,
            ", ".join(f"{cid}={psi[sid][cid]:.2f}" for cid in positive),
        )
    return Mixture(samples, psi, u_ecdna, positive, lengths)


def _draw_proportions(block, root, tumors, rng) -> list[dict[str, float]]:
    """Clone proportions for each tumor sample."""
    count = int(block["num_tumor_samples"])
    normal = float(block["normal_fraction"])
    given = block["clone_proportions"]
    if given is not None:
        rows = given if isinstance(given[0], list) else [given]
        if len(rows[0]) != len(tumors) + 1:
            raise ValueError(
                f"clone_proportions rows must have {len(tumors) + 1} entries"
            )
        return [
            dict(zip([root] + tumors, [float(x) for x in row], strict=True))
            for row in rows[:count]
        ]
    alpha = [float(block["proportion_dirichlet_alpha"])] * len(tumors)
    out = []
    for _ in range(count):
        rest = rng.dirichlet(alpha) * (1.0 - normal) if tumors else np.zeros(0)
        out.append({root: normal, **dict(zip(tumors, rest.tolist(), strict=True))})
    return out
