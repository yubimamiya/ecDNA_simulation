"""Truth and observation writers: the UGP .npz layout, schema tables, RCK and AA files.

Observations are written in the formats real data already arrives in, so no downstream
code can tell a simulated run from a real one: the Universal-Genotyping-Pipeline bin and
SNP layout, and the adjacency / extremity / path tables of
build_adjacency_graph/schema.py. Truth is written separately, and the allele-specific
part of it goes to RCK files and sidecars rather than into the AA graph, because CoRAL
parses those positionally.

Author: Runpeng Luo (2026-10-08)

Dependencies:
    python >= 3.10, numpy, pandas; ecSimulator's ecSim_IO for the AA writers

Notes/References:
    Observation layout: scripts/read_ugp_outputs.py documents the matrices, which are
    bins x samples in sample_ids.tsv order, and the 0-based half-open convention.
    RCK formats: third_party/RCK/docs/Segments.md (cn as a clone to {A, B} dict),
    docs/Adjacencies.md (cn as a clone to {AA, AB, BA, BB} dict) and
    docs/AdjacencyGroups.md (agt=M molecule groups).
    AA graph and cycles files are written by third_party/ecSimulator/src/ecSim_IO.py
    (write_bpg_file, write_cycles_file), reused unchanged so that
    third_party/CoRAL/coral/scoring/score_simulation.py runs on our truth as is.
"""

from __future__ import annotations

import logging
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from genome import cn_per_bin, novel_multiset
from io_utils import LAYER_SEED, layer_seed

log = logging.getLogger(__name__)

ECSIM_SRC = Path(__file__).resolve().parents[2] / "third_party" / "ecSimulator" / "src"


@dataclass
class _Shim:
    """The attribute surface ecSim_IO's writers read off a gInterval.

    Attributes:
        chrom: Chromosome name.
        start: 1-based inclusive start.
        end: 1-based inclusive end.
        size: Length in bp.
        seg_id: Segment number, 1-based.
        direction: +1 or -1.
    """

    chrom: str
    start: int
    end: int
    size: int
    seg_id: int
    direction: int


def _event_text(event, chroms) -> str:
    """One event as `chr:start-end:a+2|b-1`, or its type when it is balanced."""
    if event.chrom < 0:
        span = "genome"
    else:
        span = f"{chroms[event.chrom]}:{event.start / 1e6:.1f}-{event.end / 1e6:.1f}Mb"
    parts = []
    if event.delta_a:
        parts.append(f"a{event.delta_a:+d}")
    if event.delta_b:
        parts.append(f"b{event.delta_b:+d}")
    return f"{span}:{'|'.join(parts) if parts else event.etype}"


def _ecdna_insertions(clone_set, species, mixture) -> dict:
    """Child clone id to the species ids gained on the edge into it."""
    out: dict = {}
    for item in species:
        per_clone = mixture.psi.get(item.sid, {})
        carriers = {cid for cid, value in per_clone.items() if value > 0}
        for cid in carriers:
            if clone_set.clones[cid].parent not in carriers:
                out.setdefault(cid, []).append(item.sid)
    return out


def _seg_ids(grid, segmentation) -> np.ndarray:
    """Per-bin segment label in the pipeline's `region#start-end` form."""
    first = segmentation.seg_first
    last = segmentation.seg_last
    labels = np.array(
        [
            f"{grid.regions[grid.bin_region[lo]]}#{grid.bin_start[lo]}-{grid.bin_end[hi - 1]}"
            for lo, hi in zip(first, last, strict=True)
        ]
    )
    return labels[segmentation.seg_of_bin]


def write_observations(outdir: Path, cfg, grid, segmentation, counts) -> None:
    """Write the UGP-format bin and SNP tables and the schema SV tables.

    Args:
        outdir: Run output root.
        cfg: Parsed config.
        grid: The L0 grid.
        segmentation: The L2b segmentation, for the seg_id column.
        counts: The L4 counts.
    """
    windows = outdir / "obs" / "windows"
    windows.mkdir(parents=True, exist_ok=True)
    names = [item.name for item in counts.samples]

    pd.DataFrame(
        {
            "SAMPLE": [f"sim_{name}" for name in names],
            "sample_id": ["sim"] * len(names),
            "dataset_id": names,
            "sample_type": [item.sample_type for item in counts.samples],
            "assay_type": ["bulkWGS"] * len(names),
            "rdr_base_dataset_id": ["normal"] * len(names),
        }
    ).to_csv(windows / "sample_ids.tsv", sep="\t", index=False)

    labels = _seg_ids(grid, segmentation)
    pd.DataFrame(
        {
            "#CHR": np.asarray(grid.chroms)[grid.bin_chrom],
            "START": grid.bin_start,
            "END": grid.bin_end,
            "region_id": np.asarray(grid.regions)[grid.bin_region],
            "seg_id": labels,
            "is_loh": False,
        }
    ).to_csv(windows / "window.tsv.gz", sep="\t", index=False)

    np.savez_compressed(
        windows / "window.rdcount.npz",
        mat=np.column_stack([item.reads for item in counts.samples]).astype(np.int32),
    )
    np.savez_compressed(
        windows / "window.depth.npz",
        mat=np.column_stack([item.depth for item in counts.samples]).astype(np.float32),
    )
    np.savez_compressed(windows / "window.rdr.npz", mat=counts.rdr.astype(np.float32))

    alt_on_b = grid.snp_alt_hap == 1
    b_is_alt = ((grid.snp_xi > 0) & alt_on_b) | ((grid.snp_xi < 0) & ~alt_on_b)
    pd.DataFrame(
        {
            "#CHR": np.asarray(grid.chroms)[grid.bin_chrom[grid.snp_bin]],
            "POS": grid.snp_pos,
            "POS0": grid.snp_pos - 1,
            "START": grid.bin_start[grid.snp_bin],
            "END": grid.bin_end[grid.snp_bin],
            "GT": np.where(alt_on_b, "0|1", "1|0"),
            "PHASE": np.where(b_is_alt, 0, 1),
            "region_id": np.asarray(grid.regions)[grid.bin_region[grid.snp_bin]],
            "seg_id": labels[grid.snp_bin],
            "is_loh": False,
        }
    ).to_csv(windows / "snp.tsv.gz", sep="\t", index=False)

    total = np.column_stack([item.snp_total for item in counts.samples]).astype(
        np.int32
    )
    bcount = np.column_stack([item.snp_b for item in counts.samples]).astype(np.int32)
    np.savez_compressed(windows / "snp.Tallele.npz", mat=total)
    np.savez_compressed(windows / "snp.Ballele.npz", mat=bcount)
    np.savez_compressed(windows / "snp.Aallele.npz", mat=total - bcount)

    obs = outdir / "obs"
    counts.adjacency.to_csv(obs / "adjacency.tsv", sep="\t", index=False)
    counts.extremity.to_csv(obs / "extremity.tsv", sep="\t", index=False)
    # NB: a caller never sees a path with no supporting fragment.
    counts.path[counts.path["#NOV"] > 0].to_csv(obs / "path.tsv", sep="\t", index=False)
    counts.adjacency_allele.to_csv(obs / "adjacency_allele.tsv", sep="\t", index=False)
    if counts.adjacency_allele_ends is not None:
        # per junction end, in the observed phase frame of the end's block
        counts.adjacency_allele_ends.to_csv(obs / "adjacency_allele_ends.tsv", sep="\t", index=False)
    log.info("obs: %d bins, %d sites, %d samples", grid.nbins, grid.nsnps, len(names))


def write_truth(
    outdir: Path, cfg, grid, clone_set, species, segmentation, mixture, counts
) -> None:
    """Write every truth table, the RCK files and the AA files.

    Args:
        outdir: Run output root.
        cfg: Parsed config.
        grid: The L0 grid.
        clone_set: The L1 clone set.
        species: The L2 species.
        segmentation: The L2b segmentation.
        mixture: The L3 mixture.
        counts: The L4 counts.
    """
    truth = outdir / "truth"
    truth.mkdir(parents=True, exist_ok=True)
    bin_size = int(cfg["bin_size"])
    chroms = np.asarray(grid.chroms)

    # NB: one row per event, keyed by the edge it sits on, so the tree figure can stay
    # uncluttered and this table is the complete record.
    rows = []
    for event in clone_set.events:
        clone = clone_set.clones[event.clone]
        rows.append(
            {
                "VERTEX_S": clone.parent,
                "VERTEX_T": event.clone,
                "ORDER": event.order + 1,
                "EVENT": _event_text(event, grid.chroms),
                "TYPE": event.etype,
                "#CHR": grid.chroms[event.chrom] if event.chrom >= 0 else ".",
                "START": event.start,
                "END": event.end,
                "HAP": event.hap,
                "DELTA_A": event.delta_a,
                "DELTA_B": event.delta_b,
                "SIZE": event.nbins * bin_size,
                "BRANCH_CLASS": event.branch_class,
                "EID": event.eid,
                "SHARED_CLONES": ",".join(sorted(clone_set.descendants(event.clone))),
                "IS_ECDNA": False,
                "SPECIES": ".",
            }
        )
    for cid, sids in _ecdna_insertions(clone_set, species, mixture).items():
        order = len(clone_set.clones[cid].events) + 1
        for offset, sid in enumerate(sorted(sids)):
            item = next(x for x in species if x.sid == sid)
            rows.append(
                {
                    "VERTEX_S": clone_set.clones[cid].parent,
                    "VERTEX_T": cid,
                    "ORDER": order + offset,
                    "EVENT": f"+ecDNA {sid} ({','.join(item.events)})",
                    "TYPE": "ecdna_insertion",
                    "#CHR": ".",
                    "START": -1,
                    "END": -1,
                    "HAP": ".",
                    "DELTA_A": 0,
                    "DELTA_B": 0,
                    "SIZE": item.walk.nbins * bin_size,
                    "BRANCH_CLASS": clone_set.clones[cid].branch_class,
                    "EID": f"ec-{sid}",
                    "SHARED_CLONES": ",".join(sorted(clone_set.descendants(cid))),
                    "IS_ECDNA": True,
                    "SPECIES": sid,
                }
            )
    pd.DataFrame(rows).sort_values(["VERTEX_T", "ORDER"]).to_csv(
        truth / "events.tsv", sep="\t", index=False
    )

    (truth / "clone_tree.nwk").write_text(clone_set.newick() + "\n")

    # NB: the seed each layer's generator was built from, so runs meant to share clones can
    # be checked for it (same grid and clones seeds) from truth/ alone.
    pd.DataFrame(
        [
            {
                "LAYER": layer,
                "SEED_KEY": key if cfg.get(key) is not None else "random_seed",
                "SEED": layer_seed(cfg, layer),
            }
            for layer, (key, _) in LAYER_SEED.items()
        ]
    ).to_csv(truth / "seeds.tsv", sep="\t", index=False)

    first, last = segmentation.seg_first, segmentation.seg_last
    rows = []
    for index, (lo, hi) in enumerate(zip(first, last, strict=True)):
        base = {
            "SID": index + 1,
            "#CHR": grid.chroms[grid.bin_chrom[lo]],
            "START": int(grid.bin_start[lo]),
            "END": int(grid.bin_end[hi - 1]),
            "NBINS": int(hi - lo),
        }
        for cid, array in clone_set.cn.items():
            base[f"A_{cid}"] = int(np.rint(array[0, lo:hi].mean()))
            base[f"B_{cid}"] = int(np.rint(array[1, lo:hi].mean()))
        rows.append(base)
    clones_table = pd.DataFrame(rows)
    clones_table.to_csv(truth / "clones.tsv", sep="\t", index=False)

    primary = mixture.tumor_samples()[0]
    pd.DataFrame(
        {
            "SID": clones_table["SID"],
            "#CHR": clones_table["#CHR"],
            "START": clones_table["START"],
            "END": clones_table["END"],
            "CN_A": [
                float(primary.cn[0, lo:hi].mean())
                for lo, hi in zip(first, last, strict=True)
            ],
            "CN_B": [
                float(primary.cn[1, lo:hi].mean())
                for lo, hi in zip(first, last, strict=True)
            ],
        }
    ).to_csv(truth / "segments.tsv", sep="\t", index=False)

    proportion_rows = []
    for sample in mixture.samples:
        for cid, share in sample.u.items():
            proportion_rows.append(
                {
                    "SAMPLE": sample.name,
                    "KIND": "clone",
                    "ID": cid,
                    "U": share,
                    "V": sample.v.get(cid, float("nan")),
                    "GENOME_LENGTH": mixture.lengths[cid],
                }
            )
    for sid, per_clone in mixture.psi.items():
        for cid, value in per_clone.items():
            proportion_rows.append(
                {
                    "SAMPLE": ".",
                    "KIND": "ecdna_psi",
                    "ID": sid,
                    "CLONE": cid,
                    "U": mixture.u_ecdna[sid],
                    "PSI": value,
                }
            )
    # NB: phi is the only ecDNA quantity bulk depth constrains; psi above is latent.
    for sample in mixture.samples:
        for sid, value in sample.burden.items():
            proportion_rows.append(
                {
                    "SAMPLE": sample.name,
                    "KIND": "ecdna_burden",
                    "ID": sid,
                    "PHI": value,
                }
            )
    pd.DataFrame(proportion_rows).to_csv(
        truth / "proportions.tsv", sep="\t", index=False
    )

    pd.DataFrame(
        [
            {
                "SPECIES": item.sid,
                "ORIGIN": item.origin,
                "N_INTERVALS": len(item.intervals),
                "N_SEGMENTS": len(item.segments),
                "N_STEPS": len(item.walk.steps),
                "N_BREAKPOINTS": item.num_breakpoints,
                "EVENTS": ",".join(item.events) or ".",
                "SIZE": item.walk.nbins * bin_size,
                "PSI_MEAN": float(np.mean(list(mixture.psi[item.sid].values())))
                if mixture.psi.get(item.sid)
                else float("nan"),
                "PHI": sum(s.burden.get(item.sid, 0.0) for s in mixture.tumor_samples())
                / max(len(mixture.tumor_samples()), 1),
            }
            for item in species
        ]
    ).to_csv(truth / "ecdna.tsv", sep="\t", index=False)

    pd.DataFrame(
        {
            "#CHR": chroms[grid.bin_chrom[grid.snp_bin]],
            "POS": grid.snp_pos,
            "ALT_HAP": np.where(grid.snp_alt_hap == 1, "B", "A"),
            "XI": grid.snp_xi,
            "BLOCK": grid.snp_block,
        }
    ).to_csv(truth / "phasing.tsv", sep="\t", index=False)

    counts.adjacency_clone.to_csv(truth / "adjacency_clone.tsv", sep="\t", index=False)

    _write_walks(truth / "walks.walk", grid, species, mixture, counts)
    _write_rck(
        truth / "rck", cfg, grid, clone_set, species, mixture, segmentation, counts
    )
    _write_aa(truth / "aa", grid, species, bin_size)


def _mean_burden(mixture, sid: str) -> float:
    """Mean phi_s over the tumor samples, the observable ecDNA burden."""
    samples = mixture.tumor_samples()
    if not samples:
        return float("nan")
    return sum(sample.burden.get(sid, 0.0) for sample in samples) / len(samples)


def _segment_lookup(item) -> dict:
    """Species segment index by its (first bin, last+1) range."""
    return {span: index + 1 for index, span in enumerate(item.segments)}


def _write_walks(path: Path, grid, species, mixture, counts) -> None:
    """FASTA-like walk records over oriented segment ids."""
    lines = []
    for item in species:
        lookup = _segment_lookup(item)
        steps = []
        for step in item.walk.steps:
            sid = lookup.get((step.lo, step.hi))
            name = f"seg{sid:04d}" if sid else f"bin{step.lo}"
            steps.append(f"{name}{'+' if step.strand == 1 else '-'}")
        lines.append(
            f">{item.sid}  phi={_mean_burden(mixture, item.sid):.2f}  "
            f"circular=true  steps={len(steps)}"
        )
        lines.append(",".join(steps))
    for row in counts.path[counts.path["#NOV"] > 0].to_dict("records"):
        lines.append(f">{row['PID']}  support={row['#NOV']}  nstep={row['NSTEP']}")
        lines.append(row["PATH"])
    path.write_text("\n".join(lines) + "\n")


def _clone_cn_with_ecdna(cfg, grid, clone_set, species, mixture):
    """Per-clone copy numbers and novel junctions with each clone's ecDNA burden folded in.

    RCK has no notion of an extrachromosomal element: a clone is one karyotype, and every
    copy a cell carries has to appear in that clone's segment and adjacency copy numbers.
    An ecDNA-positive clone therefore gets `round(psi_s)` extra copies of each species it
    carries, on both the segments the species traverses and the junctions it uses. Without
    this the amplicon's copy number is simply absent from the input and node balance has
    nothing to support its junctions with.

    Args:
        cfg: Parsed config.
        grid: The L0 grid.
        clone_set: The L1 clone set.
        species: The L2 species.
        mixture: The L3 mixture, for psi and the ecDNA-positive clone set.

    Returns:
        Clone id to its (copy-number array, novel-junction multiset) including ecDNA.
    """
    haplotypes = tuple(cfg["haplotypes"])
    per_species_cn = {
        item.sid: cn_per_bin([item.walk], grid.nbins, haplotypes) for item in species
    }
    per_species_novel = {
        item.sid: novel_multiset([item.walk], grid.bin_chrom) for item in species
    }
    out = {}
    for cid, array in clone_set.cn.items():
        total = array.astype(np.int64).copy()
        novel = dict(clone_set.novel[cid])
        if cid in mixture.positive:
            for sid, per_clone in mixture.psi.items():
                units = int(np.rint(per_clone.get(cid, 0.0)))
                if units <= 0:
                    continue
                total += units * per_species_cn[sid]
                for key, value in per_species_novel[sid].items():
                    novel[key] = novel.get(key, 0) + units * value
        out[cid] = (total, novel)
    return out


def _write_rck(
    outdir: Path, cfg, grid, clone_set, species, mixture, segmentation, counts
) -> None:
    """RCK segment copy numbers, adjacency copy numbers and molecule groups."""
    outdir.mkdir(parents=True, exist_ok=True)
    haplotypes = tuple(cfg["haplotypes"])
    first, last = segmentation.seg_first, segmentation.seg_last
    effective = _clone_cn_with_ecdna(cfg, grid, clone_set, species, mixture)

    rows = []
    for lo, hi in zip(first, last, strict=True):
        entries = []
        for cid, (array, _) in effective.items():
            values = ", ".join(
                f"'{hap}': {int(np.rint(array[index, lo:hi].mean()))}"
                for index, hap in enumerate(haplotypes)
            )
            entries.append(f"'{cid}': {{{values}}}")
        # RCK segments are 1-based and inclusive. The grid is 0-based half-open, so bin range
        # [bin_start[lo], bin_end[hi - 1]) becomes [bin_start[lo] + 1, bin_end[hi - 1]]: the
        # start moves by one and the exclusive 0-based end is already the inclusive 1-based end.
        rows.append(
            {
                "chr": grid.chroms[grid.bin_chrom[lo]],
                "start": int(grid.bin_start[lo]) + 1,
                "end": int(grid.bin_end[hi - 1]),
                "extra": "cn={" + ", ".join(entries) + "}",
            }
        )
    pd.DataFrame(rows).to_csv(outdir / "rck.scnt.tsv", sep="\t", index=False)

    phased: dict = {}
    for cid, (_, table) in effective.items():
        for (left, right), value in table.items():
            key = (left[0], left[1], right[0], right[1])
            phased.setdefault(key, {})[(cid, left[2], right[2])] = value

    rows = []
    for row in counts.adjacency.itertuples(index=False):
        key = next(
            (item for item in counts.aid_of_key if counts.aid_of_key[item] == row.AID),
            None,
        )
        per_clone = phased.get(key, {})
        entries = []
        for cid in clone_set.clones:
            values = ", ".join(
                f"'{a}{b}': {int(per_clone.get((cid, a, b), 0))}"
                for a in haplotypes
                for b in haplotypes
            )
            entries.append(f"'{cid}': {{{values}}}")
        # RCK adjacency coordinates are 1-based base positions: the last base of the segment
        # ending at a '+' extremity, the first base of the segment starting at a '-' one.
        # adjacency.tsv START-1 / START-2 are those positions 0-based, so add 1; they then line
        # up with rck.scnt.tsv segment ends ('+') and starts ('-').
        rows.append(
            {
                "aid": row.AID,
                "chr1": getattr(row, "_2"),
                "coord1": int(getattr(row, "_3")) + 1,
                "strand1": row[5],
                "chr2": getattr(row, "_7"),
                "coord2": int(getattr(row, "_8")) + 1,
                "strand2": row[10],
                "extra": "at=N;cn={" + ", ".join(entries) + "}",
            }
        )
    pd.DataFrame(rows).to_csv(outdir / "rck.acnt.tsv", sep="\t", index=False)

    groups = []
    lookup = {
        frozenset((row["EID-1"], row["EID-2"])): row["AID"]
        for row in counts.adjacency.to_dict("records")
    }
    for index, row in enumerate(
        counts.path[counts.path["#NOV"] > 0].to_dict("records")
    ):
        members = _path_adjacency_ids(row["PATH"], lookup)
        if len(members) < 2:
            continue
        groups.append(
            {
                "gid": f"mg{index + 1:05d}",
                "aids": ",".join(members),
                "extra": f"agt=M;fp=0.0;support={row['#NOV']}",
            }
        )
    pd.DataFrame(groups, columns=["gid", "aids", "extra"]).to_csv(
        outdir / "rck.adjgroups.tsv", sep="\t", index=False
    )


def _path_adjacency_ids(path: str, lookup: dict) -> list[str]:
    """AIDs of the novel adjacencies a serialised path traverses.

    Args:
        path: The PATH field, EID@ORIENT steps joined by commas.
        lookup: Unordered extremity-id pair to AID.

    Returns:
        AIDs in traversal order, without repeats.
    """
    steps = path.split(",")
    out = []
    for left, right in zip(steps[1::2], steps[2::2], strict=False):
        pair = frozenset((left.split("@")[0], right.split("@")[0]))
        aid = lookup.get(pair)
        if aid is not None and aid not in out:
            out.append(aid)
    return out


def _write_aa(outdir: Path, grid, species, bin_size: int) -> None:
    """AA-format graph and cycles files, via ecSimulator's own writers."""
    outdir.mkdir(parents=True, exist_ok=True)
    if str(ECSIM_SRC) not in sys.path:
        sys.path.insert(0, str(ECSIM_SRC))
    try:
        import ecSim_IO
    except ImportError as error:  # pragma: no cover
        log.warning("aa: ecSim_IO unavailable (%s), AA files skipped", error)
        return

    stamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    for item in species:
        lookup = _segment_lookup(item)

        def shim(span, seg_id, direction=1):
            lo, hi = span
            start = int(grid.bin_start[lo]) + 1
            end = int(grid.bin_end[hi - 1])
            chrom = grid.chroms[grid.bin_chrom[lo]]
            return _Shim(chrom, start, end, end - start + 1, seg_id, direction)

        raw = [shim(span, index + 1) for index, span in enumerate(item.intervals)]
        segments = [shim(span, lookup[span]) for span in item.segments]
        amplicon = [
            shim((step.lo, step.hi), lookup.get((step.lo, step.hi), 0), step.strand)
            for step in item.walk.steps
        ]
        ecSim_IO.write_cycles_file(
            raw, segments, amplicon, str(outdir / f"{item.sid}_cycles.txt"), True, stamp
        )
        ecSim_IO.write_bpg_file(
            segments, amplicon, str(outdir / f"{item.sid}_graph.txt"), True, stamp
        )
    log.info("aa: %d species written with ecSim_IO", len(species))
