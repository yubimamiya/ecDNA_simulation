#!/usr/bin/env python3
"""Entry point for the allele-specific ecDNA simulator: parse arguments, run the layers.

The pipeline policy lives here: which layers exist, what each one depends on, which aux
files a given step set requires, and the command line. Every layer itself lives in its
own module, so a layer can be replaced by real data without touching the others.

Author: Runpeng Luo (2026-09-22)

Dependencies:
    python >= 3.10, numpy, pandas, pyyaml; matplotlib and cnplot for the plot layer;
    intervaltree for ecSimulator's AA writers

Usage:
    python src/simulation.py -c simulation.yaml -g GENOME_SIZE -b REGION_BED -o OUTDIR
                             [--oncogene-bed BED] [--snp-vcf VCF] [--clone-tree NWK]
                             [--mappability-bed BED] [--blacklist-bed BED [BED ...]]
                             [--reference-fasta FA] [--viral-fasta FA]
                             [--[no-]grid] [--[no-]clones] [--[no-]structures]
                             [--[no-]segments] [--[no-]mixture] [--[no-]counts]
                             [--[no-]reads] [--[no-]plots] [--only STEP [STEP ...]] [-v]
            -c/--config           # hyper-parameter YAML, the only source of parameters
            -g/--genome-size      # chromosome sizes, two columns: name, length
            -b/--region-bed       # whitelist of regions the grid is built on
            -o/--outdir           # directory for every truth and observation table
            --oncogene-bed        # oncogene targets, required only with require_oncogene_overlap
            --snp-vcf             # germline SNP panel for het positions, optional
            --clone-tree          # fixed clone tree in Newick, optional
            --mappability-bed     # 4-column mappability track for min_mappability, optional
            --blacklist-bed       # excluded regions amplicon intervals avoid, optional
            --reference-fasta     # reference sequence, required only for the read layer
            --viral-fasta         # viral genome for a human-viral hybrid amplicon, optional
            --only                # run exactly these steps, overriding the toggles
            -v/--verbose

Inputs
    config: simulation.yaml, one block per layer; see simulation.md
    genome_size: chromosome name and length per line, as samtools faidx .fai or .genome
    region_bed: BED whitelist of the regions the grid covers, e.g. chromosome arms; a
        4th column, when present, is the region id carried into window.tsv.gz
    oncogene_bed: BED of oncogene intervals an amplicon must overlap
    snp_vcf: germline SNP panel, bi-allelic SNVs with an AF field, candidate het sites
    clone_tree: Newick clone tree used in place of the randomly drawn one
    mappability_bed: BED with a 4th mappability column, filtered at min_mappability
    blacklist_bed: BED of excluded regions L2 rejects amplicon intervals in, e.g.
        ecSimulator's <ref>_centromere.bed and <ref>_wgMapabilityExcludable.bed
    reference_fasta: reference FASTA the haplotype sequences are built from
    viral_fasta: viral genome FASTA inserted into an amplicon, unused until the
        viral-insertion layer exists
Parameters
    All numeric parameters live in the YAML. No parameter is settable from the command
    line, so a run is reproducible from (config, aux files, step set) alone.
    steps: which layers to execute, in the fixed order of STEPS. A step whose upstream
        object is missing aborts the run rather than silently producing partial truth.
Outputs:
    <OUTDIR>/obs/windows/   UGP-format window and snp tables with their .npz matrices
    <OUTDIR>/obs/           adjacency.tsv, extremity.tsv, path.tsv, adjacency_allele.tsv
    <OUTDIR>/truth/         events.tsv, clone_tree.nwk, clones.tsv, segments.tsv,
                            proportions.tsv, ecdna.tsv, phasing.tsv, walks.walk,
                            rck/, aa/
    <OUTDIR>/plots/         clone_tree.pdf, clone_cnp.pdf, rdr_baf_1d.pdf, rdr_baf_2d.pdf
Notes/References:
    README.md lists every output file with its columns and names the sampling step that
    produces it. Layer names and their objects are in simulator_design.md Part B.2.
    Observation tables follow build_adjacency_graph/schema.py and the .npz layout of
    the Universal-Genotyping-Pipeline; allele-specific truth stays in sidecar and RCK
    files so the AA-format graph and cycles files remain parseable by CoRAL's scorer.
    ecSimulator config convention: third_party/ecSimulator/src/default_config.yaml
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Any, Callable

import numpy as np

from checks import run_checks
from clones import build_clones
from emit_counts import build_counts
from grid import build_grid
from io_utils import AuxFiles, check_files, ensure_outdir, list_outputs, load_config
from mixture import build_mixture
from plots import build_plots
from segments import build_segments
from structures import build_structures
from writers import write_observations, write_truth

log = logging.getLogger(__name__)

# ---- pipeline definition ---- #

# Execution order, the layers of simulator_design.md Part B.2.
STEPS = (
    "grid",
    "clones",
    "structures",
    "segments",
    "mixture",
    "counts",
    "reads",
    "plots",
)

# Upstream objects each step consumes.
STEP_DEPENDS: dict[str, tuple[str, ...]] = {
    "grid": (),
    "clones": ("grid",),
    "structures": ("grid",),
    "segments": ("clones", "structures"),
    "mixture": ("clones", "structures", "segments"),
    "counts": ("segments", "mixture"),
    "reads": ("structures", "mixture"),
    "plots": ("clones", "mixture", "counts"),
}

# Steps on by default; the read layer is off because it is the only expensive one.
STEP_DEFAULT = {step: step != "reads" for step in STEPS}

# YAML block each step reads, checked at load time.
STEP_SECTION = {
    "grid": "l0_grid",
    "clones": "l1_clones",
    "structures": "l2_structures",
    "segments": "l2b_segments",
    "mixture": "l3_mixture",
    "counts": "l4_counts",
    "reads": "l5_reads",
    "plots": "l6_plots",
}


# ---- step selection ---- #


def resolve_steps(args: argparse.Namespace) -> list[str]:
    """Turn the toggle flags into the ordered list of steps to run.

    Args:
        args: parsed arguments carrying one optional bool per step and `only`.

    Returns:
        Steps in STEPS order.

    Raises:
        ValueError: a selected step has an unselected dependency.
    """
    if args.only:
        selected = {step: step in args.only for step in STEPS}
    else:
        selected = {
            step: STEP_DEFAULT[step]
            if getattr(args, step) is None
            else getattr(args, step)
            for step in STEPS
        }

    for step in STEPS:
        if not selected[step]:
            continue
        unmet = [dep for dep in STEP_DEPENDS[step] if not selected[dep]]
        if unmet:
            raise ValueError(f"step {step} needs {', '.join(unmet)}")

    return [step for step in STEPS if selected[step]]


def required_aux(aux: AuxFiles, cfg: dict[str, Any], steps: list[str]) -> list[Path]:
    """List the aux files the selected steps read.

    Args:
        aux: aux paths as given on the command line.
        cfg: parsed config.
        steps: steps that will run.

    Returns:
        Files that must exist before the run starts.

    Raises:
        ValueError: a step is requested without the aux file it needs.
    """
    paths: list[Path] = [aux.genome_size, aux.region_bed]
    if "structures" in steps and cfg["l2_structures"]["require_oncogene_overlap"]:
        if aux.oncogene_bed is None:
            raise ValueError(
                "require_oncogene_overlap is set but --oncogene-bed is missing"
            )
        paths.append(aux.oncogene_bed)
    if "reads" in steps:
        if aux.reference_fasta is None:
            raise ValueError("step reads needs --reference-fasta")
        paths.append(aux.reference_fasta)
    paths += [
        p
        for p in (
            aux.snp_vcf,
            aux.clone_tree,
            aux.mappability_bed,
            aux.viral_fasta,
            *(aux.blacklist_bed or ()),
        )
        if p is not None
    ]
    return paths


# ---- layers ---- #


def _rng(cfg: dict[str, Any], offset: int) -> np.random.Generator:
    """A generator keyed off the config seed, one stream per layer."""
    return np.random.default_rng(int(cfg["random_seed"]) + offset)


def run_grid(
    cfg: dict[str, Any], aux: AuxFiles, outdir: Path, state: dict[str, Any]
) -> Any:
    """L0: masked bin grid, het-SNP sites, one global A/B phasing and its phase blocks."""
    return build_grid(
        cfg,
        aux.genome_size,
        aux.region_bed,
        mappability_bed=aux.mappability_bed,
        snp_vcf=aux.snp_vcf,
        rng=_rng(cfg, 0),
    )


def run_clones(
    cfg: dict[str, Any], aux: AuxFiles, outdir: Path, state: dict[str, Any]
) -> Any:
    """L1: clone tree, per-clone allele-specific CNP and the adjacencies its CNAs imply."""
    return build_clones(cfg, state["grid"], rng=_rng(cfg, 1))


def run_structures(
    cfg: dict[str, Any], aux: AuxFiles, outdir: Path, state: dict[str, Any]
) -> Any:
    """L2: S allele-labeled circular ecDNA walks, ported from ecSimulator."""
    return build_structures(
        cfg,
        state["grid"],
        blacklist_beds=aux.blacklist_bed,
        oncogene_bed=aux.oncogene_bed,
        rng=_rng(cfg, 2),
    )


def run_segments(
    cfg: dict[str, Any], aux: AuxFiles, outdir: Path, state: dict[str, Any]
) -> Any:
    """L2b: common refinement of every clone-CNA and ecDNA breakpoint boundary."""
    return build_segments(cfg, state["grid"], state["clones"], state["structures"])


def run_mixture(
    cfg: dict[str, Any], aux: AuxFiles, outdir: Path, state: dict[str, Any]
) -> Any:
    """L3: mixture multiplicity M(x) over vertices, adjacencies and paths."""
    return build_mixture(
        cfg, state["grid"], state["clones"], state["structures"], rng=_rng(cfg, 3)
    )


def run_counts(
    cfg: dict[str, Any], aux: AuxFiles, outdir: Path, state: dict[str, Any]
) -> Any:
    """L4: bin depth, het-SNP allele counts, adjacency #REF/#NOV and path support."""
    counts = build_counts(
        cfg,
        state["grid"],
        state["clones"],
        state["structures"],
        state["mixture"],
        rng=_rng(cfg, 4),
    )
    run_checks(
        cfg,
        state["grid"],
        state["clones"],
        state["structures"],
        state["mixture"],
        counts,
    )
    write_observations(outdir, cfg, state["grid"], state["segments"], counts)
    write_truth(
        outdir,
        cfg,
        state["grid"],
        state["clones"],
        state["structures"],
        state["segments"],
        state["mixture"],
        counts,
    )
    return counts


def run_reads(
    cfg: dict[str, Any], aux: AuxFiles, outdir: Path, state: dict[str, Any]
) -> Any:
    """L5: haplotype-resolved FASTA and the NanoSim or Mason wrapper."""
    raise NotImplementedError("L5 reads: milestone M3, see README.md Status")


def run_plots(
    cfg: dict[str, Any], aux: AuxFiles, outdir: Path, state: dict[str, Any]
) -> Any:
    """L6: clone-tree page with ordered branch events and one CNP page per clone."""
    return build_plots(
        cfg,
        state["grid"],
        state["clones"],
        state["structures"],
        state["mixture"],
        state["counts"],
        aux,
        outdir,
    )


STEP_FUNCS: dict[
    str, Callable[[dict[str, Any], AuxFiles, Path, dict[str, Any]], Any]
] = {
    "grid": run_grid,
    "clones": run_clones,
    "structures": run_structures,
    "segments": run_segments,
    "mixture": run_mixture,
    "counts": run_counts,
    "reads": run_reads,
    "plots": run_plots,
}


def run_pipeline(
    cfg: dict[str, Any], aux: AuxFiles, outdir: Path, steps: list[str]
) -> dict[str, Any]:
    """Run the selected steps in order, threading each layer's object to the next.

    Args:
        cfg: parsed config.
        aux: resolved aux file paths.
        outdir: directory holding the obs/ and truth/ subdirectories.
        steps: steps to run, in STEPS order.

    Returns:
        The object each step produced, keyed by step name.
    """
    state: dict[str, Any] = {}
    for step in steps:
        log.info("step %s: start", step)
        state[step] = STEP_FUNCS[step](cfg, aux, outdir, state)
        log.info("step %s: done", step)
    return state


# ---- cli ---- #


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Build the parser and parse argv.

    Args:
        argv: argument list, or None to read sys.argv.

    Returns:
        The parsed namespace.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])

    parser.add_argument("-c", "--config", type=Path, required=True)
    parser.add_argument("-o", "--outdir", type=Path, required=True)

    aux = parser.add_argument_group("aux files")
    aux.add_argument("-g", "--genome-size", type=Path, required=True)
    aux.add_argument("-b", "--region-bed", type=Path, required=True)
    aux.add_argument("--oncogene-bed", type=Path, default=None)
    aux.add_argument("--snp-vcf", type=Path, default=None)
    aux.add_argument("--clone-tree", type=Path, default=None)
    aux.add_argument("--mappability-bed", type=Path, default=None)
    aux.add_argument("--blacklist-bed", type=Path, nargs="+", default=None)
    aux.add_argument("--reference-fasta", type=Path, default=None)
    aux.add_argument("--viral-fasta", type=Path, default=None)

    toggles = parser.add_argument_group("simulation steps")
    for step in STEPS:
        toggles.add_argument(
            f"--{step}",
            action=argparse.BooleanOptionalAction,
            default=None,
            help=f"run the {step} layer (default {STEP_DEFAULT[step]})",
        )
    toggles.add_argument("--only", nargs="+", choices=STEPS, default=None)

    parser.add_argument("-v", "--verbose", action="store_true")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    """Parse arguments, load the config, run the selected steps, report output paths.

    Args:
        argv: argument list, or None to read sys.argv.
    """
    args = parse_args(argv)

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)

    steps = resolve_steps(args)
    cfg = load_config(args.config, [STEP_SECTION[step] for step in steps])
    aux = AuxFiles(
        genome_size=args.genome_size,
        region_bed=args.region_bed,
        oncogene_bed=args.oncogene_bed,
        snp_vcf=args.snp_vcf,
        clone_tree=args.clone_tree,
        mappability_bed=args.mappability_bed,
        blacklist_bed=tuple(args.blacklist_bed) if args.blacklist_bed else None,
        reference_fasta=args.reference_fasta,
        viral_fasta=args.viral_fasta,
    )
    check_files(required_aux(aux, cfg, steps))
    ensure_outdir(args.outdir)

    log.info("steps %s -> %s", ", ".join(steps), args.outdir.resolve())
    run_pipeline(cfg, aux, args.outdir, steps)

    for path in list_outputs(args.outdir):
        print(path)


if __name__ == "__main__":
    main()
