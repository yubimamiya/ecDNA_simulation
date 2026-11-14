"""File-level helpers for the simulator: aux paths, config loading, output directories.

Everything here touches the filesystem and knows nothing about the pipeline: no step
names, no layer order, no default step set. Callers pass in what they need checked.
The layer parsers (genome-size table, BED, FASTA, and the truth/observation writers of
simulator_design.md Part C) belong in this module too as they are written.

Author: Runpeng Luo (2026-09-22)

Dependencies:
    python >= 3.10, numpy, pyyaml

Usage:
    from io_utils import AuxFiles, check_files, ensure_outdir, layer_rng, load_config

Notes/References:
    Config layout: simulation.yaml, one block per layer, documented in simulation.md.
    Output layout: simulator_design.md Part C, obs/ for what a caller may read and
    truth/ for what it is scored against.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import yaml

log = logging.getLogger(__name__)

# Top-level keys every config carries, independent of which steps run.
GLOBAL_KEYS = (
    "random_seed",
    "reference",
    "chromosomes",
    "bin_size",
    "ploidy",
    "haplotypes",
    "read_type",
)

# Seed key and offset of each layer's generator. grid and clones read clone_seed when it is
# set, so configs that differ only in random_seed share the grid, phasing, clone tree and
# clone CNPs; with clone_seed absent or null every layer reads random_seed, as before.
LAYER_SEED = {
    "grid": ("clone_seed", 0),
    "clones": ("clone_seed", 1),
    "structures": ("random_seed", 2),
    "mixture": ("random_seed", 3),
    "counts": ("random_seed", 4),
    "allele_ends": ("random_seed", 41),
}

# Output split: obs/ is what a caller may consume, truth/ is what it is scored against,
# plots/ is the PDF reports.
OUT_SUBDIRS = ("obs", "truth", "plots")


@dataclass(frozen=True)
class AuxFiles:
    """Reference resources a run reads but never writes.

    Attributes:
        genome_size: chromosome sizes, two columns.
        region_bed: whitelist of regions the grid is built on.
        oncogene_bed: oncogene targets, or None.
        snp_vcf: germline SNP panel the het sites are drawn from, or None.
        clone_tree: fixed clone tree in Newick, or None to draw one.
        reference_fasta: reference sequence, or None.
        viral_fasta: viral genome, or None.
    """

    genome_size: Path
    region_bed: Path
    oncogene_bed: Path | None = None
    snp_vcf: Path | None = None
    clone_tree: Path | None = None
    mappability_bed: Path | None = None
    blacklist_bed: tuple[Path, ...] | None = None
    reference_fasta: Path | None = None
    viral_fasta: Path | None = None


def load_config(path: Path, sections: Sequence[str] = ()) -> dict[str, Any]:
    """Read the hyper-parameter YAML and check the blocks the caller asks for.

    Args:
        path: YAML file written in the layout of simulation.yaml.
        sections: block names that must be present, e.g. ("l0_grid", "l1_clones").

    Returns:
        The parsed config, global keys at the top level and one block per layer.

    Raises:
        KeyError: a global key or a requested block is missing.
        ValueError: the file does not parse to a mapping.
    """
    with path.open() as handle:
        cfg = yaml.safe_load(handle)
    if not isinstance(cfg, dict):
        raise ValueError(f"{path}: expected a mapping at the top level")

    missing = [key for key in GLOBAL_KEYS if key not in cfg]
    missing += [name for name in sections if name not in cfg]
    if missing:
        raise KeyError(f"{path}: missing {', '.join(missing)}")

    for key in ("random_seed", "clone_seed"):
        value = cfg.get(key)
        if key == "clone_seed" and value is None:
            continue
        if isinstance(value, bool) or not isinstance(value, int):
            raise ValueError(f"{path}: {key} must be an integer, got {value!r}")

    log.info(
        "config %s: %d blocks, seed %s, clone_seed %s",
        path,
        len(cfg),
        cfg["random_seed"],
        cfg.get("clone_seed"),
    )
    return cfg


def layer_seed(cfg: dict[str, Any], layer: str) -> int:
    """The seed of one layer's generator, from LAYER_SEED.

    Args:
        cfg: parsed config.
        layer: a key of LAYER_SEED.

    Returns:
        clone_seed + offset for grid and clones when clone_seed is set, otherwise
        random_seed + offset.
    """
    key, offset = LAYER_SEED[layer]
    base = cfg.get(key)
    if base is None:
        base = cfg["random_seed"]
    return int(base) + offset


def layer_rng(cfg: dict[str, Any], layer: str) -> np.random.Generator:
    """A generator for one layer, seeded by layer_seed."""
    return np.random.default_rng(layer_seed(cfg, layer))


def check_files(paths: Iterable[Path]) -> None:
    """Check that every path exists as a file.

    Args:
        paths: files a run will read.

    Raises:
        FileNotFoundError: a path is absent or is not a file.
    """
    for path in paths:
        if not path.is_file():
            raise FileNotFoundError(path)
        log.info("aux %s", path.resolve())


def ensure_outdir(outdir: Path) -> dict[str, Path]:
    """Create the output directory and its obs/ and truth/ subdirectories.

    Args:
        outdir: run output root.

    Returns:
        Each name in OUT_SUBDIRS mapped to its created directory.
    """
    dirs = {name: outdir / name for name in OUT_SUBDIRS}
    for path in dirs.values():
        path.mkdir(parents=True, exist_ok=True)
    log.info("outdir %s", outdir.resolve())
    return dirs


def list_outputs(outdir: Path) -> list[Path]:
    """List every file written under the output directory, absolute and sorted.

    Args:
        outdir: run output root.

    Returns:
        Absolute paths, sorted.
    """
    return sorted(p.resolve() for p in outdir.rglob("*") if p.is_file())
