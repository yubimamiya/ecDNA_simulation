#!/usr/bin/env python3
"""Build the universal adjacency / extremity tables for every validated-event run.

Reads the verbatim AA or CoRAL breakpoint graphs kept under each run's ``source/``
and writes the caller-independent edge list and node list beside them, so every
run of the validated-event set carries the same two tables regardless of which
tool reconstructed it. A run with no reconstruction of its own is skipped.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    python >= 3.10, numpy, pandas

Usage:
    python scripts/build_adjacency_tables.py [-r ROOT] [-s MIN_SPAN] [-v]
            -r/--root      # validated-event root, default data/COLO320/validated_events
            -s/--min-span  # extremity merge window in bp, default 50
            -v/--verbose   # per-run reader and refinement logs

Inputs
    <ROOT>/<SAMPLE>/<modality>/<SRR>.md          provenance table naming arm and reference
    <ROOT>/<SAMPLE>/<modality>/<SRR>/source/*_graph.txt   AA / CoRAL breakpoint graphs
Parameters
    min_span: extremities closer than this many bases become one graph node
Outputs
    <ROOT>/<SAMPLE>/<modality>/<SRR>/<SRR>.<refversion>.adjacencies.tsv  ADJACENCY_COLUMNS
    <ROOT>/<SAMPLE>/<modality>/<SRR>/<SRR>.<refversion>.extremity.tsv    EXTREMITY_COLUMNS
Notes/References:
    Schemas and refinement semantics: build_adjacency_graph/README.md.
    The arm prefix on the source file names selects the reader: aa_hg19 / aa_hg38
    read as caller "aa", coral as caller "coral". Both are the same graph format;
    CoRAL's #NOV counts long reads where AA's counts read pairs, so VAF is not
    comparable across the two.
    AA: Deshpande et al., Nat Commun 10:392, 2019. doi:10.1038/s41467-018-08200-y
    CoRAL: Zhu et al., Genome Res 34(9):1344, 2024. doi:10.1101/gr.279131.124
"""

from __future__ import annotations

import argparse
import logging
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "build_adjacency_graph"))

from io_adjacency import read_adjacency, refine_extremities  # noqa: E402
from schema import select_adjacency_columns, select_extremity_columns  # noqa: E402

log = logging.getLogger("build_adjacency_tables")

DEFAULT_ROOT = REPO / "data" / "COLO320" / "validated_events"

# NB: source files are named "<arm>.<sample>_amplicon<N>_graph.txt".
_ARM_RE = re.compile(r"^(?P<arm>[^.]+)\.")

# The "| primary | `arm` | `sample` | tool | reference |" row of the run's .md.
_PRIMARY_RE = re.compile(
    r"^\|\s*primary\s*\|\s*`(?P<arm>[^`]+)`\s*\|\s*`(?P<sample>[^`]+)`\s*\|"
    r"\s*(?P<tool>[^|]+?)\s*\|\s*(?P<reference>[^|]+?)\s*\|",
    re.MULTILINE,
)

# Reader per arm prefix.
CALLERS = {"aa_hg19": "aa", "aa_hg38": "aa", "coral": "coral"}

# Assembly name as written in the .md provenance table -> the token used in file names.
REFVERSIONS = {"GRCh37": "hg19", "GRCh38": "hg38", "hg19": "hg19", "hg38": "hg38"}


def find_runs(root):
    """Collect every run directory holding reconstruction graphs.

    Args:
        root: Validated-event root, one ``<SAMPLE>/<modality>/<SRR>/`` per run.

    Returns:
        List of ``(run_dir, source_dir)`` sorted by path. A run whose ``source/``
        holds no ``*_graph.txt`` -- one that inherits the consensus rather than
        carrying a reconstruction -- is left out.
    """
    runs = []
    for source in sorted(root.glob("*/*/*/source")):
        if any(source.glob("*_graph.txt")):
            runs.append((source.parent, source))
        else:
            log.info("no graph files under %s, skipping", source)
    return runs


def read_provenance(run_dir):
    """Read the arm and reference assembly of a run from its ``.md``.

    Args:
        run_dir: The ``<SRR>/`` directory; its provenance file is the sibling
            ``<SRR>.md``.

    Returns:
        (arm, refversion), e.g. ``("aa_hg38", "hg38")``.

    Raises:
        FileNotFoundError: The ``.md`` is absent.
        ValueError: It carries no primary-reconstruction row, or an assembly
            name absent from ``REFVERSIONS``.
    """
    md = run_dir.with_suffix(".md")
    if not md.exists():
        raise FileNotFoundError(f"no provenance file {md}")
    m = _PRIMARY_RE.search(md.read_text())
    if m is None:
        raise ValueError(f"no primary reconstruction row in {md}")
    reference = m["reference"]
    if reference not in REFVERSIONS:
        raise ValueError(f"unknown reference {reference!r} in {md}")
    return m["arm"], REFVERSIONS[reference]


def build_run(run_dir, source_dir, min_span=50):
    """Read one run's graphs, refine the extremities and write the two tables.

    Args:
        run_dir: Output directory, the run's own ``<SRR>/``.
        source_dir: Directory of ``*_graph.txt`` for that run.
        min_span: Merge extremities closer than this many bases.

    Returns:
        (adjacency_path, extremity_path).

    Raises:
        ValueError: The arm on the source file names has no reader in
            ``CALLERS``, or disagrees with the arm in the provenance file.
    """
    srr = run_dir.name
    arm, refversion = read_provenance(run_dir)
    graphs = sorted(source_dir.glob("*_graph.txt"))
    arms = {_ARM_RE.match(g.name)["arm"] for g in graphs if _ARM_RE.match(g.name)}
    if arms != {arm}:
        raise ValueError(f"{srr}: provenance says arm {arm!r}, file names say {arms}")
    if arm not in CALLERS:
        raise ValueError(f"{srr}: no reader for arm {arm!r}; have {sorted(CALLERS)}")

    caller = CALLERS[arm]
    log.info("%s: %d %s graphs, %s", srr, len(graphs), arm, refversion)
    adj, ext = read_adjacency(str(source_dir), caller=caller)
    adj, ext = refine_extremities(adj, ext, min_span=min_span)

    adj_path = run_dir / f"{srr}.{refversion}.adjacencies.tsv"
    ext_path = run_dir / f"{srr}.{refversion}.extremity.tsv"
    select_adjacency_columns(adj).to_csv(adj_path, sep="\t", index=False, na_rep="NA")
    select_extremity_columns(ext).to_csv(ext_path, sep="\t", index=False, na_rep="NA")
    log.info("%s: %d adjacencies, %d extremities", srr, len(adj), len(ext))
    return adj_path, ext_path


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("-s", "--min-span", type=int, default=50)
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)

    written = []
    for run_dir, source_dir in find_runs(args.root):
        written.extend(build_run(run_dir, source_dir, min_span=args.min_span))
    for path in written:
        print(path)


if __name__ == "__main__":
    main()
