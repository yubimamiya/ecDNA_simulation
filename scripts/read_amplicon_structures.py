"""
Read AmpliconArchitect / CoRAL reconstructions into tidy interval and edge tables.

Author: Runpeng Luo (2026-09-03)

Dependencies:
    pandas

Usage:
    from read_amplicon_structures import (
        read_amplicon_intervals, read_sequence_edges, read_breakpoint_edges,
        read_feature_intervals, read_result_table,
    )

Inputs
    sample_dir: <arm>/<SAMPLE>/ holding <SAMPLE>_reconstruction_results/ with
        <SAMPLE>_amplicon{N}_graph.txt and <SAMPLE>_amplicon{N}_cycles.txt.
    project_dir: <arm>/_project/ holding *_result_table.tsv and the
        *classification_bed_files/ directory written by AmpliconClassifier.
Outputs
    DataFrames in 0-based half-open coordinates (BED convention).
Notes/References:
    AmpliconArchitect: Deshpande et al., Nat Commun 10:392 (2019).
      doi:10.1038/s41467-018-08200-y
    CoRAL: Zhu et al., Genome Res 34(9):1344 (2024). doi:10.1101/gr.279131.124
    AmpliconClassifier: https://github.com/AmpliconSuite/AmpliconClassifier

    Both tools write the same `*_graph.txt`. Positions in it, and in the
    `Interval`/`Segment` lines of `*_cycles.txt`, are 1-based inclusive; the
    classification BED files are already 0-based half-open. Every table this
    module returns is 0-based half-open.

    The CN column is `PredictedCopyCount`/`NumberReadsMapped` under AA and
    `PredictedCN`/`NumberOfLongReads` under CoRAL; both are read as CN/SUPPORT.
    CoRAL emits no `source` edge and AA no `PathConstraint` section, so the
    per-graph counts of those are what separates the two arms.

    A structural adjacency is a `discordant` edge. `concordant` is the reference
    join at a segment bound and `source` is copy-number flux entering the
    amplicon from an unreconstructed partner, written from the vertex `chr:-1`.
    SUPPORT is read as a float: AA writes a fractional pseudo-count on a source
    edge that carries no read support.

    build_adjacency_graph/read_amplicon_architect.py reads the same graphs into
    the repo's universal adjacency schema; this module keeps the sequence edges
    and the raw sections instead.
"""

from __future__ import annotations

import glob
import logging
import os
import re

import pandas as pd

log = logging.getLogger(__name__)

_GRAPH_NAME_RE = re.compile(r"^(?P<sample>.+)_(?P<amplicon>amplicon\d+)_graph\.txt$")
_CYCLES_NAME_RE = re.compile(r"^(?P<sample>.+)_(?P<amplicon>amplicon\d+)_cycles\.txt$")
_BED_NAME_RE = re.compile(
    r"^(?P<sample>.+)_(?P<amplicon>amplicon\d+)_(?P<klass>.+)_(?P<idx>\d+)_intervals\.bed$"
)
_VERTEX_RE = re.compile(r"^(?P<chrom>[^:]+):(?P<pos>-?\d+)(?P<strand>[+-])$")


def _reconstruction_dir(sample_dir):
    """Locate the *_reconstruction_results directory under a sample directory."""
    hits = sorted(glob.glob(os.path.join(sample_dir, "*_reconstruction_results")))
    if not hits:
        raise FileNotFoundError(f"no *_reconstruction_results under {sample_dir}")
    return hits[0]


def _amplicon_no(amplicon):
    return int(amplicon.removeprefix("amplicon"))


def _split_sections(graph_path):
    """Split a *_graph.txt into {section header word: [line, ...]}."""
    sections, current = {}, None
    with open(graph_path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if re.match(r"^[A-Z][A-Za-z]*:", line):
                current = line.split(":", 1)[0]
                sections[current] = []
            elif current is not None:
                sections[current].append(line)
    return sections


def read_sequence_edges(sample_dir, verbose=False):
    """Read every amplicon's SequenceEdge section into one segment table.

    Args:
        sample_dir: Directory holding <SAMPLE>_reconstruction_results/.
        verbose: Log one line per graph file read.

    Returns:
        DataFrame with SAMPLE, AMPLICON, AMPLICON_NO, #CHR, START, END, CN,
        COVERAGE, SIZE, SUPPORT; one row per sequence edge, 0-based half-open.

    Raises:
        FileNotFoundError: No *_reconstruction_results or no *_graph.txt in it.
    """
    rows = []
    for graph_path in _graph_files(sample_dir):
        match = _GRAPH_NAME_RE.match(os.path.basename(graph_path))
        sections = _split_sections(graph_path)
        for line in sections.get("SequenceEdge", []):
            kind, start, end, cn, coverage, size, support = line.split("\t")[:7]
            if kind != "sequence":
                continue
            chrom, start_pos, _ = _parse_vertex(start)
            _, end_pos, _ = _parse_vertex(end)
            rows.append(
                {
                    "SAMPLE": match["sample"],
                    "AMPLICON": match["amplicon"],
                    "AMPLICON_NO": _amplicon_no(match["amplicon"]),
                    "#CHR": chrom,
                    "START": start_pos - 1,
                    "END": end_pos,
                    "CN": float(cn),
                    "COVERAGE": float(coverage),
                    "SIZE": int(size),
                    "SUPPORT": float(support),
                }
            )
        if verbose:
            log.info(
                "read %s: %d sequence edges", os.path.basename(graph_path), len(rows)
            )
    return _sorted_frame(rows, ["SAMPLE", "AMPLICON_NO", "#CHR", "START"])


def read_breakpoint_edges(sample_dir, verbose=False):
    """Read every amplicon's BreakpointEdge section into one edge table.

    Args:
        sample_dir: Directory holding <SAMPLE>_reconstruction_results/.
        verbose: Log one line per graph file read.

    Returns:
        DataFrame with SAMPLE, AMPLICON, AMPLICON_NO, EDGE_TYPE, the two vertex
        triples (#CHR-1/POS-1/ORIENT-1 and -2), CN and SUPPORT. Vertex positions
        stay 1-based, as they name a base rather than span one; the source
        vertex keeps its sentinel position -1.

    Raises:
        FileNotFoundError: No *_reconstruction_results or no *_graph.txt in it.
    """
    rows = []
    for graph_path in _graph_files(sample_dir):
        match = _GRAPH_NAME_RE.match(os.path.basename(graph_path))
        sections = _split_sections(graph_path)
        for line in sections.get("BreakpointEdge", []):
            fields = line.split("\t")
            edge_type, endpoints, cn, support = (
                fields[0],
                fields[1],
                fields[2],
                fields[3],
            )
            left, right = endpoints.split("->")
            chrom1, pos1, orient1 = _parse_vertex(left)
            chrom2, pos2, orient2 = _parse_vertex(right)
            rows.append(
                {
                    "SAMPLE": match["sample"],
                    "AMPLICON": match["amplicon"],
                    "AMPLICON_NO": _amplicon_no(match["amplicon"]),
                    "EDGE_TYPE": edge_type,
                    "#CHR-1": chrom1,
                    "POS-1": pos1,
                    "ORIENT-1": orient1,
                    "#CHR-2": chrom2,
                    "POS-2": pos2,
                    "ORIENT-2": orient2,
                    "CN": float(cn),
                    "SUPPORT": float(support),
                }
            )
        if verbose:
            log.info(
                "read %s: %d breakpoint edges", os.path.basename(graph_path), len(rows)
            )
    return _sorted_frame(
        rows, ["SAMPLE", "AMPLICON_NO", "EDGE_TYPE", "#CHR-1", "POS-1"]
    )


def read_amplicon_intervals(sample_dir, verbose=False):
    """Read the `Interval` lines of every *_cycles.txt: the amplicon hulls.

    Args:
        sample_dir: Directory holding <SAMPLE>_reconstruction_results/.
        verbose: Log one line per cycles file read.

    Returns:
        DataFrame with SAMPLE, AMPLICON, AMPLICON_NO, INTERVAL_NO, #CHR, START,
        END; 0-based half-open.

    Raises:
        FileNotFoundError: No *_reconstruction_results or no *_cycles.txt in it.
    """
    recon = _reconstruction_dir(sample_dir)
    paths = sorted(glob.glob(os.path.join(recon, "*_cycles.txt")))
    if not paths:
        raise FileNotFoundError(f"no *_cycles.txt under {recon}")
    rows = []
    for path in paths:
        match = _CYCLES_NAME_RE.match(os.path.basename(path))
        if match is None:
            continue
        with open(path) as handle:
            for line in handle:
                if not line.startswith("Interval\t"):
                    continue
                _, interval_no, chrom, start, end = line.rstrip("\n").split("\t")[:5]
                rows.append(
                    {
                        "SAMPLE": match["sample"],
                        "AMPLICON": match["amplicon"],
                        "AMPLICON_NO": _amplicon_no(match["amplicon"]),
                        "INTERVAL_NO": int(interval_no),
                        "#CHR": chrom,
                        "START": int(start) - 1,
                        "END": int(end),
                    }
                )
        if verbose:
            log.info("read %s", os.path.basename(path))
    return _sorted_frame(rows, ["SAMPLE", "AMPLICON_NO", "#CHR", "START"])


def read_cycle_counts(sample_dir):
    """Count the cycles and path constraints each amplicon carries.

    Args:
        sample_dir: Directory holding <SAMPLE>_reconstruction_results/.

    Returns:
        DataFrame with SAMPLE, AMPLICON, AMPLICON_NO, N_CYCLES, MAX_CYCLE_CN,
        N_PATH_CONSTRAINTS.
    """
    recon = _reconstruction_dir(sample_dir)
    rows = []
    for path in sorted(glob.glob(os.path.join(recon, "*_cycles.txt"))):
        match = _CYCLES_NAME_RE.match(os.path.basename(path))
        if match is None:
            continue
        copy_counts = []
        with open(path) as handle:
            for line in handle:
                if line.startswith("Cycle="):
                    field = dict(
                        p.split("=", 1)
                        for p in line.rstrip("\n").split(";")
                        if "=" in p
                    )
                    copy_counts.append(float(field["Copy_count"]))
        graph_path = os.path.join(
            recon, f"{match['sample']}_{match['amplicon']}_graph.txt"
        )
        constraints = 0
        if os.path.exists(graph_path):
            constraints = len(_split_sections(graph_path).get("PathConstraint", []))
        rows.append(
            {
                "SAMPLE": match["sample"],
                "AMPLICON": match["amplicon"],
                "AMPLICON_NO": _amplicon_no(match["amplicon"]),
                "N_CYCLES": len(copy_counts),
                "MAX_CYCLE_CN": max(copy_counts) if copy_counts else float("nan"),
                "N_PATH_CONSTRAINTS": constraints,
            }
        )
    return _sorted_frame(rows, ["SAMPLE", "AMPLICON_NO"])


def read_feature_intervals(project_dir, sample=None, verbose=False):
    """Read AmpliconClassifier's per-feature interval BEDs.

    A feature is the classified structure (ecDNA, BFB, Linear, ...) carved out of
    an amplicon, so its intervals are a subset of that amplicon's hull.

    Args:
        project_dir: The arm's _project directory.
        sample: Keep only this sample name; None keeps every sample in the
            project.
        verbose: Log the directory and the number of BED files read.

    Returns:
        DataFrame with SAMPLE, AMPLICON, AMPLICON_NO, FEATURE_ID, CLASS, #CHR,
        START, END; 0-based half-open, as written.

    Raises:
        FileNotFoundError: No *classification_bed_files directory.
    """
    hits = sorted(glob.glob(os.path.join(project_dir, "*classification_bed_files")))
    if not hits:
        raise FileNotFoundError(f"no *classification_bed_files under {project_dir}")
    bed_dir = hits[0]
    rows = []
    paths = sorted(glob.glob(os.path.join(bed_dir, "*_intervals.bed")))
    for path in paths:
        match = _BED_NAME_RE.match(os.path.basename(path))
        if match is None or (sample is not None and match["sample"] != sample):
            continue
        bed = pd.read_csv(path, sep="\t", header=None, names=["#CHR", "START", "END"])
        for _, row in bed.iterrows():
            rows.append(
                {
                    "SAMPLE": match["sample"],
                    "AMPLICON": match["amplicon"],
                    "AMPLICON_NO": _amplicon_no(match["amplicon"]),
                    "FEATURE_ID": (
                        f"{match['sample']}_{match['amplicon']}_{match['klass']}_{match['idx']}"
                    ),
                    "CLASS": match["klass"],
                    "#CHR": row["#CHR"],
                    "START": int(row["START"]),
                    "END": int(row["END"]),
                }
            )
    if verbose:
        log.info("read %d interval BEDs from %s", len(paths), bed_dir)
    return _sorted_frame(rows, ["SAMPLE", "AMPLICON_NO", "FEATURE_ID", "#CHR", "START"])


def read_result_table(project_dir, sample=None):
    """Read the project's AmpliconClassifier master feature table.

    Args:
        project_dir: The arm's _project directory.
        sample: Keep only this `Sample name`; None keeps every sample.

    Returns:
        The `*_result_table.tsv` as a DataFrame.

    Raises:
        FileNotFoundError: No *_result_table.tsv in project_dir.
    """
    hits = sorted(glob.glob(os.path.join(project_dir, "*_result_table.tsv")))
    if not hits:
        raise FileNotFoundError(f"no *_result_table.tsv under {project_dir}")
    table = pd.read_csv(hits[0], sep="\t")
    if sample is not None:
        table = table[table["Sample name"] == sample].reset_index(drop=True)
    return table


def _graph_files(sample_dir):
    recon = _reconstruction_dir(sample_dir)
    paths = [
        p
        for p in sorted(glob.glob(os.path.join(recon, "*_graph.txt")))
        if _GRAPH_NAME_RE.match(os.path.basename(p))
    ]
    if not paths:
        raise FileNotFoundError(f"no *_graph.txt under {recon}")
    return paths


def _parse_vertex(vertex):
    match = _VERTEX_RE.match(vertex)
    if match is None:
        raise ValueError(f"unparsable vertex {vertex!r}")
    return match["chrom"], int(match["pos"]), match["strand"]


def _sorted_frame(rows, by):
    frame = pd.DataFrame(rows)
    if frame.empty:
        return frame
    return frame.sort_values(by).reset_index(drop=True)
