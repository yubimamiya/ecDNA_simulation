"""
Read AmpliconArchitect breakpoint graphs into the universal adjacency table.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    numpy, pandas

Usage:
    from read_amplicon_architect import read_amplicon_architect
    adj = read_amplicon_architect("data/COLO320/aa_hg38/COLO320DM")

Notes/References:
    AA writes one ``{sample}_amplicon{N}_graph.txt`` per amplicon; this reader
    unions every amplicon of one sample into a single edge list, which is what
    the sample's reconstruction says about its structural junctions as a whole.

    CoRAL writes the same graph, declaring ``BreakpointEdge: StartPosition->
    EndPosition, PredictedCN, NumberOfLongReads`` where AA declares
    ``PredictedCopyCount, NumberOfReadPairs, HomologySizeIfAvailable,
    Homology/InsertionSequence``. The two homology columns are simply absent and
    are read as ``None``; ``#NOV`` then counts long reads, not read pairs.

    The file carries its own column spec in two header lines. Three breakpoint
    edge types:
      discordant  a real structural junction, the only one emitted as an adjacency
      concordant  the reference join at a segment boundary; consumed as #REF
      source      copy-number flux entering the amplicon from an unreconstructed
                  partner, written from the artificial vertex ``chr:-1``

    AA vertices are ``chrom:pos<strand>`` with pos 1-based, and a sequence edge
    runs ``start-`` to ``end+``, so ``-`` is the tail of a segment and ``+`` its
    head. That is the same convention as ORIENT here: AA's concordant edge
    ``chr6:256499+->chr6:256500-`` is exactly the reference adjacency
    ``{(chr, x, +), (chr, x+1, -)}``. Strands are carried through unchanged.

    A discordant edge whose two vertices are identical is a foldback, AA's
    representation of a breakage-fusion-bridge junction. It is a genuine
    self-loop, not an artefact; ``io_adjacency.refine_extremities`` keeps it.

    AmpliconArchitect: Deshpande et al., Nat Commun 10:392 (2019).
      doi:10.1038/s41467-018-08200-y
    Graph file format: https://github.com/AmpliconSuite/AmpliconArchitect
"""

from __future__ import annotations

import glob
import logging
import os
import re

import numpy as np
import pandas as pd

from schema import ADJACENCY_COUNTS

log = logging.getLogger(__name__)

# NB: an AA vertex, e.g. "chr8:127003454-"; pos is -1 on the source vertex.
_VERTEX_RE = re.compile(r"^(?P<chrom>[^:]+):(?P<pos>-?\d+)(?P<strand>[+-])$")

_GRAPH_GLOB = "*_graph.txt"
_GRAPH_NAME_RE = re.compile(r"^(?P<sample>.+)_(?P<amplicon>amplicon\d+)_graph\.txt$")

# BreakpointEdge columns after the endpoint pair, per the file's own header.
_EDGE_COLS = ["CN", "#NOV", "HOMLEN", "HOMSEQ"]

# Every column one graph file contributes, before SAMPLE and AMPLICON.
_GRAPH_COLUMNS = (
    ["EDGE_TYPE"]
    + [f"{c}-{i}" for i in (1, 2) for c in ("#CHR", "POS0", "ORIENT", "EID")]
    + _EDGE_COLS
)

# Fields carried per side with a "-1"/"-2" suffix. The first block is the
# universal per-side evidence io_adjacency.py builds the node list from.
_SIDE_FIELDS = ["EID", "#REF", "#NOV", "VAF"]

# NB: AA marks an absent optional value with this.
_NONE = "None"


def read_amplicon_architect(
    path,
    sample=None,
    include_source=False,
    min_read_support=0,
):
    """Read every AA amplicon graph of one sample into one adjacency dataframe.

    Only ``discordant`` edges become adjacencies. ``concordant`` edges are the
    reference join at each segment boundary, so their read-pair count is the
    reference support of the two vertices they touch and is reported as ``#REF``;
    that is the only place AA states evidence against a junction.

    An extremity keeps AA's own vertex name, so a breakend used by several
    junctions is one node, and ``#NOV`` pools across them in the extremity table.

    Args:
        path: An AA sample directory searched recursively for
            ``*_graph.txt``, or one such file.
        sample: Sample name. Defaults to the one parsed from the file names.
        include_source: Also emit source edges, as rows whose ``*-2`` fields are
            all NA. They are not junctions: the partner was never reconstructed,
            only the copy-number flux into the amplicon is known.
        min_read_support: Drop adjacencies supported by fewer read pairs.

    Returns:
        pandas.DataFrame carrying the universal ``ADJACENCY_COLUMNS``, the
        per-side ``POS0``/``#REF``/``#NOV``/``VAF`` the node list is built from,
        and AA's ``CN``, ``AMPLICON``, ``EDGE_TYPE``, ``HOMLEN``, ``HOMSEQ``.

    Raises:
        FileNotFoundError: No graph file under ``path``.
        ValueError: ``path`` holds graph files for more than one sample and
            ``sample`` was not given, or a vertex cannot be parsed.
    """
    files = _graph_files(path)
    log.info("reading %d amplicon graphs from %s", len(files), path)

    edges = pd.concat([_read_graph(f) for f in files], ignore_index=True)
    samples = sorted(edges["SAMPLE"].unique())
    if sample is None:
        if len(samples) > 1:
            raise ValueError(f"graph files span samples {samples}; pass sample=")
        sample = samples[0]
    edges = edges[edges["SAMPLE"].eq(sample)]
    log.info(
        "%d breakpoint edges, sample=%s: %s",
        len(edges),
        sample,
        edges["EDGE_TYPE"].value_counts().to_dict(),
    )

    ref = _reference_support(edges)
    wanted = ["discordant"] + (["source"] if include_source else [])
    edges = edges[edges["EDGE_TYPE"].isin(wanted)].reset_index(drop=True)

    adj = _assemble(edges, ref)
    n_all = len(adj)
    if min_read_support > 0:
        adj = adj[adj["#NOV"] >= min_read_support]
        log.info(
            "%d/%d adjacencies kept at #NOV >= %d", len(adj), n_all, min_read_support
        )

    adj["SAMPLE"] = sample
    adj = adj.sort_values(
        ["#CHR-1", "POS0-1", "#CHR-2", "POS0-2"],
        key=lambda s: s.map(_chrom_rank) if s.name.startswith("#CHR") else s,
        kind="stable",
    ).reset_index(drop=True)

    foldback = adj["EID-1"].eq(adj["EID-2"]).fillna(False).sum()
    log.info(
        "%d adjacencies over %d amplicons, %d foldbacks",
        len(adj),
        adj["AMPLICON"].nunique(),
        foldback,
    )
    return adj


# ---- graph file reading ---- #


def _graph_files(path):
    """Return the AA graph files under ``path``, or ``[path]`` if it is one."""
    if os.path.isfile(path):
        return [path]
    files = sorted(glob.glob(os.path.join(path, "**", _GRAPH_GLOB), recursive=True))
    if not files:
        raise FileNotFoundError(f"no {_GRAPH_GLOB} under {path}")
    return files


def _read_graph(graph_path):
    """Parse one ``*_graph.txt`` into a frame of breakpoint edges.

    Sequence edges are skipped: they are the amplicon's segments, and every
    breakend they define is already an endpoint of some breakpoint edge.
    """
    name = _GRAPH_NAME_RE.match(os.path.basename(graph_path))
    if name is None:
        raise ValueError(f"unexpected graph file name {graph_path}")

    rows = []
    with open(graph_path) as fh:
        for line in fh:
            part = line.rstrip("\n").split("\t")
            if part[0] not in ("discordant", "concordant", "source"):
                continue
            left, right = part[1].split("->", 1)
            row = {"EDGE_TYPE": part[0]}
            for i, vertex in ((1, left), (2, right)):
                row.update(_parse_vertex(vertex, i, graph_path))
            # NB: CoRAL's breakpoint edges stop after #NOV, with no homology columns.
            fields = part[2:6]
            fields += [_NONE] * (len(_EDGE_COLS) - len(fields))
            for col, value in zip(_EDGE_COLS, fields, strict=True):
                row[col] = value
            rows.append(row)

    # NB: an amplicon of one segment has no breakpoint edge at all.
    out = pd.DataFrame(rows, columns=_GRAPH_COLUMNS)
    out["SAMPLE"] = name["sample"]
    out["AMPLICON"] = name["amplicon"]
    out["CN"] = pd.to_numeric(out["CN"], errors="coerce").astype("float64")
    # NB: AA writes fractional read support on low-copy source edges.
    out["#NOV"] = np.rint(pd.to_numeric(out["#NOV"], errors="coerce")).astype("Int64")
    out["HOMLEN"] = pd.to_numeric(
        out["HOMLEN"].replace(_NONE, None), errors="coerce"
    ).astype("Int64")
    out["HOMSEQ"] = out["HOMSEQ"].replace(_NONE, "")
    return out


def _parse_vertex(vertex, side, graph_path):
    """Decode ``chrom:pos<strand>`` into the side-``side`` locus columns."""
    m = _VERTEX_RE.match(vertex)
    if m is None:
        raise ValueError(f"unparseable vertex {vertex!r} in {graph_path}")
    pos = int(m["pos"])
    return {
        f"#CHR-{side}": m["chrom"],
        # NB: AA positions are 1-based; -1 is the artificial source vertex.
        f"POS0-{side}": pos - 1 if pos > 0 else pd.NA,
        f"ORIENT-{side}": m["strand"],
        f"EID-{side}": f"{m['chrom']}:{pos}{m['strand']}" if pos > 0 else pd.NA,
    }


def _reference_support(edges):
    """Map each vertex touched by a concordant edge to its read-pair count.

    A concordant edge is the reference join at a segment boundary, so its count
    is fragments spanning that locus intact -- ``#REF`` for both of its vertices.
    """
    conc = edges[edges["EDGE_TYPE"].eq("concordant")]
    ref = {}
    for side in (1, 2):
        ref.update(dict(zip(conc[f"EID-{side}"], conc["#NOV"], strict=True)))
    ref.pop(pd.NA, None)
    log.info("%d vertices carry a concordant reference count", len(ref))
    return ref


# ---- adjacency assembly ---- #


def _chrom_rank(chrom):
    """Sort key placing chr1..chr22 before chrX, chrY, chrM, then anything else."""
    base = str(chrom)[3:] if str(chrom).startswith("chr") else str(chrom)
    if base.isdigit():
        return (0, int(base), "")
    return (1, {"X": 0, "Y": 1, "M": 2}.get(base, 3), base)


def _assemble(edges, ref):
    """Order the two sides, attach evidence, and derive the adjacency columns."""
    out = edges.copy()
    for i in (1, 2):
        for col in ("#CHR", "ORIENT", "EID"):
            out[f"{col}-{i}"] = out[f"{col}-{i}"].astype("string")
        out[f"POS0-{i}"] = out[f"POS0-{i}"].astype("Int64")

    # NB: side 1 is the vertex sorting first, so the row is record-order independent.
    key = [
        [
            (_chrom_rank(c), p, o)
            for c, p, o in zip(
                out[f"#CHR-{i}"], out[f"POS0-{i}"], out[f"ORIENT-{i}"], strict=True
            )
        ]
        for i in (1, 2)
    ]
    placed = [out[f"POS0-{i}"].notna().to_numpy() for i in (1, 2)]
    # NB: a source edge carries its unplaced vertex on side 2, never side 1.
    flip = np.array(
        [
            (not p1 and p2) or (p1 and p2 and b < a)
            for a, b, p1, p2 in zip(key[0], key[1], placed[0], placed[1], strict=True)
        ]
    )
    for col in ("#CHR", "POS0", "ORIENT", "EID"):
        left = out[f"{col}-1"].where(~flip, out[f"{col}-2"])
        right = out[f"{col}-2"].where(~flip, out[f"{col}-1"])
        out[f"{col}-1"], out[f"{col}-2"] = left, right
    if flip.any():
        log.info("%d edges written with their vertices swapped", flip.sum())

    for i in (1, 2):
        pos = out[f"POS0-{i}"]
        out[f"START-{i}"] = pos
        # NB: AA reports one position, so the interval is one base unless the
        # edge carries microhomology, which places the junction anywhere in it.
        out[f"END-{i}"] = pos + 1 + out["HOMLEN"].clip(lower=0).fillna(0)
        out[f"#NOV-{i}"] = out["#NOV"]
        out[f"#REF-{i}"] = out[f"EID-{i}"].map(ref).astype("Int64")
        total = out[f"#NOV-{i}"] + out[f"#REF-{i}"]
        out[f"VAF-{i}"] = (out[f"#NOV-{i}"] / total.where(total > 0)).astype("float64")

    out["AID"] = out["AMPLICON"] + "_" + out.groupby("AMPLICON").cumcount().astype(str)
    out["IS_INTRA"] = (
        (out["#CHR-1"].eq(out["#CHR-2"]) & out["EID-2"].notna())
        .fillna(False)
        .astype(bool)
    )
    span = out["POS0-2"] - out["POS0-1"]
    out["SVLEN"] = span.where(out["IS_INTRA"]).astype("float64")

    missing = out[["#REF-1", "#REF-2"]].isna().sum().sum()
    if missing:
        log.info(
            "%d of %d breakends have no concordant edge, #REF is NA",
            missing,
            2 * len(out),
        )

    geometry = [
        f"{c}-{i}" for i in (1, 2) for c in ("#CHR", "START", "END", "POS0", "ORIENT")
    ]
    per_side = [f"{c}-{i}" for c in _SIDE_FIELDS for i in (1, 2)]
    return out.reindex(
        columns=["AID"]
        + geometry
        + ADJACENCY_COUNTS
        + ["IS_INTRA", "SVLEN", "CN", "AMPLICON", "EDGE_TYPE"]
        + per_side
        + ["HOMLEN", "HOMSEQ"]
    )


if __name__ == "__main__":
    import sys

    logging.basicConfig(
        level=logging.INFO, format="%(levelname)s %(name)s: %(message)s"
    )
    adj = read_amplicon_architect(sys.argv[1])
    pd.set_option("display.width", 250, "display.max_columns", 40)
    print(adj.head(20))
