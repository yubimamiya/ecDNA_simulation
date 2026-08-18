#!/usr/bin/env python
"""
Caller-independent assembly, refinement and I/O of the adjacency graph tables.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    numpy, pandas

Usage:
    from io_adjacency import read_adjacency, refine_extremities, write_adjacency
    adj, ext = read_adjacency(vcf_path, caller="gridss2", pass_only=True)
    adj, ext = refine_extremities(adj, ext, min_span=50)
    write_adjacency(adj, ext, out_dir)

    python io_adjacency.py <vcf> <out_dir> [caller]
            vcf         # caller VCF, plain or bgzipped
            out_dir     # directory the two TSVs are written into
            caller      # key of READERS, default "gridss2"

Inputs
    vcf_path: a caller VCF one of the read_{caller} readers understands
Parameters
    min_span: extremities closer than this many bases are one graph node
Outputs:
    {prefix}.adjacency.{sample}.tsv: the edge list, ADJACENCY_COLUMNS
    {prefix}.extremity.{sample}.tsv: the node list, EXTREMITY_COLUMNS
Notes/References:
    A read_{caller} reader reports every quality-passing adjacency the caller
    made and nothing else. Everything that reshapes the graph -- collapsing
    co-located extremities into one node, dropping adjacencies that collapse to
    a self-loop -- happens here, once, identically for every caller.
    The two schemas are defined in schema.py and documented in README.md.
"""

from __future__ import annotations

import logging
import os

import numpy as np
import pandas as pd

from read_amplicon_architect import read_amplicon_architect
from read_gridss import read_gridss
from schema import (
    EXTREMITY_COUNTS,
    select_adjacency_columns,
    select_extremity_columns,
)

log = logging.getLogger(__name__)

# Reader per caller. Each takes a path and returns the wide adjacency frame:
# ADJACENCY_COLUMNS, per-side POS0/#REF/#NOV/VAF, plus its own native fields.
# NB: CoRAL writes AA's breakpoint-graph format, so one reader serves both.
READERS = {
    "gridss2": read_gridss,
    "aa": read_amplicon_architect,
    "coral": read_amplicon_architect,
}

# Universal per-side columns every reader emits, suffixed "-1" and "-2".
_SIDE_COLUMNS = ["EID", "#CHR", "START", "END", "POS0", "#REF", "#NOV", "VAF"]

# Geometry of an extremity, rewritten on both tables when nodes are merged.
_LOCUS_COLUMNS = ["#CHR", "START", "END", "POS0"]

# NB: merged extremity ids are the member ids joined by this.
EID_SEP = "|"


def read_adjacency(path, caller="gridss2", **reader_kwargs):
    """Read a caller's output into the adjacency edge list and extremity node list.

    Args:
        path: What the reader takes -- a VCF for ``gridss2``, an AA sample
            directory of ``*_graph.txt`` for ``aa``.
        caller: Key of ``READERS`` selecting the reader.
        **reader_kwargs: Passed to the reader, e.g. ``pass_only``, ``min_qual``.

    Returns:
        (adjacency, extremity). The adjacency frame is wide: universal columns
        plus every caller-native field. The extremity frame is exactly
        ``EXTREMITY_COLUMNS``.

    Raises:
        KeyError: ``caller`` has no reader.
    """
    if caller not in READERS:
        raise KeyError(f"no reader for caller {caller!r}; have {sorted(READERS)}")
    adj = READERS[caller](path, **reader_kwargs)
    return adj, explode_extremities(adj)


def explode_extremities(adj_df):
    """Derive the extremity node list from the adjacency edge list.

    One row per distinct ``EID``. Sides of unmated records, whose ``EID-2`` is
    NA, contribute nothing. Where several adjacency sides share an ``EID`` --
    always after ``refine_extremities``, and for any caller that reuses one
    breakend across adjacencies -- their evidence is pooled: ``#REF`` is the
    largest reference support seen at the locus, never the sum, because the same
    reference fragments span every side of it, while ``#NOV`` is summed over
    distinct ``AID``, because distinct adjacencies are supported by distinct
    fragments but the two sides of one adjacency report the same fragments.

    Args:
        adj_df: Adjacency table carrying ``AID`` and ``_SIDE_COLUMNS`` for both
            sides.

    Returns:
        DataFrame with exactly ``EXTREMITY_COLUMNS``, sorted by locus.

    Raises:
        KeyError: A required column is missing.
    """
    missing = [
        f"{c}-{i}" for i in (1, 2) for c in _SIDE_COLUMNS if f"{c}-{i}" not in adj_df
    ]
    if "AID" not in adj_df.columns:
        missing.append("AID")
    if missing:
        raise KeyError(f"adjacency table is missing columns {missing}")

    sides = [
        adj_df[[f"{c}-{i}" for c in _SIDE_COLUMNS]]
        .set_axis(_SIDE_COLUMNS, axis=1)
        .assign(AID=adj_df["AID"].values)
        for i in (1, 2)
    ]
    out = pd.concat(sides, ignore_index=True)
    out = out[out["EID"].notna()].reset_index(drop=True)
    for col in ["START", "END", "POS0"] + EXTREMITY_COUNTS:
        out[col] = pd.to_numeric(out[col], errors="coerce").astype("Int64")

    order = _chrom_order(adj_df)
    node = out.groupby("EID", sort=False).agg(
        {"#CHR": "first", "START": "min", "END": "max", "POS0": "first", "#REF": "max"}
    )
    node["#NOV"] = (
        out.drop_duplicates(["EID", "AID"]).groupby("EID", sort=False)["#NOV"].sum()
    )
    if len(node) != len(out):
        log.info("%d adjacency sides on %d extremities", len(out), len(node))

    node = node.reset_index()
    total = node["#NOV"] + node["#REF"]
    node["VAF"] = (node["#NOV"] / total.where(total > 0)).astype("float64")
    node = node.sort_values(
        ["#CHR", "POS0"],
        key=lambda s: s.map(order) if s.name == "#CHR" else s,
        kind="stable",
    ).reset_index(drop=True)
    return select_extremity_columns(node)


def refine_extremities(adj_df, ext_df, min_span=50, drop_self_loops=True):
    """Collapse extremities that are too close to be distinct into single nodes.

    A caller reports one extremity per record, so a breakend seen through two
    events, or an indel-scale call reported alongside the rearrangement it sits
    in, appears as several loci a few bases apart. They are one node of the
    adjacency graph. Extremities are swept in genome order and merged while the
    next ``POS0`` lies within ``min_span`` of the running mean of the cluster so
    far, giving a merged node whose ``START``/``END`` is the union of its
    members' confidence intervals and whose ``POS0`` is their mean. The merged
    ``EID`` is the member ids joined by ``EID_SEP``, so the caller's records stay
    recoverable from it.

    Sweeping per chromosome rather than per chromosome arm is the same partition
    here: a centromere is megabases wide, so no ``min_span`` window spans one.

    An adjacency whose two extremities land in the same node became a self-loop.
    Only the ``(+,-)`` and ``(-,+)`` ones are dropped: those are reference
    geometry, which is what an indel-scale intra-chromosomal call collapses to,
    and they add no connectivity. A same-orientation self-loop is a foldback, the
    signature of a breakage-fusion-bridge cycle, and is always kept.

    Args:
        adj_df: Adjacency table from a reader or ``read_adjacency``.
        ext_df: Matching extremity table; must cover every ``EID`` in ``adj_df``.
        min_span: Merge extremities closer than this many bases. 0 disables
            merging and returns the inputs unchanged.
        drop_self_loops: Drop adjacencies whose two sides landed in one node with
            opposite orientations. Foldbacks are kept either way.

    Returns:
        (adjacency, extremity) with merged ids and geometry on both, the
        extremity table re-derived from the surviving adjacencies.

    Raises:
        ValueError: ``adj_df`` references an ``EID`` absent from ``ext_df``.
    """
    if min_span <= 0:
        log.info("min_span=%d, no extremity merging", min_span)
        return adj_df, ext_df

    locus, mapping = _merge_loci(ext_df, min_span)
    adj = adj_df.copy()
    for i in (1, 2):
        eid = adj[f"EID-{i}"]
        unknown = eid.notna() & ~eid.isin(set(mapping))
        if unknown.any():
            raise ValueError(
                f"{unknown.sum()} EID-{i} values are absent from the extremity table"
            )
        merged = eid.map(mapping)
        adj[f"EID-{i}"] = merged
        for col in _LOCUS_COLUMNS:
            value = merged.map(locus[col])
            if col != "#CHR":
                value = pd.to_numeric(value, errors="coerce").astype("Int64")
            adj[f"{col}-{i}"] = value

    if "IS_INTRA" in adj.columns:
        adj["IS_INTRA"] = adj["#CHR-1"].eq(adj["#CHR-2"])
    if "SVLEN" in adj.columns:
        span = pd.to_numeric(adj["POS0-2"], errors="coerce") - pd.to_numeric(
            adj["POS0-1"], errors="coerce"
        )
        adj["SVLEN"] = span.where(adj["IS_INTRA"]).astype("float64")

    same = adj["EID-1"].eq(adj["EID-2"]) & adj["ORIENT-1"].eq(adj["ORIENT-2"])
    loop = (adj["EID-1"].eq(adj["EID-2"]) & adj["EID-2"].notna()).fillna(False)
    foldback = (loop & same).fillna(False)
    if loop.any():
        log.info(
            "%d self-loops after merging: %d reference geometry%s, %d foldbacks kept",
            loop.sum(),
            (loop & ~foldback).sum(),
            " dropped" if drop_self_loops else "",
            foldback.sum(),
        )
        if drop_self_loops:
            adj = adj[~(loop & ~foldback)]

    order = _chrom_order(adj)
    adj = adj.sort_values(
        ["#CHR-1", "POS0-1", "#CHR-2", "POS0-2"],
        key=lambda s: s.map(order) if s.name.startswith("#CHR") else s,
        kind="stable",
    ).reset_index(drop=True)

    key = list(
        zip(adj["EID-1"], adj["ORIENT-1"], adj["EID-2"], adj["ORIENT-2"], strict=True)
    )
    if len(set(key)) != len(key):
        log.warning(
            "%d adjacencies duplicate another (EID-1, ORIENT-1, EID-2, ORIENT-2)",
            len(key) - len(set(key)),
        )

    ext = explode_extremities(adj)
    log.info("%d adjacencies on %d extremities after refinement", len(adj), len(ext))
    return adj, ext


def write_adjacency(adj_df, ext_df, out_dir, sample_id=None, prefix="gridss2"):
    """Write the edge list and node list as TSVs, reduced to the universal schema.

    Caller-native columns are not written; keep ``adj_df`` to inspect them.

    Args:
        adj_df: Adjacency table.
        ext_df: Extremity table.
        out_dir: Directory to write into; created if absent.
        sample_id: Short sample name used in the file names. Defaults to the part
            of ``adj_df["SAMPLE"]`` before the first dot, e.g. "SRR28996238" from
            "SRR28996238.cs.rmdup.bam".
        prefix: Leading file-name token, normally the caller.

    Returns:
        (adjacency_path, extremity_path).
    """
    if sample_id is None:
        sample_id = str(adj_df["SAMPLE"].iloc[0]).split(".")[0]
    os.makedirs(out_dir, exist_ok=True)

    adj_path = os.path.join(out_dir, f"{prefix}.adjacency.{sample_id}.tsv")
    ext_path = os.path.join(out_dir, f"{prefix}.extremity.{sample_id}.tsv")
    select_adjacency_columns(adj_df).to_csv(
        adj_path, sep="\t", index=False, na_rep="NA"
    )
    select_extremity_columns(ext_df).to_csv(
        ext_path, sep="\t", index=False, na_rep="NA"
    )

    log.info("wrote %s", adj_path)
    log.info("wrote %s", ext_path)
    return adj_path, ext_path


# ---- extremity merging ---- #


def _merge_loci(ext_df, min_span):
    """Sweep each chromosome and cluster extremities closer than ``min_span``.

    Returns:
        (locus, mapping). ``locus`` is the merged geometry indexed by the merged
        ``EID``; ``mapping`` sends every input ``EID`` to the merged one.
    """
    ext = ext_df.sort_values(["#CHR", "POS0"], kind="stable")
    mapping, rows = {}, []

    def flush(chrom, members):
        eids = [str(e) for e in members["EID"]]
        eid = EID_SEP.join(eids)
        mapping.update(dict.fromkeys(eids, eid))
        rows.append(
            {
                "EID": eid,
                "#CHR": chrom,
                "START": int(members["START"].min()),
                "END": int(members["END"].max()),
                "POS0": int(round(members["POS0"].mean())),
                "N": len(eids),
            }
        )

    for chrom, grp in ext.groupby("#CHR", sort=False):
        pos = grp["POS0"].to_numpy(dtype=np.float64)
        head, running = 0, 0.0
        for i in range(len(pos)):
            if i > head and pos[i] - running / (i - head) >= min_span:
                flush(chrom, grp.iloc[head:i])
                head, running = i, 0.0
            running += pos[i]
        if len(pos):
            flush(chrom, grp.iloc[head:])

    locus = pd.DataFrame(rows, columns=_LOCUS_COLUMNS + ["EID", "N"]).set_index("EID")
    sizes = locus["N"]
    log.info(
        "%d extremities merged into %d nodes (largest cluster %d)",
        len(ext),
        len(locus),
        sizes.max() if len(sizes) else 0,
    )
    return locus, mapping


def _chrom_order(adj_df):
    """Map contig to its rank, taken from the order rows appear in ``adj_df``."""
    seen = pd.concat([adj_df["#CHR-1"], adj_df["#CHR-2"]], ignore_index=True).dropna()
    return {c: i for i, c in enumerate(pd.unique(seen))}


if __name__ == "__main__":
    import sys

    logging.basicConfig(
        level=logging.INFO, format="%(levelname)s %(name)s: %(message)s"
    )
    caller = sys.argv[3] if len(sys.argv) > 3 else "gridss2"
    adjacency, extremity = read_adjacency(sys.argv[1], caller=caller, pass_only=True)
    adjacency, extremity = refine_extremities(adjacency, extremity)
    write_adjacency(adjacency, extremity, sys.argv[2], prefix=caller)
