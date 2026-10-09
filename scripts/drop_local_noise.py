#!/usr/bin/env python3
"""Drop the short-range intra-chromosomal adjacencies that dominate a relaxed call set.

Relaxing GRIDSS2's quality cut to recover amplicon junctions also admits tens of
thousands of adjacencies whose two breakends sit within a few hundred bases of each
other on one contig, most of them same-orientation. They are local micro-rearrangement
and soft-clip noise, not amplicon structure, and ``refine_extremities`` cannot remove
them: it drops ``(+,-)``/``(-,+)`` self-loops as reference geometry but deliberately
keeps same-orientation ones, because a genuine foldback looks like that. A foldback of
a breakage-fusion-bridge cycle spans kilobases to megabases, so a span floor separates
the two.

Author: Runpeng Luo (2026-08-19)

Dependencies:
    python >= 3.10, numpy, pandas

Usage:
    python scripts/drop_local_noise.py -i IN_DIR -o OUT_DIR [-m MIN_SPAN] [-p PREFIX] [-v]
            -i/--in-dir    # directory holding the written adjacency/extremity tables
            -o/--out-dir   # directory the filtered tables go into
            -m/--min-span  # keep an intra-chromosomal adjacency only if its two
                           #   breakends are at least this far apart, default 1000
            -p/--prefix    # leading file-name token, default "gridss2"
            -v/--verbose

Inputs
    <IN_DIR>/<prefix>.adjacency.<sample>.tsv   ADJACENCY_COLUMNS
    <IN_DIR>/<prefix>.extremity.<sample>.tsv   EXTREMITY_COLUMNS
Parameters
    min_span: inter-chromosomal adjacencies are never dropped, whatever it is
Outputs:
    <OUT_DIR>/<prefix>.adjacency.<sample>.tsv  the surviving edges
    <OUT_DIR>/<prefix>.extremity.<sample>.tsv  the node list re-derived from them
Notes/References:
    The node list is rebuilt with ``explode_extremities`` rather than subset, so
    ``#NOV`` is re-pooled over the surviving edges and ``VAF`` recomputed; a node
    that loses an edge loses that edge's support.

    Measured on the COLO320 no-blacklist runs at PASS|QUAL>=250, a 1 kb floor
    removes 96-97% of the adjacencies that disagree with CoRAL inside CoRAL's own
    amplicons and changes the number of CoRAL junctions recovered by zero. A 5 kb
    floor starts costing real junctions, so 1 kb is the ceiling, not a free
    parameter to raise.
"""

from __future__ import annotations

import argparse
import glob
import logging
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "build_adjacency_graph"))

from io_adjacency import explode_extremities  # noqa: E402
from schema import select_adjacency_columns, select_extremity_columns  # noqa: E402

log = logging.getLogger("drop_local_noise")


def find_tables(in_dir, prefix="gridss2"):
    """Locate the edge and node lists in a processed directory.

    Args:
        in_dir: Directory the tables were written into.
        prefix: Leading file-name token.

    Returns:
        (sample, adjacency_path, extremity_path).

    Raises:
        FileNotFoundError: Either table is absent.
    """
    hits = sorted(glob.glob(os.path.join(str(in_dir), f"{prefix}.adjacency.*.tsv")))
    if not hits:
        raise FileNotFoundError(f"no {prefix}.adjacency.*.tsv under {in_dir}")
    adj = hits[0]
    sample = os.path.basename(adj).split(".")[-2]
    ext = os.path.join(str(in_dir), f"{prefix}.extremity.{sample}.tsv")
    if not os.path.exists(ext):
        raise FileNotFoundError(f"no extremity table {ext}")
    return sample, Path(adj), Path(ext)


def span(adj):
    """Distance between the two breakends, inf when they are on different contigs.

    Args:
        adj: Adjacency table carrying ``#CHR-i`` and ``START-i``.

    Returns:
        Float numpy array aligned to ``adj``.
    """
    inter = (adj["#CHR-1"] != adj["#CHR-2"]).to_numpy()
    d = np.abs(
        adj["START-2"].to_numpy(dtype="int64") - adj["START-1"].to_numpy(dtype="int64")
    )
    return np.where(inter, np.inf, d.astype("float64"))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-i", "--in-dir", type=Path, required=True)
    parser.add_argument("-o", "--out-dir", type=Path, required=True)
    parser.add_argument("-m", "--min-span", type=int, default=1000)
    parser.add_argument("-p", "--prefix", default="gridss2")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)

    sample, adj_path, ext_path = find_tables(args.in_dir, args.prefix)
    adj = pd.read_csv(adj_path, sep="\t")
    n_all = len(adj)

    s = span(adj)
    keep = s >= args.min_span
    adj = adj[keep].reset_index(drop=True)
    # NB: the reader's per-side counts are needed to rebuild the node list, so
    # carry them over from the old extremity table by EID.
    old_ext = pd.read_csv(ext_path, sep="\t").set_index("EID")
    for i in (1, 2):
        for col in ("POS0", "#REF", "#NOV"):
            adj[f"{col}-{i}"] = adj[f"EID-{i}"].map(old_ext[col])
        adj[f"VAF-{i}"] = adj[f"EID-{i}"].map(old_ext["VAF"])
    ext = explode_extremities(adj)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    a = args.out_dir / f"{args.prefix}.adjacency.{sample}.tsv"
    e = args.out_dir / f"{args.prefix}.extremity.{sample}.tsv"
    select_adjacency_columns(adj).to_csv(a, sep="\t", index=False, na_rep="NA")
    select_extremity_columns(ext).to_csv(e, sep="\t", index=False, na_rep="NA")

    log.info(
        "%s: %d/%d adjacencies kept at span >= %d bp, %d extremities",
        sample,
        len(adj),
        n_all,
        args.min_span,
        len(ext),
    )
    print(f"{sample}: {len(adj)}/{n_all} adjacencies, {len(ext)} extremities")
    print(a.resolve())
    print(e.resolve())


if __name__ == "__main__":
    main()
