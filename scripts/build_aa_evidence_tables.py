#!/usr/bin/env python3
"""Split an AA / CoRAL breakpoint graph into its read-evidence and copy-number halves.

AA's graph asserts two different kinds of thing and writes them in one file. Some
breakends rest on a cluster of discordant read pairs, which is what a coverage-blind
caller such as GRIDSS2 also reports. Others rest only on read depth: a source edge
declaring copy-number flux from an unreconstructed partner, or a segment boundary
AA introduced because the meanshift segmentation changed there and no junction
explains it. Comparing a caller against the union of the two is not a fair test of
the caller, so this writes the two halves separately.

Author: Runpeng Luo (2026-08-18)

Dependencies:
    python >= 3.10, numpy, pandas

Usage:
    python scripts/build_aa_evidence_tables.py [-r ROOT] [-n MIN_READS] [-s MIN_SPAN]
                                               [-c MIN_CN_SHIFT] [-v]
            -r/--root          # validated-event root, default data/COLO320/validated_events
            -n/--min-reads     # flat read-pair floor replacing AA's adaptive one, default 3
            -s/--min-span      # extremity merge window in bp, default 50
            -c/--min-cn-shift  # copy-count change making a concordant boundary a
                               #   coverage shift, default 0.5
            -v/--verbose

Inputs
    <ROOT>/<SAMPLE>/<modality>/<SRR>.md                   provenance, arm and reference
    <ROOT>/<SAMPLE>/<modality>/<SRR>/source/*_graph.txt   the verbatim AA / CoRAL graphs
Parameters
    min_reads: keep a discordant edge only when NumberOfReadPairs >= this. AA's own
        floor is 2 and its coverage-shift rescue searches at exactly 2, so 3 is the
        smallest value admitting no edge that could have needed coverage to exist.
    min_span: merge extremities closer than this many bases, as build_adjacency_tables.py
    min_cn_shift: a concordant boundary counts as a coverage-only breakend when the
        flanking sequence edges differ in PredictedCopyCount by at least this
Outputs:
    <ROOT>/.../<SRR>/<SRR>.<ref>.adjacencies.read_only.tsv  ADJACENCY_COLUMNS
    <ROOT>/.../<SRR>/<SRR>.<ref>.extremity.read_only.tsv    EXTREMITY_COLUMNS
    <ROOT>/.../<SRR>/<SRR>.<ref>.adjacencies.cov_only.tsv   ADJACENCY_JOIN, no #NOV
    <ROOT>/.../<SRR>/<SRR>.<ref>.extremity.cov_only.tsv     EID/#CHR/START/END/POS0/REASON
    <ROOT>/aa_evidence_tables.summary.tsv                   counts per run
Notes/References:
    read_only keeps only ``discordant`` edges above a flat read-pair floor. It drops
    AA's coverage-adaptive threshold, ``pair_support_count``, which returns
    ``max(mc[4] * cd / 20.0 * (...) * mc[12], 2)`` with ``cd`` the local meanshift
    copy number (bam_to_breakpoint.py:851-877), and the rescue in
    ``get_sensitive_discordant_edges`` that re-searches an unexplained coverage shift
    with ``pair_support=2`` hard-coded (bam_to_breakpoint.py:1743 onward).

    cov_only holds what has no read pair behind it at all:
      source          a ``source`` edge, written from the artificial vertex ``chr:-1``;
                      copy number enters or leaves the amplicon here with no partner.
                      Emitted as a one-ended adjacency, EID-2 NA, like a single breakend.
      coverage_shift  a ``concordant`` boundary -- the reference join is intact -- whose
                      flanking segments differ in copy count and which no discordant
                      edge touches. AA split the segment there on depth alone.

    ``#REF`` / ``#NOV`` / ``VAF`` are not carried on the cov_only tables. They would be
    fabrications: a source edge's read column counts reads at the boundary, not reads
    supporting a junction, and a coverage shift has no junction to support.

    The two halves are disjoint by construction: a breakend touched by any discordant
    edge is read_only, never cov_only, even when it also carries a source edge. The
    summary reports the overlap so the claim stays checkable.

    AA: Deshpande et al., Nat Commun 10:392, 2019. doi:10.1038/s41467-018-08200-y
    CoRAL: Zhu et al., Genome Res 34(9):1344, 2024. doi:10.1101/gr.279131.124
"""

from __future__ import annotations

import argparse
import logging
import re
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "build_adjacency_graph"))
sys.path.insert(0, str(REPO / "scripts"))

from build_adjacency_tables import CALLERS, find_runs, read_provenance  # noqa: E402
from io_adjacency import explode_extremities, read_adjacency, refine_extremities  # noqa: E402
from schema import (  # noqa: E402
    ADJACENCY_JOIN,
    select_adjacency_columns,
    select_extremity_columns,
)

log = logging.getLogger("build_aa_evidence_tables")

DEFAULT_ROOT = REPO / "data" / "COLO320" / "validated_events"

# AA's own read-pair floor, and the support its coverage-shift rescue searches at.
AA_PAIR_SUPPORT_MIN = 2

_VERTEX = re.compile(r"^(?P<chrom>[^:]+):(?P<pos>-?\d+)(?P<strand>[+-])$")
_AMPLICON = re.compile(r"(amplicon\d+)_graph\.txt$")

COV_ADJACENCY_COLUMNS = ADJACENCY_JOIN
COV_EXTREMITY_COLUMNS = ["EID", "#CHR", "START", "END", "POS0", "REASON"]


def parse_graph(path):
    """Split one graph file into its four edge kinds, vertices decoded.

    Args:
        path: A ``*_graph.txt`` written by AA or CoRAL.

    Returns:
        Dict with ``sequence``/``concordant``/``discordant``/``source``, each a list
        of ``(v1, v2, cn)`` where a vertex is ``(chrom, pos0, strand)`` and ``pos0``
        is the AA 1-based position minus one. The artificial vertex keeps pos -2.
    """
    out = {k: [] for k in ("sequence", "concordant", "discordant", "source")}
    for line in path.read_text().splitlines():
        f = line.split("\t")
        if not f or f[0] not in out:
            continue
        # NB: a sequence edge puts its two vertices in separate columns; every
        # breakpoint edge joins them with "->" in one.
        if f[0] == "sequence":
            v1, v2, cn = _decode(f[1]), _decode(f[2]), float(f[3])
        else:
            v1, v2 = (_decode(v) for v in f[1].split("->"))
            cn = float(f[2])
        out[f[0]].append((v1, v2, cn))
    return out


def _decode(vertex):
    m = _VERTEX.match(vertex)
    return (m["chrom"], int(m["pos"]) - 1, m["strand"])


def _eid(v):
    return f"{v[0]}:{v[1] + 1}{v[2]}"


def coverage_only(source_dir, min_cn_shift=0.5):
    """Collect the breakends of a run that rest on read depth alone.

    Args:
        source_dir: The run's ``source/`` directory of ``*_graph.txt``.
        min_cn_shift: Minimum copy-count change across a concordant boundary for it
            to count as a coverage shift.

    Returns:
        (adjacency, extremity, n_shared). ``adjacency`` holds the source edges as
        one-ended rows; ``extremity`` holds every coverage-only breakend with a
        ``REASON``; ``n_shared`` counts source vertices that a discordant edge also
        touches, which are excluded and belong to the read half.
    """
    adj_rows, ext_rows, shared = [], {}, 0
    for path in sorted(source_dir.glob("*_graph.txt")):
        amp = _AMPLICON.search(path.name)
        amp = amp.group(1) if amp else path.stem
        g = parse_graph(path)

        discordant_v = {v for e in g["discordant"] for v in e[:2]}
        # NB: sequence edges are the segments; index them by their two endpoints.
        cn_at = {}
        for v1, v2, cn in g["sequence"]:
            cn_at[v1] = cn
            cn_at[v2] = cn

        for i, (v1, v2, _cn) in enumerate(g["source"]):
            real = v2 if v1[1] < 0 else v1
            if real in discordant_v:
                shared += 1
                continue
            aid = f"{amp}_source_{i}"
            adj_rows.append(
                {
                    "AID": aid,
                    "EID-1": _eid(real),
                    "#CHR-1": real[0],
                    "START-1": real[1],
                    "END-1": real[1] + 1,
                    "ORIENT-1": real[2],
                    "EID-2": pd.NA,
                    "#CHR-2": pd.NA,
                    "START-2": pd.NA,
                    "END-2": pd.NA,
                    "ORIENT-2": pd.NA,
                }
            )
            ext_rows[_eid(real)] = (real[0], real[1], real[1] + 1, real[1], "source")

        for v1, v2, _cn in g["concordant"]:
            if v1 in discordant_v or v2 in discordant_v:
                continue
            if abs(cn_at.get(v1, 0.0) - cn_at.get(v2, 0.0)) < min_cn_shift:
                continue
            for v in (v1, v2):
                ext_rows.setdefault(
                    _eid(v), (v[0], v[1], v[1] + 1, v[1], "coverage_shift")
                )

    adj = pd.DataFrame(adj_rows, columns=COV_ADJACENCY_COLUMNS)
    ext = pd.DataFrame(
        [(k, *v) for k, v in ext_rows.items()], columns=COV_EXTREMITY_COLUMNS
    ).sort_values(["#CHR", "POS0"], kind="stable")
    return adj, ext.reset_index(drop=True), shared


def build_run(run_dir, source_dir, min_reads=3, min_span=50, min_cn_shift=0.5):
    """Write one run's read_only and cov_only tables.

    Args:
        run_dir: The run's ``<SRR>/`` directory, where the tables are written.
        source_dir: Its ``source/`` directory.
        min_reads: Flat read-pair floor for the read half.
        min_span: Merge extremities closer than this many bases.
        min_cn_shift: Copy-count change defining a coverage shift.

    Returns:
        (paths, stats).

    Raises:
        ValueError: The arm named on the source files has no reader.
    """
    srr = run_dir.name
    arm, refversion = read_provenance(run_dir)
    if arm not in CALLERS:
        raise ValueError(f"{srr}: no reader for arm {arm!r}")

    adj, _ = read_adjacency(str(source_dir), caller=CALLERS[arm])
    n_all = len(adj)
    keep = adj["#NOV"] >= min_reads
    dropped = adj[~keep]

    adj = adj[keep].reset_index(drop=True)
    adj, ext = refine_extremities(adj, explode_extremities(adj), min_span=min_span)

    cov_adj, cov_ext, n_shared = coverage_only(source_dir, min_cn_shift=min_cn_shift)
    # NB: disjointness is enforced in coverage_only; assert it on the written tables.
    overlap = set(cov_ext["EID"]) & set(ext["EID"])
    if overlap:
        raise ValueError(
            f"{srr}: {len(overlap)} breakends in both halves: {sorted(overlap)[:5]}"
        )

    paths = []
    for name, frame, selector in (
        ("adjacencies.read_only", adj, select_adjacency_columns),
        ("extremity.read_only", ext, select_extremity_columns),
        (
            "adjacencies.cov_only",
            cov_adj,
            lambda d: d.reindex(columns=COV_ADJACENCY_COLUMNS),
        ),
        (
            "extremity.cov_only",
            cov_ext,
            lambda d: d.reindex(columns=COV_EXTREMITY_COLUMNS),
        ),
    ):
        p = run_dir / f"{srr}.{refversion}.{name}.tsv"
        selector(frame).to_csv(p, sep="\t", index=False, na_rep="NA")
        paths.append(p)

    stats = {
        "SRR": srr,
        "ARM": arm,
        "REF": refversion,
        "MIN_READS": min_reads,
        "N_DISCORDANT": n_all,
        "N_READ_ONLY_ADJ": len(adj),
        "N_READ_ONLY_EXT": len(ext),
        "N_DROPPED_BY_READ_FLOOR": int((~keep).sum()),
        "MEDIAN_CN_DROPPED": float(dropped["CN"].median())
        if len(dropped)
        else float("nan"),
        "N_COV_ONLY_ADJ": len(cov_adj),
        "N_COV_ONLY_EXT": len(cov_ext),
        "N_COV_ONLY_SOURCE": int((cov_ext["REASON"] == "source").sum()),
        "N_COV_ONLY_SHIFT": int((cov_ext["REASON"] == "coverage_shift").sum()),
        "N_SOURCE_ON_DISCORDANT": n_shared,
    }
    log.info(
        "%s: read_only %d adj / %d ext, cov_only %d adj / %d ext (%d source, %d shift)",
        srr,
        len(adj),
        len(ext),
        len(cov_adj),
        len(cov_ext),
        stats["N_COV_ONLY_SOURCE"],
        stats["N_COV_ONLY_SHIFT"],
    )
    return paths, stats


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("-n", "--min-reads", type=int, default=3)
    parser.add_argument("-s", "--min-span", type=int, default=50)
    parser.add_argument("-c", "--min-cn-shift", type=float, default=0.5)
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)

    written, rows = [], []
    for run_dir, source_dir in find_runs(args.root):
        paths, stats = build_run(
            run_dir,
            source_dir,
            min_reads=args.min_reads,
            min_span=args.min_span,
            min_cn_shift=args.min_cn_shift,
        )
        written += paths
        rows.append(stats)

    summary = pd.DataFrame(rows)
    p = args.root / "aa_evidence_tables.summary.tsv"
    summary.to_csv(p, sep="\t", index=False, na_rep="NA")
    written.append(p)

    print(summary.to_string(index=False))
    for path in written:
        print(path.resolve())


if __name__ == "__main__":
    main()
