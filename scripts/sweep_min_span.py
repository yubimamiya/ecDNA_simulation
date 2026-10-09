#!/usr/bin/env python3
"""Sweep the extremity merge window against the CoRAL agreement, per quality rule.

``refine_extremities`` collapses breakends closer than ``min_span`` into one graph
node. Widening it merges more of the short-range call noise into single nodes, but
only the ``(+,-)``/``(-,+)`` self-loops that result are dropped as reference
geometry -- same-orientation ones are kept, because that is what a foldback looks
like. So a wider window does not simply clean up; it can convert noise into
foldbacks. This measures what it actually does to the false-negative and
false-positive counts, crossed with the quality rule and with a span floor on
intra-chromosomal adjacencies.

Author: Runpeng Luo (2026-08-19)

Dependencies:
    python >= 3.10, numpy, pandas

Usage:
    python scripts/sweep_min_span.py -s SRR -c CORAL_SRR --vcf VCF -o OUT
                                     [--spans S [S ...]] [--rules R [R ...]]
                                     [--local-floors F [F ...]] [-w WINDOW] [-v]
            -s/--srr           # the Illumina run being filtered
            -c/--coral-srr     # the matched CoRAL run supplying the comparison set
            --vcf              # VCF to read; may be pre-filtered
            --spans            # min_span values, default 0 50 100 150 200
            --rules            # quality rules, default PASS QUAL>=500 QUAL>=250
            --local-floors     # intra-chromosomal span floors in bp, default 0 1000
            -w/--window        # breakend match window in bp, default 100
            -o/--out           # output directory
            -v/--verbose

Inputs
    --vcf                                          GRIDSS2 VCF, any FILTER
    <ROOT>/*/*/<CORAL_SRR>/<SRR>.hg38.{adjacencies,extremity}.tsv
Parameters
    spans: 0 disables merging entirely and is the control
    local_floors: applied after refinement, dropping intra-chromosomal adjacencies
        whose breakends are closer than the floor; 0 disables it
Outputs:
    <OUT>/min_span_sweep.<SRR>.tsv   one row per (rule, min_span, local floor)
Notes/References:
    The prefiltered VCF must contain every record any listed rule needs. A cut of
    ``QUAL >= 250 or FILTER == PASS`` is lossless for the default rules, because
    ``variantcalling.breakpointLowQuality = 500.0`` means a PASS breakpoint already
    scores at least 500.

    FP is a proxy: calls inside CoRAL's own amplicon intervals that no CoRAL
    adjacency agrees with. CoRAL is a different BioSample on a different platform,
    so an unmatched call is not necessarily an error.
"""

from __future__ import annotations

import argparse
import importlib.util
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "build_adjacency_graph"))

from io_adjacency import explode_extremities, refine_extremities  # noqa: E402
from read_gridss import read_gridss  # noqa: E402

log = logging.getLogger("sweep_min_span")

DEFAULT_ROOT = REPO / "data" / "COLO320" / "evaluation"
DEFAULT_SPANS = (0, 50, 100, 150, 200)
DEFAULT_RULES = ("PASS", "QUAL>=500", "QUAL>=250")
DEFAULT_FLOORS = (0, 1000)


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


tn = _load("tn", REPO / "scripts" / "tune_gridss2_filter.py")
ev = tn.ev


# GRIDSS filter tags that are about breakend assembly rather than evidence or
# geometry. These are the ones that reject high-QUAL amplicon junctions.
ASSEMBLY_TAGS = frozenset(
    {
        "NO_ASSEMBLY",
        "SINGLE_ASSEMBLY",
        "ASSEMBLY_BIAS",
        "ASSEMBLY_ONLY",
        "ASSEMBLY_TOO_FEW_READ",
        "ASSEMBLY_TOO_SHORT",
    }
)


def _assembly_only_failure(filter_value):
    """True when a record fails GRIDSS only on assembly criteria."""
    tags = {t for t in str(filter_value).split(";") if t and t != "PASS"}
    return not (tags - ASSEMBLY_TAGS)


def select(adj_all, rule):
    """Rows of the read frame a quality rule keeps.

    Args:
        adj_all: Wide adjacency frame from ``read_gridss``.
        rule: ``"PASS"``, ``"QUAL>=<n>"``, or ``"PASS-minus-assembly"`` -- every
            GRIDSS criterion except the assembly ones, which are what reject
            high-scoring amplicon junctions.

    Returns:
        The selected sub-frame, index reset.

    Raises:
        ValueError: The rule is not one of the two understood forms.
    """
    if rule == "PASS":
        return adj_all[adj_all["IS_PASS"]].reset_index(drop=True)
    if rule == "PASS-minus-assembly":
        keep = adj_all["FILTER"].map(_assembly_only_failure)
        return adj_all[keep].reset_index(drop=True)
    if rule.startswith("QUAL>="):
        return adj_all[adj_all["QUAL"] >= float(rule[6:])].reset_index(drop=True)
    raise ValueError(f"unknown rule {rule!r}")


def apply_floor(adj, floor):
    """Drop intra-chromosomal adjacencies whose breakends are closer than ``floor``."""
    if floor <= 0:
        return adj
    inter = (adj["#CHR-1"] != adj["#CHR-2"]).to_numpy()
    d = np.abs(
        adj["START-2"].to_numpy(dtype="int64") - adj["START-1"].to_numpy(dtype="int64")
    )
    return adj[inter | (d >= floor)].reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-s", "--srr", required=True)
    parser.add_argument("-c", "--coral-srr", required=True)
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("--spans", type=int, nargs="+", default=list(DEFAULT_SPANS))
    parser.add_argument("--rules", nargs="+", default=list(DEFAULT_RULES))
    parser.add_argument(
        "--local-floors", type=int, nargs="+", default=list(DEFAULT_FLOORS)
    )
    parser.add_argument("-w", "--window", type=int, default=100)
    parser.add_argument("-o", "--out", type=Path, required=True)
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)
    args.out.mkdir(parents=True, exist_ok=True)

    coral_adj, coral_ends, coral_run = tn.load_coral(args.root, args.coral_srr)
    footprint = ev.amplicon_footprint(coral_run)
    adj_all = read_gridss(str(args.vcf), pass_only=False, min_as=0, min_ras=0)
    log.info("%s: %d adjacencies read", args.srr, len(adj_all))

    rows = []
    for rule in args.rules:
        base = select(adj_all, rule)
        for span in args.spans:
            adj, ext = refine_extremities(
                base.copy(), explode_extremities(base), min_span=span
            )
            for floor in args.local_floors:
                a = apply_floor(adj, floor)
                e = explode_extremities(a) if floor > 0 else ext
                rows.append(
                    {
                        "SRR": args.srr,
                        "RULE": rule,
                        "MIN_SPAN": span,
                        "LOCAL_FLOOR": floor,
                        **tn.score(a, e, coral_adj, coral_ends, args.window, footprint),
                    }
                )
                r = rows[-1]
                log.info(
                    "%s min_span=%d floor=%d: %d adj, FN %d, FP %d",
                    rule,
                    span,
                    floor,
                    r["N_ADJ"],
                    r["FN"],
                    r["FP_FOOTPRINT"],
                )

    summary = pd.DataFrame(rows)
    p = args.out / f"min_span_sweep.{args.srr}.tsv"
    summary.to_csv(p, sep="\t", index=False, na_rep="NA")
    cols = [
        "RULE",
        "MIN_SPAN",
        "LOCAL_FLOOR",
        "N_ADJ",
        "N_EXT",
        "FN",
        "FN_EXT",
        "FP_FOOTPRINT",
    ]
    print(summary[cols].to_string(index=False))
    print(p.resolve())


if __name__ == "__main__":
    main()
