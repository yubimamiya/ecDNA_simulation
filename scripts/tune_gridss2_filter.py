#!/usr/bin/env python3
"""Sweep one GRIDSS2 quality cut and report how much of CoRAL each setting recovers.

The packaged reader keeps ``FILTER=PASS`` only, which on the COLO320 runs discards
assembly-poor records carrying QUAL in the thousands -- junctions CoRAL calls from
long reads. This walks a single global knob, the breakpoint QUAL floor, and reports
the call-set size and the CoRAL agreement at each setting, so an operating point is
chosen from the whole curve rather than from the junctions one happens to like.

Author: Runpeng Luo (2026-08-19)

Dependencies:
    python >= 3.10, numpy, pandas

Usage:
    python scripts/tune_gridss2_filter.py -s SRR -c CORAL_SRR --vcf VCF
                                          [-q Q [Q ...]] [--floor F] [--write Q]
                                          [-o OUT] [-w WINDOW] [-v]
            -s/--srr        # the Illumina run being filtered
            -c/--coral-srr  # the matched CoRAL run supplying the comparison set
            --vcf           # VCF to read; may be pre-filtered to --floor
            -q/--quals      # QUAL thresholds to sweep, default 50 100 250 500 1000
            --floor         # QUAL the --vcf was already cut at, default 50
            --write         # also write the processed tables at PASS|QUAL>=this
            -o/--out        # directory for the written tables, default beside the run
            -w/--window     # breakend match window in bp, default 100
            -v/--verbose

Inputs
    --vcf                                          GRIDSS2 VCF, any FILTER
    <ROOT>/*/*/<CORAL_SRR>/<SRR>.hg38.{adjacencies,extremity}.tsv
Parameters
    quals: every threshold must be >= floor, else the sweep would report a recall
        the pre-filtered VCF cannot support
    window: two adjacencies agree when both breakends share contig and ORIENT and
        lie within this many bases, either pairing round
Outputs:
    <OUT>/filter_sweep.<SRR>.tsv                   one row per threshold, with FN and
                                                   the two false-positive proxies
    <OUT>/gridss2.adjacency.<SRR>.tsv              when --write is given
    <OUT>/gridss2.extremity.<SRR>.tsv              when --write is given
Notes/References:
    QUAL is the only knob swept, deliberately. GRIDSS assigns one breakpoint score
    to both mate records, so a QUAL cut never orphans a mate, and PASS already
    implies QUAL >= variantcalling.minScore (50.0) -- so the QUAL family is nested
    and contains the PASS set, which makes the curve monotone and comparable.
    ``pass_only``/``min_as``/``min_ras`` are all switched off so the cut is the
    only thing selecting records.

    CoRAL is a comparison set, not truth: it is a different BioSample on a
    different platform, and it carries junctions GRIDSS2 should not be expected to
    reproduce. Agreement is reported, not precision and recall.

    GRIDSS2: Cameron et al., Genome Biol 22:202, 2021. doi:10.1186/s13059-021-02423-x
    CoRAL: Zhu et al., Genome Res 34(9):1344, 2024. doi:10.1101/gr.279131.124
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
from schema import select_adjacency_columns, select_extremity_columns  # noqa: E402

log = logging.getLogger("tune_gridss2_filter")

DEFAULT_ROOT = REPO / "data" / "COLO320" / "evaluation"
DEFAULT_QUALS = (50, 100, 250, 500, 1000)


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ev = _load("ev", REPO / "scripts" / "eval_gridss2_vs_validated.py")


def matched_call_mask(calls, coral, window):
    """Mask over ``calls`` marking every one a CoRAL adjacency agrees with.

    Loops over the comparison set rather than the call set, because the call set
    is up to four orders of magnitude larger.

    Args:
        calls: Call adjacencies with ``POS0-i``.
        coral: CoRAL adjacencies with ``POS0-i``.
        window: Tolerance in bases.

    Returns:
        Boolean numpy array aligned to ``calls``.
    """
    c = {k: calls[k].to_numpy() for k in calls.columns}
    hit = np.zeros(len(calls), dtype=bool)
    for _, r in coral.iterrows():
        direct = _ends_agree(c, r, 1, 1, window) & _ends_agree(c, r, 2, 2, window)
        swap = _ends_agree(c, r, 1, 2, window) & _ends_agree(c, r, 2, 1, window)
        hit |= direct | swap
    return hit


def _ends_agree(c, coral_row, ci, li, window):
    same = (c[f"#CHR-{ci}"] == coral_row[f"#CHR-{li}"]) & (
        c[f"ORIENT-{ci}"] == coral_row[f"ORIENT-{li}"]
    )
    d = np.abs(c[f"POS0-{ci}"].astype("int64") - int(coral_row[f"POS0-{li}"]))
    return same & (d <= window)


def load_coral(root, coral_srr, ref="hg38"):
    """Load the CoRAL comparison set with POS0 on both sides.

    Args:
        root: Validated-event root.
        coral_srr: The CoRAL run accession.
        ref: Assembly token in the file names.

    Returns:
        (adjacencies, oriented_breakends, run_dir).

    Raises:
        FileNotFoundError: The run carries no tables.
    """
    hits = sorted(root.glob(f"*/*/{coral_srr}/{coral_srr}.{ref}.adjacencies.tsv"))
    if not hits:
        raise FileNotFoundError(f"no CoRAL tables for {coral_srr} under {root}")
    run = hits[0].parent
    adj = ev.oriented_ends(
        pd.read_csv(hits[0], sep="\t"),
        pd.read_csv(run / f"{coral_srr}.{ref}.extremity.tsv", sep="\t"),
    )
    return adj, ev.explode_oriented_ends(adj, "coral"), run


def build(adj_all, qual=None, keep_pass=False, min_span=50):
    """Select adjacencies by QUAL and/or the caller's own verdict, then refine.

    Args:
        adj_all: Wide adjacency frame from ``read_gridss``, unfiltered.
        qual: Keep adjacencies scoring at least this; ``None`` selects none on
            score alone.
        keep_pass: Also keep every ``FILTER=PASS`` adjacency whatever it scores.
        min_span: Merge extremities closer than this many bases.

    Returns:
        (adjacency, extremity) after refinement.

    Raises:
        ValueError: Neither criterion was given, which would select nothing.
    """
    if qual is None and not keep_pass:
        raise ValueError("build needs a QUAL floor, keep_pass, or both")
    mask = adj_all["QUAL"] >= qual if qual is not None else adj_all["IS_PASS"]
    if keep_pass and qual is not None:
        mask = mask | adj_all["IS_PASS"]
    sub = adj_all[mask].reset_index(drop=True)
    return refine_extremities(sub, explode_extremities(sub), min_span=min_span)


def score(adj, ext, coral_adj, coral_ends, window, footprint=None):
    """Agreement of one call set with the CoRAL comparison set.

    Args:
        adj: Call adjacency table.
        ext: Call extremity table.
        coral_adj: CoRAL adjacencies with POS0 on both sides.
        coral_ends: CoRAL oriented breakends.
        window: Tolerance in bases.
        footprint: CoRAL amplicon intervals. Calls outside them are counted
            separately, because CoRAL asserts nothing there and an unmatched call
            outside the footprint is not evidence of anything.

    Returns:
        Dict of counts and rates. ``FN`` is CoRAL adjacencies no call agrees with;
        ``FP_FOOTPRINT`` is calls inside the footprint that no CoRAL adjacency
        agrees with -- a proxy, since CoRAL is a comparison set and not truth.
    """
    calls = ev.oriented_ends(adj, ext)
    call_ends = ev.explode_oriented_ends(calls, "gridss2")
    a = ev.match_adjacencies(coral_adj, calls, window)["DETECTED"]
    e = ev.match_extremities(coral_ends, call_ends, window)["DETECTED"]

    hit = matched_call_mask(calls, coral_adj, window)
    inside = (
        ev.in_footprint(calls, footprint).to_numpy()
        if footprint is not None and not footprint.empty
        else np.ones(len(calls), dtype=bool)
    )
    return {
        "N_ADJ": len(adj),
        "N_EXT": len(ext),
        "N_CORAL_ADJ": len(coral_adj),
        "N_CORAL_ADJ_MATCHED": int(a.sum()),
        "CORAL_ADJ_RATE": round(float(a.mean()), 4),
        "FN": int((~a).sum()),
        "N_CORAL_EXT": len(coral_ends),
        "N_CORAL_EXT_MATCHED": int(e.sum()),
        "CORAL_EXT_RATE": round(float(e.mean()), 4),
        "FN_EXT": int((~e).sum()),
        "N_CALL_MATCHED": int(hit.sum()),
        "FP_GENOME": int((~hit).sum()),
        "N_CALL_IN_FOOTPRINT": int(inside.sum()),
        "FP_FOOTPRINT": int((inside & ~hit).sum()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-s", "--srr", required=True)
    parser.add_argument("-c", "--coral-srr", required=True)
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument(
        "-q", "--quals", type=int, nargs="+", default=list(DEFAULT_QUALS)
    )
    parser.add_argument("--floor", type=int, default=50)
    parser.add_argument("--write", type=int, default=None)
    parser.add_argument("-o", "--out", type=Path, required=True)
    parser.add_argument("-w", "--window", type=int, default=100)
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)

    bad = [q for q in args.quals if q < args.floor]
    if bad:
        sys.exit(f"thresholds {bad} are below the VCF's floor {args.floor}")
    args.out.mkdir(parents=True, exist_ok=True)

    coral_adj, coral_ends, coral_run = load_coral(args.root, args.coral_srr)
    footprint = ev.amplicon_footprint(coral_run)
    log.info("CoRAL footprint: %d intervals", len(footprint))
    log.info(
        "%s: comparing against %d CoRAL adjacencies / %d breakends",
        args.srr,
        len(coral_adj),
        len(coral_ends),
    )

    adj_all = read_gridss(str(args.vcf), pass_only=False, min_as=0, min_ras=0)
    log.info("%s: %d adjacencies at QUAL >= %d", args.srr, len(adj_all), args.floor)

    # NB: PASS is not nested inside a high QUAL cut -- a PASS record may score
    # below it -- so the union of the two is swept as its own family.
    plan = [("PASS", None, True)]
    plan += [(f"QUAL>={q}", q, False) for q in sorted(args.quals, reverse=True)]
    plan += [(f"PASS|QUAL>={q}", q, True) for q in sorted(args.quals, reverse=True)]

    rows = []
    for rule, q, keep_pass in plan:
        adj, ext = build(adj_all, qual=q, keep_pass=keep_pass)
        rows.append(
            {
                "SRR": args.srr,
                "RULE": rule,
                "QUAL": q if q is not None else pd.NA,
                **score(adj, ext, coral_adj, coral_ends, args.window, footprint),
            }
        )
        log.info(
            "%s: %d adjacencies, CoRAL adj %s ext %s",
            rule,
            len(adj),
            rows[-1]["CORAL_ADJ_RATE"],
            rows[-1]["CORAL_EXT_RATE"],
        )

    for q in sorted(args.quals, reverse=True):
        adj, ext = build(adj_all, q)
        rows.append(
            {
                "SRR": args.srr,
                "RULE": f"QUAL>={q}",
                "QUAL": q,
                **score(adj, ext, coral_adj, coral_ends, args.window),
            }
        )
        log.info(
            "QUAL>=%d: %d adjacencies, CoRAL %s",
            q,
            len(adj),
            rows[-1]["CORAL_ADJ_RATE"],
        )

    summary = pd.DataFrame(rows)
    p = args.out / f"filter_sweep.{args.srr}.tsv"
    summary.to_csv(p, sep="\t", index=False, na_rep="NA")
    written = [p]

    if args.write is not None:
        adj, ext = build(adj_all, qual=args.write, keep_pass=True)
        a = args.out / f"gridss2.adjacency.{args.srr}.tsv"
        e = args.out / f"gridss2.extremity.{args.srr}.tsv"
        select_adjacency_columns(adj).to_csv(a, sep="\t", index=False, na_rep="NA")
        select_extremity_columns(ext).to_csv(e, sep="\t", index=False, na_rep="NA")
        written += [a, e]
        log.info("wrote the QUAL>=%d tables: %d adjacencies", args.write, len(adj))

    print(summary.to_string(index=False))
    for path in written:
        print(path.resolve())


if __name__ == "__main__":
    main()
