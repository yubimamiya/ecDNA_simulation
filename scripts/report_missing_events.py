#!/usr/bin/env python3
"""List the AA events GRIDSS2 still misses once blacklisted loci are set aside.

A label GRIDSS2 did not recover is only actionable once you can look at it. This
writes one row per still-missing adjacency and per still-missing breakend,
carrying AA's own predicted copy count for the edge, its read support, and the
path of the AA amplicon plot that shows it, so each can be judged by eye.

Author: Runpeng Luo (2026-08-18)

Dependencies:
    python >= 3.10, pandas

Usage:
    python scripts/report_missing_events.py [-s SRR [SRR ...]] [-r ROOT] [-e EVAL] [-v]
            -s/--srr    # runs to report, default SRR8236746 SRR9157088
            -r/--root   # validated-event root, default data/COLO320/validated_events
            -e/--eval   # dir of the scored tables, default data/COLO320/my_run/eval_vs_validated
            -v/--verbose

Inputs
    <EVAL>/<SRR>.aa_vs_gridss.tsv          scored labels with AA_CN, from compare_aa_gridss.py
    <EVAL>/<SRR>.extremity_eval.tsv        scored breakends, from eval_gridss2_vs_validated.py
    <ROOT>/*/*/<SRR>/amplicons.tsv         per-amplicon classification
    <ROOT>/*/*/<SRR>/plots/index.tsv       plot file per amplicon
Parameters
    none; the scored inputs already fix the match window and the blacklist
Outputs:
    <EVAL>/<SRR>.missing_events.adjacency.tsv   still-missing adjacencies, plot paths attached
    <EVAL>/<SRR>.missing_events.extremity.tsv   still-missing breakends
Notes/References:
    Blacklisted labels are excluded, not reported as misses: GRIDSS2 was handed
    --blacklist and could not call there, so they are a run-configuration result,
    not a caller result. Rerun without the exclude list to recover them.

    AA_CN is the copy count AA's own solve assigned the edge. It is the sharpest
    available discriminator between a reconstruction-carrying junction and a
    graph edge AA itself gave almost no weight.
"""

from __future__ import annotations

import argparse
import logging
import re
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]

log = logging.getLogger("report_missing_events")

DEFAULT_SRRS = ("SRR8236746", "SRR9157088")
DEFAULT_ROOT = REPO / "data" / "COLO320" / "validated_events"
DEFAULT_EVAL = REPO / "data" / "COLO320" / "my_run" / "eval_vs_validated"

# AA names an edge "<amplicon>_<index>" in the label table's AID.
_AID_AMPLICON = re.compile(r"^(amplicon\d+)_")


def run_dir(root, srr):
    """Locate a run's validated-event directory.

    Args:
        root: Validated-event root.
        srr: Run accession.

    Returns:
        The ``<SRR>/`` path.

    Raises:
        FileNotFoundError: No such run under ``root``.
    """
    hits = sorted(root.glob(f"*/*/{srr}"))
    if not hits:
        raise FileNotFoundError(f"no run directory for {srr} under {root}")
    return hits[0]


def plot_index(run):
    """Map amplicon -> its amplicon-view plot paths and classification.

    Args:
        run: The run's ``<SRR>/`` directory.

    Returns:
        DataFrame indexed by amplicon with ``PLOT_PNG``, ``PLOT_PDF``,
        ``CLASSIFICATION``. Empty frame when the run carries no plot index.
    """
    idx = run / "plots" / "index.tsv"
    if not idx.exists():
        return pd.DataFrame(columns=["PLOT_PNG", "PLOT_PDF", "CLASSIFICATION"])
    df = pd.read_csv(idx, sep="\t")
    view = df[df["kind"] == "amplicon_view"]
    out = {}
    for amp, grp in view.groupby("amplicon"):
        png = [f for f in grp["#file"] if f.endswith(".png")]
        pdf = [f for f in grp["#file"] if f.endswith(".pdf")]
        out[amp] = {
            "PLOT_PNG": str((run / "plots" / png[0]).resolve()) if png else "",
            "PLOT_PDF": str((run / "plots" / pdf[0]).resolve()) if pdf else "",
            "CLASSIFICATION": ";".join(sorted(set(grp["classifications"].dropna()))),
        }
    return pd.DataFrame.from_dict(out, orient="index")


def missing_adjacencies(srr, root, eval_dir):
    """Still-missing adjacencies of one run, blacklisted labels excluded.

    Args:
        srr: Run accession.
        root: Validated-event root.
        eval_dir: Directory of the scored tables.

    Returns:
        DataFrame, one row per missing adjacency, sorted by AA copy count.

    Raises:
        FileNotFoundError: The run has no ``aa_vs_gridss`` table.
    """
    path = eval_dir / f"{srr}.aa_vs_gridss.tsv"
    if not path.exists():
        raise FileNotFoundError(f"{path} absent; run compare_aa_gridss.py first")
    d = pd.read_csv(path, sep="\t")
    miss = d[~d["DETECTED"] & ~d["IN_BLACKLIST"]].copy()
    miss["AMPLICON"] = miss["AID"].str.extract(_AID_AMPLICON)[0]

    run = run_dir(root, srr)
    idx = plot_index(run)
    for col in ["PLOT_PNG", "PLOT_PDF", "CLASSIFICATION"]:
        miss[col] = miss["AMPLICON"].map(idx[col]) if col in idx else ""

    miss.insert(0, "SRR", srr)
    cols = [
        "SRR",
        "AID",
        "AMPLICON",
        "CLASSIFICATION",
        "EID-1",
        "#CHR-1",
        "START-1",
        "END-1",
        "ORIENT-1",
        "EID-2",
        "#CHR-2",
        "START-2",
        "END-2",
        "ORIENT-2",
        "#NOV",
        "AA_CN",
        "AA_CN_BIN",
        "IS_FOLDBACK",
        "IN_ECDNA",
        "PLOT_PNG",
        "PLOT_PDF",
    ]
    return miss.reindex(columns=cols).sort_values("AA_CN", ascending=False)


def missing_extremities(srr, root, eval_dir, missing_adj):
    """Still-missing breakends of one run, blacklisted breakends excluded.

    Args:
        srr: Run accession.
        root: Validated-event root.
        eval_dir: Directory of the scored tables.
        missing_adj: Output of ``missing_adjacencies``, used to name the amplicon
            and copy count of the edge each breakend belongs to.

    Returns:
        DataFrame, one row per missing breakend.
    """
    d = pd.read_csv(eval_dir / f"{srr}.extremity_eval.tsv", sep="\t")
    miss = d[~d["DETECTED"]].copy()
    if "BLACKLIST" in miss.columns:
        miss = miss[miss["BLACKLIST"].isna() | (miss["BLACKLIST"] == "")]

    # NB: a breakend can carry several edges; take the highest-CN one.
    owner = {}
    for _, r in missing_adj.iterrows():
        for i in (1, 2):
            eid = r[f"EID-{i}"]
            cn = r["AA_CN"]
            if eid not in owner or (pd.notna(cn) and cn > owner[eid][1]):
                owner[eid] = (r["AMPLICON"], cn, r["PLOT_PNG"], r["CLASSIFICATION"])
    miss["AMPLICON"] = miss["EID"].map(lambda e: owner.get(e, ("", None, "", ""))[0])
    miss["AA_CN"] = miss["EID"].map(lambda e: owner.get(e, ("", None, "", ""))[1])
    miss["CLASSIFICATION"] = miss["EID"].map(
        lambda e: owner.get(e, ("", None, "", ""))[3]
    )
    miss["PLOT_PNG"] = miss["EID"].map(lambda e: owner.get(e, ("", None, "", ""))[2])
    miss.insert(0, "SRR", srr)
    cols = [
        "SRR",
        "EID",
        "#CHR",
        "POS0",
        "ORIENT",
        "AMPLICON",
        "CLASSIFICATION",
        "AA_CN",
        "PLOT_PNG",
    ]
    return miss.reindex(columns=cols).sort_values(["#CHR", "POS0"])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-s", "--srr", nargs="+", default=list(DEFAULT_SRRS))
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument(
        "-e", "--eval", dest="eval_dir", type=Path, default=DEFAULT_EVAL
    )
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)

    written = []
    for srr in args.srr:
        adj = missing_adjacencies(srr, args.root, args.eval_dir)
        ext = missing_extremities(srr, args.root, args.eval_dir, adj)
        log.info(
            "%s: %d missing adjacencies, %d missing breakends", srr, len(adj), len(ext)
        )

        p = args.eval_dir / f"{srr}.missing_events.adjacency.tsv"
        adj.to_csv(p, sep="\t", index=False, na_rep="NA")
        written.append(p)
        p = args.eval_dir / f"{srr}.missing_events.extremity.tsv"
        ext.to_csv(p, sep="\t", index=False, na_rep="NA")
        written.append(p)

        print(f"\n=== {srr}: {len(adj)} missing adjacencies (blacklisted excluded)")
        show = [
            "AID",
            "AMPLICON",
            "CLASSIFICATION",
            "EID-1",
            "EID-2",
            "#NOV",
            "AA_CN",
            "IS_FOLDBACK",
            "IN_ECDNA",
        ]
        print(adj[show].to_string(index=False))
        print(f"\n--- amplicon plots carrying them, {srr}")
        for amp, grp in adj.groupby("AMPLICON"):
            print(
                f"  {amp} ({grp['CLASSIFICATION'].iloc[0]}): "
                f"{len(grp)} missing, AA_CN max {grp['AA_CN'].max():.3g}"
            )
            print(f"    {grp['PLOT_PNG'].iloc[0]}")

    print()
    for p in written:
        print(p.resolve())


if __name__ == "__main__":
    main()
