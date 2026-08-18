#!/usr/bin/env python3
"""Cross-tabulate the AA and CoRAL adjacency sets of the same COLO320 arm.

The two reconstructions of one arm come from different material: same ATCC line
name, different BioSample, different BioProject, different lab, different platform,
sequenced five years apart. They are a biological replicate of a named line, not a
technical replicate of one library, so an adjacency present in one and absent from
the other is evidence but not proof of a calling artefact -- a genuinely subclonal
junction can differ between stocks. This writes the full cross-tabulation so that
judgement is made on the numbers rather than asserted.

Author: Runpeng Luo (2026-08-18)

Dependencies:
    python >= 3.10, numpy, pandas

Usage:
    python scripts/compare_aa_coral.py [-r ROOT] [-w W [W ...]] [-o OUT] [-v]
            -r/--root   # validated-event root, default data/COLO320/validated_events
            -w/--windows  # breakend match windows in bp, default 10 50 100 500 1000
            --primary-window  # window for the per-adjacency table, default 100
            -o/--out    # output dir, default data/COLO320/my_run/eval_vs_validated
            -v/--verbose

Inputs
    <ROOT>/*/*/<SRR>/<SRR>.<ref>.{adjacencies,extremity}.tsv   both arms' label tables
    <ROOT>/*/*/<SRR>/source/*_graph.txt                        for AA's per-edge copy count
Parameters
    windows: two adjacencies agree when both breakends share contig and ORIENT and
        lie within this many bases, either pairing round
Outputs:
    <OUT>/aa_vs_coral.confusion.tsv        counts per arm, window and stratum
    <OUT>/<ARM>.aa_vs_coral.adjacency.tsv  one row per adjacency of either caller
Notes/References:
    Pairs are fixed by the ``Matched run, other modality`` line of each run's ``.md``.
    Accessions, recorded so the comparison is auditable:
      COLO320-DM   AA  SRR8236746 SAMN10442472 PRJNA506071   Illumina 53.1x Wu 2019
                   CoRAL SRR28996228 SAMN41342326 PRJNA1110283 ONT 20.9x  Zhu 2024
      COLO320-HSR  AA  SRR9157088 SAMN11877743 PRJNA506071   Illumina 59.2x Wu 2019
                   CoRAL SRR28996227 SAMN41342327 PRJNA1110283 ONT 11.2x  Zhu 2024
    Both reconstructions are on GRCh38, so no liftover is involved.

    Neither call set is a superset of the other and neither is a truth set; SHARED /
    AA_ONLY / CORAL_ONLY is the honest summary, not precision and recall.

    AA: Deshpande et al., Nat Commun 10:392, 2019. doi:10.1038/s41467-018-08200-y
    CoRAL: Zhu et al., Genome Res 34(9):1344, 2024. doi:10.1101/gr.279131.124
"""

from __future__ import annotations

import argparse
import importlib.util
import logging
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]

log = logging.getLogger("compare_aa_coral")

DEFAULT_ROOT = REPO / "data" / "COLO320" / "validated_events"
DEFAULT_OUT = REPO / "data" / "COLO320" / "my_run" / "eval_vs_validated"
DEFAULT_WINDOWS = (10, 50, 100, 500, 1000)

# Arm -> (AA illumina run, CoRAL ont run), from each run's provenance .md.
ARMS = {
    "COLO320-DM": ("SRR8236746", "SRR28996228"),
    "COLO320-HSR": ("SRR9157088", "SRR28996227"),
}


def _load(module, path):
    spec = importlib.util.spec_from_file_location(module, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ev = _load("ev", REPO / "scripts" / "eval_gridss2_vs_validated.py")
cg = _load("cg", REPO / "scripts" / "compare_aa_gridss.py")


def load_labels(root, srr):
    """Load one run's edge list with POS0 on both sides and a foldback flag.

    Args:
        root: Validated-event root.
        srr: Run accession.

    Returns:
        (labels, run_dir).

    Raises:
        FileNotFoundError: The run carries no label tables.
    """
    hits = sorted(root.glob(f"*/*/{srr}/{srr}.*.adjacencies.tsv"))
    if not hits:
        raise FileNotFoundError(f"no adjacency table for {srr} under {root}")
    run = hits[0].parent
    ref = hits[0].name.split(".")[1]
    adj = ev.oriented_ends(
        pd.read_csv(hits[0], sep="\t"),
        pd.read_csv(run / f"{srr}.{ref}.extremity.tsv", sep="\t"),
    )
    adj["IS_FOLDBACK"] = adj["EID-1"] == adj["EID-2"]
    return adj, run


def cross_tabulate(aa, coral, window):
    """Mark, for each adjacency of each caller, whether the other caller agrees.

    Args:
        aa: AA edge list with ``POS0-i``.
        coral: CoRAL edge list with ``POS0-i``.
        window: Breakend tolerance in bases.

    Returns:
        (aa_shared, coral_shared), boolean Series aligned to each input.
    """
    return (
        ev.match_adjacencies(aa, coral, window)["DETECTED"],
        ev.match_adjacencies(coral, aa, window)["DETECTED"],
    )


def summarise(arm, window, aa, coral, aa_shared, coral_shared):
    """Counts per stratum for one arm at one window."""
    strata = {
        "all": pd.Series(True, index=aa.index),
        "non_foldback": ~aa["IS_FOLDBACK"],
        "foldback": aa["IS_FOLDBACK"],
        "AA_CN_ge_0.5": aa["AA_CN"] >= 0.5,
        "AA_CN_lt_0.5": aa["AA_CN"] < 0.5,
    }
    rows = []
    for name, mask in strata.items():
        n = int(mask.sum())
        shared = int((aa_shared & mask).sum())
        rows.append(
            {
                "ARM": arm,
                "WINDOW_BP": window,
                "STRATUM": name,
                "N_AA": n,
                "N_SHARED": shared,
                "N_AA_ONLY": n - shared,
                "FRAC_AA_REPRODUCED": round(shared / n, 4) if n else float("nan"),
                # NB: CoRAL-only is a property of the whole set, not of an AA stratum.
                "N_CORAL": len(coral) if name == "all" else pd.NA,
                "N_CORAL_ONLY": int((~coral_shared).sum()) if name == "all" else pd.NA,
            }
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("-o", "--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument(
        "-w", "--windows", type=int, nargs="+", default=list(DEFAULT_WINDOWS)
    )
    parser.add_argument("--primary-window", type=int, default=100)
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)
    args.out.mkdir(parents=True, exist_ok=True)
    windows = sorted(set(args.windows) | {args.primary_window})

    rows, written = [], []
    for arm, (aa_srr, coral_srr) in ARMS.items():
        aa, aa_run = load_labels(args.root, aa_srr)
        coral, _ = load_labels(args.root, coral_srr)
        aa["AA_CN"] = cg.attach_cn(aa, cg.read_aa_edges(aa_run / "source"), 50)
        log.info("%s: %d AA edges, %d CoRAL edges", arm, len(aa), len(coral))

        primary = None
        for w in windows:
            aa_shared, coral_shared = cross_tabulate(aa, coral, w)
            rows += summarise(arm, w, aa, coral, aa_shared, coral_shared)
            if w == args.primary_window:
                primary = (aa_shared, coral_shared)

        aa_out = aa.drop(columns=["POS0-1", "POS0-2"]).copy()
        aa_out["CALLER"] = "AA"
        aa_out["SHARED"] = primary[0].values
        aa_out["STATUS"] = aa_out["SHARED"].map({True: "shared", False: "AA_only"})
        coral_out = coral.drop(columns=["POS0-1", "POS0-2"]).copy()
        coral_out["CALLER"] = "CoRAL"
        coral_out["SHARED"] = primary[1].values
        coral_out["STATUS"] = coral_out["SHARED"].map(
            {True: "shared", False: "CoRAL_only"}
        )
        both = pd.concat([aa_out, coral_out], ignore_index=True)
        both.insert(0, "ARM", arm)
        both.insert(1, "WINDOW_BP", args.primary_window)
        p = args.out / f"{arm}.aa_vs_coral.adjacency.tsv"
        both.to_csv(p, sep="\t", index=False, na_rep="NA")
        written.append(p)

    summary = pd.DataFrame(rows)
    p = args.out / "aa_vs_coral.confusion.tsv"
    summary.to_csv(p, sep="\t", index=False, na_rep="NA")
    written.append(p)

    print(summary[summary["WINDOW_BP"] == args.primary_window].to_string(index=False))
    for path in written:
        print(path.resolve())


if __name__ == "__main__":
    main()
