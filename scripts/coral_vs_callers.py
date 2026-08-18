#!/usr/bin/env python3
"""Take every CoRAL adjacency of a COLO320 arm and ask what AA and GRIDSS2 did with it.

CoRAL reconstructs from long reads and is the only one of the three callers whose
graph carries no copy-number-only edges, so its edge list is the natural axis to
cross-tabulate the other two against. For each arm this answers three questions in
sequence: which CoRAL adjacencies AA and GRIDSS2 recover; of those GRIDSS2 misses,
which rest on read evidence rather than depth; and of those, which GRIDSS2 was
forbidden to call, which it called and filtered, and which it never saw at all.

Author: Runpeng Luo (2026-08-18)

Dependencies:
    python >= 3.10, numpy, pandas; gzip on PATH

Usage:
    python scripts/coral_vs_callers.py [-r ROOT] [-c CALLS] [-b BLACKLIST]
                                       [-w WINDOW] [-o OUT] [-v]
            -r/--root       # validated-event root, default data/COLO320/validated_events
            -c/--calls-root # dir of gridss2_<SRR>_{raw,processed}/, default data/COLO320/my_run
            -b/--blacklist  # BED handed to GRIDSS as --blacklist; required for part 3
            -w/--window     # breakend match window in bp, default 100
            -o/--out        # output dir, default <CALLS>/eval_vs_validated
            -v/--verbose

Inputs
    <ROOT>/*/*/<CORAL_SRR>/<SRR>.hg38.{adjacencies,extremity}.tsv        CoRAL edge list
    <ROOT>/*/*/<CORAL_SRR>/<SRR>.hg38.adjacencies.{read_only,cov_only}.tsv  evidence split
    <ROOT>/*/*/<AA_SRR>/<SRR>.hg38.{adjacencies,extremity}.tsv           AA edge list
    <CALLS>/gridss2_<AA_SRR>_processed/gridss2.{adjacency,extremity}.<SRR>.tsv
    <CALLS>/gridss2_<AA_SRR>_raw/gridss.vcf.gz                           every record, unfiltered
Parameters
    window: two adjacencies agree when both breakends share contig and ORIENT and
        lie within this many bases, either pairing round
Outputs:
    <OUT>/<ARM>.coral_vs_callers.tsv        one row per CoRAL adjacency, all verdicts
    <OUT>/coral_vs_callers.summary.tsv      the three cross-tabulations, per arm
Notes/References:
    The GRIDSS2 column is the CURRENT processed call set: FILTER=PASS via
    read_gridss's ``pass_only`` default, and called with --blacklist, so both the
    quality filter and the exclusion are already baked in. Part 3 undoes them one at
    a time against the raw VCF to attribute each miss.

    Miss attribution, in the order it is applied, first match wins:
      blacklist     a breakend lies in the --blacklist BED; GRIDSS2 could not call it
      filtered_out  no blacklist hit, but the raw VCF holds a mate pair joining the
                    two breakends -- the call exists and did not survive FILTER
      absent        no such record anywhere in the raw VCF

    The AA and CoRAL runs are different BioSamples from different BioProjects (see
    compare_aa_coral.py), so CoRAL-only is not by itself an AA error.

    CoRAL: Zhu et al., Genome Res 34(9):1344, 2024. doi:10.1101/gr.279131.124
    AA: Deshpande et al., Nat Commun 10:392, 2019. doi:10.1038/s41467-018-08200-y
    GRIDSS2: Cameron et al., Genome Biol 22:202, 2021. doi:10.1186/s13059-021-02423-x
"""

from __future__ import annotations

import argparse
import importlib.util
import logging
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]

log = logging.getLogger("coral_vs_callers")

DEFAULT_ROOT = REPO / "data" / "COLO320" / "validated_events"
DEFAULT_CALLS = REPO / "data" / "COLO320" / "my_run"

# Arm -> (CoRAL ont run, AA illumina run whose BAM GRIDSS2 also ran on).
ARMS = {
    "COLO320-DM": ("SRR28996228", "SRR8236746"),
    "COLO320-HSR": ("SRR28996227", "SRR9157088"),
}


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ev = _load("ev", REPO / "scripts" / "eval_gridss2_vs_validated.py")
raw = _load("raw", REPO / "scripts" / "check_raw_vcf_presence.py")


def run_dir(root, srr):
    """Locate a run's validated-event directory.

    Args:
        root: Validated-event root.
        srr: Run accession.

    Returns:
        The ``<SRR>/`` path.

    Raises:
        FileNotFoundError: No such run.
    """
    hits = sorted(root.glob(f"*/*/{srr}"))
    if not hits:
        raise FileNotFoundError(f"no run directory for {srr} under {root}")
    return hits[0]


def load_edges(root, srr, ref="hg38"):
    """Load a run's edge list with POS0 attached to both sides."""
    run = run_dir(root, srr)
    return ev.oriented_ends(
        pd.read_csv(run / f"{srr}.{ref}.adjacencies.tsv", sep="\t"),
        pd.read_csv(run / f"{srr}.{ref}.extremity.tsv", sep="\t"),
    )


def evidence_class(root, srr, edges, ref="hg38"):
    """Label each edge read_supported / cov_only / below_read_floor.

    Membership is by ``AID``: the full, read_only and cov_only tables are all built
    by the same reader from the same graphs, so the ids are shared.

    Args:
        root: Validated-event root.
        srr: Run accession.
        edges: The run's full edge list.
        ref: Assembly token in the file names.

    Returns:
        Series aligned to ``edges``.

    Raises:
        FileNotFoundError: The evidence split has not been built for this run.
    """
    run = run_dir(root, srr)
    read_only = run / f"{srr}.{ref}.adjacencies.read_only.tsv"
    cov_only = run / f"{srr}.{ref}.adjacencies.cov_only.tsv"
    if not read_only.exists():
        raise FileNotFoundError(
            f"{read_only} absent; run build_aa_evidence_tables.py first"
        )
    ro = set(pd.read_csv(read_only, sep="\t")["AID"])
    co = set(pd.read_csv(cov_only, sep="\t")["AID"]) if cov_only.exists() else set()
    return edges["AID"].map(
        lambda a: (
            "read_supported"
            if a in ro
            else "cov_only"
            if a in co
            else "below_read_floor"
        )
    )


def attribute_misses(missed, vcf, window):
    """Split GRIDSS2 misses into blacklist / filtered_out / absent.

    Args:
        missed: CoRAL edges GRIDSS2 did not recover, carrying ``IN_BLACKLIST``.
        vcf: The raw ``gridss.vcf.gz`` of the matching Illumina run.
        window: Breakend tolerance in bases.

    Returns:
        DataFrame indexed like ``missed`` with ``MISS_REASON``, ``RAW_ID``,
        ``RAW_FILTER``, ``RAW_QUAL``.
    """
    out = pd.DataFrame(
        index=missed.index,
        columns=["MISS_REASON", "RAW_ID", "RAW_FILTER", "RAW_QUAL"],
        dtype=object,
    )
    out.loc[missed["IN_BLACKLIST"], "MISS_REASON"] = "blacklist"

    todo = missed[~missed["IN_BLACKLIST"]]
    if todo.empty:
        return out

    ends = raw.label_breakends(todo)
    records = raw.collect_records(vcf, ends, window)
    pairs = raw.raw_adjacencies(records)
    presence = raw.adjacency_presence(todo, pairs, window)
    out.loc[todo.index, "MISS_REASON"] = presence["PRESENT"].map(
        {True: "filtered_out", False: "absent"}
    )
    for src, dst in (
        ("BEST_ID", "RAW_ID"),
        ("BEST_FILTER", "RAW_FILTER"),
        ("BEST_QUAL", "RAW_QUAL"),
    ):
        out.loc[todo.index, dst] = presence[src]
    return out


def analyse_arm(arm, coral_srr, aa_srr, root, calls_root, blacklist, window):
    """Run all three cross-tabulations for one arm.

    Args:
        arm: Display name of the arm.
        coral_srr: The CoRAL long-read run.
        aa_srr: The AA Illumina run, whose BAM GRIDSS2 also used.
        root: Validated-event root.
        calls_root: Directory of the GRIDSS2 outputs.
        blacklist: Loaded blacklist frame.
        window: Breakend tolerance in bases.

    Returns:
        (per_adjacency, summary_rows).
    """
    coral = load_edges(root, coral_srr)
    aa = load_edges(root, aa_srr)
    d = calls_root / f"gridss2_{aa_srr}_processed"
    gridss = ev.oriented_ends(
        pd.read_csv(d / f"gridss2.adjacency.{aa_srr}.tsv", sep="\t"),
        pd.read_csv(d / f"gridss2.extremity.{aa_srr}.tsv", sep="\t"),
    )
    log.info(
        "%s: %d CoRAL edges vs %d AA edges and %d GRIDSS2 adjacencies",
        arm,
        len(coral),
        len(aa),
        len(gridss),
    )

    coral["IN_AA"] = ev.match_adjacencies(coral, aa, window)["DETECTED"]
    coral["IN_GRIDSS2"] = ev.match_adjacencies(coral, gridss, window)["DETECTED"]
    coral["EVIDENCE"] = evidence_class(root, coral_srr, coral)
    for i in (1, 2):
        coral[f"BLACKLIST-{i}"] = ev.blacklist_hits(
            coral[f"#CHR-{i}"], coral[f"POS0-{i}"], blacklist
        )
    coral["IN_BLACKLIST"] = (coral["BLACKLIST-1"] != "") | (coral["BLACKLIST-2"] != "")

    missed = coral[~coral["IN_GRIDSS2"] & (coral["EVIDENCE"] == "read_supported")]
    attribution = attribute_misses(
        missed, calls_root / f"gridss2_{aa_srr}_raw" / "gridss.vcf.gz", window
    )
    coral = coral.join(attribution)

    n = len(coral)
    rows = [
        {
            "ARM": arm,
            "PART": "1_recovery",
            "GROUP": "CoRAL adjacencies",
            "N": n,
            "FRAC": 1.0,
        },
        {
            "ARM": arm,
            "PART": "1_recovery",
            "GROUP": "in AA",
            "N": int(coral["IN_AA"].sum()),
            "FRAC": round(float(coral["IN_AA"].mean()), 4),
        },
        {
            "ARM": arm,
            "PART": "1_recovery",
            "GROUP": "in GRIDSS2 (PASS + blacklist)",
            "N": int(coral["IN_GRIDSS2"].sum()),
            "FRAC": round(float(coral["IN_GRIDSS2"].mean()), 4),
        },
        {
            "ARM": arm,
            "PART": "1_recovery",
            "GROUP": "in both",
            "N": int((coral["IN_AA"] & coral["IN_GRIDSS2"]).sum()),
            "FRAC": round(float((coral["IN_AA"] & coral["IN_GRIDSS2"]).mean()), 4),
        },
        {
            "ARM": arm,
            "PART": "1_recovery",
            "GROUP": "in neither",
            "N": int((~coral["IN_AA"] & ~coral["IN_GRIDSS2"]).sum()),
            "FRAC": round(float((~coral["IN_AA"] & ~coral["IN_GRIDSS2"]).mean()), 4),
        },
    ]

    miss_all = coral[~coral["IN_GRIDSS2"]]
    for name, grp in miss_all.groupby("EVIDENCE"):
        rows.append(
            {
                "ARM": arm,
                "PART": "2_evidence_of_misses",
                "GROUP": name,
                "N": len(grp),
                "FRAC": round(len(grp) / len(miss_all), 4)
                if len(miss_all)
                else float("nan"),
            }
        )
    rows.append(
        {
            "ARM": arm,
            "PART": "2_evidence_of_misses",
            "GROUP": "missed by GRIDSS2 (total)",
            "N": len(miss_all),
            "FRAC": 1.0,
        }
    )

    rs = miss_all[miss_all["EVIDENCE"] == "read_supported"]
    for name, grp in rs.groupby("MISS_REASON"):
        rows.append(
            {
                "ARM": arm,
                "PART": "3_miss_attribution",
                "GROUP": name,
                "N": len(grp),
                "FRAC": round(len(grp) / len(rs), 4) if len(rs) else float("nan"),
            }
        )
    rows.append(
        {
            "ARM": arm,
            "PART": "3_miss_attribution",
            "GROUP": "read-supported misses (total)",
            "N": len(rs),
            "FRAC": 1.0,
        }
    )

    coral.insert(0, "ARM", arm)
    coral.insert(1, "WINDOW_BP", window)
    return coral.drop(columns=["POS0-1", "POS0-2"]), rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("-c", "--calls-root", type=Path, default=DEFAULT_CALLS)
    parser.add_argument("-b", "--blacklist", type=Path, default=None)
    parser.add_argument("-w", "--window", type=int, default=100)
    parser.add_argument("-o", "--out", type=Path, default=None)
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    for name in ("coral_vs_callers", "check_raw_vcf_presence", "eval_gridss2"):
        logging.getLogger(name).setLevel(logging.INFO)

    out_dir = args.out or (args.calls_root / "eval_vs_validated")
    out_dir.mkdir(parents=True, exist_ok=True)
    blacklist = ev.load_blacklist(args.blacklist)
    if blacklist.empty:
        log.warning(
            "no --blacklist given; part 3 cannot separate blacklist from absent"
        )

    rows, written = [], []
    for arm, (coral_srr, aa_srr) in ARMS.items():
        table, arm_rows = analyse_arm(
            arm, coral_srr, aa_srr, args.root, args.calls_root, blacklist, args.window
        )
        rows += arm_rows
        p = out_dir / f"{arm}.coral_vs_callers.tsv"
        table.to_csv(p, sep="\t", index=False, na_rep="NA")
        written.append(p)

    summary = pd.DataFrame(rows)
    p = out_dir / "coral_vs_callers.summary.tsv"
    summary.to_csv(p, sep="\t", index=False, na_rep="NA")
    written.append(p)

    for part, grp in summary.groupby("PART"):
        print(f"\n=== {part}")
        print(grp[["ARM", "GROUP", "N", "FRAC"]].to_string(index=False))
    print()
    for path in written:
        print(path.resolve())


if __name__ == "__main__":
    main()
