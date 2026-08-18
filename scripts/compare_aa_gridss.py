#!/usr/bin/env python3
"""Compare the GRIDSS2 call set against AA edge by edge, weighted by AA's own copy count.

``eval_gridss2_vs_validated.py`` scores every discordant edge of the AA graph
equally. AA does not: the same optimisation that writes the graph assigns each
breakpoint edge a predicted copy count, and a large share of the edges it emits
carry a copy count near zero. This script attaches that number to the scored
labels, so agreement can be read against the weight AA itself puts on the edge,
and reports how closely the two callers agree where they do agree.

Author: Runpeng Luo (2026-08-18)

Dependencies:
    python >= 3.10, pandas, numpy

Usage:
    python scripts/compare_aa_gridss.py [-s SRR [SRR ...]] [-r ROOT] [-e EVAL] [-v]
            -s/--srr    # runs to compare, default SRR8236746 SRR9157088
            -r/--root   # validated-event root, default data/COLO320/validated_events
            -e/--eval   # dir of <SRR>.adjacency_eval.tsv, default data/COLO320/my_run/eval_vs_validated
            -m/--merge-window  # bp tolerance joining a label back to its raw AA edge, default 50
            -v/--verbose

Inputs
    <EVAL>/<SRR>.adjacency_eval.tsv                    scored labels, from the eval script
    <ROOT>/*/*/<SRR>/<SRR>.<ref>.extremity.tsv         label breakend positions
    <ROOT>/*/*/<SRR>/source/*_graph.txt                the verbatim AA/CoRAL graphs
Parameters
    merge_window: the label tables were built with refine_extremities(min_span=50),
        so a label position can sit a few bases off its raw AA vertex
Outputs:
    <EVAL>/<SRR>.aa_vs_gridss.tsv        the scored labels plus AA_CN
    <EVAL>/aa_vs_gridss.summary.tsv      detection rate per AA copy-count bin
Notes/References:
    AA writes the breakpoint graph inside ``interval_filter_vertices``, and
    ``runmode='BPGRAPH'`` returns immediately afterwards
    (``bam_to_breakpoint.py``), so the graph -- and therefore every label here --
    is fixed before cycle decomposition runs. The edge's copy count is column 3
    of a ``discordant`` row, the same solve that gives sequence edges theirs.

    AA: Deshpande et al., Nat Commun 10:392, 2019. doi:10.1038/s41467-018-08200-y
    GRIDSS2: Cameron et al., Genome Biol 22:202, 2021. doi:10.1186/s13059-021-02423-x
"""

from __future__ import annotations

import argparse
import logging
import re
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]

log = logging.getLogger("compare_aa_gridss")

DEFAULT_SRRS = ("SRR8236746", "SRR9157088")
DEFAULT_ROOT = REPO / "data" / "COLO320" / "validated_events"
DEFAULT_EVAL = REPO / "data" / "COLO320" / "my_run" / "eval_vs_validated"

_VERTEX = re.compile(r"^(?P<chrom>[^:]+):(?P<pos>-?\d+)(?P<strand>[+-])$")
_AMPLICON = re.compile(r"(amplicon\d+)_graph\.txt$")

# Bin edges on AA's predicted copy count for the edge, and their labels.
CN_BINS = [0.0, 0.5, 2.0, 10.0, np.inf]
CN_LABELS = ["<0.5", "0.5-2", "2-10", ">10"]


def read_aa_edges(source_dir):
    """Read every discordant edge of a run's graphs with its copy count.

    Args:
        source_dir: The run's ``source/`` directory of ``*_graph.txt``.

    Returns:
        DataFrame ``AMP``/``CHR1``/``POS1``/``STR1``/``CHR2``/``POS2``/``STR2``/
        ``CN``/``NREADS``, positions 0-based to match the label tables.
    """
    rows = []
    for path in sorted(source_dir.glob("*_graph.txt")):
        amp = _AMPLICON.search(path.name)
        amp = amp.group(1) if amp else path.stem
        for line in path.read_text().splitlines():
            f = line.split("\t")
            if not f or f[0] != "discordant":
                continue
            v1, v2 = (_VERTEX.match(v) for v in f[1].split("->"))
            rows.append(
                (
                    amp,
                    v1["chrom"],
                    int(v1["pos"]) - 1,
                    v1["strand"],
                    v2["chrom"],
                    int(v2["pos"]) - 1,
                    v2["strand"],
                    float(f[2]),
                    int(f[3]),
                )
            )
    out = pd.DataFrame(
        rows,
        columns=["AMP", "CHR1", "POS1", "STR1", "CHR2", "POS2", "STR2", "CN", "NREADS"],
    )
    log.info("%d discordant edges from %s", len(out), source_dir)
    return out


def attach_cn(labels, edges, window):
    """Join each scored label back to its raw AA edge and take that edge's copy count.

    Args:
        labels: Scored label table carrying ``#CHR-i`` and ``POS0-i``.
        edges: Output of ``read_aa_edges``.
        window: Endpoint tolerance in bases; ties resolve to the highest copy count.

    Returns:
        Series of AA copy counts aligned to ``labels``, NA where nothing joined.
    """
    e = {k: edges[k].to_numpy() for k in edges.columns}
    cn = np.asarray(e["CN"], dtype="float64")

    out = []
    for _, r in labels.iterrows():
        direct = _both_ends(e, r, 1, 2, window)
        swap = _both_ends(e, r, 2, 1, window)
        ok = direct | swap
        out.append(float(cn[ok].max()) if ok.any() else np.nan)
    return pd.Series(out, index=labels.index)


def _both_ends(e, label, i, j, window):
    return _one_end(e, label, 1, i, window) & _one_end(e, label, 2, j, window)


def _one_end(e, label, li, ei, window):
    return (e[f"CHR{ei}"] == label[f"#CHR-{li}"]) & (
        np.abs(e[f"POS{ei}"] - int(label[f"POS0-{li}"])) <= window
    )


def compare_run(srr, root, eval_dir, window):
    """Attach AA copy counts to one run's scored labels and summarise the agreement.

    Args:
        srr: Run accession.
        root: Validated-event root.
        eval_dir: Directory holding ``<SRR>.adjacency_eval.tsv``.
        window: Endpoint tolerance for the copy-count join.

    Returns:
        (annotated_labels, summary_rows, concordance_row).

    Raises:
        FileNotFoundError: The run has no scored table or no label extremities.
    """
    scored = eval_dir / f"{srr}.adjacency_eval.tsv"
    if not scored.exists():
        raise FileNotFoundError(f"no scored table {scored}; run the eval script first")
    labels = pd.read_csv(scored, sep="\t")

    hits = sorted(root.glob(f"*/*/{srr}/{srr}.*.extremity.tsv"))
    if not hits:
        raise FileNotFoundError(f"no extremity table for {srr} under {root}")
    pos = pd.read_csv(hits[0], sep="\t").set_index("EID")["POS0"]
    for i in (1, 2):
        labels[f"POS0-{i}"] = labels[f"EID-{i}"].map(pos).astype("int64")

    labels["AA_CN"] = attach_cn(
        labels, read_aa_edges(hits[0].parent / "source"), window
    )
    labels["AA_CN_BIN"] = pd.cut(labels["AA_CN"], CN_BINS, labels=CN_LABELS)

    # NB: foldbacks have no GRIDSS counterpart and blacklisted loci were never
    # callable, so both are held out of the copy-count breakdown.
    core = labels[
        ~labels["IS_FOLDBACK"] & ~labels["IN_BLACKLIST"] & labels["AA_CN"].notna()
    ]
    rows = []
    for name, grp in core.groupby("AA_CN_BIN", observed=True):
        rows.append(
            {
                "SRR": srr,
                "AA_CN_BIN": str(name),
                "N_TRUTH": len(grp),
                "N_DETECTED": int(grp["DETECTED"].sum()),
                "N_MISSED": int((~grp["DETECTED"]).sum()),
                "DETECTION_RATE": round(float(grp["DETECTED"].mean()), 4),
                "MEDIAN_AA_READS": float(grp["#NOV"].median()),
            }
        )

    det = labels[labels["DETECTED"]]
    conc = {
        "SRR": srr,
        "N_DETECTED": len(det),
        "MEDIAN_OFFSET_BP": float(det["OFFSET_BP"].median()),
        "P95_OFFSET_BP": float(det["OFFSET_BP"].quantile(0.95)),
        "MAX_OFFSET_BP": float(det["OFFSET_BP"].max()),
        "SPEARMAN_SUPPORT": round(
            float(det["#NOV"].corr(det["CALL_NOV"], method="spearman")), 4
        ),
    }
    return labels, rows, conc


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-s", "--srr", nargs="+", default=list(DEFAULT_SRRS))
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument(
        "-e", "--eval", dest="eval_dir", type=Path, default=DEFAULT_EVAL
    )
    parser.add_argument("-m", "--merge-window", type=int, default=50)
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    log.setLevel(logging.INFO)

    rows, concs, written = [], [], []
    for srr in args.srr:
        labels, run_rows, conc = compare_run(
            srr, args.root, args.eval_dir, args.merge_window
        )
        rows += run_rows
        concs.append(conc)
        p = args.eval_dir / f"{srr}.aa_vs_gridss.tsv"
        labels.to_csv(p, sep="\t", index=False, na_rep="NA")
        written.append(p)

    summary = pd.DataFrame(rows)
    p = args.eval_dir / "aa_vs_gridss.summary.tsv"
    summary.to_csv(p, sep="\t", index=False, na_rep="NA")
    written.append(p)

    print("Detection by AA's own predicted copy count (non-foldback, not blacklisted):")
    print(summary.to_string(index=False))
    print("\nAgreement where both callers fire:")
    print(pd.DataFrame(concs).to_string(index=False))
    for path in written:
        print(path.resolve())


if __name__ == "__main__":
    main()
