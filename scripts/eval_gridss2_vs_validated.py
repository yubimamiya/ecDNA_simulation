#!/usr/bin/env python3
"""Score processed GRIDSS2 calls against the validated AA/CoRAL adjacency tables.

The validated-event set carries, per sequencing run, the reconstruction's own
edge list and node list (``<SRR>.<ref>.adjacencies.tsv`` / ``.extremity.tsv``).
Those are treated here as the positive label set: every adjacency the published
reconstruction asserts. This script asks, per run, how many of them the GRIDSS2
run recovers. Recall only -- the label set covers the amplicon footprint alone,
so a genome-wide precision against it would be meaningless, and the count of
unmatched GRIDSS2 calls inside the amplicon footprint is reported as context
rather than as false positives.

Author: Runpeng Luo (2026-08-18)

Dependencies:
    python >= 3.10, pandas, numpy

Usage:
    python scripts/eval_gridss2_vs_validated.py [-c CALLS] [-r ROOT] [-o OUT]
                                                [-w W [W ...]] [--primary-window W] [-v]
            -c/--calls-root      # dir of gridss2_<SRR>_processed/, default data/COLO320/my_run
            -r/--root            # validated-event root, default data/COLO320/validated_events
            -o/--out             # output dir, default <CALLS>/eval_vs_validated
            -b/--blacklist       # BED of regions excluded from the GRIDSS2 run
            -w/--windows         # breakend match windows in bp, default 10 50 100 500 1000
            --primary-window     # window used for the per-adjacency detail tables, default 100
            -v/--verbose         # per-run logs

Inputs
    <ROOT>/*/*/<SRR>/<SRR>.<ref>.adjacencies.tsv   label edge list (ADJACENCY_COLUMNS)
    <ROOT>/*/*/<SRR>/<SRR>.<ref>.extremity.tsv     label node list (EXTREMITY_COLUMNS)
    <ROOT>/*/*/<SRR>/ecdna_adjacencies.tsv         used only to flag the ecDNA-feature subset
    <ROOT>/*/*/<SRR>/amplicons.tsv                 amplicon intervals, for the footprint context count
    <CALLS>/gridss2_<SRR>_processed/gridss2.{adjacency,extremity}.<SRR>.tsv   GRIDSS2 tables
    <CALLS>/gridss2_<SRR>_raw/gridss.vcf.gz        header only, to read the assembly the calls are on
    BLACKLIST                                      the --blacklist BED handed to GRIDSS, so the
                                                   misses it was never allowed to make are split out
Parameters
    windows: a truth breakend is recovered if a call breakend of the same
        contig and orientation lies within this many bases of it
    primary_window: the window the per-adjacency and per-extremity tables use
Outputs:
    <OUT>/summary.tsv                        one row per (run, window, level, stratum)
    <OUT>/<SRR>.adjacency_eval.tsv           one row per label adjacency, detected or not
    <OUT>/<SRR>.extremity_eval.tsv           one row per label oriented breakend
    <OUT>/report.md                          the same numbers as a readable table
Notes/References:
    Matching is on the breakend point estimate POS0, contig and ORIENT, with the
    two ends of an adjacency allowed to pair either way round. ORIENT follows the
    RCK convention on both sides ("+" = the local segment ends here), which
    read_gridss and read_amplicon_architect already emit, so no re-polarising is
    needed. Distances use POS0 rather than the START/END confidence interval
    because AA's interval is 1 bp wide and GRIDSS's is at most a few tens of bp,
    both far inside any useful window.

    A run is scored only when the assembly of the calls matches the assembly of
    its labels. Cross-assembly pairs are reported as unscored, not lifted over.

    The ``foldback`` stratum is AA's zero-length self-loop on a single vertex,
    its representation of a breakage-fusion-bridge junction. GRIDSS2 has no such
    record -- a foldback there is an inversion-orientation adjacency between two
    distinct breakends -- so those labels are reported separately rather than
    folded into the headline rate.

    AA: Deshpande et al., Nat Commun 10:392, 2019. doi:10.1038/s41467-018-08200-y
    CoRAL: Zhu et al., Genome Res 34(9):1344, 2024. doi:10.1101/gr.279131.124
    GRIDSS2: Cameron et al., Genome Biol 22:202, 2021. doi:10.1186/s13059-021-02423-x
"""

from __future__ import annotations

import argparse
import gzip
import logging
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]

log = logging.getLogger("eval_gridss2")

DEFAULT_CALLS = REPO / "data" / "COLO320" / "my_run"
DEFAULT_ROOT = REPO / "data" / "COLO320" / "validated_events"
DEFAULT_WINDOWS = (10, 50, 100, 500, 1000)

# chr1 length per assembly, read from the caller VCF header.
CHR1_LENGTH = {249250621: "hg19", 248956422: "hg38"}

_CALLS_DIR_RE = re.compile(r"^gridss2_(?P<srr>[^_]+)_processed$")
_LABEL_RE = re.compile(r"^(?P<srr>[^.]+)\.(?P<ref>hg\d+)\.adjacencies\.tsv$")

# "['chr1:146509560-148014549', 'chr8:127...']" as written in amplicons.tsv.
_LOCATION_RE = re.compile(r"(?P<chrom>[\w.]+):(?P<start>\d+)-(?P<end>\d+)")

# Label adjacencies are stratified by AA/CoRAL read support at this cut.
LOW_SUPPORT = 5


# ---- discovery ---- #


def calls_assembly(calls_root, srr, default="hg38"):
    """Read the assembly a GRIDSS2 run was called on from its VCF header.

    Args:
        calls_root: Directory holding ``gridss2_<SRR>_raw/``.
        srr: Run accession.
        default: Returned when no raw VCF is kept beside the processed tables.

    Returns:
        An assembly token of ``CHR1_LENGTH``, or ``default``.
    """
    vcf = calls_root / f"gridss2_{srr}_raw" / "gridss.vcf.gz"
    if not vcf.exists():
        log.info("%s: no raw VCF, assuming calls are %s", srr, default)
        return default
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            m = re.match(r"^##contig=<ID=(?:chr)?1,length=(\d+)", line)
            if m:
                return CHR1_LENGTH.get(int(m.group(1)), default)
    return default


def find_pairs(calls_root, root):
    """Pair every processed GRIDSS2 run with the label tables of the same run.

    Args:
        calls_root: Directory of ``gridss2_<SRR>_processed/``.
        root: Validated-event root.

    Returns:
        List of dicts, one per GRIDSS2 run, with keys ``srr``, ``calls_dir``,
        ``calls_ref``, and -- when the run carries its own reconstruction --
        ``run_dir``, ``label_ref``, ``sample``, ``modality``. Runs with no label
        tables, and runs whose label assembly differs from the call assembly,
        are returned too, carrying a ``skip`` reason.
    """
    pairs = []
    for d in sorted(calls_root.glob("gridss2_*_processed")):
        m = _CALLS_DIR_RE.match(d.name)
        if m is None:
            continue
        srr = m["srr"]
        rec = {"srr": srr, "calls_dir": d, "calls_ref": calls_assembly(calls_root, srr)}

        labels = sorted(root.glob(f"*/*/{srr}/{srr}.*.adjacencies.tsv"))
        if not labels:
            rec["skip"] = "no validated reconstruction for this run"
            pairs.append(rec)
            continue
        label = labels[0]
        rec["run_dir"] = label.parent
        rec["label_ref"] = _LABEL_RE.match(label.name)["ref"]
        rec["sample"] = label.parents[2].name
        rec["modality"] = label.parents[1].name
        if rec["label_ref"] != rec["calls_ref"]:
            rec["skip"] = (
                f"labels are {rec['label_ref']} but calls are {rec['calls_ref']}; "
                "no liftover applied"
            )
        pairs.append(rec)
    return pairs


# ---- table loading ---- #


def oriented_ends(adj, ext):
    """Attach the breakend point estimate to both sides of an adjacency table.

    Args:
        adj: Edge list carrying ``EID-i`` / ``#CHR-i`` / ``ORIENT-i``.
        ext: Node list carrying ``EID`` and ``POS0``.

    Returns:
        A copy of ``adj`` with ``POS0-1`` / ``POS0-2`` added as int64.

    Raises:
        ValueError: An ``EID`` of the edge list is absent from the node list.
    """
    pos = ext.set_index("EID")["POS0"]
    out = adj.copy()
    for i in (1, 2):
        missing = ~out[f"EID-{i}"].isin(pos.index)
        if missing.any():
            raise ValueError(f"{missing.sum()} EID-{i} values absent from node list")
        out[f"POS0-{i}"] = out[f"EID-{i}"].map(pos).astype("int64")
    return out


def load_run(rec):
    """Load the label and call tables of one run.

    Args:
        rec: A ``find_pairs`` record with ``run_dir``, ``label_ref``, ``calls_dir``.

    Returns:
        (labels, calls), both edge lists with ``POS0-1`` / ``POS0-2`` attached.
    """
    srr, ref = rec["srr"], rec["label_ref"]
    run = rec["run_dir"]
    labels = oriented_ends(
        pd.read_csv(run / f"{srr}.{ref}.adjacencies.tsv", sep="\t"),
        pd.read_csv(run / f"{srr}.{ref}.extremity.tsv", sep="\t"),
    )
    d = rec["calls_dir"]
    calls = oriented_ends(
        pd.read_csv(d / f"gridss2.adjacency.{srr}.tsv", sep="\t"),
        pd.read_csv(d / f"gridss2.extremity.{srr}.tsv", sep="\t"),
    )
    log.info(
        "%s: %d label adjacencies, %d call adjacencies", srr, len(labels), len(calls)
    )
    return labels, calls


def ecdna_flags(run_dir, labels, window=50):
    """Flag which label adjacencies belong to an ecDNA-classified feature.

    ``ecdna_adjacencies.tsv`` holds the classified features only, so its
    discordant rows are a subset of the sample-wide label edge list. Matching is
    on the unordered pair of endpoint positions with a small window, because the
    label table has been through ``refine_extremities`` and its positions may sit
    a few bases off the verbatim graph.

    Args:
        run_dir: The run's ``<SRR>/`` directory.
        labels: Label edge list with ``POS0-i``.
        window: Endpoint tolerance in bases.

    Returns:
        Boolean Series aligned to ``labels``. All-False when the file is absent.
    """
    path = run_dir / "ecdna_adjacencies.tsv"
    if not path.exists():
        return pd.Series(False, index=labels.index)
    feat = pd.read_csv(path, sep="\t")
    feat = feat[(feat["edge_type"] == "discordant") & feat["in_feature"].astype(bool)]
    # NB: build_validated_events writes the first column as "#chrom1".
    c1 = "#chrom1" if "#chrom1" in feat.columns else "chrom1"

    flag = np.zeros(len(labels), dtype=bool)
    l1 = list(zip(labels["#CHR-1"], labels["POS0-1"], strict=True))
    l2 = list(zip(labels["#CHR-2"], labels["POS0-2"], strict=True))
    for _, r in feat.iterrows():
        a, b = (r[c1], int(r["pos1"])), (r["chrom2"], int(r["pos2"]))
        for k, (x, y) in enumerate(zip(l1, l2, strict=True)):
            if _near(x, a, window) and _near(y, b, window):
                flag[k] = True
            elif _near(x, b, window) and _near(y, a, window):
                flag[k] = True
    return pd.Series(flag, index=labels.index)


def _near(u, v, window):
    return u[0] == v[0] and abs(u[1] - v[1]) <= window


def load_blacklist(path):
    """Read an excluded-region BED, the one handed to GRIDSS as ``--blacklist``.

    Args:
        path: BED, plain or bgzipped. ``None`` yields an empty frame.

    Returns:
        DataFrame ``chrom``/``start``/``end``/``reason``; ``reason`` is the BED
        name column where present, else "".
    """
    if path is None:
        return pd.DataFrame(columns=["chrom", "start", "end", "reason"])
    bed = pd.read_csv(path, sep="\t", header=None, comment="#", dtype=str)
    out = pd.DataFrame(
        {
            "chrom": bed[0],
            "start": bed[1].astype("int64"),
            "end": bed[2].astype("int64"),
            "reason": bed[3] if bed.shape[1] > 3 else "",
        }
    )
    log.info("%d blacklist intervals from %s", len(out), path)
    return out


def blacklist_hits(chrom, pos, bl):
    """Reason string per position, "" where the position is not excluded.

    Args:
        chrom: Series of contig names.
        pos: Series of 0-based positions.
        bl: Output of ``load_blacklist``.

    Returns:
        Series of the same length, aligned to ``chrom``.
    """
    out = pd.Series("", index=chrom.index, dtype=object)
    if bl.empty:
        return out
    c = chrom.to_numpy()
    p = pos.to_numpy(dtype="int64")
    for _, iv in bl.iterrows():
        hit = (c == iv["chrom"]) & (p >= iv["start"]) & (p < iv["end"])
        out[hit] = iv["reason"] or "blacklist"
    return out


def amplicon_footprint(run_dir):
    """Read the amplicon intervals of a run from ``amplicons.tsv``.

    Args:
        run_dir: The run's ``<SRR>/`` directory.

    Returns:
        DataFrame of ``chrom``/``start``/``end``, empty when the file is absent.
    """
    path = run_dir / "amplicons.tsv"
    if not path.exists():
        return pd.DataFrame(columns=["chrom", "start", "end"])
    amp = pd.read_csv(path, sep="\t")
    rows = [
        (m["chrom"], int(m["start"]), int(m["end"]))
        for loc in amp["location"].dropna()
        for m in _LOCATION_RE.finditer(str(loc))
    ]
    return pd.DataFrame(rows, columns=["chrom", "start", "end"]).drop_duplicates()


# ---- matching ---- #


def match_adjacencies(labels, calls, window):
    """Find, for each label adjacency, the closest call adjacency within ``window``.

    A call matches when each of its two breakends sits on the same contig and
    carries the same ORIENT as a distinct breakend of the label, within
    ``window`` bases; either pairing of the two ends counts. Among matches the
    one minimising the summed endpoint offset is reported, ties broken by call
    support.

    Args:
        labels: Label edge list with ``POS0-i``, ``#CHR-i``, ``ORIENT-i``.
        calls: Call edge list, same columns plus ``#NOV``.
        window: Endpoint tolerance in bases.

    Returns:
        DataFrame indexed like ``labels`` with ``DETECTED``, ``MATCH_AID``,
        ``OFFSET_BP`` (the larger of the two endpoint offsets), ``CALL_NOV``.
    """
    c = {k: calls[k].to_numpy() for k in calls.columns}
    nov = np.asarray(c["#NOV"], dtype="float64")

    out = []
    for _, r in labels.iterrows():
        d_direct = _pair_offset(c, r, 1, 2, window)
        d_swap = _pair_offset(c, r, 2, 1, window)
        d = np.fmin(d_direct, d_swap)
        ok = np.isfinite(d)
        if not ok.any():
            out.append((False, pd.NA, pd.NA, pd.NA))
            continue
        # NB: -nov as the second key makes the best-supported call win a tie.
        best = np.lexsort((-nov[ok], d[ok]))[0]
        idx = np.flatnonzero(ok)[best]
        out.append((True, c["AID"][idx], float(d[idx]), float(nov[idx])))
    return pd.DataFrame(
        out,
        index=labels.index,
        columns=["DETECTED", "MATCH_AID", "OFFSET_BP", "CALL_NOV"],
    )


def _pair_offset(c, label, i, j, window):
    """Worst-end offset of every call under one pairing, inf where it fails."""
    d1 = _end_offset(c, label, 1, i, window)
    d2 = _end_offset(c, label, 2, j, window)
    return np.fmax(d1, d2)


def _end_offset(c, label, li, ci, window):
    """Offset of call side ``ci`` from label side ``li``, inf outside ``window``."""
    same = (c[f"#CHR-{ci}"] == label[f"#CHR-{li}"]) & (
        c[f"ORIENT-{ci}"] == label[f"ORIENT-{li}"]
    )
    d = np.abs(c[f"POS0-{ci}"].astype("int64") - int(label[f"POS0-{li}"])).astype(
        "float64"
    )
    return np.where(same & (d <= window), d, np.inf)


def explode_oriented_ends(adj, source):
    """Flatten an edge list into its distinct oriented breakends.

    Args:
        adj: Edge list with ``EID-i`` / ``#CHR-i`` / ``ORIENT-i`` / ``POS0-i``.
        source: Value written into the ``SOURCE`` column.

    Returns:
        DataFrame ``EID``/``#CHR``/``POS0``/``ORIENT``/``SOURCE``, one row per
        distinct (EID, ORIENT).
    """
    sides = [
        adj[[f"EID-{i}", f"#CHR-{i}", f"POS0-{i}", f"ORIENT-{i}"]].set_axis(
            ["EID", "#CHR", "POS0", "ORIENT"], axis=1
        )
        for i in (1, 2)
    ]
    out = pd.concat(sides, ignore_index=True).drop_duplicates(["EID", "ORIENT"])
    out["SOURCE"] = source
    return out.sort_values(["#CHR", "POS0"]).reset_index(drop=True)


def match_extremities(label_ends, call_ends, window):
    """Find, for each label breakend, the closest call breakend within ``window``.

    Args:
        label_ends: Output of ``explode_oriented_ends`` on the labels.
        call_ends: Output of ``explode_oriented_ends`` on the calls.
        window: Tolerance in bases.

    Returns:
        DataFrame indexed like ``label_ends`` with ``DETECTED``, ``MATCH_EID``,
        ``OFFSET_BP``.
    """
    ch = call_ends["#CHR"].to_numpy()
    orient = call_ends["ORIENT"].to_numpy()
    pos = call_ends["POS0"].to_numpy(dtype="int64")
    eid = call_ends["EID"].to_numpy()

    out = []
    for _, r in label_ends.iterrows():
        d = np.abs(pos - int(r["POS0"])).astype("float64")
        ok = (ch == r["#CHR"]) & (orient == r["ORIENT"]) & (d <= window)
        if not ok.any():
            out.append((False, pd.NA, pd.NA))
            continue
        idx = np.flatnonzero(ok)[np.argmin(d[ok])]
        out.append((True, eid[idx], float(d[idx])))
    return pd.DataFrame(
        out, index=label_ends.index, columns=["DETECTED", "MATCH_EID", "OFFSET_BP"]
    )


def in_footprint(adj, footprint):
    """Flag call adjacencies with at least one breakend inside the amplicon intervals."""
    if footprint.empty:
        return pd.Series(False, index=adj.index)
    hit = np.zeros(len(adj), dtype=bool)
    for i in (1, 2):
        ch = adj[f"#CHR-{i}"].to_numpy()
        pos = adj[f"POS0-{i}"].to_numpy(dtype="int64")
        for _, iv in footprint.iterrows():
            hit |= (ch == iv["chrom"]) & (pos >= iv["start"]) & (pos < iv["end"])
    return pd.Series(hit, index=adj.index)


# ---- reporting ---- #


def rate_rows(rec, level, window, detected, strata):
    """Build the summary rows for one level of one run at one window.

    Args:
        rec: The run record.
        level: "adjacency" or "extremity".
        window: Match window in bases.
        detected: Boolean Series, one entry per label item.
        strata: Mapping stratum name -> boolean mask over the same index.

    Returns:
        List of dicts, one per stratum.
    """
    rows = []
    for name, mask in strata.items():
        n = int(mask.sum())
        det = int((detected & mask).sum())
        rows.append(
            {
                "SRR": rec["srr"],
                "SAMPLE": rec.get("sample", ""),
                "MODALITY": rec.get("modality", ""),
                "REF": rec.get("label_ref", ""),
                "LEVEL": level,
                "STRATUM": name,
                "WINDOW_BP": window,
                "N_TRUTH": n,
                "N_DETECTED": det,
                "N_MISSED": n - det,
                "DETECTION_RATE": round(det / n, 4) if n else float("nan"),
            }
        )
    return rows


def evaluate_run(rec, windows, primary_window, out_dir, blacklist=None):
    """Score one run at every window and write its two detail tables.

    Args:
        rec: A scorable ``find_pairs`` record.
        windows: Iterable of match windows in bases.
        primary_window: The window the detail tables are written at.
        out_dir: Directory the detail tables go into.

    Returns:
        (summary_rows, written_paths).
    """
    labels, calls = load_run(rec)
    labels["IN_ECDNA"] = ecdna_flags(rec["run_dir"], labels)
    # NB: AA writes a BFB foldback as a zero-length self-loop on one vertex.
    labels["IS_FOLDBACK"] = labels["EID-1"] == labels["EID-2"]
    bl = blacklist if blacklist is not None else load_blacklist(None)
    for i in (1, 2):
        labels[f"BLACKLIST-{i}"] = blacklist_hits(
            labels[f"#CHR-{i}"], labels[f"POS0-{i}"], bl
        )
    labels["IN_BLACKLIST"] = (labels["BLACKLIST-1"] != "") | (
        labels["BLACKLIST-2"] != ""
    )
    label_ends = explode_oriented_ends(labels, "label")
    label_ends["BLACKLIST"] = blacklist_hits(label_ends["#CHR"], label_ends["POS0"], bl)
    call_ends = explode_oriented_ends(calls, "gridss2")

    adj_strata = {
        "all": pd.Series(True, index=labels.index),
        "ecdna_feature": labels["IN_ECDNA"],
        "foldback": labels["IS_FOLDBACK"],
        "non_foldback": ~labels["IS_FOLDBACK"],
        f"support_ge_{LOW_SUPPORT}": labels["#NOV"] >= LOW_SUPPORT,
        f"support_lt_{LOW_SUPPORT}": labels["#NOV"] < LOW_SUPPORT,
        "blacklisted": labels["IN_BLACKLIST"],
        "not_blacklisted": ~labels["IN_BLACKLIST"],
        "non_foldback_not_blacklisted": ~labels["IS_FOLDBACK"]
        & ~labels["IN_BLACKLIST"],
    }
    ends_strata = {
        "all": pd.Series(True, index=label_ends.index),
        "blacklisted": label_ends["BLACKLIST"] != "",
        "not_blacklisted": label_ends["BLACKLIST"] == "",
    }

    rows, adj_primary, ends_primary = [], None, None
    for w in windows:
        adj_m = match_adjacencies(labels, calls, w)
        end_m = match_extremities(label_ends, call_ends, w)
        rows += rate_rows(rec, "adjacency", w, adj_m["DETECTED"], adj_strata)
        rows += rate_rows(rec, "extremity", w, end_m["DETECTED"], ends_strata)
        if w == primary_window:
            adj_primary, ends_primary = adj_m, end_m

    written = []
    if adj_primary is not None:
        detail = pd.concat(
            [labels.drop(columns=["POS0-1", "POS0-2"]), adj_primary], axis=1
        )
        detail.insert(0, "WINDOW_BP", primary_window)
        p = out_dir / f"{rec['srr']}.adjacency_eval.tsv"
        detail.to_csv(p, sep="\t", index=False, na_rep="NA")
        written.append(p)

        detail = pd.concat([label_ends, ends_primary], axis=1)
        detail.insert(0, "WINDOW_BP", primary_window)
        p = out_dir / f"{rec['srr']}.extremity_eval.tsv"
        detail.to_csv(p, sep="\t", index=False, na_rep="NA")
        written.append(p)

    fp = amplicon_footprint(rec["run_dir"])
    inside = in_footprint(calls, fp)
    for row in rows:
        row["N_CALLS_TOTAL"] = len(calls)
        row["N_CALLS_IN_AMPLICON"] = int(inside.sum())
    log.info(
        "%s: %d/%d GRIDSS2 adjacencies fall in the amplicon footprint",
        rec["srr"],
        int(inside.sum()),
        len(calls),
    )
    return rows, written


def _md_table(df, index=False):
    """Render a frame as a GitHub-flavoured Markdown table without extra deps."""
    frame = df.reset_index() if index else df
    head = [str(c) for c in frame.columns]
    rows = [
        [("" if pd.isna(v) else str(v)) for v in r]
        for r in frame.itertuples(index=False)
    ]
    out = ["| " + " | ".join(head) + " |", "|" + "|".join(["---"] * len(head)) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out)


def write_report(summary, skipped, primary_window, path):
    """Write the human-readable summary beside the TSVs."""
    lines = [
        "# GRIDSS2 vs validated AA/CoRAL adjacency labels",
        "",
        "Label set: the validated reconstruction's own edge list for the same",
        "sequencing run, unioned over all amplicons of the sample. Recall only.",
        "",
        f"## Detection rate at {primary_window} bp",
        "",
    ]
    prim = summary[summary["WINDOW_BP"] == primary_window]
    cols = [
        "SRR",
        "SAMPLE",
        "REF",
        "LEVEL",
        "STRATUM",
        "N_TRUTH",
        "N_DETECTED",
        "N_MISSED",
        "DETECTION_RATE",
    ]
    lines += [
        _md_table(prim[cols]),
        "",
        "## Window sweep, stratum `all`",
        "",
    ]
    sweep = summary[summary["STRATUM"] == "all"].pivot_table(
        index=["SRR", "LEVEL"], columns="WINDOW_BP", values="DETECTION_RATE"
    )
    lines += [_md_table(sweep, index=True), ""]

    lines += [
        "## Call-set size (context, not precision)",
        "",
        "`N_CALLS_IN_AMPLICON` counts GRIDSS2 adjacencies with at least one",
        "breakend inside the amplicon intervals of `amplicons.tsv`. The label set",
        "is not exhaustive there, so these are not false positives.",
        "",
    ]
    ctx = summary[
        (summary["LEVEL"] == "adjacency") & (summary["STRATUM"] == "all")
    ].drop_duplicates("SRR")[["SRR", "SAMPLE", "N_CALLS_TOTAL", "N_CALLS_IN_AMPLICON"]]
    lines += [_md_table(ctx), ""]
    if skipped:
        lines += ["## Not scored", ""]
        lines += [f"- `{r['srr']}`: {r['skip']}" for r in skipped]
        lines += [""]
    path.write_text("\n".join(lines))
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-c", "--calls-root", type=Path, default=DEFAULT_CALLS)
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("-o", "--out", type=Path, default=None)
    parser.add_argument("-b", "--blacklist", type=Path, default=None)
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

    windows = sorted(set(args.windows) | {args.primary_window})
    out_dir = args.out or (args.calls_root / "eval_vs_validated")
    out_dir.mkdir(parents=True, exist_ok=True)

    bl = load_blacklist(args.blacklist)
    pairs = find_pairs(args.calls_root, args.root)
    if not pairs:
        sys.exit(f"no gridss2_*_processed directories under {args.calls_root}")

    rows, written, skipped = [], [], []
    for rec in pairs:
        if "skip" in rec:
            log.info("%s: not scored -- %s", rec["srr"], rec["skip"])
            skipped.append(rec)
            continue
        run_rows, run_written = evaluate_run(
            rec, windows, args.primary_window, out_dir, blacklist=bl
        )
        rows += run_rows
        written += run_written

    summary = pd.DataFrame(rows)
    summary_path = out_dir / "summary.tsv"
    summary.to_csv(summary_path, sep="\t", index=False, na_rep="NA")
    written.append(summary_path)
    written.append(
        write_report(summary, skipped, args.primary_window, out_dir / "report.md")
    )

    for p in written:
        print(p.resolve())


if __name__ == "__main__":
    main()
