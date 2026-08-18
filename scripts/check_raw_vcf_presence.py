#!/usr/bin/env python3
"""Ask whether the validated AA breakpoints exist anywhere in the unfiltered GRIDSS2 VCF.

The scoring in ``eval_gridss2_vs_validated.py`` compares against the processed
call set, which ``io_adjacency.py`` builds with ``read_gridss``'s defaults
(``pass_only=True``). A label it misses can therefore have failed in two
different places, and they call for opposite fixes:

    filtered   GRIDSS2 emitted a record at that locus, but it did not survive
               the FILTER column -- a processing choice we control
    absent     GRIDSS2 emitted no record there at all -- a sensitivity limit of
               the caller or the library

This script separates them by streaming every record of the raw VCF, with no
filtering of any kind, and asking which labels have a record at all.

Author: Runpeng Luo (2026-08-18)

Dependencies:
    python >= 3.10, pandas, numpy; gzip on PATH

Usage:
    python scripts/check_raw_vcf_presence.py [-s SRR] [-c CALLS] [-r ROOT] [-o OUT]
                                             [-w W [W ...]] [--primary-window W] [-v]
            -s/--srr             # run accession, default SRR8236746
            -c/--calls-root      # dir of gridss2_<SRR>_raw/, default data/COLO320/my_run
            -r/--root            # validated-event root, default data/COLO320/validated_events
            -o/--out             # output dir, default <CALLS>/eval_vs_validated
            -w/--windows         # presence windows in bp, default 10 50 100 500 1000
            --primary-window     # window used for the detail tables, default 100
            -v/--verbose         # progress logs

Inputs
    <ROOT>/*/*/<SRR>/<SRR>.<ref>.{adjacencies,extremity}.tsv   the label tables
    <CALLS>/gridss2_<SRR>_raw/gridss.vcf.gz                    every record, unfiltered
Parameters
    windows: a label breakend counts as present when a VCF record of the same
        contig and orientation lies within this many bases of it
Outputs:
    <OUT>/<SRR>.raw_presence.extremity.tsv   one row per label breakend
    <OUT>/<SRR>.raw_presence.adjacency.tsv   one row per label adjacency
    <OUT>/<SRR>.raw_presence.summary.tsv     counts per window and status
Notes/References:
    Orientation is decoded from the ALT bracket exactly as ``read_gridss._parse_alt``
    does -- an ALT leading with the REF base means the local segment ends here,
    which is RCK "+" -- so presence here and matching there use one convention.

    An adjacency is present only when BOTH mate records are found and they join
    the label's two breakends; the pair is resolved through INFO/MATEID, which is
    what read_gridss pairs on. GRIDSS single breakends (ALT ".SEQ" / "SEQ.")
    carry no partner and count for breakend presence only, flagged by IS_SINGLE.

    Records are pre-screened by a 1 kb bucket on (contig, POS) so the whole VCF
    can be streamed without holding it; only records near a label survive.

    GRIDSS2: Cameron et al., Genome Biol 22:202, 2021. doi:10.1186/s13059-021-02423-x
    AA: Deshpande et al., Nat Commun 10:392, 2019. doi:10.1038/s41467-018-08200-y
"""

from __future__ import annotations

import argparse
import logging
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

log = logging.getLogger("check_raw_vcf_presence")

DEFAULT_SRR = "SRR8236746"
DEFAULT_CALLS = REPO / "data" / "COLO320" / "my_run"
DEFAULT_ROOT = REPO / "data" / "COLO320" / "validated_events"
DEFAULT_WINDOWS = (10, 50, 100, 500, 1000)

BUCKET = 1000
_LABEL_RE = re.compile(r"^(?P<srr>[^.]+)\.(?P<ref>hg\d+)\.adjacencies\.tsv$")

# Mated BND ALT, e.g. "T]chr8:127744388]" or "]chr8:127824395]G".
_ALT_BND = re.compile(
    rb"^(?P<pre>[A-Za-z.]*)(?P<br>[\[\]])(?P<chrom>[^:\[\]]+):(?P<pos>\d+)"
    rb"(?P=br)(?P<post>[A-Za-z.]*)$"
)
# Single breakend, e.g. "AGCT." or ".AGCT".
_ALT_SINGLE = re.compile(rb"^(?:(?P<left>[A-Za-z]+)\.|\.(?P<right>[A-Za-z]+))$")

_MATEID = re.compile(rb"(?:^|;)MATEID=([^;]+)")


# ---- labels ---- #


def load_labels(root, srr):
    """Load one run's label edge list with a POS0 on both sides.

    Args:
        root: Validated-event root.
        srr: Run accession.

    Returns:
        (labels, refversion). ``labels`` carries the schema columns plus
        ``POS0-1`` / ``POS0-2`` and ``IS_FOLDBACK``.

    Raises:
        FileNotFoundError: The run carries no label tables.
    """
    hits = sorted(root.glob(f"*/*/{srr}/{srr}.*.adjacencies.tsv"))
    if not hits:
        raise FileNotFoundError(f"no adjacency label table for {srr} under {root}")
    ref = _LABEL_RE.match(hits[0].name)["ref"]
    adj = pd.read_csv(hits[0], sep="\t")
    ext = pd.read_csv(hits[0].parent / f"{srr}.{ref}.extremity.tsv", sep="\t")
    pos = ext.set_index("EID")["POS0"]
    for i in (1, 2):
        adj[f"POS0-{i}"] = adj[f"EID-{i}"].map(pos).astype("int64")
    adj["IS_FOLDBACK"] = adj["EID-1"] == adj["EID-2"]
    return adj, ref


def label_breakends(labels):
    """Flatten the label edge list into its distinct oriented breakends.

    Args:
        labels: Output of ``load_labels``.

    Returns:
        DataFrame ``EID``/``#CHR``/``POS0``/``ORIENT``, one row per (EID, ORIENT).
    """
    sides = [
        labels[[f"EID-{i}", f"#CHR-{i}", f"POS0-{i}", f"ORIENT-{i}"]].set_axis(
            ["EID", "#CHR", "POS0", "ORIENT"], axis=1
        )
        for i in (1, 2)
    ]
    out = pd.concat(sides, ignore_index=True).drop_duplicates(["EID", "ORIENT"])
    return out.sort_values(["#CHR", "POS0"]).reset_index(drop=True)


# ---- raw VCF streaming ---- #


def collect_records(vcf, breakends, slop):
    """Stream every VCF record and keep those within ``slop`` of a label breakend.

    Args:
        vcf: Path to ``gridss.vcf.gz``.
        breakends: Label breakend table with ``#CHR`` and ``POS0``.
        slop: Half-width in bases of the region kept around each label.

    Returns:
        DataFrame of the surviving records: ``ID``/``#CHR``/``POS0``/``ORIENT``/
        ``FILTER``/``QUAL``/``MATEID``/``IS_SINGLE``/``ALT``.

    Raises:
        subprocess.CalledProcessError: The decompressor failed.
    """
    keep = set()
    for chrom, p in zip(breakends["#CHR"], breakends["POS0"], strict=True):
        for b in range((int(p) - slop) // BUCKET, (int(p) + slop) // BUCKET + 1):
            keep.add((chrom.encode(), b))
    log.info("screening on %d one-kb buckets", len(keep))

    rows, n = [], 0
    proc = subprocess.Popen(["gzip", "-cd", str(vcf)], stdout=subprocess.PIPE)
    with proc.stdout as stream:
        for line in stream:
            if line.startswith(b"#"):
                continue
            n += 1
            chrom, rest = line.split(b"\t", 1)
            pos_b, rest = rest.split(b"\t", 1)
            if (chrom, int(pos_b) // BUCKET) not in keep:
                continue
            vid, rest = rest.split(b"\t", 1)
            _ref, rest = rest.split(b"\t", 1)
            alt, rest = rest.split(b"\t", 1)
            qual, rest = rest.split(b"\t", 1)
            filt, rest = rest.split(b"\t", 1)
            info = rest.split(b"\t", 1)[0]
            orient, is_single = _alt_orientation(alt)
            if orient is None:
                continue
            mate = _MATEID.search(info)
            rows.append(
                (
                    vid.decode(),
                    chrom.decode(),
                    int(pos_b) - 1,
                    orient,
                    filt.decode(),
                    float(qual) if qual not in (b".", b"") else float("nan"),
                    mate.group(1).decode() if mate else "",
                    is_single,
                    alt.decode(),
                )
            )
    if proc.wait() != 0:
        raise subprocess.CalledProcessError(proc.returncode, "gzip -cd")
    log.info("%d VCF records streamed, %d near a label breakend", n, len(rows))
    return pd.DataFrame(
        rows,
        columns=[
            "ID",
            "#CHR",
            "POS0",
            "ORIENT",
            "FILTER",
            "QUAL",
            "MATEID",
            "IS_SINGLE",
            "ALT",
        ],
    )


def _alt_orientation(alt):
    """Decode one ALT into (ORIENT, IS_SINGLE); ORIENT is None when unparseable."""
    m = _ALT_BND.match(alt)
    if m is not None:
        return ("+" if m.group("pre") else "-"), False
    s = _ALT_SINGLE.match(alt)
    if s is not None:
        return ("-" if s.group("right") is not None else "+"), True
    return None, False


def raw_adjacencies(records):
    """Pair the collected records into breakpoints through INFO/MATEID.

    Args:
        records: Output of ``collect_records``.

    Returns:
        DataFrame with both sides of every mate pair whose partner was also
        collected, one row per pair: ``ID-i``/``#CHR-i``/``POS0-i``/``ORIENT-i``
        plus the pair's ``FILTER``, ``QUAL`` and ``IS_PASS``.
    """
    mated = records[~records["IS_SINGLE"] & records["MATEID"].ne("")]
    by_id = mated.set_index("ID")
    partner = mated["MATEID"].isin(by_id.index)
    log.info(
        "%d mated records collected, %d with the partner also collected",
        len(mated),
        int(partner.sum()),
    )
    left = mated[partner]
    right = by_id.loc[left["MATEID"].to_numpy()]

    out = pd.DataFrame(
        {
            "ID-1": left["ID"].to_numpy(),
            "#CHR-1": left["#CHR"].to_numpy(),
            "POS0-1": left["POS0"].to_numpy(),
            "ORIENT-1": left["ORIENT"].to_numpy(),
            "FILTER-1": left["FILTER"].to_numpy(),
            "ID-2": right.index.to_numpy(),
            "#CHR-2": right["#CHR"].to_numpy(),
            "POS0-2": right["POS0"].to_numpy(),
            "ORIENT-2": right["ORIENT"].to_numpy(),
            "FILTER-2": right["FILTER"].to_numpy(),
            "QUAL": left["QUAL"].to_numpy(),
        }
    )
    # NB: each pair appears twice, once from either mate; keep one.
    out = out[out["ID-1"] < out["ID-2"]].reset_index(drop=True)
    out["FILTER"] = np.where(
        (out["FILTER-1"] == "PASS") & (out["FILTER-2"] == "PASS"),
        "PASS",
        out["FILTER-1"] + ";" + out["FILTER-2"],
    )
    out["IS_PASS"] = out["FILTER"] == "PASS"
    log.info("%d distinct raw breakpoints near the labels", len(out))
    return out


# ---- presence ---- #


def breakend_presence(breakends, records, window):
    """Report, per label breakend, the best raw record within ``window``.

    Args:
        breakends: Label breakend table.
        records: Collected raw records.
        window: Tolerance in bases.

    Returns:
        DataFrame indexed like ``breakends`` with ``PRESENT``, ``ANY_PASS``,
        ``N_RECORDS``, ``BEST_ID``, ``BEST_FILTER``, ``BEST_QUAL``, ``OFFSET_BP``,
        ``STATUS``.
    """
    ch = records["#CHR"].to_numpy()
    orient = records["ORIENT"].to_numpy()
    pos = records["POS0"].to_numpy(dtype="int64")
    qual = records["QUAL"].to_numpy(dtype="float64")
    is_pass = (records["FILTER"] == "PASS").to_numpy()

    rows = []
    for _, r in breakends.iterrows():
        d = np.abs(pos - int(r["POS0"])).astype("float64")
        ok = (ch == r["#CHR"]) & (orient == r["ORIENT"]) & (d <= window)
        if not ok.any():
            rows.append((False, False, 0, pd.NA, pd.NA, pd.NA, pd.NA, "absent"))
            continue
        idx = np.flatnonzero(ok)
        # NB: nearest first, best-scoring among equals.
        best = idx[np.lexsort((-np.nan_to_num(qual[idx]), d[idx]))[0]]
        anyp = bool(is_pass[idx].any())
        rows.append(
            (
                True,
                anyp,
                int(ok.sum()),
                records["ID"].to_numpy()[best],
                records["FILTER"].to_numpy()[best],
                float(qual[best]),
                float(d[best]),
                "pass_called" if anyp else "filtered_out",
            )
        )
    return pd.DataFrame(
        rows,
        index=breakends.index,
        columns=[
            "PRESENT",
            "ANY_PASS",
            "N_RECORDS",
            "BEST_ID",
            "BEST_FILTER",
            "BEST_QUAL",
            "OFFSET_BP",
            "STATUS",
        ],
    )


def adjacency_presence(labels, pairs, window):
    """Report, per label adjacency, the best raw breakpoint within ``window``.

    Both ends must match on contig and ORIENT, either pairing round.

    Args:
        labels: Label edge list with ``POS0-i``.
        pairs: Output of ``raw_adjacencies``.
        window: Tolerance in bases.

    Returns:
        DataFrame indexed like ``labels``, columns as ``breakend_presence`` plus
        ``BEST_ID`` naming the raw pair.
    """
    c = {k: pairs[k].to_numpy() for k in pairs.columns}
    qual = np.asarray(c["QUAL"], dtype="float64")
    is_pass = np.asarray(c["IS_PASS"], dtype=bool)

    rows = []
    for _, r in labels.iterrows():
        d = np.fmin(
            _pair_offset(c, r, 1, 2, window),
            _pair_offset(c, r, 2, 1, window),
        )
        ok = np.isfinite(d)
        if not ok.any():
            rows.append((False, False, 0, pd.NA, pd.NA, pd.NA, pd.NA, "absent"))
            continue
        idx = np.flatnonzero(ok)
        best = idx[np.lexsort((-np.nan_to_num(qual[idx]), d[idx]))[0]]
        anyp = bool(is_pass[idx].any())
        rows.append(
            (
                True,
                anyp,
                int(ok.sum()),
                f"{c['ID-1'][best]}/{c['ID-2'][best]}",
                c["FILTER"][best],
                float(qual[best]),
                float(d[best]),
                "pass_called" if anyp else "filtered_out",
            )
        )
    return pd.DataFrame(
        rows,
        index=labels.index,
        columns=[
            "PRESENT",
            "ANY_PASS",
            "N_RECORDS",
            "BEST_ID",
            "BEST_FILTER",
            "BEST_QUAL",
            "OFFSET_BP",
            "STATUS",
        ],
    )


def _pair_offset(c, label, i, j, window):
    """Worst-end offset of every raw pair under one pairing, inf where it fails."""
    return np.fmax(
        _end_offset(c, label, 1, i, window),
        _end_offset(c, label, 2, j, window),
    )


def _end_offset(c, label, li, ci, window):
    same = (c[f"#CHR-{ci}"] == label[f"#CHR-{li}"]) & (
        c[f"ORIENT-{ci}"] == label[f"ORIENT-{li}"]
    )
    d = np.abs(c[f"POS0-{ci}"].astype("int64") - int(label[f"POS0-{li}"])).astype(
        "float64"
    )
    return np.where(same & (d <= window), d, np.inf)


# ---- driver ---- #


def summarise(srr, level, window, status, strata):
    """Count labels per presence status, for one level at one window."""
    rows = []
    for name, mask in strata.items():
        s = status[mask]
        n = len(s)
        rows.append(
            {
                "SRR": srr,
                "LEVEL": level,
                "STRATUM": name,
                "WINDOW_BP": window,
                "N_TRUTH": n,
                "N_PASS_CALLED": int((s == "pass_called").sum()),
                "N_FILTERED_OUT": int((s == "filtered_out").sum()),
                "N_ABSENT": int((s == "absent").sum()),
                "FRAC_PRESENT_RAW": round(float((s != "absent").mean()), 4)
                if n
                else np.nan,
            }
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("-s", "--srr", default=DEFAULT_SRR)
    parser.add_argument("-c", "--calls-root", type=Path, default=DEFAULT_CALLS)
    parser.add_argument("-r", "--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("-o", "--out", type=Path, default=None)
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

    labels, ref = load_labels(args.root, args.srr)
    ends = label_breakends(labels)
    log.info(
        "%s: %s labels, %d adjacencies, %d breakends",
        args.srr,
        ref,
        len(labels),
        len(ends),
    )

    vcf = args.calls_root / f"gridss2_{args.srr}_raw" / "gridss.vcf.gz"
    records = collect_records(vcf, ends, max(windows))
    pairs = raw_adjacencies(records)

    adj_strata = {
        "all": pd.Series(True, index=labels.index),
        "foldback": labels["IS_FOLDBACK"],
        "non_foldback": ~labels["IS_FOLDBACK"],
    }
    end_strata = {"all": pd.Series(True, index=ends.index)}

    rows, adj_primary, end_primary = [], None, None
    for w in windows:
        ap = adjacency_presence(labels, pairs, w)
        ep = breakend_presence(ends, records, w)
        rows += summarise(args.srr, "adjacency", w, ap["STATUS"], adj_strata)
        rows += summarise(args.srr, "extremity", w, ep["STATUS"], end_strata)
        if w == args.primary_window:
            adj_primary, end_primary = ap, ep

    written = []
    detail = pd.concat([labels.drop(columns=["POS0-1", "POS0-2"]), adj_primary], axis=1)
    detail.insert(0, "WINDOW_BP", args.primary_window)
    p = out_dir / f"{args.srr}.raw_presence.adjacency.tsv"
    detail.to_csv(p, sep="\t", index=False, na_rep="NA")
    written.append(p)

    detail = pd.concat([ends, end_primary], axis=1)
    detail.insert(0, "WINDOW_BP", args.primary_window)
    p = out_dir / f"{args.srr}.raw_presence.extremity.tsv"
    detail.to_csv(p, sep="\t", index=False, na_rep="NA")
    written.append(p)

    summary = pd.DataFrame(rows)
    p = out_dir / f"{args.srr}.raw_presence.summary.tsv"
    summary.to_csv(p, sep="\t", index=False, na_rep="NA")
    written.append(p)

    print(summary.to_string(index=False))
    for path in written:
        print(path.resolve())


if __name__ == "__main__":
    main()
