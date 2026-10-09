#!/usr/bin/env python
"""Compare the validated extremity sets of two COLO320 arms, DM versus HSR.

Author: Runpeng Luo (2026-08-19)

Dependencies:
    numpy, pandas (conda env: copytyping-env)

Usage:
    python compare_arms_extremities.py [-d validated_dir] [-o out_dir]
                                       [-w window [window ...]] [-v variant ...]

Inputs
    {validated_dir}/{sample}_{srr}.{variant}.adjacency.tsv: edge list, carries ORIENT
    {validated_dir}/{sample}_{srr}.{variant}.extremity.tsv: node list, carries POS0
    {consensus}/COLO320-{DM,HSR}/amplicons.tsv: validated amplicon intervals,
        unioned over both arms to define the in-amplicon stratum
Parameters
    windows: match tolerances in bp; two oriented breakends on the same chromosome
        with the same orientation pair up when |dPOS0| <= window
    variants: caller/filter labels compared arm-to-arm, each arm against its own
    pad: bases added to each side of an amplicon interval before the IN_AMPLICON test
Outputs:
    {out_dir}/arm_extremity_overlap.tsv: one row per (variant, window, stratum)
        with shared / unique counts and Jaccard; STRATUM is all / in_amplicon /
        outside_amplicon
    {out_dir}/arm_extremity_assignment.{variant}.w{window}.tsv: per-extremity
        SHARED flag, partner EID and offset, at the reference window
    {out_dir}/arm_extremity_by_chrom.{variant}.w{window}.tsv: the same split by
        chromosome
Notes/References:
    Matching is one-to-one: candidate pairs inside a (chrom, orient) group are
    consumed in increasing distance, so one DM extremity never claims several HSR
    partners. Orientation is taken from the edge list because the node list does
    not carry it; an extremity used at both orientations contributes two rows.
    DM and HSR are separate captures of the same parental line (Wu 2019,
    doi:10.1038/s41586-019-1763-5), so shared breakends are the amplicon core the
    two arms inherited, not a technical replicate agreement.
"""

from __future__ import annotations

import argparse
import logging
import os

import re

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VALIDATED = os.path.join(REPO, "data", "COLO320", "processed")
CONSENSUS = os.path.join(REPO, "data", "COLO320", "evaluation", "consensus")
_LOCATION_RE = re.compile(r"(chr[\w]+):(\d+)-(\d+)")

ARMS = (
    ("DM", "COLO320DM", "SRR8236746", "SRR28996228"),
    ("HSR", "COLO320HSR", "SRR9157088", "SRR28996227"),
)
VARIANTS = ("gridss2_noblacklist", "gridss2_noblacklist_pass_only", "coral")
WINDOWS = (0, 50, 100, 200, 1000)
REF_WINDOW = 100
PAD = 10_000


def stem(variant, sample, gridss_srr, coral_srr):
    """Build the validated-file stem of one arm and variant."""
    srr = coral_srr if variant == "coral" else gridss_srr
    return f"{sample}_{srr}.{variant}"


def load_ends(validated_dir, file_stem):
    """Read one arm's tables and flatten them into distinct oriented breakends.

    Args:
        validated_dir: Directory holding the validated TSVs.
        file_stem: File-name stem without the trailing table name.

    Returns:
        DataFrame ``EID``/``#CHR``/``POS0``/``ORIENT``, one row per (EID, ORIENT).

    Raises:
        FileNotFoundError: Either table is absent.
    """
    adj_path = os.path.join(validated_dir, f"{file_stem}.adjacency.tsv")
    ext_path = os.path.join(validated_dir, f"{file_stem}.extremity.tsv")
    for p in (adj_path, ext_path):
        if not os.path.exists(p):
            raise FileNotFoundError(p)
    adj = pd.read_csv(adj_path, sep="\t")
    ext = pd.read_csv(ext_path, sep="\t")

    pos = ext.set_index("EID")["POS0"]
    sides = []
    for i in (1, 2):
        s = adj[[f"EID-{i}", f"#CHR-{i}", f"ORIENT-{i}"]].set_axis(
            ["EID", "#CHR", "ORIENT"], axis=1
        )
        s["POS0"] = s["EID"].map(pos)
        sides.append(s)
    out = pd.concat(sides, ignore_index=True).drop_duplicates(["EID", "ORIENT"])
    if out["POS0"].isna().any():
        raise ValueError(f"{int(out['POS0'].isna().sum())} EIDs absent from {ext_path}")
    out["POS0"] = out["POS0"].astype("int64")
    return out.sort_values(["#CHR", "POS0"]).reset_index(drop=True)


def amplicon_footprint(consensus_dir, samples=("COLO320DM", "COLO320HSR")):
    """Union the validated amplicon intervals of both arms.

    Args:
        consensus_dir: Directory holding ``COLO320-{DM,HSR}/amplicons.tsv``.
        samples: ``sample`` values to keep, i.e. the primary run of each arm.

    Returns:
        DataFrame ``chrom``/``start``/``end``, deduplicated, over every tool.
    """
    rows = []
    for arm in ("DM", "HSR"):
        path = os.path.join(consensus_dir, f"COLO320-{arm}", "amplicons.tsv")
        if not os.path.exists(path):
            continue
        amp = pd.read_csv(path, sep="\t")
        amp = amp[amp["sample"].isin(samples)]
        rows += [
            (m.group(1), int(m.group(2)), int(m.group(3)))
            for loc in amp["location"].dropna()
            for m in _LOCATION_RE.finditer(str(loc))
        ]
    return pd.DataFrame(rows, columns=["chrom", "start", "end"]).drop_duplicates()


def in_amplicon(ends, footprint, pad):
    """Flag oriented breakends falling inside a padded amplicon interval."""
    hit = np.zeros(len(ends), dtype=bool)
    if footprint.empty:
        return pd.Series(hit, index=ends.index)
    ch = ends["#CHR"].to_numpy()
    pos = ends["POS0"].to_numpy()
    for _, iv in footprint.iterrows():
        hit |= (
            (ch == iv["chrom"]) & (pos >= iv["start"] - pad) & (pos < iv["end"] + pad)
        )
    return pd.Series(hit, index=ends.index)


def match_one_to_one(left, right, window):
    """Pair oriented breakends of two arms, each extremity used at most once.

    Args:
        left: Oriented ends of arm A.
        right: Oriented ends of arm B.
        window: Tolerance in bases; 0 demands an exact POS0 hit.

    Returns:
        (left_partner, right_partner, left_offset, right_offset) as object/float
        arrays aligned to the two inputs, holding the partner EID or ``pd.NA``.
    """
    lp = np.full(len(left), None, dtype=object)
    rp = np.full(len(right), None, dtype=object)
    lo = np.full(len(left), np.nan)
    ro = np.full(len(right), np.nan)

    key = ["#CHR", "ORIENT"]
    rgroups = {k: g for k, g in right.groupby(key, sort=False)}
    for k, lg in left.groupby(key, sort=False):
        rg = rgroups.get(k)
        if rg is None:
            continue
        lpos = lg["POS0"].to_numpy()
        rpos = rg["POS0"].to_numpy()
        d = np.abs(lpos[:, None] - rpos[None, :])
        li, ri = np.nonzero(d <= window)
        if li.size == 0:
            continue
        order = np.argsort(d[li, ri], kind="stable")
        used_l, used_r = set(), set()
        for j in order:
            a, b = int(li[j]), int(ri[j])
            if a in used_l or b in used_r:
                continue
            used_l.add(a)
            used_r.add(b)
            ia, ib = lg.index[a], rg.index[b]
            lp[ia], rp[ib] = rg["EID"].iloc[b], lg["EID"].iloc[a]
            lo[ia] = ro[ib] = float(d[a, b])
    return lp, rp, lo, ro


def compare(validated_dir, out_dir, variants, windows, ref_window, consensus_dir, pad):
    """Run the arm-to-arm comparison for every variant and window.

    Args:
        validated_dir: Directory holding the validated TSVs.
        out_dir: Directory to write the reports into.
        variants: Caller/filter labels to compare.
        windows: Match tolerances in bases.
        ref_window: Window whose per-extremity assignment is written out.
        consensus_dir: Directory holding the validated amplicon tables.
        pad: Bases added to each side of an amplicon interval.

    Returns:
        (summary DataFrame, list of written paths).
    """
    os.makedirs(out_dir, exist_ok=True)
    written = []
    rows = []
    footprint = amplicon_footprint(consensus_dir)
    log.info("amplicon footprint: %d intervals, pad %d bp", len(footprint), pad)

    for variant in variants:
        ends, amp = {}, {}
        for arm, sample, g_srr, c_srr in ARMS:
            ends[arm] = load_ends(validated_dir, stem(variant, sample, g_srr, c_srr))
            amp[arm] = in_amplicon(ends[arm], footprint, pad)
            log.info(
                "%s %s: %d oriented extremities, %d in amplicon",
                variant,
                arm,
                len(ends[arm]),
                int(amp[arm].sum()),
            )
        dm, hsr = ends["DM"], ends["HSR"]
        strata = {
            "all": (np.ones(len(dm), bool), np.ones(len(hsr), bool)),
            "in_amplicon": (amp["DM"].to_numpy(), amp["HSR"].to_numpy()),
            "outside_amplicon": (~amp["DM"].to_numpy(), ~amp["HSR"].to_numpy()),
        }
        for w in windows:
            lp, rp, lo, ro = match_one_to_one(dm, hsr, w)
            l_ok, r_ok = pd.notna(pd.Series(lp)), pd.notna(pd.Series(rp))
            for stratum, (m_dm, m_hsr) in strata.items():
                n_dm, n_hsr = int(m_dm.sum()), int(m_hsr.sum())
                shared = int((l_ok.to_numpy() & m_dm).sum())
                shared_hsr = int((r_ok.to_numpy() & m_hsr).sum())
                if shared != shared_hsr:
                    log.warning(
                        "%s w=%d %s: %d shared on the DM side, %d on the HSR side "
                        "(a pair straddling the padded amplicon edge)",
                        variant,
                        w,
                        stratum,
                        shared,
                        shared_hsr,
                    )
                denom = n_dm + n_hsr - shared
                rows.append(
                    dict(
                        VARIANT=variant,
                        WINDOW=w,
                        STRATUM=stratum,
                        N_DM=n_dm,
                        N_HSR=n_hsr,
                        SHARED=shared,
                        UNIQUE_DM=n_dm - shared,
                        UNIQUE_HSR=n_hsr - shared,
                        FRAC_DM_SHARED=shared / n_dm if n_dm else np.nan,
                        FRAC_HSR_SHARED=shared / n_hsr if n_hsr else np.nan,
                        JACCARD=shared / denom if denom else np.nan,
                    )
                )
            if w != ref_window:
                continue
            parts = []
            for arm, tbl, partner, off in (("DM", dm, lp, lo), ("HSR", hsr, rp, ro)):
                t = tbl.copy()
                t.insert(0, "ARM", arm)
                t["IN_AMPLICON"] = amp[arm].to_numpy()
                t["SHARED"] = pd.notna(pd.Series(partner, index=t.index))
                t["PARTNER_EID"] = partner
                t["OFFSET_BP"] = off
                parts.append(t)
            assign = pd.concat(parts, ignore_index=True)
            p = os.path.join(out_dir, f"arm_extremity_assignment.{variant}.w{w}.tsv")
            assign.to_csv(p, sep="\t", index=False)
            written.append(p)

            per = (
                assign.groupby(["#CHR", "ARM"])["SHARED"]
                .agg(N="size", SHARED="sum")
                .reset_index()
            )
            per["UNIQUE"] = per["N"] - per["SHARED"]
            per = per.pivot(
                index="#CHR", columns="ARM", values=["N", "SHARED", "UNIQUE"]
            )
            per.columns = [f"{a}_{b}" for a, b in per.columns]
            per = per.fillna(0).astype(int).reset_index()
            p = os.path.join(out_dir, f"arm_extremity_by_chrom.{variant}.w{w}.tsv")
            per.to_csv(p, sep="\t", index=False)
            written.append(p)

    summary = pd.DataFrame(rows)
    p = os.path.join(out_dir, "arm_extremity_overlap.tsv")
    summary.to_csv(p, sep="\t", index=False)
    written.append(p)
    return summary, written


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-d", "--validated-dir", default=VALIDATED)
    ap.add_argument("-o", "--out-dir", default=os.path.join(VALIDATED, "arm_overlap"))
    ap.add_argument("-v", "--variants", nargs="+", default=list(VARIANTS))
    ap.add_argument("-w", "--windows", nargs="+", type=int, default=list(WINDOWS))
    ap.add_argument("-r", "--ref-window", type=int, default=REF_WINDOW)
    ap.add_argument("-c", "--consensus-dir", default=CONSENSUS)
    ap.add_argument("-p", "--pad", type=int, default=PAD)
    args = ap.parse_args()

    logging.basicConfig(
        level=logging.INFO, format="%(levelname)s %(name)s: %(message)s"
    )
    summary, written = compare(
        args.validated_dir,
        args.out_dir,
        args.variants,
        args.windows,
        args.ref_window,
        args.consensus_dir,
        args.pad,
    )
    print(summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    for p in written:
        print(f"wrote {p}")


if __name__ == "__main__":
    main()
