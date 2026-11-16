#!/usr/bin/env python3
"""Check one case's simulated reads against the simulator's count layer (bench_IW_intpsi end-to-end work, 2026-11-15).

    python e2e/check_reads.py --run RUN_DIR --config CONFIG.yaml --reads READS_DIR [--windows 300] [--snps 400]

Run with the e2e-align env's python (pysam). Writes READS_DIR/check_reads.json and prints a summary. Three checks:
  depth     mean primary-alignment depth (MAPQ >= 20) in random 10 kb windows of the footprint, over the count
            layer's expectation gamma * total CN (Sample.total_cn): ratio per window; reported separately for
            windows outside and inside the ecDNA species' bins, tumour and normal
  baf       ALT fraction at random het SNPs (MAPQ >= 20, base quality >= 7) against the mixture's expectation
            (Sample.baf, B's share of copies; ALT is on B when grid.snp_alt_hap = 1); tumour only
  junctions reads with alignments ending within 200 bp of both extremities of each ecDNA novel adjacency
            (obs/adjacency.tsv rows whose truth/adjacency_clone.tsv IS_ECDNA is True), against that adjacency's
            #NOV in obs/adjacency.tsv (the count layer's draw; the ratio is expected near 1, not equal)
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import emit_reads as er  # noqa: E402


def window_depth(bam, chrom, start, end, minq=20):
    total = 0
    for r in bam.fetch(chrom, start, end):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.mapping_quality < minq:
            continue
        total += max(0, min(end, r.reference_end) - max(start, r.reference_start))
    return total / (end - start)


def alignment_ends(read):
    """(chrom, pos) of both ends of the primary alignment and of every SA alignment."""
    out = [(read.reference_name, read.reference_start), (read.reference_name, read.reference_end)]
    if read.has_tag("SA"):
        for sa in read.get_tag("SA").rstrip(";").split(";"):
            chrom, pos, strand, cigar = sa.split(",")[:4]
            pos = int(pos) - 1
            ref_len = sum(int(n) for n, op in zip(*[iter(__import__("re").split(r"([MIDNSHP=X])", cigar)[:-1])] * 2)
                          if op in "MDN=X")
            out += [(chrom, pos), (chrom, pos + ref_len)]
    return out


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--reads", type=Path, required=True)
    p.add_argument("--windows", type=int, default=300)
    p.add_argument("--snps", type=int, default=400)
    a = p.parse_args(argv)
    cfg, grid, clones, species, mixture = er.rebuild(a.config)
    rng = np.random.default_rng(0)
    fp = er.footprint(grid, species, 5_000_000, 2_000_000)
    in_species = np.zeros(grid.nbins, dtype=bool)
    for sp in species:
        for st in sp.walk.steps:
            in_species[st.lo:st.hi] = True
    mean_len = er.read_length_params(cfg)[0]
    out = {}
    fp_bins = np.concatenate([np.arange(lo, hi - 10) for lo, hi in fp])
    for sample in mixture.samples:
        name = "normal" if sample.sample_type == "normal" else "tumor"
        bam = pysam.AlignmentFile(str(a.reads / f"{name}.bam"))
        gamma = er.gamma_of(cfg, sample, mean_len)
        rows = []
        for k in rng.choice(fp_bins, size=min(a.windows, fp_bins.size), replace=False):
            k = int(k)
            if grid.bin_end[k + 9] - grid.bin_start[k] != 10 * (grid.bin_end[k] - grid.bin_start[k]):
                continue
            chrom = grid.chroms[int(grid.bin_chrom[k])]
            expected = gamma * float(sample.total_cn[k:k + 10].mean())
            observed = window_depth(bam, chrom, int(grid.bin_start[k]), int(grid.bin_end[k + 9]))
            rows.append(dict(ecdna=bool(in_species[k:k + 10].any()), expected=expected, observed=observed))
        d = pd.DataFrame(rows)
        d["ratio"] = d["observed"] / d["expected"]
        out[f"depth_{name}"] = {("ecdna" if e else "background"): dict(n=int(len(g)), median_ratio=float(g["ratio"].median()),
                                                                       iqr=[float(g["ratio"].quantile(.25)), float(g["ratio"].quantile(.75))])
                                for e, g in d.groupby("ecdna")}
        if name != "tumor":
            continue
        # BAF at het SNPs
        sel = np.flatnonzero(np.isin(grid.snp_bin, fp_bins))
        pick = rng.choice(sel, size=min(a.snps, sel.size), replace=False)
        brow = []
        ref = pysam.FastaFile(str(Path("/n/fs/yubi-iw/ref/GRCh38_no_alt.fa")))
        for i in pick:
            k = int(grid.snp_bin[i])
            chrom, pos0 = grid.chroms[int(grid.bin_chrom[k])], int(grid.snp_pos[i]) - 1
            refb = ref.fetch(chrom, pos0, pos0 + 1).upper()
            if refb not in "ACGT":
                continue
            altb = refb.translate(er.TRANSITION)
            counts = {"A": 0, "C": 0, "G": 0, "T": 0}
            for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, min_mapping_quality=20, min_base_quality=7, stepper="nofilter"):
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                        continue
                    b = pr.alignment.query_sequence[pr.query_position]
                    if b in counts:
                        counts[b] += 1
            n = counts[refb] + counts[altb]
            if n < 5:
                continue
            baf_b = float(sample.baf[k])
            exp_alt = baf_b if int(grid.snp_alt_hap[i]) == 1 else 1 - baf_b
            brow.append(dict(ecdna=bool(in_species[k]), expected=exp_alt, observed=counts[altb] / n, depth=n))
        b = pd.DataFrame(brow)
        b["err"] = b["observed"] - b["expected"]
        out["baf_tumor"] = {("ecdna" if e else "background"): dict(n=int(len(g)), mean_err=float(g["err"].mean()),
                                                                   mean_abs_err=float(g["err"].abs().mean()),
                                                                   corr=float(np.corrcoef(g["expected"], g["observed"])[0, 1]) if len(g) > 2 and g["expected"].std() > 0 else None)
                            for e, g in b.groupby("ecdna")}
        # junction-spanning reads of ecDNA novel adjacencies
        adj = pd.read_csv(a.run / "obs" / "adjacency.tsv", sep="\t")
        cl = pd.read_csv(a.run / "truth" / "adjacency_clone.tsv", sep="\t")
        ec = adj.merge(cl[["AID", "IS_ECDNA"]], on="AID")
        ec = ec[ec["IS_ECDNA"].astype(str) == "True"]
        jrows = []
        for _, r in ec.iterrows():
            c1, p1, c2, p2 = r["#CHR-1"], int(r["START-1"]), r["#CHR-2"], int(r["START-2"])
            names = set()
            for read in bam.fetch(c1, max(0, p1 - 200), p1 + 200):
                if read.is_secondary or read.mapping_quality < 20:
                    continue
                ends = alignment_ends(read)
                near1 = any(c == c1 and abs(q - p1) <= 200 for c, q in ends)
                near2 = any(c == c2 and abs(q - p2) <= 200 for c, q in ends)
                if near1 and near2 and (c1 != c2 or abs(p1 - p2) > 400):
                    names.add(read.query_name)
            jrows.append(dict(aid=r["AID"], nov_counts=int(r["#NOV"]), reads=len(names)))
        j = pd.DataFrame(jrows)
        out["junctions_ecdna"] = dict(n=int(len(j)), total_nov_counts=int(j["nov_counts"].sum()) if len(j) else 0,
                                      total_reads=int(j["reads"].sum()) if len(j) else 0,
                                      per_adjacency=j.to_dict("records"))
    (a.reads / "check_reads.json").write_text(json.dumps(out, indent=2))
    summary = {k: v for k, v in out.items() if k != "junctions_ecdna"}
    summary["junctions_ecdna"] = {k: v for k, v in out.get("junctions_ecdna", {}).items() if k != "per_adjacency"}
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
