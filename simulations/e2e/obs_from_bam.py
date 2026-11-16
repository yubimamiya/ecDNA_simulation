#!/usr/bin/env python3
"""Observation tables (obs/) from one case's simulated BAMs, in the simulator's schema (bench_IW_intpsi end-to-end, 2026-11-15).

So RCK-ecDNA can run end to end on the same reads CoRAL and CE see, instead of on the count layer's draw.
Run with the e2e-align env's python (pysam, bcftools and whatshap on PATH).

    python e2e/obs_from_bam.py --reads READS_DIR --run SIM_RUN_DIR --out OUT_RUN_DIR [--threads 8]

Writes OUT_RUN_DIR/obs/ (the files subgraph_construct.py and rck_inputs.py read) and links OUT_RUN_DIR/truth to the
simulator run's truth/ (used only for scoring and the subgraph's truth-coverage report, never by the observations).
The simulator run itself is only read (obs/windows/sample_ids.tsv is copied).

Observations, all from the BAMs (MAPQ >= 20 everywhere):
  windows/   1 kb bins over footprint.bed (the grid's bins; the rest of the genome has no reads):
             rdcount = primary reads starting in the bin, depth = mean primary depth, rdr = (T/sum T)/(N/sum N);
             region_id = chromosome, seg_id = '.', is_loh = False (neither is read downstream)
  snp.*      het SNVs called in the normal (bcftools mpileup | call -mv, 1 Mb chunks in parallel; GT 0/1, QUAL >= 20, DP >= 8), phased by
             WhatsHap on the normal and tumour reads together (--ignore-read-groups); unphased sites dropped.
             A / B = reads carrying the allele of WhatsHap's first / second haplotype (bcftools mpileup AD), per
             sample, so A/B follow the observed phase within each WhatsHap block, as the simulator's do.
  adjacency.tsv   novel adjacencies from split reads of the tumour: each read's alignments (primary + SA tag),
             ordered along the read, each with >= MIN_ALN bp on the reference; consecutive alignments give a join
             (exit extremity, entry extremity) unless they continue the reference within REF_GAP bp. Joins with
             the same chromosomes and sides cluster when both positions are within CLUSTER_BP (greedy, sorted);
             the cluster's position is the median. #NOV = distinct reads.
  extremity.tsv   every adjacency extremity: #NOV summed over its adjacencies, #REF = tumour alignments that
             cross the extremity with >= MIN_ANCHOR bp on both sides, VAF = NOV / (NOV + REF).
  adjacency_allele(_ends).tsv   per supporting read, the haplotype of the alignment at each end (>= 2 phased SNPs,
             >= 75% agreeing, else unknown). Ends: counts per end. Adjacency: A when the known ends are all A, B
             when all B, otherwise (none known, or A and B) U.
  path.tsv   reads with >= 1 novel join, as the simulator writes them: one EID@side pair per traversed segment;
             an interior end is its join's clustered extremity; an outer end is snapped to the nearest adjacency
             extremity of the same side beyond the alignment's end (else the footprint boundary), so reads of one
             molecule path share one PATH. #NOV = reads per distinct PATH (either direction).
"""
import argparse
import gzip
import os
import re
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

MAPQ = 20
MIN_ALN = 500
REF_GAP = 50
CLUSTER_BP = 100
MIN_ANCHOR = 1000
BIN = 1000
REFERENCE = "/n/fs/yubi-iw/ref/GRCh38_no_alt.fa"
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


# ---------------------------------------------------------------------------------------------- windows

def footprint(reads):
    return [(c, int(s), int(e)) for c, s, e in
            (l.split()[:3] for l in open(reads / "footprint.bed") if l.strip())]


def windows(reads, fp, obs, sim_run):
    rows, depth, count = [], {}, {}
    for name in ("normal", "tumor"):
        bam = pysam.AlignmentFile(str(reads / f"{name}.bam"))
        d_all, c_all = [], []
        for chrom, s, e in fp:
            n = (e - s) // BIN
            d, c = np.zeros(n), np.zeros(n, dtype=np.int64)
            for r in bam.fetch(chrom, s, e):
                if r.is_secondary or r.is_supplementary or r.is_unmapped or r.mapping_quality < MAPQ:
                    continue
                a, b = max(s, r.reference_start), min(e, r.reference_end)
                if r.reference_start >= s and r.reference_start < e:
                    c[(r.reference_start - s) // BIN] += 1
                if b <= a:
                    continue
                i, j = (a - s) // BIN, (b - 1 - s) // BIN
                if i == j:
                    d[i] += b - a
                else:
                    d[i] += (s + (i + 1) * BIN) - a
                    d[i + 1:j] += BIN
                    d[j] += b - (s + j * BIN)
            d_all.append(d / BIN)
            c_all.append(c)
            if name == "normal":
                for k in range(n):
                    rows.append((chrom, s + k * BIN, s + (k + 1) * BIN, chrom, ".", False))
        depth[name], count[name] = np.concatenate(d_all), np.concatenate(c_all)
    wdir = obs / "windows"
    wdir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=["#CHR", "START", "END", "region_id", "seg_id", "is_loh"]).to_csv(
        wdir / "window.tsv.gz", sep="\t", index=False)
    np.savez_compressed(wdir / "window.depth.npz", mat=np.stack([depth["normal"], depth["tumor"]], 1).astype(np.float32))
    np.savez_compressed(wdir / "window.rdcount.npz", mat=np.stack([count["normal"], count["tumor"]], 1).astype(np.int32))
    t, n = count["tumor"] / max(count["tumor"].sum(), 1), count["normal"] / max(count["normal"].sum(), 1)
    rdr = np.divide(t, n, out=np.full(t.shape, np.nan), where=n > 0)
    np.savez_compressed(wdir / "window.rdr.npz", mat=rdr[:, None].astype(np.float32))
    shutil.copy(sim_run / "obs" / "windows" / "sample_ids.tsv", wdir / "sample_ids.tsv")
    return len(rows)


# ---------------------------------------------------------------------------------------------- SNPs

def sh(cmd, **kw):
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash", **kw)


def snps(reads, fp, obs, work, threads):
    bed = work / "fp.bed"
    bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in fp))
    calls, het, phased = work / "calls.vcf.gz", work / "het.vcf.gz", work / "phased.vcf.gz"
    chunks = [(c, x, min(e, x + 1_000_000)) for c, s, e in fp for x in range(s, e, 1_000_000)]
    parts = []
    jobs = []
    for k, (c, x, y) in enumerate(chunks):  # 1 Mb chunks in parallel: single-threaded mpileup on long reads is slow
        part = work / f"calls.{k:04d}.vcf.gz"
        parts.append(part)
        jobs.append(f"bcftools mpileup -f {REFERENCE} -r {c}:{x + 1}-{y} -q {MAPQ} -Q 0 -a AD,DP -d 2000 {reads}/normal.bam 2>/dev/null"
                    f" | bcftools call -mv -Oz -o {part} 2>/dev/null")
    (work / "calls.jobs").write_text("\n".join(jobs) + "\n")
    sh(f"xargs -P {threads} -I CMD bash -c CMD < {work}/calls.jobs")
    sh(f"bcftools concat -Oz -o {calls} " + " ".join(str(p) for p in parts))
    sh(f"bcftools view -v snps -m2 -M2 -i 'GT=\"het\" && QUAL>=20 && INFO/DP>=8' -Oz -o {het} {calls} && bcftools index -f {het}")
    sh(f"whatshap phase --ignore-read-groups --reference {REFERENCE} -o {phased} {het} {reads}/normal.bam {reads}/tumor.bam"
       f" > {work}/whatshap.log 2>&1 && bcftools index -f {phased}")
    q = subprocess.run(f"bcftools query -i 'GT=\"0|1\" || GT=\"1|0\"' -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\n' {phased}",
                       shell=True, check=True, capture_output=True, text=True, executable="/bin/bash").stdout
    sites = pd.DataFrame([l.split("\t") for l in q.strip().split("\n") if l], columns=["#CHR", "POS", "REF", "ALT", "GT"])
    sites["POS"] = sites["POS"].astype(int)
    tsv = work / "sites.tsv"
    sites[["#CHR", "POS"]].to_csv(tsv, sep="\t", index=False, header=False)
    ad = subprocess.run(f"bcftools mpileup -f {REFERENCE} -T {tsv} -q {MAPQ} -Q 0 -a AD -d 5000 {reads}/normal.bam {reads}/tumor.bam 2>/dev/null"
                        f" | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%AD\\t]\\n'",
                        shell=True, check=True, capture_output=True, text=True, executable="/bin/bash").stdout
    counts = {}
    for line in ad.strip().split("\n"):
        f = line.rstrip("\t").split("\t")
        if len(f) < 6:
            continue
        alts = f[3].split(",")
        per = []
        for sample_ad in f[4:6]:
            v = [int(x) if x != "." else 0 for x in sample_ad.split(",")]
            per.append(v)
        counts[(f[0], int(f[1]))] = (alts, per)
    A = np.zeros((len(sites), 2), dtype=np.int32)
    B = np.zeros((len(sites), 2), dtype=np.int32)
    for i, r in enumerate(sites.itertuples(index=False)):
        if (r[0], r[1]) not in counts:
            continue
        alts, per = counts[(r[0], r[1])]
        k = alts.index(r[3]) + 1 if r[3] in alts else None
        for j in range(2):
            ref_n, alt_n = per[j][0], (per[j][k] if k is not None and k < len(per[j]) else 0)
            A[i, j], B[i, j] = (ref_n, alt_n) if r[4] == "0|1" else (alt_n, ref_n)
    starts = (sites["POS"] - 1) // BIN * BIN
    out = pd.DataFrame({"#CHR": sites["#CHR"], "POS": sites["POS"], "POS0": sites["POS"] - 1, "START": starts,
                        "END": starts + BIN, "GT": sites["GT"], "PHASE": (sites["GT"] == "0|1").astype(int),
                        "region_id": sites["#CHR"], "seg_id": ".", "is_loh": False})
    wdir = obs / "windows"
    out.to_csv(wdir / "snp.tsv.gz", sep="\t", index=False)
    np.savez_compressed(wdir / "snp.Aallele.npz", mat=A)
    np.savez_compressed(wdir / "snp.Ballele.npz", mat=B)
    np.savez_compressed(wdir / "snp.Tallele.npz", mat=A + B)
    # haplotype lookup for reads: chrom -> (pos0 sorted, base on hap A (first), base on hap B)
    lookup = {}
    for chrom, g in sites.groupby("#CHR"):
        g = g.sort_values("POS")
        first = np.where(g["GT"] == "0|1", g["REF"], g["ALT"])
        second = np.where(g["GT"] == "0|1", g["ALT"], g["REF"])
        lookup[chrom] = (g["POS"].values - 1, first, second)
    return len(sites), lookup


# ---------------------------------------------------------------------------------------------- reads -> joins

def parse_cigar(cigar):
    ops = [(int(n), op) for n, op in CIGAR_RE.findall(cigar)]
    lead = ops[0][0] if ops[0][1] in "SH" else 0
    trail = ops[-1][0] if ops[-1][1] in "SH" else 0
    ref_len = sum(n for n, op in ops if op in "MDN=X")
    q_len = sum(n for n, op in ops if op in "MI=X")
    return lead, trail, ref_len, q_len


def alignments(read):
    """[(chrom, start, end, strand, qstart_on_read, mapq)] of the primary record and its SA entries."""
    out = []
    lead, trail, ref_len, q_len = parse_cigar(read.cigarstring)
    strand = "-" if read.is_reverse else "+"
    q0 = lead if strand == "+" else trail
    out.append((read.reference_name, read.reference_start, read.reference_start + ref_len, strand, q0, read.mapping_quality))
    for sa in read.get_tag("SA").rstrip(";").split(";"):
        chrom, pos, strand, cigar, mapq = sa.split(",")[:5]
        lead, trail, ref_len, q_len = parse_cigar(cigar)
        q0 = lead if strand == "+" else trail
        out.append((chrom, int(pos) - 1, int(pos) - 1 + ref_len, strand, q0, int(mapq)))
    return sorted(out, key=lambda a: a[4])


def entry_exit(aln):
    chrom, s, e, strand = aln[:4]
    return ((chrom, s, "-"), (chrom, e - 1, "+")) if strand == "+" else ((chrom, e - 1, "+"), (chrom, s, "-"))


def is_reference(x, y):
    """exit x continues into entry y along the reference."""
    if x[0] != y[0]:
        return False
    if x[2] == "+" and y[2] == "-":
        return 0 <= y[1] - (x[1] + 1) <= REF_GAP or abs(y[1] - (x[1] + 1)) <= REF_GAP
    if x[2] == "-" and y[2] == "+":
        return abs(x[1] - (y[1] + 1)) <= REF_GAP
    return False


def read_haplotype(rec, lookup):
    if rec.reference_name not in lookup:
        return "U"
    pos, first, second = lookup[rec.reference_name]
    i, j = np.searchsorted(pos, [rec.reference_start, rec.reference_end])
    if j - i < 2:
        return "U"
    pairs = dict((r, q) for q, r in rec.get_aligned_pairs(matches_only=True) if pos[i] <= r <= pos[j - 1])
    seq = rec.query_sequence
    a = b = 0
    for k in range(i, j):
        q = pairs.get(int(pos[k]))
        if q is None:
            continue
        base = seq[q]
        a += base == first[k]
        b += base == second[k]
    if a + b < 2:
        return "U"
    return "A" if a >= 0.75 * (a + b) else ("B" if b >= 0.75 * (a + b) else "U")


def joins(reads, fp, lookup):
    bam = pysam.AlignmentFile(str(reads / "tumor.bam"))
    hap, chains, seen = {}, {}, set()
    for chrom, s, e in fp:
        for rec in bam.fetch(chrom, s, e):
            if rec.is_secondary or rec.is_unmapped or rec.mapping_quality < MAPQ or not rec.has_tag("SA"):
                continue
            hap[(rec.query_name, rec.reference_name, rec.reference_start, "-" if rec.is_reverse else "+")] = read_haplotype(rec, lookup)
            if rec.is_supplementary or rec.query_name in seen:
                continue
            seen.add(rec.query_name)
            alns = [a for a in alignments(rec) if a[5] >= MAPQ and a[2] - a[1] >= MIN_ALN]
            if len(alns) >= 2:
                chains[rec.query_name] = alns
    return chains, hap


def cluster(chains, hap):
    """Novel joins clustered into adjacencies; per read, its chain as [(entry, exit)] with join ids."""
    raw = []  # (key, p1, p2, read, idx, h1, h2)
    for name, alns in chains.items():
        ends = [entry_exit(a) for a in alns]
        for i in range(len(alns) - 1):
            x, y = ends[i][1], ends[i + 1][0]
            if is_reference(x, y):
                continue
            hx = hap.get((name, alns[i][0], alns[i][1], alns[i][3]), "U")
            hy = hap.get((name, alns[i + 1][0], alns[i + 1][1], alns[i + 1][3]), "U")
            a, b, ha, hb = (x, y, hx, hy) if (x[0], x[1], x[2]) <= (y[0], y[1], y[2]) else (y, x, hy, hx)
            raw.append(((a[0], a[2], b[0], b[2]), a[1], b[1], name, i, ha, hb))
    raw.sort(key=lambda r: (r[0], r[1], r[2]))
    clusters, member = [], {}
    for r in raw:
        placed = False
        for cid in range(len(clusters) - 1, max(-1, len(clusters) - 50), -1):
            c = clusters[cid]
            if c["key"] == r[0] and abs(np.median(c["p1"]) - r[1]) <= CLUSTER_BP and abs(np.median(c["p2"]) - r[2]) <= CLUSTER_BP:
                c["p1"].append(r[1]); c["p2"].append(r[2]); c["reads"].append(r)
                member[(r[3], r[4])] = cid
                placed = True
                break
        if not placed:
            clusters.append({"key": r[0], "p1": [r[1]], "p2": [r[2]], "reads": [r]})
            member[(r[3], r[4])] = len(clusters) - 1
    for c in clusters:
        c["pos1"], c["pos2"] = int(np.median(c["p1"])), int(np.median(c["p2"]))
    return clusters, member


def eid(chrom, pos, side):
    return f"{chrom}:{pos}{side}"


def adjacency_tables(clusters, obs, reads):
    rows, allele, ends = [], [], []
    for k, c in enumerate(clusters, 1):
        c1, o1, c2, o2 = c["key"]
        aid = f"bam{k:05d}"
        c["aid"] = aid
        names = {r[3] for r in c["reads"]}
        rows.append({"AID": aid, "EID-1": eid(c1, c["pos1"], o1), "#CHR-1": c1, "START-1": c["pos1"], "END-1": c["pos1"] + 1,
                     "ORIENT-1": o1, "EID-2": eid(c2, c["pos2"], o2), "#CHR-2": c2, "START-2": c["pos2"],
                     "END-2": c["pos2"] + 1, "ORIENT-2": o2, "#NOV": len(names)})
        per_read = {}
        for r in c["reads"]:
            per_read.setdefault(r[3], (r[5], r[6]))
        nA = nB = nU = 0
        e = {"A1": 0, "B1": 0, "A2": 0, "B2": 0}
        for h1, h2 in per_read.values():
            known = {h for h in (h1, h2) if h != "U"}
            if known == {"A"}:
                nA += 1
            elif known == {"B"}:
                nB += 1
            else:
                nU += 1
            for h, side in ((h1, "1"), (h2, "2")):
                if h != "U":
                    e[h + side] += 1
        allele.append({"AID": aid, "#NOV_A": nA, "#NOV_B": nB, "#NOV_U": nU})
        ends.append({"AID": aid, "EID-1": rows[-1]["EID-1"], "#NOV_A-1": e["A1"], "#NOV_B-1": e["B1"],
                     "EID-2": rows[-1]["EID-2"], "#NOV_A-2": e["A2"], "#NOV_B-2": e["B2"]})
    adj = pd.DataFrame(rows, columns=["AID", "EID-1", "#CHR-1", "START-1", "END-1", "ORIENT-1", "EID-2", "#CHR-2",
                                      "START-2", "END-2", "ORIENT-2", "#NOV"])
    adj.to_csv(obs / "adjacency.tsv", sep="\t", index=False)
    pd.DataFrame(allele, columns=["AID", "#NOV_A", "#NOV_B", "#NOV_U"]).to_csv(obs / "adjacency_allele.tsv", sep="\t", index=False)
    pd.DataFrame(ends, columns=["AID", "EID-1", "#NOV_A-1", "#NOV_B-1", "EID-2", "#NOV_A-2", "#NOV_B-2"]).to_csv(
        obs / "adjacency_allele_ends.tsv", sep="\t", index=False)
    # extremities
    nov = defaultdict(int)
    where = {}
    for _, r in adj.iterrows():
        for s in ("1", "2"):
            nov[r[f"EID-{s}"]] += int(r["#NOV"])
            where[r[f"EID-{s}"]] = (r[f"#CHR-{s}"], int(r[f"START-{s}"]), r[f"ORIENT-{s}"])
    bam = pysam.AlignmentFile(str(reads / "tumor.bam"))
    ext = []
    for e, (chrom, pos, side) in sorted(where.items()):
        cut = pos + 1 if side == "+" else pos  # the reference junction crossed: [.. cut-1 | cut ..]
        ref_n = 0
        for rec in bam.fetch(chrom, max(0, cut - 1), cut + 1):
            if rec.is_secondary or rec.is_unmapped or rec.mapping_quality < MAPQ:
                continue
            if rec.reference_start <= cut - MIN_ANCHOR and rec.reference_end >= cut + MIN_ANCHOR:
                ref_n += 1
        denom = ref_n + nov[e]
        ext.append({"EID": e, "#CHR": chrom, "START": pos, "END": pos + 1, "POS0": pos, "#REF": ref_n,
                    "#NOV": nov[e], "VAF": nov[e] / denom if denom else np.nan})
    pd.DataFrame(ext, columns=["EID", "#CHR", "START", "END", "POS0", "#REF", "#NOV", "VAF"]).to_csv(
        obs / "extremity.tsv", sep="\t", index=False)
    return adj


def path_table(chains, clusters, member, fp, obs):
    side_pos = defaultdict(list)  # (chrom, side) -> sorted known extremity positions
    for c in clusters:
        side_pos[(c["key"][0], c["key"][1])].append(c["pos1"])
        side_pos[(c["key"][2], c["key"][3])].append(c["pos2"])
    for k in side_pos:
        side_pos[k] = sorted(set(side_pos[k]))
    bounds = defaultdict(list)
    for chrom, s, e in fp:
        bounds[chrom].append((s, e))

    def snap(chrom, pos, side):
        """outer end: the nearest known extremity of this side beyond pos (the segment end the read lies in)."""
        cand = side_pos.get((chrom, side), [])
        lo_bound = min((s for s, e in bounds[chrom] if s <= pos < e), default=pos)
        hi_bound = max((e for s, e in bounds[chrom] if s <= pos < e), default=pos + 1) - 1
        if side == "-":  # a segment's left end: the largest known '-' position <= pos
            i = np.searchsorted(cand, pos + CLUSTER_BP, side="right") - 1
            return cand[i] if i >= 0 else lo_bound
        i = np.searchsorted(cand, pos - CLUSTER_BP, side="left")
        return cand[i] if i < len(cand) else hi_bound

    def joined_end(cid, which):
        c = clusters[cid]
        return eid(c["key"][0], c["pos1"], c["key"][1]) if which == 1 else eid(c["key"][2], c["pos2"], c["key"][3])

    counts = defaultdict(int)
    for name, alns in chains.items():
        ends = [entry_exit(a) for a in alns]
        n = len(alns)
        jid = [member.get((name, i)) for i in range(n - 1)]
        if all(j is None for j in jid):
            continue
        # split the chain where a consecutive pair is neither a reference continuation nor a clustered join
        steps, run = [], []
        for i in range(n):
            entry, exit_ = ends[i]
            if i == 0 or (jid[i - 1] is None and not is_reference(ends[i - 1][1], entry)):
                if run:
                    steps.append(run)
                run = []
            ent = None
            if i > 0 and jid[i - 1] is not None:
                c = clusters[jid[i - 1]]
                ent = joined_end(jid[i - 1], 1) if (c["key"][0], c["key"][1]) == (entry[0], entry[2]) and abs(c["pos1"] - entry[1]) <= CLUSTER_BP else joined_end(jid[i - 1], 2)
            ex = None
            if i < n - 1 and jid[i] is not None:
                c = clusters[jid[i]]
                ex = joined_end(jid[i], 1) if (c["key"][0], c["key"][1]) == (exit_[0], exit_[2]) and abs(c["pos1"] - exit_[1]) <= CLUSTER_BP else joined_end(jid[i], 2)
            if ent is None:
                ent = eid(entry[0], snap(entry[0], entry[1], entry[2]), entry[2])
            if ex is None:
                ex = eid(exit_[0], snap(exit_[0], exit_[1], exit_[2]), exit_[2])
            run.append((f"{ent}@{entry[2]}", f"{ex}@{exit_[2]}"))
        if run:
            steps.append(run)
        for run in steps:
            if len(run) < 2:
                continue
            flat = [t for pair in run for t in pair]
            rev = [t for pair in reversed(run) for t in reversed(pair)]
            key = min(",".join(flat), ",".join(rev))
            counts[key] += 1
    rows = [{"PID": f"bampath{i:05d}", "PATH": p, "NSTEP": p.count(",") + 1, "#NOV": n}
            for i, (p, n) in enumerate(sorted(counts.items(), key=lambda kv: -kv[1]), 1)]
    pd.DataFrame(rows, columns=["PID", "PATH", "NSTEP", "#NOV"]).to_csv(obs / "path.tsv", sep="\t", index=False)
    return len(rows)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--reads", type=Path, required=True)
    p.add_argument("--run", type=Path, required=True, help="the simulator run (truth/ is linked, sample_ids.tsv copied)")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=8)
    a = p.parse_args(argv)
    if (a.out / "obs" / ".obs_ok").exists():
        print(f"{a.out}: done already")
        return
    obs = a.out / "obs"
    obs.mkdir(parents=True, exist_ok=True)
    work = a.out / ".work"
    work.mkdir(exist_ok=True)
    if not (a.out / "truth").exists():
        os.symlink(os.path.abspath(a.run / "truth"), a.out / "truth")
    fp = footprint(a.reads)
    nbins = windows(a.reads, fp, obs, a.run)
    nsnps, lookup = snps(a.reads, fp, obs, work, a.threads)
    chains, hap = joins(a.reads, fp, lookup)
    clusters, member = cluster(chains, hap)
    adj = adjacency_tables(clusters, obs, a.reads)
    npaths = path_table(chains, clusters, member, fp, obs)
    shutil.copy(work / "whatshap.log", obs / "whatshap.log")
    shutil.rmtree(work, ignore_errors=True)
    summary = dict(bins=nbins, het_snps_phased=nsnps, split_reads=len(chains), adjacencies=len(adj),
                   adjacencies_ge20=int((adj["#NOV"] >= 20).sum()), paths=npaths)
    (obs / "obs_from_bam.json").write_text(pd.Series(summary).to_json(indent=2))
    (obs / ".obs_ok").write_text("ok\n")
    print(summary)


if __name__ == "__main__":
    main()
