#!/usr/bin/env python3
"""L5 reads for an existing simulator run: haplotype sequences of the amplicon footprint and NanoSim long reads.

Separate from the simulator on purpose (bench_IW_intpsi end-to-end work, 2026-11-15). It does not
re-run or rewrite the run: it rebuilds layers L0-L3 in memory from the run's config (each layer has
its own seeded generator, io_utils.layer_rng, so the rebuild is exact), checks the rebuild against the
run's stored truth, and writes everything under a separate output folder. src/simulation.py::run_reads
is left as it is.

Author: written with Claude Code for the bench_IW_intpsi end-to-end comparison (2026-11-15)

Usage:
    python e2e/emit_reads.py --run RUN_DIR --config CONFIG.yaml --out OUTDIR --reference GRCh38.fa
                             [--flank-bp 5000000] [--threads 8] [--nanosim-env ENV] [--model PREFIX]
                             [--sequences-only] [--keep-sequences] [--seed-offset 0]

Inputs
    RUN_DIR      an existing simulator run (truth/ is read for the consistency check only)
    CONFIG.yaml  the run's config (configs/<set>/<case>.yaml)
    reference    chr-prefixed GRCh38 FASTA with a samtools .fai beside it; must match hg38.sizes
Outputs (OUTDIR, created; refuses to overwrite a finished one)
    footprint.bed            the simulated regions: every ecDNA interval +- flank, clipped to the grid, plus a
                             sentinel window at the middle of every chromosome arm (purity / ploidy), merged
    groups.tsv               one row per NanoSim run: sample, group, topology, sequences, bp, per-base
                             coverage, reads requested, reads written
    tumor.fastq.gz, normal.fastq.gz   all reads of a sample (aligned and unaligned NanoSim reads)
    manifest.json            parameters, gamma, the truth checks, tool versions, timings
    sequences/               the haplotype FASTAs (deleted unless --keep-sequences)
Model
    Sequences. Haplotype H of a reference interval is the reference with every het SNP whose ALT sits on
    H (grid.snp_alt_hap) replaced by its transition (A<->G, C<->T). A clone contributes its chromosome
    walks (Clone.walks) restricted to the footprint: maximal runs of the walk that stay inside it, so its
    own SVs inside the footprint are kept. An ecDNA species contributes its whole circular walk.
    Coverage. The count layer's depth per copy, gamma = library * mean read length / sum_bins(total CN *
    bin size) (emit_counts._bin_reads), per sample. A clone i sequence gets gamma * u_i, species s gets
    gamma * burden_s (= sum_i u_i psi_{s,i}); the normal sample is its one clone at u = 1.
    Footprint. Why reads cover only part of the genome, how the footprint is built and what each size is based
    on: README.md, "Partial-genome design".
    Reads. Requested reads = coverage * bp / mean length * (1 + unaligned/aligned), the model's unaligned
    (random) read rate, so the aligned reads give the coverage. NanoSim genome mode per group (circular for species), lognormal lengths with the count layer's
    mean and N50 (median = mean / exp(s^2/2), s = sqrt(2 ln(N50/mean))), seed from the run's
    random_seed. Not modelled (unlike the counts): the per-bin coverage bias and NB over-dispersion.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SIM = HERE.parent
sys.path.insert(0, str(SIM / "src"))

from clones import build_clones  # noqa: E402
from grid import build_grid  # noqa: E402
from io_utils import layer_rng, load_config  # noqa: E402
from mixture import build_mixture  # noqa: E402
from structures import build_structures  # noqa: E402

REF_AUX = SIM.parent / "data" / "COLO320" / "COLO320DM_0911" / "GRCh38_reference"
SECTIONS = ["l0_grid", "l1_clones", "l2_structures", "l2b_segments", "l3_mixture", "l4_counts", "l5_reads"]
TRANSITION = str.maketrans("ACGTacgt", "GTACgtac")
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
QUAL = "5"  # Phred 20
DEFAULT_NANOSIM_ENV = "/n/fs/yubi-iw/conda/envs/e2e-nanosim"
DEFAULT_MODEL = "/n/fs/yubi-iw/ref/nanosim_models/promethion_10_4_1_guppy_model/colo320dm_promethion_r10_4_1"


# ---------------------------------------------------------------------------- rebuild + checks


def rebuild(config: Path):
    """Layers L0-L3 exactly as the simulator built them (same aux files as bench_nested.simulate)."""
    cfg = load_config(config, SECTIONS)
    grid = build_grid(cfg, REF_AUX / "hg38.sizes", REF_AUX / "hg38.regions.bed", mappability_bed=None,
                      snp_vcf=None, rng=layer_rng(cfg, "grid"))
    clones = build_clones(cfg, grid, rng=layer_rng(cfg, "clones"))
    species = build_structures(cfg, grid, blacklist_beds=None, oncogene_bed=None, rng=layer_rng(cfg, "structures"))
    mixture = build_mixture(cfg, grid, clones, species, rng=layer_rng(cfg, "mixture"))
    return cfg, grid, clones, species, mixture


def check_truth(run: Path, grid, clones, species, mixture) -> dict:
    """Compare the rebuild with the run's truth tables; raise on any difference."""
    out: dict = {}
    prop = pd.read_csv(run / "truth" / "proportions.tsv", sep="\t")
    tumor = next(s for s in mixture.samples if s.sample_type == "tumor")
    for _, r in prop[prop["KIND"] == "clone"].iterrows():
        sample = next(s for s in mixture.samples if s.name == r["SAMPLE"])
        if not math.isclose(sample.u[r["ID"]], float(r["U"]), rel_tol=1e-9):
            raise RuntimeError(f"u mismatch {r['SAMPLE']} {r['ID']}: {sample.u[r['ID']]} vs {r['U']}")
    for _, r in prop[prop["KIND"] == "ecdna_psi"].iterrows():
        if not math.isclose(mixture.psi[r["ID"]][r["CLONE"]], float(r["PSI"]), rel_tol=1e-9):
            raise RuntimeError(f"psi mismatch {r['ID']} {r['CLONE']}")
    for _, r in prop[(prop["KIND"] == "ecdna_burden") & (prop["SAMPLE"] == tumor.name)].iterrows():
        if not math.isclose(tumor.burden[r["ID"]], float(r["PHI"]), rel_tol=1e-9):
            raise RuntimeError(f"burden mismatch {r['ID']}")
    out["proportions"] = "ok"
    # species footprint: the bins of every species walk against truth/aa intervals
    seg = pd.read_csv(run / "truth" / "clones.tsv", sep="\t")
    for _, r in seg.iterrows():
        if r["#CHR"] not in grid.chrom_bins:
            continue
        clo, chi = grid.chrom_bins[r["#CHR"]]
        lo = clo + int(np.searchsorted(grid.bin_start[clo:chi], int(r["START"]), side="left"))
        if lo >= chi or grid.bin_start[lo] != int(r["START"]):
            continue
        for cid, clone in clones.clones.items():
            for hi, hap in ((0, "A"), (1, "B")):
                col = f"{hap}_{cid}"
                if col in seg.columns and int(clones.cn[cid][hi][lo]) != int(r[col]):
                    raise RuntimeError(f"clone CN mismatch {cid} {hap} at segment {r['SID']}")
    out["clone_cn"] = "ok"
    walks = (run / "truth" / "walks.walk").read_text().split(">")
    names = {w.split()[0] for w in walks if w.strip() and not w.startswith("path")}
    if names != {sp.sid for sp in species}:
        raise RuntimeError(f"species mismatch {names} vs {[sp.sid for sp in species]}")
    out["species"] = sorted(names)
    return out


# ---------------------------------------------------------------------------- footprint


def footprint(grid, species, flank_bp: int, sentinel_bp: int = 0) -> list[tuple[int, int]]:
    """Bin ranges [lo, hi): every species step +- flank, clipped to its grid region, merged; plus, with
    sentinel_bp, one window of that size at the middle of every grid region (chromosome arm) it does not
    overlap, so a purity / ploidy fit sees the clones' arm-level copy numbers as in whole-genome data."""
    bin_size = int(grid.bin_end[0] - grid.bin_start[0])
    pad = flank_bp // bin_size
    ranges = []
    if sentinel_bp:
        half = sentinel_bp // bin_size // 2
        for rlo, rhi in grid.region_bins.values():
            mid = (rlo + rhi) // 2
            ranges.append((max(rlo, mid - half), min(rhi, mid + half)))
    for sp in species:
        for st in sp.walk.steps:
            region = int(grid.bin_region[st.lo])
            rlo, rhi = grid.region_bins[region]
            ranges.append((max(rlo, st.lo - pad), min(rhi, st.hi + pad)))
    ranges.sort()
    merged: list[list[int]] = []
    for lo, hi in ranges:
        if merged and lo <= merged[-1][1] and grid.bin_region[lo] == grid.bin_region[merged[-1][1] - 1]:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return [(a, b) for a, b in merged]


def in_footprint_mask(nbins: int, fp) -> np.ndarray:
    mask = np.zeros(nbins, dtype=bool)
    for lo, hi in fp:
        mask[lo:hi] = True
    return mask


# ---------------------------------------------------------------------------- sequences


class Fasta:
    """Random access to a FASTA through its samtools .fai (fixed-width lines)."""

    def __init__(self, path: Path):
        self.fh = open(path, "rb")
        self.idx = {}
        for line in open(str(path) + ".fai"):
            name, length, offset, lbases, lwidth = line.split("\t")[:5]
            self.idx[name] = (int(length), int(offset), int(lbases), int(lwidth))

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """0-based half-open [start, end), upper case."""
        length, offset, lbases, lwidth = self.idx[chrom]
        end = min(end, length)
        a = offset + (start // lbases) * lwidth + start % lbases
        b = offset + (end // lbases) * lwidth + end % lbases
        self.fh.seek(a)
        return self.fh.read(b - a).replace(b"\n", b"").decode().upper()


class Haplotypes:
    """Haplotype-specific sequence of grid bin ranges, SNPs applied, cached per (bin range, hap)."""

    def __init__(self, grid, fasta: Fasta):
        self.grid, self.fasta = grid, fasta
        self.cache: dict = {}

    def contiguous_runs(self, lo: int, hi: int):
        """Split [lo, hi) where consecutive bins are not genomically adjacent."""
        g = self.grid
        cut = [lo]
        for k in range(lo + 1, hi):
            if g.bin_chrom[k] != g.bin_chrom[k - 1] or g.bin_start[k] != g.bin_end[k - 1]:
                cut.append(k)
        cut.append(hi)
        return [(cut[i], cut[i + 1]) for i in range(len(cut) - 1)]

    def seq(self, lo: int, hi: int, hap: str) -> str:
        key = (lo, hi, hap)
        if key in self.cache:
            return self.cache[key]
        g = self.grid
        chrom = g.chroms[int(g.bin_chrom[lo])]
        start, end = int(g.bin_start[lo]), int(g.bin_end[hi - 1])
        s = list(self.fasta.fetch(chrom, start, end))
        want = 1 if hap == "B" else 0
        a = int(np.searchsorted(g.snp_bin, lo, side="left"))
        b = int(np.searchsorted(g.snp_bin, hi, side="left"))
        for k in range(a, b):
            if int(g.snp_alt_hap[k]) == want:
                p = int(g.snp_pos[k]) - 1 - start
                if 0 <= p < len(s):
                    s[p] = s[p].translate(TRANSITION)
        out = "".join(s)
        if len(self.cache) < 4096:
            self.cache[key] = out
        return out


def step_seq(hs: Haplotypes, lo: int, hi: int, hap: str, strand: int) -> str:
    parts = [hs.seq(a, b, hap) for a, b in hs.contiguous_runs(lo, hi)]
    s = "".join(parts)
    return s if strand == 1 else s.translate(COMPLEMENT)[::-1]


def clone_pieces(walk, mask: np.ndarray):
    """Maximal runs of a linear walk inside the footprint, as lists of (lo, hi, hap, strand).

    A run continues from one step into the next only when it leaves the first step at its exit end and
    enters the next step at its entry end, so nothing outside the footprint is skipped silently.
    """
    pieces, cur, open_ = [], [], False
    for st in walk.steps:
        inside = mask[st.lo:st.hi]
        if not inside.any():
            if cur:
                pieces.append(cur)
            cur, open_ = [], False
            continue
        edges = np.flatnonzero(np.diff(np.concatenate([[0], inside.astype(np.int8), [0]])))
        subs = [(st.lo + int(edges[i]), st.lo + int(edges[i + 1])) for i in range(0, len(edges), 2)]
        if st.strand == -1:
            subs = subs[::-1]
        for j, (lo, hi) in enumerate(subs):
            entry = (lo == st.lo) if st.strand == 1 else (hi == st.hi)
            exit_ = (hi == st.hi) if st.strand == 1 else (lo == st.lo)
            if cur and not (j == 0 and entry and open_):
                pieces.append(cur)
                cur = []
            cur.append((lo, hi, st.hap, st.strand))
            open_ = exit_
    if cur:
        pieces.append(cur)
    return pieces


def write_fasta(path: Path, records) -> int:
    total = 0
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")
            total += len(seq)
    return total


# ---------------------------------------------------------------------------- reads


def read_length_params(cfg) -> tuple[float, float, float]:
    block = cfg["l4_counts"]
    mean = float(block["read_length_mean"])
    n50 = max(float(block["read_length_n50"]), mean * 1.000001)
    sigma = math.sqrt(2.0 * math.log(n50 / mean))
    return mean, mean / math.exp(sigma ** 2 / 2), sigma


def gamma_of(cfg, sample, mean_len: float) -> float:
    """emit_counts._bin_reads: budget * mean read length / sum(total CN * bin size)."""
    block = cfg["l4_counts"]
    budget = float(block["normal_library_size"] or block["library_size"]) if sample.sample_type == "normal" \
        else float(block["library_size"])
    return budget * mean_len / max(float(sample.total_cn.sum()) * float(cfg["bin_size"]), 1.0)


def nanosim(env: str, model: str, fasta: Path, n: int, circular: bool, prefix: Path, med: float, sd: float,
            seed: int, threads: int) -> None:
    cmd = [os.path.join(env, "bin", "simulator.py"), "genome", "-rg", str(fasta), "-c", model, "-o", str(prefix),
           "-n", str(n), "-dna_type", "circular" if circular else "linear",
           "-med", str(int(med)), "-sd", f"{sd:.4f}", "--seed", str(seed), "-t", str(threads)]
    env_vars = dict(os.environ, PATH=os.path.join(env, "bin") + os.pathsep + os.environ.get("PATH", ""))
    subprocess.run(cmd, check=True, env=env_vars, stdout=subprocess.DEVNULL)


def append_reads(prefix: Path, sink, tag: str) -> int:
    """Append NanoSim's FASTA reads (aligned + unaligned) to the sample's gzip FASTQ sink, prefixing read names.

    The promethion r10.4.1 model (NanoSim 3.1.0) has no base-quality profile, which NanoSim 3.2's --fastq needs,
    so reads are written as FASTA and given a constant quality (QUAL, Phred 20) here.
    """
    n = 0
    for part in sorted(prefix.parent.glob(prefix.name + "*_reads.fasta")):
        name, seq = None, []
        with open(part) as fh:
            for line in list(fh) + [">"]:
                if line.startswith(">"):
                    if name is not None:
                        s = "".join(seq)
                        sink.write(f"@{tag}_{name}\n{s}\n+\n{QUAL * len(s)}\n".encode())
                        n += 1
                    name, seq = line[1:].strip(), []
                else:
                    seq.append(line.strip())
        part.unlink()
    return n


# ---------------------------------------------------------------------------- main


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--reference", type=Path, required=True)
    p.add_argument("--flank-bp", type=int, default=5_000_000)
    p.add_argument("--sentinel-bp", type=int, default=2_000_000,
                   help="a window of this size at the middle of every chromosome arm (0: none)")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--nanosim-env", default=DEFAULT_NANOSIM_ENV)
    p.add_argument("--model", default=DEFAULT_MODEL)
    p.add_argument("--sequences-only", action="store_true")
    p.add_argument("--keep-sequences", action="store_true")
    p.add_argument("--seed-offset", type=int, default=0)
    p.add_argument("--coverage-scale", type=float, default=1.0,
                   help="multiply every coverage (pilot speed tests only; the manifest records it)")
    a = p.parse_args(argv)

    out = a.out
    if (out / "manifest.json").exists():
        sys.exit(f"{out}: finished already (manifest.json); remove the folder to redo it")
    (out / "sequences").mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    cfg, grid, clones, species, mixture = rebuild(a.config)
    checks = check_truth(a.run, grid, clones, species, mixture)
    fp = footprint(grid, species, a.flank_bp, a.sentinel_bp)
    mask = in_footprint_mask(grid.nbins, fp)
    with open(out / "footprint.bed", "w") as fh:
        for lo, hi in fp:
            fh.write(f"{grid.chroms[int(grid.bin_chrom[lo])]}\t{int(grid.bin_start[lo])}\t{int(grid.bin_end[hi - 1])}\n")

    hs = Haplotypes(grid, Fasta(a.reference))
    mean_len, med, sd = read_length_params(cfg)
    base_seed = int(cfg.get("random_seed", 0)) * 1000 + a.seed_offset
    groups = []
    for sample in mixture.samples:
        gamma = gamma_of(cfg, sample, mean_len)
        for cid, u in sample.u.items():
            if u <= 0:
                continue
            recs = []
            for walk in clones.clones[cid].walks:
                for k, piece in enumerate(clone_pieces(walk, mask)):
                    seq = "".join(step_seq(hs, lo, hi, hap, strand) for lo, hi, hap, strand in piece)
                    recs.append((f"{cid}|{walk.wid}|{k}", seq))
            groups.append(dict(sample=sample.name, group=f"clone_{cid}", circular=False, records=recs,
                               coverage=gamma * u, gamma=gamma))
        for sp in species:
            b = float(sample.burden.get(sp.sid, 0.0))
            if b <= 0:
                continue
            seq = "".join(step_seq(hs, st.lo, st.hi, st.hap, st.strand) for st in sp.walk.steps)
            groups.append(dict(sample=sample.name, group=f"ecdna_{sp.sid}", circular=True,
                               records=[(sp.sid, seq)], coverage=gamma * b, gamma=gamma))

    # NanoSim also writes unaligned (random) reads at the model's rate; ask for more so aligned reads give the coverage
    rate_file = Path(str(a.model) + "_reads_alignment_rate")
    ratio = float(rate_file.read_text().split(":")[1]) if rate_file.exists() else float("inf")
    unaligned_factor = 1.0 + 1.0 / ratio
    rows = []
    for gi, g in enumerate(groups):
        fa = out / "sequences" / f"{g['sample']}_{g['group']}.fa"
        bp = write_fasta(fa, g["records"])
        n = int(round(g["coverage"] * a.coverage_scale * bp / mean_len * unaligned_factor))
        rows.append(dict(sample=g["sample"], group=g["group"], topology="circular" if g["circular"] else "linear",
                         sequences=len(g["records"]), bp=bp, gamma=g["gamma"], coverage=g["coverage"] * a.coverage_scale,
                         reads_requested=n, reads_written=0, fasta=fa.name, seed=base_seed + gi))
    pd.DataFrame(rows).to_csv(out / "groups.tsv", sep="\t", index=False)
    timing = {"sequences_s": round(time.time() - t0, 1)}
    if a.sequences_only:
        print(pd.DataFrame(rows).drop(columns=["fasta"]).to_string())
        return

    work = out / "nanosim"
    work.mkdir(exist_ok=True)
    sinks = {}
    t1 = time.time()
    for r in rows:
        name = r["sample"] if r["sample"] == "normal" else "tumor"
        if name not in sinks:
            sinks[name] = gzip.open(out / f"{name}.fastq.gz.part", "wb", compresslevel=3)
        if r["reads_requested"] <= 0:
            continue
        prefix = work / f"{r['sample']}_{r['group']}"
        nanosim(a.nanosim_env, a.model, out / "sequences" / r["fasta"], r["reads_requested"],
                r["topology"] == "circular", prefix, med, sd, r["seed"], a.threads)
        r["reads_written"] = append_reads(prefix, sinks[name], f"{r['sample']}.{r['group']}")
    for name, fh in sinks.items():
        fh.close()
        os.replace(out / f"{name}.fastq.gz.part", out / f"{name}.fastq.gz")
    timing["nanosim_s"] = round(time.time() - t1, 1)
    pd.DataFrame(rows).to_csv(out / "groups.tsv", sep="\t", index=False)
    shutil.rmtree(work, ignore_errors=True)
    if not a.keep_sequences:
        shutil.rmtree(out / "sequences", ignore_errors=True)
    manifest = dict(run=str(a.run), config=str(a.config), reference=str(a.reference), flank_bp=a.flank_bp, sentinel_bp=a.sentinel_bp,
                    read_length=dict(mean=mean_len, median=med, sigma_log=sd), coverage_scale=a.coverage_scale,
                    model=a.model, nanosim_env=a.nanosim_env, base_quality="constant Phred 20 (NanoSim FASTA output)", base_seed=base_seed, unaligned_factor=unaligned_factor, checks=checks,
                    footprint_bp=int(sum(int(grid.bin_end[hi - 1]) - int(grid.bin_start[lo]) for lo, hi in fp)),
                    timing=timing)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
