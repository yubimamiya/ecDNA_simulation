"""Truth mixture graph of a simulator run, per amplicon, in AmpliconArchitect (AA) format.

    python simulations/truth_mixture.py RUN_DIR [--sample tumor1] [--outdir DIR]

The simulator writes one AA graph per ecDNA species (``truth/aa/<species>_graph.txt``), each
with the copy counts of a single molecule. A method run on the sample sees the mixture: every
species at its copies per cell plus the background genome. Graph-level metrics (AA's
error-free reconstruction, CoRAL's breakpoint-graph accuracy, segment copy-number error) need
that mixture, so this script builds it from the truth tables:

* ``truth/aa/<species>_cycles.txt`` and ``_graph.txt``: each species' intervals, segments, walk
  and junctions (with their traversal counts);
* ``truth/proportions.tsv``: the species' copies per cell (``ecdna_burden`` PHI) and the clone
  shares U of the sample;
* ``truth/clones.tsv``: the background (chromosomal) allele copy numbers of every clone;
* ``truth/segments.tsv``: the allele copy numbers of the mixture, background and ecDNA, for the
  primary (first) tumor sample;
* ``truth/adjacency_clone.tsv``, ``obs/adjacency.tsv`` and ``truth/rck/rck.acnt.tsv``: the
  background (non-ecDNA) junctions inside the amplicon and their copy numbers per clone.

Amplicons follow ecSimulator. ecSimulator (``ecSimulator.py`` ``run_sim``, ``ecSim_IO.write_outputs``)
generates each amplicon on its own and writes one ``<prefix>_amplicon<N>_graph.txt`` and
``_cycles.txt`` per amplicon (N from 1); it has no joint multi-amplicon graph. An amplicon's
graph holds the segments of its intervals (``bp_intervals``) and every edge its structure
traverses, with the traversal counts. Here an amplicon is a connected group of species whose
intervals overlap or abut (nested species share intervals by construction), and each gets its
own pair of files, as ecSimulator would write them:

``truth/aa/mixture_amplicon<N>_graph.txt``
    sequence edges: the amplicon's intervals cut at every species segment boundary, every
    ``segments.tsv`` boundary and every background breakend inside them. PredictedCopyCount
    is the mixture total copy number per cell: sum over clones of U x (a + b) plus, for each
    species, PHI x the number of times its walk covers the segment. Discordant edges: every
    species junction (PHI x its traversal count, summed over species) and every background
    junction with an end in the amplicon (sum over clones of U x copies). Concordant edges join
    neighbouring segments, with the copy number left by node balance. AverageCoverage repeats
    the copy number and NumberReadsMapped / NumberOfReadPairs are 0 (no reads in the truth).
``truth/aa/mixture_amplicon<N>_cycles.txt``
    the amplicon's merged intervals and segments, and one cycle per species over those
    segments, ``Copy_count`` = PHI (``Species=`` names it).
``truth/aa/mixture_amplicon<N>_segments.tsv``
    the allele copy numbers the AA format cannot hold (its graph is parsed positionally by
    CoRAL; see the README): ``chrom start end cn cn_a cn_b``, AA coordinates. Alleles are
    known for the primary tumor sample only (``segments.tsv``); for another sample cn_a and
    cn_b are left empty.
``truth/aa/mixture_amplicons.tsv``
    one row per amplicon: its species, intervals and sample.

Coordinates are AA's: 1-based, inclusive. A simulator position ``p`` (0-based) is AA ``p + 1``
at both ends (``chr:p-`` is the 1-based start ``p + 1``; ``chr:p+``, the last base, is ``p + 1``).
"""
from __future__ import annotations

import argparse
import ast
import glob
import os
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import pandas as pd

Breakend = Tuple[str, int, str]  # (chrom, AA position, strand)


@dataclass
class Species:
    name: str
    intervals: List[Tuple[str, int, int]]  # AA, 1-based inclusive
    segments: Dict[str, Tuple[str, int, int]]
    walk: List[Tuple[str, str]]  # (segment id, strand)
    circular: bool
    junctions: Dict[Tuple[Breakend, Breakend], float] = field(default_factory=dict)  # traversal counts
    phi: float = 0.0


# ---------------------------------------------------------------------------------------------- #
# reading
# ---------------------------------------------------------------------------------------------- #

def parse_breakend(text: str) -> Breakend:
    chrom, rest = text.strip().rsplit(":", 1)
    return chrom, int(rest[:-1]), rest[-1]


def edge_key(a: Breakend, b: Breakend) -> Tuple[Breakend, Breakend]:
    """One key for both directions of an edge (ecSimulator writes the smaller breakend first)."""
    return (a, b) if (a[0], a[1]) <= (b[0], b[1]) else (b, a)


def read_species(aa_dir: str, name: str) -> Species:
    intervals, segments, walk, circular = [], {}, [], True
    with open(os.path.join(aa_dir, name + "_cycles.txt")) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if f[0] == "Interval":
                intervals.append((f[2], int(f[3]), int(f[4])))
            elif f[0] == "Segment":
                segments[f[1]] = (f[2], int(f[3]), int(f[4]))
            elif line.startswith("Cycle=") and not walk:
                parts = dict(p.split("=", 1) for p in line.strip().split(";") if "=" in p)
                tokens = [t.strip() for t in parts["Segments"].split(",") if t.strip()]
                circular = not any(t[:-1] == "0" for t in tokens)
                walk = [(t[:-1], t[-1]) for t in tokens if t[:-1] != "0"]
    sp = Species(name, intervals, segments, walk, circular)
    graph_path = os.path.join(aa_dir, name + "_graph.txt")
    if not os.path.exists(graph_path):
        sp.junctions = walk_junctions(sp)
        return sp
    with open(graph_path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if f[0] == "discordant":
                a, b = f[1].split("->")
                key = edge_key(parse_breakend(a), parse_breakend(b))
                sp.junctions[key] = sp.junctions.get(key, 0.0) + float(f[2])
    return sp


def walk_junctions(sp: Species) -> Dict[Tuple[Breakend, Breakend], float]:
    """Discordant edges and their traversal counts from the walk, as ``ecSim_IO.write_bpg_file``
    derives them (for runs whose truth/aa has a cycles file but no graph file)."""
    out: Dict[Tuple[Breakend, Breakend], float] = {}
    steps = [(sp.segments[sid], strand) for sid, strand in sp.walk]
    pairs = list(zip(steps, steps[1:] + steps[:1])) if sp.circular else list(zip(steps, steps[1:]))
    for ((c1, s1, e1), st1), ((c2, s2, e2), st2) in pairs:
        a = (c1, e1, "+") if st1 == "+" else (c1, s1, "-")
        b = (c2, s2, "-") if st2 == "+" else (c2, e2, "+")
        key = edge_key(a, b)
        (x, y) = key
        if x[0] == y[0] and y[1] - x[1] == 1 and x[2] == "+" and y[2] == "-":
            continue  # concordant
        out[key] = out.get(key, 0.0) + 1.0
    return out


def read_tsv(path: str) -> Optional[pd.DataFrame]:
    return pd.read_csv(path, sep="\t") if os.path.exists(path) else None


def tumor_samples(props: pd.DataFrame) -> List[str]:
    clones = props[props["KIND"] == "clone"]
    return [s for s in dict.fromkeys(clones["SAMPLE"].astype(str)) if s != "normal"]


def clone_shares(props: pd.DataFrame, sample: str) -> Dict[str, float]:
    rows = props[(props["KIND"] == "clone") & (props["SAMPLE"].astype(str) == sample)]
    return {str(r["ID"]): float(r["U"]) for r in rows.to_dict("records")}


def species_phi(props: pd.DataFrame, sample: str) -> Dict[str, float]:
    rows = props[(props["KIND"] == "ecdna_burden") & (props["SAMPLE"].astype(str) == sample)]
    return {str(r["ID"]): float(r["PHI"]) for r in rows.to_dict("records") if pd.notna(r["PHI"])}


def background_junctions(run_dir: str, shares: Dict[str, float]) -> Dict[Tuple[Breakend, Breakend], float]:
    """Non-ecDNA junctions with their copies per cell (sum over clones of U x copies, all phasings).

    Copy numbers come from ``truth/rck/rck.acnt.tsv``; without it, every clone the junction is
    shared by (``SHARED_CLONES``) carries one copy."""
    tdir = os.path.join(run_dir, "truth")
    clone = read_tsv(os.path.join(tdir, "adjacency_clone.tsv"))
    adjs = read_tsv(os.path.join(run_dir, "obs", "adjacency.tsv"))
    if clone is None or adjs is None:
        return {}
    acnt = read_tsv(os.path.join(tdir, "rck", "rck.acnt.tsv"))
    copies: Dict[str, Dict[str, float]] = {}
    if acnt is not None:
        for r in acnt.to_dict("records"):
            m = re.search(r"cn=(\{.*\})", str(r["extra"]))
            if m:
                copies[str(r["aid"])] = {c: float(sum(v.values())) for c, v in ast.literal_eval(m.group(1)).items()}
    background = {str(r["AID"]): r for r in clone.to_dict("records") if not str(r["IS_ECDNA"]).lower() == "true"}
    out: Dict[Tuple[Breakend, Breakend], float] = {}
    for r in adjs.to_dict("records"):
        aid = str(r["AID"])
        if aid not in background:
            continue
        if aid in copies:
            cn = sum(shares.get(c, 0.0) * v for c, v in copies[aid].items())
        else:
            shared = [c for c in str(background[aid]["SHARED_CLONES"]).split(",") if c and c != "."]
            cn = sum(shares.get(c, 0.0) for c in shared)
        if cn <= 0:
            continue
        a = (str(r["#CHR-1"]), int(r["START-1"]) + 1, str(r["ORIENT-1"]))
        b = (str(r["#CHR-2"]), int(r["START-2"]) + 1, str(r["ORIENT-2"]))
        key = edge_key(a, b)
        out[key] = out.get(key, 0.0) + cn
    return out


# ---------------------------------------------------------------------------------------------- #
# building
# ---------------------------------------------------------------------------------------------- #

def merge_intervals(intervals: Sequence[Tuple[str, int, int]], gap: int = 1) -> List[Tuple[str, int, int]]:
    """Merge AA intervals that overlap or lie within ``gap`` bp (1 = abutting)."""
    out: List[Tuple[str, int, int]] = []
    for c, s, e in sorted(intervals):
        if out and out[-1][0] == c and s <= out[-1][2] + gap:
            out[-1] = (c, out[-1][1], max(out[-1][2], e))
        else:
            out.append((c, s, e))
    return out


def group_amplicons(species: Sequence[Species], gap: int = 1) -> List[List[Species]]:
    """Connected groups of species whose intervals overlap or abut, ordered by first interval."""
    parent = list(range(len(species)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, a in enumerate(species):
        for j in range(i + 1, len(species)):
            b = species[j]
            if any(ca == cb and sa <= eb + gap and sb <= ea + gap
                   for ca, sa, ea in a.intervals for cb, sb, eb in b.intervals):
                parent[find(i)] = find(j)
    groups: Dict[int, List[Species]] = defaultdict(list)
    for i, sp in enumerate(species):
        groups[find(i)].append(sp)
    return sorted(groups.values(), key=lambda g: min(iv for sp in g for iv in sp.intervals))


def _inside(intervals, chrom, pos) -> bool:
    return any(c == chrom and s <= pos <= e for c, s, e in intervals)


def mixture_segments(intervals, cuts: Dict[str, set]) -> List[Tuple[str, int, int]]:
    """The intervals cut at ``cuts`` ({chrom: 1-based starts of a new segment})."""
    out = []
    for c, s, e in intervals:
        starts = sorted({s} | {p for p in cuts.get(c, ()) if s < p <= e})
        for a, b in zip(starts, starts[1:] + [e + 1]):
            out.append((c, a, b - 1))
    return out


def _cn_at(table: pd.DataFrame, chrom: str, s: int, e: int, column: str) -> float:
    """Length-weighted mean of ``column`` of 0-based half-open ``table`` rows over AA [s, e]."""
    rows = table[(table["#CHR"].astype(str) == chrom) & (table["START"] < e) & (table["END"] > s - 1)]
    total = 0.0
    for r in rows.to_dict("records"):
        overlap = min(e, int(r["END"])) - max(s - 1, int(r["START"]))
        total += overlap * float(r[column])
    return total / (e - s + 1)


def _same(x: Optional[float], y: Optional[float]) -> bool:
    return (x is None and y is None) or (x is not None and y is not None and abs(x - y) <= 1e-9 * max(1.0, abs(x)))


def merge_silent(segments, cn, cn_a, cn_b, at):
    """Join neighbouring segments whose boundary no method could see: no junction ends there
    and the copy numbers (total and alleles) are the same on both sides. ecSimulator keeps such
    boundaries (a segment it split for an SV that a later event removed); AA's segments end
    only at breakpoints and copy-number changes."""
    out = [[segments[0], cn[0], cn_a[0], cn_b[0]]] if segments else []
    for seg, t, a, b in zip(segments[1:], cn[1:], cn_a[1:], cn_b[1:]):
        (c1, s1, e1), last = out[-1][0], out[-1]
        silent = (seg[0] == c1 and seg[1] == e1 + 1 and (c1, e1, "+") not in at and (c1, seg[1], "-") not in at
                  and _same(last[1], t) and _same(last[2], a) and _same(last[3], b))
        if silent:
            last[0] = (c1, s1, seg[2])
        else:
            out.append([seg, t, a, b])
    return [o[0] for o in out], [o[1] for o in out], [o[2] for o in out], [o[3] for o in out]


def species_coverage(sp: Species, segment: Tuple[str, int, int]) -> int:
    """How many times the species' walk covers a mixture segment (it lies within whole steps)."""
    c, s, e = segment
    n = 0
    for sid, _ in sp.walk:
        cc, ss, ee = sp.segments[sid]
        if cc == c and ss <= s and e <= ee:
            n += 1
    return n


def species_walk_over(sp: Species, segments: Sequence[Tuple[str, int, int]], number: Dict[Tuple[str, int, int], int]) -> List[str]:
    """The species walk over the mixture segments: reference-contiguous steps merged into runs
    (a mixture segment can span a silent boundary of the species), each run cut into the
    segments it covers."""
    runs: List[Tuple[str, int, int, str]] = []
    for sid, strand in sp.walk:
        c, s, e = sp.segments[sid]
        if runs:
            pc, ps, pe, pst = runs[-1]
            if pc == c and pst == strand and ((strand == "+" and s == pe + 1) or (strand == "-" and e == ps - 1)):
                runs[-1] = (c, min(ps, s), max(pe, e), strand)
                continue
        runs.append((c, s, e, strand))
    if sp.circular and len(runs) > 1:
        (c, s, e, st), (fc, fs, fe, fst) = runs[-1], runs[0]
        if c == fc and st == fst and ((st == "+" and fs == e + 1) or (st == "-" and fe == s - 1)):
            runs[0] = (c, min(s, fs), max(e, fe), st)
            runs.pop()
    out = []
    for c, s, e, strand in runs:
        pieces = [seg for seg in segments if seg[0] == c and s <= seg[1] and seg[2] <= e]
        pieces.sort(key=lambda x: x[1], reverse=(strand == "-"))
        out += ["{n}{st}".format(n=number[p], st=strand) for p in pieces]
    return out


@dataclass
class Amplicon:
    index: int
    species: List[Species]
    intervals: List[Tuple[str, int, int]]
    segments: List[Tuple[str, int, int]]
    cn: List[float]
    cn_a: List[Optional[float]]
    cn_b: List[Optional[float]]
    discordant: Dict[Tuple[Breakend, Breakend], float]
    concordant: Dict[Tuple[Breakend, Breakend], float]


def build(run_dir: str, sample: Optional[str] = None, merge_gap: int = 1) -> Tuple[str, List[Amplicon], List[str]]:
    """(sample, amplicons, warnings) of a simulator run."""
    tdir = os.path.join(run_dir, "truth")
    aa_dir = os.path.join(tdir, "aa")
    props = read_tsv(os.path.join(tdir, "proportions.tsv"))
    clones = read_tsv(os.path.join(tdir, "clones.tsv"))
    segtab = read_tsv(os.path.join(tdir, "segments.tsv"))
    ecdna = read_tsv(os.path.join(tdir, "ecdna.tsv"))
    if props is None or clones is None:
        raise ValueError("{d}: truth/proportions.tsv and truth/clones.tsv are needed".format(d=run_dir))
    names = [str(n) for n in ecdna["SPECIES"]] if ecdna is not None else sorted(
        os.path.basename(p)[:-len("_cycles.txt")] for p in glob.glob(os.path.join(aa_dir, "*_cycles.txt"))
        if not os.path.basename(p).startswith("mixture_"))
    missing = [n for n in names if not os.path.exists(os.path.join(aa_dir, n + "_cycles.txt"))]
    if missing:
        raise ValueError("{d}: no truth/aa files for {m}; this run predates truth/aa".format(d=run_dir, m=", ".join(missing)))
    tumors = tumor_samples(props)
    sample = sample or tumors[0]
    primary = sample == tumors[0]
    shares = clone_shares(props, sample)
    phi = species_phi(props, sample)
    warnings: List[str] = []
    species = [read_species(aa_dir, n) for n in names]
    for sp in species:
        sp.phi = phi.get(sp.name, 0.0)
    background = background_junctions(run_dir, shares)
    bg_a = sum(u * clones["A_" + k] for k, u in shares.items() if "A_" + k in clones)
    bg_b = sum(u * clones["B_" + k] for k, u in shares.items() if "B_" + k in clones)
    bgtab = clones[["#CHR", "START", "END"]].assign(BG_A=bg_a, BG_B=bg_b)

    amplicons = []
    for index, group in enumerate(group_amplicons(species, merge_gap), start=1):
        intervals = merge_intervals([iv for sp in group for iv in sp.intervals], merge_gap)
        cuts: Dict[str, set] = defaultdict(set)
        for sp in group:
            for c, s, e in sp.segments.values():
                cuts[c] |= {s, e + 1}
        if segtab is not None:
            for r in segtab.to_dict("records"):
                cuts[str(r["#CHR"])] |= {int(r["START"]) + 1, int(r["END"]) + 1}
        edges = {k: v for k, v in background.items() if _inside(intervals, k[0][0], k[0][1]) or _inside(intervals, k[1][0], k[1][1])}
        for key in edges:
            for c, p, strand in key:
                cuts[c].add(p if strand == "-" else p + 1)
        segments = mixture_segments(intervals, cuts)
        cn, cn_a, cn_b = [], [], []
        for seg in segments:
            c, s, e = seg
            ec = sum(sp.phi * species_coverage(sp, seg) for sp in group)
            bga, bgb = _cn_at(bgtab, c, s, e, "BG_A"), _cn_at(bgtab, c, s, e, "BG_B")
            total = bga + bgb + ec
            cn.append(total)
            if primary and segtab is not None:
                a, b = _cn_at(segtab, c, s, e, "CN_A"), _cn_at(segtab, c, s, e, "CN_B")
                if abs(a + b - total) > 1e-6 * max(1.0, total):
                    warnings.append("amplicon {i} {c}:{s}-{e}: segments.tsv total {t1:.4f}, background + species {t2:.4f}".format(
                        i=index, c=c, s=s, e=e, t1=a + b, t2=total))
                cn_a.append(a)
                cn_b.append(b)
            else:
                cn_a.append(None)
                cn_b.append(None)
        discordant: Dict[Tuple[Breakend, Breakend], float] = defaultdict(float)
        for sp in group:
            for key, count in sp.junctions.items():
                discordant[key] += sp.phi * count
        for key, value in edges.items():
            discordant[key] += value
        at: Dict[Breakend, float] = defaultdict(float)
        for (a, b), v in discordant.items():
            at[a] += v
            if b != a:
                at[b] += v
        segments, cn, cn_a, cn_b = merge_silent(segments, cn, cn_a, cn_b, at)
        concordant = {}
        for i in range(len(segments) - 1):
            (c1, _, e1), (c2, s2, _) = segments[i], segments[i + 1]
            if c1 != c2 or s2 != e1 + 1:
                continue
            left = cn[i] - at.get((c1, e1, "+"), 0.0)
            right = cn[i + 1] - at.get((c2, s2, "-"), 0.0)
            concordant[((c1, e1, "+"), (c2, s2, "-"))] = max(0.0, min(left, right))
        amplicons.append(Amplicon(index, group, intervals, segments, cn, cn_a, cn_b, dict(discordant), concordant))
    return sample, amplicons, warnings


# ---------------------------------------------------------------------------------------------- #
# writing
# ---------------------------------------------------------------------------------------------- #

def _be(b: Breakend) -> str:
    return "{c}:{p}{s}".format(c=b[0], p=b[1], s=b[2])


def write_amplicon(outdir: str, amp: Amplicon, sample: str, header: str) -> Dict[str, str]:
    prefix = os.path.join(outdir, "mixture_amplicon{i}".format(i=amp.index))
    paths = {"graph": prefix + "_graph.txt", "cycles": prefix + "_cycles.txt", "segments": prefix + "_segments.tsv"}
    lines = [header, "SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped"]
    for (c, s, e), cn in zip(amp.segments, amp.cn):
        lines.append("\t".join(["sequence", "{c}:{s}-".format(c=c, s=s), "{c}:{e}+".format(c=c, e=e), repr(float(cn)),
                                repr(float(cn)), str(e - s + 1), "0"]))
    lines.append("BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, "
                 "HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence")
    for kind, edges in (("concordant", amp.concordant), ("discordant", amp.discordant)):
        for (a, b), cn in sorted(edges.items()):
            lines.append("\t".join([kind, _be(a) + "->" + _be(b), repr(float(cn)), "0", "None", "None"]))
    with open(paths["graph"], "w") as handle:
        handle.write("\n".join(lines) + "\n")

    number = {seg: i for i, seg in enumerate(amp.segments, start=1)}
    lines = [header] + ["\t".join(["Interval", str(i), c, str(s), str(e)]) for i, (c, s, e) in enumerate(amp.intervals, start=1)]
    lines.append("List of cycle segments")
    lines += ["\t".join(["Segment", str(number[seg]), seg[0], str(seg[1]), str(seg[2])]) for seg in amp.segments]
    for k, sp in enumerate(amp.species, start=1):
        walk = species_walk_over(sp, amp.segments, number)
        length = sum(sp.segments[sid][2] - sp.segments[sid][1] + 1 for sid, _ in sp.walk)
        if not sp.circular:
            walk = ["0+"] + walk + ["0-"]
        lines.append("Cycle={k};Copy_count={w};Length={n};Segments={s};Species={sp}".format(
            k=k, w=repr(float(sp.phi)), n=length, s=",".join(walk), sp=sp.name))
    with open(paths["cycles"], "w") as handle:
        handle.write("\n".join(lines) + "\n")

    pd.DataFrame({"chrom": [s[0] for s in amp.segments], "start": [s[1] for s in amp.segments],
                  "end": [s[2] for s in amp.segments], "cn": amp.cn, "cn_a": amp.cn_a, "cn_b": amp.cn_b}).to_csv(
        paths["segments"], sep="\t", index=False)
    return paths


def write_all(run_dir: str, outdir: Optional[str] = None, sample: Optional[str] = None) -> pd.DataFrame:
    outdir = outdir or os.path.join(run_dir, "truth", "aa")
    os.makedirs(outdir, exist_ok=True)
    sample, amplicons, warnings = build(run_dir, sample)
    for w in warnings:
        print("warning: " + w, file=sys.stderr)
    header = "# truth mixture (amplicon-allele-analysis simulations/truth_mixture.py) sample={s}".format(s=sample)
    rows = []
    for amp in amplicons:
        paths = write_amplicon(outdir, amp, sample, header)
        rows.append({"amplicon": amp.index, "species": ",".join(sp.name for sp in amp.species),
                     "intervals": ",".join("{c}:{s}-{e}".format(c=c, s=s, e=e) for c, s, e in amp.intervals),
                     "sample": sample, "n_segments": len(amp.segments), "n_discordant": len(amp.discordant),
                     "graph": os.path.basename(paths["graph"]), "cycles": os.path.basename(paths["cycles"]),
                     "segments": os.path.basename(paths["segments"])})
    index = pd.DataFrame(rows)
    index.to_csv(os.path.join(outdir, "mixture_amplicons.tsv"), sep="\t", index=False)
    return index


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run_dir", nargs="+", help="simulator run directories (with truth/ and obs/)")
    parser.add_argument("--sample", default=None, help="tumor sample (default: the first, which segments.tsv describes)")
    parser.add_argument("--outdir", default=None, help="default RUN_DIR/truth/aa; with several runs, OUTDIR/<run name>")
    args = parser.parse_args(argv)
    for run in args.run_dir:
        out = None
        if args.outdir:
            out = args.outdir if len(args.run_dir) == 1 else os.path.join(args.outdir, os.path.basename(os.path.normpath(run)))
        index = write_all(run, out, args.sample)
        print("{r}: {n} amplicon(s) -> {o}".format(r=run, n=len(index), o=out or os.path.join(run, "truth", "aa")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
