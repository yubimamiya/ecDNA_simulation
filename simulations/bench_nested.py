#!/usr/bin/env python3
"""bench_nested: simulate the nested-ecDNA scenarios, check each seed, build and check subgraphs.

The scenarios are make_scenarios.py's `--set nested` (NESTED_SCENARIOS, demo7-based). For one
scenario, `scenario` takes its candidate seeds (NESTED_SEEDS) in order. Each seed is simulated,
then checked against the scenario's intent from truth/ alone:

  nested    every nested species has >= 80% of its bases inside the first (outer) species
  cross     at least one haplotype-crossing ecDNA junction
  samehap   no crossing ecDNA junction, and every species on one and the same haplotype
  separate  the species share no reference base (control)
  dup       the species traverses some segment at least twice (control)
  always    bulk copies per species within 10% of the ecdna_proportions target, and every
            ecDNA junction with at least 20 reads

A rejected seed is recorded and the next one tried, at most --max-tries per accepted seed,
until --accept seeds pass. Each accepted run gets one union subgraph, built with the demo7 /
demo8 flags and truth_segments.bed from truth/aa, then check_segment_blocks.py,
verify_subgraph.py, and subgraph_check.json (truth segments and junctions recovered, phase
blocks oriented right / wrong / not at all, the junction reads per copy rck_inputs.py would have
fitted). Every step is skipped when its outputs exist, so a task can be resubmitted.

    python bench_nested.py scenario nest_samehap_3to1     # simulate, check seeds, subgraphs
    python bench_nested.py scenario nest_cross_1to1 --accept 6 --candidates 30   # more seeds, from 501-530
    python bench_nested.py check-seed runs/bench_nested/nest_samehap_3to1_s301 nest_samehap_3to1
    python bench_nested.py dryrun --candidates 4 --jobs 8      # simulate + check only: configs/.../dryrun.tsv
    python bench_nested.py seeds                          # configs/bench_nested/seeds.tsv
    python bench_nested.py report                         # subgraphs/bench_nested/subgraph_checks.tsv
    python bench_nested.py rebuild [RUN ...]              # rebuild accepted seeds' subgraphs, no simulation
    python bench_nested.py --cnp rebuild [RUN ...]        # the multi-clone variant: subgraphs/bench_nested_cnp/

BENCH_NESTED_RCK_PLOIDY=N adds --rck-ploidy N to the subgraph flags (unset: the class is fitted).

Layout (relative to simulations/):
    configs/bench_nested/<scenario>_s<seed>.yaml    configs of every seed tried (tracked)
    configs/bench_nested/seeds.tsv                  accepted and rejected seeds (tracked)
    runs/bench_nested/<scenario>_s<seed>/           simulator output (ignored)
    runs/bench_nested/<scenario>.seeds.tsv          per-scenario seed records, merged into seeds.tsv
    subgraphs/bench_nested/<scenario>_s<seed>/      union/ subgraph and its checks (tracked)

    subgraphs/bench_nested_cnp/<scenario>_s<seed>/  --cnp: the same subgraphs built with --clone-profiles truth,
                                                    so union/ also holds rck_input/ (the annotated DIAG for
                                                    rck-ecdna --model multiclone); the subgraphs above are untouched

With BENCH_NESTED_ROOT set, these are $BENCH_NESTED_ROOT/configs, runs, subgraphs and subgraphs_cnp instead.

bench_IW.py reuses this module for make_scenarios.py's `--set iw` (configure()), with the extra
checks capN (no segment traversed more than N times), footprint (union of the species' bases at
most make_scenarios.IW_MAX_FOOTPRINT) and placed (every species present, with every interval it drew).
For `--set iw_allelic` (allelic siblings, l2_structures.allelic_sibling) also, per sibling and its
source species (truth cycles read with RCK's rck.ecdna.evaluate, as the scoring reads them, from the
RCK-cnp checkout beside this repository or $RCK_ROOT):

  sibling   >= 80% of the sibling's bases on the source's walk (as `nested`)
  opp       the sibling on the other haplotype on >= 90% of the shared bases
  mixed     each relation (other haplotype, same haplotype) on >= MIXED_SHARE_MIN (20%) of the shared
            bases, so >= 1 shared interval of each
  is_clean  the two alleles' rearrangements independent: no sibling breakpoint within one bin of a
            source breakpoint; RCK's generalized-IS counts over the whole truth (rck.ecdna.rck_eval,
            novel adjacencies with their haplotype labels) is_hom_same = is_hom = is_recip = 0; and no
            extremity whose distinct novel adjacencies come from different species (cross-species
            is_ext). Extremity reuse inside one species (ecSimulator's duplication / translocation
            loop, within-species is_ext) is allowed and recorded: it sets the case's stratum
  minor     every species >= make_scenarios.IW_MIN_BULK bulk copies (tumor1 phi)
  mirror    each species' larger psi in its intended tumour clone (the larger entry of its
            l3_mixture.ecdna_clone_weights_per_species row)

Strata (make_scenarios.SETS[...]["strata"], iw_allelic): `scenario` fills a quota per stratum instead of
--accept slots, e.g. 2 `clean` (no within-species is_ext: the truth is fully IS-clean) and 2 `reuse` (>= 1):
candidates are taken in order, a passing seed whose stratum is full is recorded as rejected ("stratum
... full"), and it stops when every quota is met.
"""

import argparse
import glob
import json
import os
import re
import subprocess
import sys
from argparse import Namespace
from collections import Counter

import numpy as np
import pandas as pd
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import make_scenarios  # noqa: E402
import verify_subgraph  # noqa: E402

REF = os.path.join(HERE, "..", "data", "COLO320", "COLO320DM_0911", "GRCh38_reference")
# BENCH_NESTED_ROOT relocates the three folders below (configs/, runs/, subgraphs/ under it), so a
# new benchmark can be built on scratch without touching the tracked configs and subgraphs
ROOT = os.environ.get("BENCH_NESTED_ROOT")
CONFIGS = os.path.join(ROOT, "configs") if ROOT else os.path.join(HERE, "configs", "bench_nested")
RUNS = os.path.join(ROOT, "runs") if ROOT else os.path.join(HERE, "runs", "bench_nested")
SUBGRAPHS = os.path.join(ROOT, "subgraphs") if ROOT else os.path.join(HERE, "subgraphs", "bench_nested")
SUBGRAPHS_CNP = os.path.join(ROOT, "subgraphs_cnp") if ROOT else os.path.join(HERE, "subgraphs", "bench_nested_cnp")
CNP_FLAGS = ["--clone-profiles", "truth"]  # --cnp: per-clone copy numbers (HATCHet stand-in) and the DIAG
SUBGRAPH_FLAGS = ["--union", "--observed-seeds-only", "--strong-sv-support", "20", "--jump-sv-support", "20",
                  "--rck-junction-reads-per-copy", "6.5", "--no-plot"]
# BENCH_NESTED_RCK_PLOIDY fixes rck_inputs.py's ploidy class (--rck-ploidy); unset, the class is fitted
RCK_PLOIDY = os.environ.get("BENCH_NESTED_RCK_PLOIDY")
if RCK_PLOIDY:
    SUBGRAPH_FLAGS = SUBGRAPH_FLAGS + ["--rck-ploidy", RCK_PLOIDY]
THETA_USED = 6.5
CNP = False  # set by --cnp
SET = "nested"  # make_scenarios.SETS entry; bench_IW.py sets "iw" through configure()
NAME = "bench_nested"
MIN_INSIDE, MIN_READS, MAX_RATIO_ERR, COVERAGE = 0.80, 20, 0.10, 80.0
SEED_COLUMNS = ["scenario", "slot", "try", "seed", "run", "accepted", "reasons", "n_species", "nested_inside_min",
                "n_crossing", "haplotypes", "bulk", "bulk_target", "bulk_ratio_err_max", "junction_reads_min",
                "n_junctions", "segment_max_traversals", "shared_bp", "footprint_bp", "intervals_placed"]


OPP_MIN = 0.90  # opp: share of the shared bases on the other haplotype
MIXED_SHARE_MIN = 0.20  # mixed: least share of the shared bases on each relation (other, same)
# RCK-cnp checkout (yubi_CNP_ionic) for the allelic-sibling checks' truth reader and IS counts; RCK_ROOT
# overrides the default, the checkout beside this repository
RCK_ROOT = os.path.abspath(os.environ.get("RCK_ROOT", os.path.join(HERE, "..", "..", "RCK-cnp")))


def seed_columns():
    """SEED_COLUMNS plus the configured set's own (make_scenarios.SETS[...]["seed_columns"])."""
    return SEED_COLUMNS + list(spec().get("seed_columns", ()))


def configure(set_name, name, configs, runs, subgraphs, subgraphs_cnp, cnp_flags=None, extra_subgraph_flags=()):
    """Point this module at another scenario set and its folders (bench_IW.py)."""
    global SET, NAME, CONFIGS, RUNS, SUBGRAPHS, SUBGRAPHS_CNP, CNP_FLAGS, SUBGRAPH_FLAGS
    SET, NAME, CONFIGS, RUNS, SUBGRAPHS, SUBGRAPHS_CNP = set_name, name, configs, runs, subgraphs, subgraphs_cnp
    if cnp_flags is not None:
        CNP_FLAGS = list(cnp_flags)
    SUBGRAPH_FLAGS = SUBGRAPH_FLAGS + list(extra_subgraph_flags)


def spec():
    """The make_scenarios.SETS entry of the configured set."""
    return make_scenarios.SETS[SET]


def run_name(scenario, seed):
    return "{n}_s{s}".format(n=scenario, s=seed)


def log(msg):
    print("[{n}] {m}".format(n=NAME, m=msg), flush=True)


# ---------------------------------------------------------------------------------------------- #
# simulation
# ---------------------------------------------------------------------------------------------- #

def config_path(scenario, seed):
    path = os.path.join(CONFIGS, run_name(scenario, seed) + ".yaml")
    if not os.path.exists(path):
        default = make_scenarios.load_base(spec()["base"])
        make_scenarios.write_config(make_scenarios.scenario_config(default, SET, scenario, seed), CONFIGS, scenario, seed)
    return path


def simulated(run_dir):
    return os.path.exists(os.path.join(run_dir, ".sim_ok"))


def simulate(scenario, seed):
    run_dir = os.path.join(RUNS, run_name(scenario, seed))
    if simulated(run_dir):
        log("simulated already: " + run_dir)
        return run_dir
    cmd = [sys.executable, os.path.join(HERE, "src", "simulation.py"), "-c", config_path(scenario, seed),
           "-g", os.path.join(REF, "hg38.sizes"), "-b", os.path.join(REF, "hg38.regions.bed"),
           "-o", run_dir, "--no-plots", "-v"]
    log("simulate: " + " ".join(cmd))
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    if not glob.glob(os.path.join(run_dir, "truth", "aa", "*_cycles.txt")):
        raise RuntimeError("{r}: no truth/aa cycles written (is third_party/ecSimulator checked out?)".format(r=run_dir))
    open(os.path.join(run_dir, ".sim_ok"), "w").close()
    return run_dir


# ---------------------------------------------------------------------------------------------- #
# seed check (truth/ and the config only)
# ---------------------------------------------------------------------------------------------- #

def merged_intervals(frame):
    out = {}
    for chrom, g in frame.groupby("chrom"):
        out[chrom] = verify_subgraph.merge(list(zip(g["start"], g["end"])))
    return out


def bases(intervals):
    return sum(b - a for v in intervals.values() for a, b in v)


def overlap_bp(a, b):
    return sum(verify_subgraph.overlap(b.get(c, []), s, e) for c, v in a.items() for s, e in v)


def max_traversals(run_dir, species):
    """Largest number of times the species' AA cycle lists one segment."""
    path = os.path.join(run_dir, "truth", "aa", species + "_cycles.txt")
    text = open(path).read() if os.path.exists(path) else ""
    m = re.search(r"Segments=([^;\n]+)", text)
    if not m:
        return 0
    counts = Counter(tok.strip().rstrip("+-") for tok in m.group(1).split(",") if tok.strip().rstrip("+-") not in ("", "0"))
    return max(counts.values()) if counts else 0


def bulk_copies(run_dir, sample="tumor1"):
    p = pd.read_csv(os.path.join(run_dir, "truth", "proportions.tsv"), sep="\t")
    p = p[(p["SAMPLE"] == sample) & (p["KIND"] == "ecdna_burden")]
    return {str(r.ID): float(r.PHI) for r in p.itertuples()}


def run_config(run_dir):
    path = os.path.join(run_dir, "simulation.yaml")  # the demo fixtures keep their config
    if not os.path.exists(path):
        path = os.path.join(CONFIGS, os.path.basename(run_dir.rstrip("/")) + ".yaml")
    return yaml.safe_load(open(path))


def target_shares(run_dir, species):
    cfg = run_config(run_dir)
    given = cfg["l3_mixture"].get("ecdna_proportions")
    shares = np.full(len(species), 1.0) if given is None else np.asarray(given[:len(species)], dtype=float)
    return dict(zip(species, shares / shares.sum()))


def check_seed(run_dir, scenario):
    """Intent checks of one simulated seed (module docstring). Returns a seeds.tsv row."""
    intent = spec()["intent"][scenario]
    segs = verify_subgraph.load_truth_segments(run_dir, 0.0)
    junc = verify_subgraph.load_truth_junctions(run_dir)
    ec = junc[junc["IS_ECDNA"]]
    species = sorted(segs["species"].unique(), key=lambda s: int(re.sub(r"\D", "", s) or 0))
    iv = {sp: merged_intervals(segs[segs["species"] == sp]) for sp in species}
    reasons = []

    inside = [overlap_bp(iv[sp], iv[species[0]]) / max(1, bases(iv[sp])) for sp in species[1:]]
    if "nested" in intent and (not inside or min(inside) < MIN_INSIDE):
        reasons.append("nested species {f} inside the outer one (< {m:.0%})".format(
            f=", ".join("%.2f" % x for x in inside) or "missing", m=MIN_INSIDE))
    # every phasing a junction is traversed with (PHASINGS), not only its most common one
    crossing = int(ec["PHASINGS"].map(lambda p: bool(set(p) & {"AB", "BA"})).sum())
    if "cross" in intent and crossing < 1:
        reasons.append("no haplotype-crossing ecDNA junction")
    haps = verify_subgraph.species_haplotype(junc)
    hap_text = ",".join("{s}={h}".format(s=sp, h=haps.get(sp, "?")) for sp in species)
    if "samehap" in intent and (crossing or len({haps.get(sp) for sp in species}) != 1 or haps.get(species[0]) not in ("A", "B")):
        reasons.append("species not on one haplotype ({h}; {c} crossing)".format(h=hap_text, c=crossing))
    shared = sum(overlap_bp(iv[a], iv[b]) for i, a in enumerate(species) for b in species[i + 1:])
    if "separate" in intent and shared > 0:
        reasons.append("species share {b} bp".format(b=shared))
    traversals = max(max_traversals(run_dir, sp) for sp in species)
    if "dup" in intent and traversals < 2:
        reasons.append("no segment traversed twice")
    for flag in intent:
        if flag.startswith("cap") and traversals > int(flag[3:]):
            reasons.append("a segment traversed {t} times (> {c})".format(t=traversals, c=flag[3:]))
    footprint = bases(merged_intervals(segs))
    if "footprint" in intent and footprint > make_scenarios.IW_MAX_FOOTPRINT:
        reasons.append("footprint {f:.2f} Mb (> {m:.0f} Mb)".format(f=footprint / 1e6, m=make_scenarios.IW_MAX_FOOTPRINT / 1e6))
    l2 = run_config(run_dir)["l2_structures"]
    ecdna = pd.read_csv(os.path.join(run_dir, "truth", "ecdna.tsv"), sep="\t")
    placed = ",".join(str(n) for n in ecdna["N_INTERVALS"])
    if "placed" in intent and (len(ecdna) != int(l2["num_species"]) or (ecdna["N_INTERVALS"] != int(l2["num_intervals"])).any()):
        reasons.append("{n} of {s} species, intervals placed {p} of {i}".format(
            n=len(ecdna), s=l2["num_species"], p=placed, i=l2["num_intervals"]))

    sib_row = {}
    if intent & SIBLING_FLAGS:
        sib_reasons, sib_row = sibling_checks(run_dir, intent, species)
        reasons += sib_reasons

    bulk = bulk_copies(run_dir)
    target = target_shares(run_dir, species)
    total = sum(bulk.get(sp, 0.0) for sp in species)
    errors = [abs(bulk.get(sp, 0.0) / total - target[sp]) / target[sp] for sp in species] if total > 0 else [1.0]
    if max(errors) > MAX_RATIO_ERR:
        reasons.append("bulk ratio off target by {e:.0%}".format(e=max(errors)))
    reads = ec["#NOV"].astype(float) if "#NOV" in ec else pd.Series(dtype=float)
    if not len(ec):
        reasons.append("no ecDNA junctions in truth")
    elif reads.isna().any() or reads.min() < MIN_READS:
        reasons.append("junction with {r:.0f} reads (< {m})".format(r=reads.min(), m=MIN_READS))
    seed = re.search(r"_s(\d+)$", run_dir.rstrip("/"))
    row = {"scenario": scenario, "seed": int(seed.group(1)) if seed else None,
            "run": os.path.basename(run_dir.rstrip("/")), "accepted": not reasons, "reasons": "; ".join(reasons),
            "n_species": len(species), "nested_inside_min": round(min(inside), 4) if inside else None,
            "n_crossing": crossing, "haplotypes": hap_text,
            "bulk": ",".join("%.2f" % bulk.get(sp, 0.0) for sp in species),
            "bulk_target": ",".join("%.3f" % target[sp] for sp in species),
            "bulk_ratio_err_max": round(max(errors), 4), "junction_reads_min": float(reads.min()) if len(reads) else None,
            "n_junctions": len(ec), "segment_max_traversals": traversals, "shared_bp": shared,
            "footprint_bp": footprint, "intervals_placed": placed}
    if sib_row:
        row.update(sib_row)
        row["accepted"] = not reasons
        row["reasons"] = "; ".join(reasons)
    return row


SIBLING_FLAGS = {"sibling", "opp", "mixed", "is_clean", "minor", "mirror"}


def species_hap_intervals(cycles):
    """{species: {chrom: [(start, end_exclusive, hap)]}} from RCK truth cycles (CStep ends inclusive);
    a cycle named <species>.<k> counts for <species>."""
    out = {}
    for cyc in cycles:
        name = cyc.name.split(".")[0]
        for st in cyc.steps:
            out.setdefault(name, {}).setdefault(st.chrom, set()).add((int(st.start), int(st.end) + 1, st.hap))
    return {sp: {c: sorted(v) for c, v in by.items()} for sp, by in out.items()}


def hap_overlap(sibling, source):
    """(opposite bp, same bp) where the sibling's labelled bases meet the source's."""
    opposite = same = 0
    for chrom, items in sibling.items():
        for s0, e0, h0 in items:
            for s1, e1, h1 in source.get(chrom, ()):
                bp = min(e0, e1) - max(s0, s1)
                if bp <= 0 or h0 not in ("A", "B") or h1 not in ("A", "B"):
                    continue
                if h0 == h1:
                    same += bp
                else:
                    opposite += bp
    return opposite, same


def breakpoints(cycles, species):
    """{chrom: sorted positions} of the segment boundaries of one species' truth cycles."""
    out = {}
    for cyc in cycles:
        if cyc.name.split(".")[0] != species:
            continue
        for st in cyc.steps:
            out.setdefault(st.chrom, set()).update((int(st.start), int(st.end) + 1))
    return {c: sorted(v) for c, v in out.items()}


def min_gap(a, b):
    """Smallest distance between a position of `a` and one of `b` on one chromosome (inf if none)."""
    best = float("inf")
    for chrom, xs in a.items():
        ys = np.asarray(b.get(chrom, ()), dtype=float)
        if ys.size:
            best = min(best, float(np.min(np.abs(np.asarray(xs, dtype=float)[:, None] - ys[None, :]))))
    return best


def extremity_reuse(truth, rck_eval):
    """(within, cross): extremities (rck_eval's definition) in two or more distinct novel adjacencies of one
    species, and extremities whose distinct adjacencies no single species holds all of (they come from
    different species). An extremity can count in both."""
    from collections import defaultdict

    by_species = defaultdict(list)
    for cyc in truth:
        by_species[cyc.name.split(".")[0]].append(cyc)
    adjs = {sp: rck_eval.novel_adjacencies(cs, phased=True) for sp, cs in by_species.items()}
    ids = rck_eval._extremities([j for js in adjs.values() for j in js], rck_eval.EXT_TOL)
    of = defaultdict(lambda: defaultdict(set))  # extremity -> species -> unlabelled adjacencies
    for sp, js in adjs.items():
        for a, b, _, _ in js:
            key = frozenset((ids[a], ids[b]))
            of[ids[a]][sp].add(key)
            of[ids[b]][sp].add(key)
    within = sum(1 for per in of.values() if any(len(v) > 1 for v in per.values()))
    cross = 0
    for per in of.values():
        union = set().union(*per.values())
        if len(union) > 1 and not any(v == union for v in per.values()):
            cross += 1
    return within, cross


def clone_psi(run_dir):
    """{species: {clone: psi}} from the ecdna_psi rows of truth/proportions.tsv."""
    p = pd.read_csv(os.path.join(run_dir, "truth", "proportions.tsv"), sep="\t")
    p = p[p["KIND"] == "ecdna_psi"]
    out = {}
    for r in p.itertuples():
        out.setdefault(str(r.ID), {})[str(r.CLONE)] = float(r.PSI)
    return out


def sibling_checks(run_dir, intent, species):
    """The allelic-sibling flags of the module docstring. Returns (reasons, extra seeds.tsv fields)."""
    if RCK_ROOT not in sys.path:  # appended, so no RCK module shadows one of the simulator's
        sys.path.append(RCK_ROOT)
    from rck.ecdna import evaluate as rev
    from rck.ecdna import rck_eval

    cfg = run_config(run_dir)
    l2, l3 = cfg["l2_structures"], cfg["l3_mixture"]
    bin_size = int(cfg["bin_size"])
    sources = l2.get("allelic_sibling") or []
    pairs = [("ecdna{i}".format(i=i + 1), "ecdna{j}".format(j=int(j) + 1)) for i, j in enumerate(sources) if j is not None]
    reasons = []
    if not pairs:
        return ["no allelic sibling in the config"], {}
    truth = rev.load_truth(run_dir)
    haps = species_hap_intervals(truth)
    segs = verify_subgraph.load_truth_segments(run_dir, 0.0)
    iv = {sp: merged_intervals(segs[segs["species"] == sp]) for sp in species}
    inside_all, opp_frac_all, opp_all, same_all, gaps = [], [], [], [], []
    for sib, src in pairs:
        if sib not in iv or src not in iv:
            reasons.append("sibling {s} or source {o} missing".format(s=sib, o=src))
            continue
        inside = overlap_bp(iv[sib], iv[src]) / max(1, bases(iv[sib]))
        opp, same = hap_overlap(haps.get(sib, {}), haps.get(src, {}))
        frac = opp / (opp + same) if opp + same else 0.0
        gap = min_gap(breakpoints(truth, sib), breakpoints(truth, src))
        inside_all.append(inside), opp_frac_all.append(frac), opp_all.append(opp), same_all.append(same), gaps.append(gap)
        if "sibling" in intent and inside < MIN_INSIDE:
            reasons.append("sibling {s} {f:.2f} inside {o} (< {m:.0%})".format(s=sib, f=inside, o=src, m=MIN_INSIDE))
        if "opp" in intent and frac < OPP_MIN:
            reasons.append("sibling {s} opposite on {f:.0%} of shared bases (< {m:.0%})".format(s=sib, f=frac, m=OPP_MIN))
        if "mixed" in intent and not (MIXED_SHARE_MIN <= frac <= 1 - MIXED_SHARE_MIN and same > 0 and opp > 0):
            reasons.append("sibling {s} not mixed: {f:.0%} of shared bases opposite (each relation needs >= {m:.0%})".format(
                s=sib, f=frac, m=MIXED_SHARE_MIN))
        if "is_clean" in intent and gap <= bin_size:
            reasons.append("sibling {s} breakpoint {g:.0f} bp from a {o} breakpoint (<= 1 bin)".format(s=sib, g=gap, o=src))
    is_counts = {k: v for k, v in rck_eval.score_truth(truth)["is"].items() if k.startswith("is_")}
    within, cross = extremity_reuse(truth, rck_eval)
    cross_counts = {k: is_counts[k] for k in ("is_hom_same", "is_hom", "is_recip")}
    cross_counts["is_ext_cross"] = cross
    if "is_clean" in intent and any(cross_counts.values()):
        reasons.append("truth cross-species IS violations " + ",".join(
            "{k}={v}".format(k=k, v=v) for k, v in cross_counts.items() if v))
    bulk = bulk_copies(run_dir)
    bulk_min = min(bulk.get(sp, 0.0) for sp in species)
    if "minor" in intent and bulk_min < make_scenarios.IW_MIN_BULK:
        reasons.append("a species with {b:.2f} bulk copies (< {m:g})".format(b=bulk_min, m=make_scenarios.IW_MIN_BULK))
    psi = clone_psi(run_dir)
    if "mirror" in intent:
        rows = l3.get("ecdna_clone_weights_per_species") or []
        for k, sp in enumerate(species):
            weights = rows[k] if k < len(rows) and rows[k] is not None else l3.get("ecdna_clone_weights")
            got = psi.get(sp, {})
            clones = sorted(got, key=lambda c: int(re.sub(r"\D", "", c) or 0))
            if not weights or len(clones) < 2:
                reasons.append("mirror: no clone weights or psi for {s}".format(s=sp))
                continue
            want = clones[int(np.argmax(weights[:len(clones)]))]
            top = max(got.values())
            if [c for c in clones if got[c] == top] != [want]:
                reasons.append("mirror: {s} psi {p} not largest in {w}".format(
                    s=sp, p=",".join("%g" % got[c] for c in clones), w=want))
    return reasons, {"sibling_inside": ",".join("%.3f" % x for x in inside_all),
                     "sibling_opp_frac": ",".join("%.3f" % x for x in opp_frac_all),
                     "sibling_opp_bp": ",".join(str(x) for x in opp_all),
                     "sibling_same_bp": ",".join(str(x) for x in same_all),
                     "breakpoint_gap_min": ",".join("%g" % x for x in gaps),
                     "is_truth": ",".join("{k}={v}".format(k=k, v=v) for k, v in is_counts.items()),
                     "is_ext_within": within, "is_ext_cross": cross,
                     "ext_stratum": "clean" if is_counts["is_ext"] == 0 else "reuse",
                     "bulk_min": round(bulk_min, 3),
                     "psi": ";".join("{s}:{p}".format(s=sp, p=",".join("%g" % psi.get(sp, {})[c] for c in sorted(psi.get(sp, {}))))
                                     for sp in species)}


# ---------------------------------------------------------------------------------------------- #
# subgraph and its checks
# ---------------------------------------------------------------------------------------------- #

def write_truth_segments(run_dir, path):
    segs = verify_subgraph.load_truth_segments(run_dir, 0.0)
    segs[["chrom", "start", "end"]].to_csv(path, sep="\t", index=False)


def build_subgraph(run_dir, out_dir):
    union = os.path.join(out_dir, "union")
    os.makedirs(out_dir, exist_ok=True)
    bed = os.path.join(out_dir, "truth_segments.bed")
    if not os.path.exists(bed):
        write_truth_segments(run_dir, bed)
    needed = ("edges.tsv", "segment_blocks.tsv", "scale.json") + ((os.path.join("rck_input", "rck.scnt.tsv"),) if CNP else ())
    if all(os.path.exists(os.path.join(union, f)) for f in needed):
        log("subgraph built already: " + union)
    else:
        cmd = [sys.executable, os.path.join(HERE, "subgraph_construct.py"), "--sim-dir", run_dir, "--out-dir", out_dir,
               "--truth-segments", bed] + SUBGRAPH_FLAGS + (CNP_FLAGS if CNP else [])
        log("subgraph: " + " ".join(cmd))
        with open(os.path.join(out_dir, "subgraph_construct.log"), "w") as handle:
            subprocess.run(cmd, check=True, stdout=handle, stderr=subprocess.STDOUT)
    report = os.path.join(out_dir, "check_segment_blocks.txt")
    if not os.path.exists(report):
        with open(report, "w") as handle:
            code = subprocess.run([sys.executable, os.path.join(HERE, "check_segment_blocks.py"), union],
                                  stdout=handle, stderr=subprocess.STDOUT).returncode
            handle.write("exit code {c}\n".format(c=code))
    if not os.path.exists(os.path.join(out_dir, "verify_report.txt")):
        with open(os.path.join(out_dir, "verify_subgraph.log"), "w") as handle:
            subprocess.run([sys.executable, os.path.join(HERE, "verify_subgraph.py"), "--run-dir", run_dir, "--out-dir", out_dir],
                           stdout=handle, stderr=subprocess.STDOUT)  # exit 1 = a check failed; recorded below
    check = os.path.join(out_dir, "subgraph_check.json")
    if not os.path.exists(check):  # written whole, then renamed: other tasks' reports read it
        tmp = "{c}.tmp{p}".format(c=check, p=os.getpid())
        with open(tmp, "w") as handle:
            json.dump(subgraph_check(run_dir, out_dir), handle, indent=2, default=str)
        os.replace(tmp, check)
    return union


def fitted_theta(run_dir, out_dir):
    """The junction reads per copy rck_inputs.py fits when it is not set by hand: the same
    background extremities, depth per copy and excluded amplicon spans."""
    import rck_inputs
    from subgraph_construct import load_svs

    obs_dir = os.path.join(run_dir, "obs")
    scale = json.load(open(os.path.join(out_dir, "union", "scale.json")))
    amps = json.load(open(os.path.join(out_dir, "discovered_amplicons.json")))
    exclude = [(c, int(s0), int(e0)) for a in amps for c, (s0, e0) in a["breakpoint_spans"].items()]
    obs = rck_inputs.Observations(obs_dir)
    primary = obs.tumors[0] if obs.tumors else 0
    gamma = float(scale["all_samples"][obs.names[primary]]["depth_per_copy"])
    _, ext = load_svs(obs_dir)
    theta, n = rck_inputs.junction_scale(obs, ext, primary, gamma, exclude)
    return theta, n


def block_overlaps(block, iv):
    chrom, index = block.rsplit(":", 1)
    lo, hi = int(index) * 1_000_000, (int(index) + 1) * 1_000_000
    return verify_subgraph.overlap(iv.get(chrom, []), lo, hi) > 0


def subgraph_check(run_dir, out_dir):
    """Truth segments and junctions in the union subgraph, allele calls, phase blocks, theta."""
    folder = os.path.join(out_dir, "union")
    segs = verify_subgraph.load_truth_segments(run_dir, 0.0)
    junc = verify_subgraph.load_truth_junctions(run_dir)
    sp_hap = verify_subgraph.species_haplotype(junc)
    blocks_truth = verify_subgraph.truth_block_orientation(run_dir, 1_000_000)
    R, scored = verify_subgraph.score_folder("union", folder, segs, junc, sp_hap, blocks_truth,
                                             Namespace(coverage_threshold=COVERAGE),
                                             verify_subgraph.truth_segment_haplotypes(run_dir))
    jt = R["junctions"]
    ec = jt[jt["IS_ECDNA"]]
    out = {"run": os.path.basename(run_dir.rstrip("/")),
           "segments_total": int(len(scored)), "segments_covered": int((scored["coverage_percent"] >= COVERAGE).sum()),
           "segment_coverage_min": round(float(scored["coverage_percent"].min()), 2),
           "junctions_total": int(len(ec)), "junctions_included": int(ec["in_subgraph"].sum()),
           "junctions_missing": ",".join(ec.loc[~ec["in_subgraph"], "AID"]),
           "background_junctions": int(len(R["background_junctions"])),
           "subgraph_bp": int(R["total_bp"]), "non_ecdna_bp": int(R["non_ecdna_bp"])}
    out["subgraph_fail"] = bool(out["junctions_included"] < out["junctions_total"] or out["segment_coverage_min"] < COVERAGE)
    a = R["allele"]
    out.update({"seg_calls_ok": a["seg_ok"], "seg_calls_wrong": len(a["seg_wrong"]), "seg_calls_unknown": a["seg_unknown"],
                "seg_calls_borderline": a["seg_borderline"],
                "junction_labels_ok": a["j_ok"], "junction_labels_wrong": len(a["j_wrong"]), "junction_labels_unphased": a["j_other"]})
    b = R["blocks"]
    if b is not None:
        iv = merged_intervals(segs)
        b = b.assign(ecdna=[block_overlaps(x, iv) for x in b["phase_block"]])
        for label, sub in (("blocks", b), ("ecdna_blocks", b[b["ecdna"]])):
            called = sub[sub["orientation"] != 0]
            out[label + "_correct"] = int((called["orientation"] == called["truth_orientation"]).sum())
            out[label + "_wrong"] = int((called["orientation"] != called["truth_orientation"]).sum())
            out[label + "_unoriented"] = int((sub["orientation"] == 0).sum())
        out["ecdna_blocks_unoriented_ids"] = ",".join(b.loc[b["ecdna"] & (b["orientation"] == 0), "phase_block"])
    scale = json.load(open(os.path.join(folder, "scale.json")))
    theta, n = fitted_theta(run_dir, out_dir)
    out.update({"theta_used": scale.get("junction_reads_per_copy", THETA_USED),
                "theta_fitted": None if theta is None else round(theta, 3), "theta_fit_extremities": n,
                "depth_per_copy": round(float(scale["depth_per_copy"]), 3), "purity": round(float(scale["purity"]), 3)})
    report = os.path.join(out_dir, "check_segment_blocks.txt")
    code = open(report).read().strip().rsplit(" ", 1)[-1] if os.path.exists(report) else None
    out["check_segment_blocks"] = None if code is None else ("pass" if code == "0" else "FAIL")
    verdict = open(os.path.join(out_dir, "verify_report.txt")).read() if os.path.exists(os.path.join(out_dir, "verify_report.txt")) else ""
    out["verify_verdict"] = "PASS" if "overall: PASS" in verdict else "CHECK"
    return out


# ---------------------------------------------------------------------------------------------- #
# commands
# ---------------------------------------------------------------------------------------------- #

def seed_record_path(scenario):
    return os.path.join(RUNS, scenario + ".seeds.tsv")


def write_atomic(frame, path):
    tmp = "{p}.tmp{pid}".format(p=path, pid=os.getpid())
    frame.to_csv(tmp, sep="\t", index=False)
    os.replace(tmp, path)


def cmd_scenario(args):
    """Simulate seeds until --accept pass (or every stratum's quota is met), then build and check their subgraphs."""
    if spec().get("strata"):
        return cmd_scenario_strata(args)
    scenario = args.name
    # --candidates N: the first N seeds of the scenario's block of 100 (default 10, NESTED_SEEDS / IW_SEEDS)
    first = spec()["seed_blocks"][scenario][0]
    candidates = list(range(first, first + args.candidates))
    os.makedirs(RUNS, exist_ok=True)
    rows, accepted = [], []
    for slot in range(1, args.accept + 1):
        for attempt in range(1, args.max_tries + 1):
            if not candidates:
                log("{s}: out of candidate seeds".format(s=scenario))
                break
            seed = candidates.pop(0)
            run_dir = simulate(scenario, seed)
            row = check_seed(run_dir, scenario)
            row.update({"slot": slot, "try": attempt})
            rows.append(row)
            log("{r}: {v}{why}".format(r=row["run"], v="accepted" if row["accepted"] else "REJECTED",
                                       why="" if row["accepted"] else " (" + row["reasons"] + ")"))
            write_atomic(pd.DataFrame(rows, columns=seed_columns()), seed_record_path(scenario))
            if row["accepted"]:
                accepted.append(run_dir)
                break
        else:
            log("{s}: slot {k} has no accepted seed after {n} tries".format(s=scenario, k=slot, n=args.max_tries))
    cmd_seeds(args)
    for run_dir in accepted:
        build_subgraph(run_dir, os.path.join(SUBGRAPHS, os.path.basename(run_dir)))
    cmd_report(args)
    return 0 if len(accepted) == args.accept else 1


def _dryrun_one(job):
    scenario, seed = job
    try:
        row = check_seed(simulate(scenario, seed), scenario)
    except Exception as exc:  # recorded, not raised: one failing seed must not stop the others
        row = {"scenario": scenario, "seed": seed, "run": run_name(scenario, seed), "accepted": False,
               "reasons": "error: {e!r}".format(e=exc)}
    return row


def cmd_dryrun(args):
    """Simulate and check the first --candidates seeds of each scenario, in parallel; no subgraphs and
    no seeds.tsv. Rows go to CONFIGS/dryrun.tsv (merged with earlier dry runs, one row per run)."""
    from multiprocessing import Pool

    names = args.names or list(spec()["scenarios"])
    jobs = [(name, seed) for name in names for seed in spec()["seed_blocks"][name][:args.candidates]]
    for name, seed in jobs:  # written here, not in the workers, so no two processes write one file
        config_path(name, seed)
    os.makedirs(RUNS, exist_ok=True)
    with Pool(min(args.jobs, len(jobs))) as pool:
        rows = pool.map(_dryrun_one, jobs, chunksize=1)
    path = os.path.join(CONFIGS, "dryrun.tsv")
    frame = pd.DataFrame(rows).reindex(columns=[c for c in seed_columns() if c not in ("slot", "try")])
    if os.path.exists(path):
        old = pd.read_csv(path, sep="\t")
        frame = pd.concat([old[~old["run"].isin(frame["run"])], frame], ignore_index=True)
    write_atomic(frame, path)
    for name in names:
        sub = frame[frame["scenario"] == name]
        log("{s}: {a} of {n} accepted".format(s=name, a=int(sub["accepted"].astype(str).str.lower().eq("true").sum()), n=len(sub)))
    return 0


def cmd_scenario_strata(args):
    """cmd_scenario for a set with strata (module docstring): candidates in order until every quota is met."""
    scenario = args.name
    strata = spec()["strata"]
    column, quota = strata["column"], dict(strata["quota"])
    first = spec()["seed_blocks"][scenario][0]
    candidates = list(range(first, first + args.candidates))
    os.makedirs(RUNS, exist_ok=True)
    rows, accepted, filled = [], [], {k: 0 for k in quota}
    for attempt, seed in enumerate(candidates, start=1):
        if all(filled[k] >= quota[k] for k in quota):
            break
        run_dir = simulate(scenario, seed)
        row = check_seed(run_dir, scenario)
        stratum = row.get(column)
        if row["accepted"] and filled.get(stratum, 0) >= quota.get(stratum, 0):
            row["accepted"] = False
            row["reasons"] = "stratum {s} full ({n} of {q})".format(s=stratum, n=filled.get(stratum, 0), q=quota.get(stratum, 0))
        if row["accepted"]:
            filled[stratum] += 1
            accepted.append(run_dir)
        row.update({"slot": len(accepted) if row["accepted"] else None, "try": attempt})
        rows.append(row)
        log("{r}: {v}{why}".format(r=row["run"], v="accepted ({s})".format(s=stratum) if row["accepted"] else "REJECTED",
                                   why="" if row["accepted"] else " (" + row["reasons"] + ")"))
        write_atomic(pd.DataFrame(rows, columns=seed_columns()), seed_record_path(scenario))
    missing = {k: quota[k] - filled[k] for k in quota if filled[k] < quota[k]}
    if missing:
        log("{s}: quotas not met after {n} candidates: {m}".format(s=scenario, n=len(rows), m=missing))
    cmd_seeds(args)
    for run_dir in accepted:
        build_subgraph(run_dir, os.path.join(SUBGRAPHS, os.path.basename(run_dir)))
    cmd_report(args)
    return 1 if missing else 0


def cmd_rebuild(args):
    """Build and check the subgraph of every accepted seed in configs/seeds.tsv from its existing
    simulation (no simulation, no seed checks), into SUBGRAPHS; then the report."""
    runs = [run for _scenario, run in accepted_runs() if not args.runs or run in args.runs]
    missing = [run for run in runs if not simulated(os.path.join(RUNS, run))]
    if missing:
        log("not simulated: " + ", ".join(missing))
        return 1
    for run in runs:
        build_subgraph(os.path.join(RUNS, run), os.path.join(SUBGRAPHS, run))
    cmd_report(args)
    return 0


def cmd_check_seed(args):
    row = check_seed(args.run_dir, args.name)
    print(json.dumps(row, indent=2, default=str))
    return 0 if row["accepted"] else 1


def cmd_seeds(args):
    """Merge the per-scenario records into CONFIGS/seeds.tsv."""
    frames = [pd.read_csv(seed_record_path(s), sep="\t") for s in spec()["scenarios"] if os.path.exists(seed_record_path(s))]
    if frames:
        os.makedirs(CONFIGS, exist_ok=True)
        write_atomic(pd.concat(frames, ignore_index=True)[seed_columns()], os.path.join(CONFIGS, "seeds.tsv"))
    return 0


def accepted_runs():
    """(scenario, run name) of every accepted seed, in scenario and slot order."""
    path = os.path.join(CONFIGS, "seeds.tsv")
    if not os.path.exists(path):
        return []
    seeds = pd.read_csv(path, sep="\t")
    seeds = seeds[seeds["accepted"].astype(str).str.lower() == "true"]
    order = {s: i for i, s in enumerate(spec()["scenarios"])}
    seeds = seeds.assign(o=seeds["scenario"].map(order)).sort_values(["o", "slot"])
    return list(zip(seeds["scenario"], seeds["run"]))


def cmd_report(args):
    """SUBGRAPHS/subgraph_checks.tsv: one row per accepted run with a checked subgraph."""
    rows = []
    for scenario, run in accepted_runs():
        path = os.path.join(SUBGRAPHS, run, "subgraph_check.json")
        try:
            rows.append(dict(scenario=scenario, **json.load(open(path))))
        except (OSError, ValueError):  # not built yet, or another task is still writing it
            continue
    if rows:
        os.makedirs(SUBGRAPHS, exist_ok=True)
        write_atomic(pd.DataFrame(rows), os.path.join(SUBGRAPHS, "subgraph_checks.tsv"))
        failed = [r["run"] for r in rows if r["subgraph_fail"]]
        log("subgraph checks: {n} runs, subgraph-stage failures: {f}".format(n=len(rows), f=", ".join(failed) or "none"))
    return 0


def main(doc=None, extra=None):
    """Command line; bench_IW.py passes its own docstring and `extra(sub)` to add commands."""
    global SUBGRAPHS, CNP
    scenarios = list(spec()["scenarios"])
    parser = argparse.ArgumentParser(description=doc or __doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cnp", action="store_true",
                        help="multi-clone variant: subgraphs (and the report) under {d}, built with {f}".format(
                            d=SUBGRAPHS_CNP, f=" ".join(CNP_FLAGS)))
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("scenario", help="simulate, check seeds, build and check subgraphs for one scenario")
    p.add_argument("name", choices=scenarios)
    p.add_argument("--accept", type=int, default=2, help="accepted seeds wanted (default 2)")
    p.add_argument("--max-tries", type=int, default=5, help="seeds tried per accepted seed (default 5)")
    p.add_argument("--candidates", type=int, default=10, choices=range(1, 100), metavar="{1..99}",
                   help="candidate seeds, the first N of the scenario's block of 100 (default 10: s01-s10)")
    p.set_defaults(func=cmd_scenario)
    p = sub.add_parser("dryrun", help="simulate and check candidate seeds in parallel, no subgraphs (CONFIGS/dryrun.tsv)")
    p.add_argument("names", nargs="*", choices=scenarios + [[]], metavar="scenario", help="default: every scenario")
    p.add_argument("--candidates", type=int, default=4, help="first N seeds of each scenario's block (default 4)")
    p.add_argument("--jobs", type=int, default=8, help="parallel simulations (default 8)")
    p.set_defaults(func=cmd_dryrun)
    p = sub.add_parser("check-seed", help="intent checks of one simulated run")
    p.add_argument("run_dir")
    p.add_argument("name", choices=scenarios)
    p.set_defaults(func=cmd_check_seed)
    p = sub.add_parser("seeds", help="merge the per-scenario seed records into {c}/seeds.tsv".format(c=CONFIGS))
    p.set_defaults(func=cmd_seeds)
    p = sub.add_parser("rebuild", help="build and check the subgraphs of the accepted seeds from their simulations")
    p.add_argument("runs", nargs="*", help="only these runs (default: every accepted seed)")
    p.set_defaults(func=cmd_rebuild)
    p = sub.add_parser("report", help="write {s}/subgraph_checks.tsv".format(s=SUBGRAPHS))
    p.set_defaults(func=cmd_report)
    if extra is not None:
        extra(sub)
    args = parser.parse_args()
    if args.cnp:
        SUBGRAPHS, CNP = SUBGRAPHS_CNP, True
    sys.exit(args.func(args))


if __name__ == "__main__":
    main()
