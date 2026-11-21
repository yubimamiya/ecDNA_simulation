#!/usr/bin/env python3
"""Write one simulation config per benchmark scenario and seed.

The simulator takes every numeric setting from its YAML (nothing numeric is settable on the
command line), so each scenario is the default simulation.yaml with a few keys overridden.

    python make_scenarios.py --base simulation.yaml --out configs/bench --seeds 1 2 3
    python make_scenarios.py --base simulation.yaml --out configs/bench --only lowcn negative

Each scenario changes one difficulty axis against an easy baseline, so a failure points at
its cause. Configs are written as configs/bench/<scenario>_s<seed>.yaml.

`--set nested` writes the bench_nested scenarios instead (configs/bench_nested/), for choosing
RCK's --step-penalty and measuring nested ecDNA species and haplotype-crossing junctions. They
start from the demo7 config (runs/demo7_nestedcycles_ecdna/simulation.yaml: 3 clones, one tumor
sample, long-read counts, no reads) and keep its library size, read model and bin size, so
junction reads per copy stay 6.5. `bench_nested.py` simulates them, checks each seed against
the scenario's intent (NESTED_INTENT) and builds the subgraphs.

    python make_scenarios.py --set nested               # first two seeds of each scenario's block
    python make_scenarios.py --set nested --only ctrl_dup --seeds 703

`--set iw` writes bench_IW (configs/bench_IW/): two classes (simple: species share no reference
base; hard: species nested in the first, or one species with repeats) x S in {1, 2, 4}. Every
config shares the demo7 grid, clone tree, clone CNPs and clone proportions (clone_seed 7 and
demo7's realised clone_proportions); only random_seed and the ecDNA settings differ. The ecDNA
settings are drawn from default_rng(random_seed) by iw_draw (sizes, copies, intervals, breakpoints,
from AmpliconRepository statistics) and written into the config, so each config is self-contained.
`bench_IW.py` simulates them, checks each seed (IW_INTENT) and builds the subgraphs.

    python make_scenarios.py --set iw                   # first two seeds of each scenario's block
    python make_scenarios.py --set iw --only hard_S4 --seeds 16001

`--set iw_intpsi` writes bench_IW_intpsi (configs/bench_IW_intpsi/): bench_IW with one change,
l3_mixture.integer_psi true, so each clone's ecDNA copies (psi) are whole numbers before the reads
are simulated. Scenarios, seed blocks, draws and checks are bench_IW's, so a seed gives the same
structures in both sets. Why: bench_IW's psi is real-valued, the reads carry it, but the clone
karyotypes in truth/rck/ (the multi-clone route's --clone-profiles truth input) fold in round(psi);
with integer psi the reads, that input and the scoring truth agree (CHANGELOG, 2026-11-14).

`--set iw_allelic` writes bench_IW_allelic (configs/bench_IW_allelic/): the allelic-sibling cases
(RCK results/bench_IW_allele/PLAN.md, item 1). Each case is bench_IW_intpsi's hard_S2 (same clones,
draws, bounds and checks) with the nested species made an allelic sibling of the outer one
(l2_structures.allelic_sibling, own breakpoints, footprint = iw_draw's nested fraction) and its
haplotype set relative to the outer's: opposite on every shared interval (sib_opp_*) or on a proper
subset (sib_mixed_*). Mirror scenarios give the outer species clone weights [1, 0.25] and the
sibling [0.25, 1] (l3_mixture.ecdna_clone_weights_per_species); the control keeps [1, 0.5] for both.
Seed blocks 17001-19099, after bench_IW's.

    python make_scenarios.py --set iw_allelic --only sib_opp_mirror --seeds 17001
"""

import argparse
import copy
import os

import numpy as np
import yaml

# a small, easy baseline: one ecDNA species, long reads, moderate copy number
BASE = {
    "l2_structures": {"num_species": 1, "origin": "episome"},
    "l3_mixture": {"num_ecdna_units": 20},
}

SCENARIOS = {
    # baseline (demo3/demo4-like)
    "baseline": {},
    # several species that share reference segments: all species drawn on one chromosome
    "shared": {"chromosomes": ["chr8"], "l2_structures": {"num_species": 3, "allow_interval_reuse": True,
                                                          "same_chromosome": True, "num_intervals": 2}},
    # many breakpoints, 10 intervals on one chromosome (CoRAL's hardest origin)
    "chromothripsis": {"l2_structures": {"origin": "chromothripsis", "num_breakpoints": 20}},
    # a walk concatenated with its own reverse: foldbacks, repeated segments
    "foldback": {"l2_structures": {"origin": "two-foldback"}},
    # low and high copy number
    "lowcn": {"l3_mixture": {"num_ecdna_units": 4}},
    "highcn": {"l3_mixture": {"num_ecdna_units": 40}},
    # lower coverage: fewer junction reads and fewer spanning long reads
    "lowcov": {"l4_counts": {"library_size": 1500000}},
    # short reads: no multi-junction paths, so orderings must come from copy numbers alone
    "shortreads": {"read_type": "short"},
    # harder phasing: more haplotype-crossing junctions and more switch errors
    "phasing": {"l0_grid": {"switch_error_rate": 0.01}, "l2_structures": {"p_cross": 0.3}},
    # ecDNA in one clone only, with cell-to-cell copy-number variation
    "subclonal": {"l3_mixture": {"ecdna_clone_weights": [1.0, 0.0, 0.0], "per_cell_sampling": True}},
    # negative control: no ecDNA, extra chromosomal focal gains (RCK should call "none" or "linear")
    "negative": {"l2_structures": {"num_species": 0},
                 "l1_clones": {"event_rate_matrix": {"focal_gain": [12.0, 8.0, 8.0], "foldback": [1.0, 1.0, 1.0]}}},
}


# bench_nested: demo7 (two nested species, 0.65 / 0.35) with one or two keys changed.
# With per_positive_cell abundance and no per-cell sampling, psi[s][k] = scale * share_s * w_k, so
# the bulk copy ratio between species equals the ecdna_proportions ratio whatever the clone weights.
HERE = os.path.dirname(os.path.abspath(__file__))
NESTED_BASE_CONFIG = os.path.join(HERE, "runs", "demo7_nestedcycles_ecdna", "simulation.yaml")
# hap_labels inherit: one haplotype per source interval, kept by every copy a rearrangement makes, so
# a junction has one phasing (structures.inherit_haplotypes). p_cross then switches the haplotype only
# between source intervals (once per species with two intervals). At 0.2 only 2-6 of a scenario's 10-30
# candidate species crossed; at 0.5, 6-12 (11 of 20 for nest_cross_2to1). The samehap scenarios set it to 0.
NESTED_BASE = {"emit_reads": False, "l2_structures": {"hap_labels": "inherit", "p_cross": 0.5}}
SAME_HAPLOTYPE = {"p_cross": 0.0, "nest_same_haplotype": True}
NESTED_SCENARIOS = {
    # demo7-like, new seeds: the nested species is told apart by haplotype-crossing junctions
    "nest_cross_2to1": {"l3_mixture": {"ecdna_proportions": [2, 1]}},
    # both species on one haplotype at 2:1: a merged walk saves a species (the untested case)
    "nest_samehap_2to1": {"l2_structures": SAME_HAPLOTYPE, "l3_mixture": {"ecdna_proportions": [2, 1]}},
    # demo8-like, 3:1 on one haplotype: separate and merged answers tie on species, λ decides
    "nest_samehap_3to1": {"l2_structures": SAME_HAPLOTYPE, "l3_mixture": {"ecdna_proportions": [3, 1]}},
    # two species nested inside the first, with crossings
    "nest_cross_3sp": {"l2_structures": {"num_species": 3}, "l3_mixture": {"ecdna_proportions": [0.5, 0.3, 0.2]}},
    # a non-integer ratio with close copy numbers
    "nest_cross_1to1": {"l3_mixture": {"ecdna_proportions": [0.55, 0.45]}},
    # demo6-like control: two species that share no sequence, 1:1 (λ must not hurt)
    "ctrl_separate": {"l2_structures": {"nest_species": False, "allow_interval_reuse": False},
                      "l3_mixture": {"ecdna_proportions": [1, 1]}},
    # control: one species with true internal duplications and fold-backs (λ must not split it)
    "ctrl_dup": {"l2_structures": {"num_species": 1, "nest_species": False,
                                   "sv_probs": {"del": 0.0, "dup": 0.8, "inv": 0.3, "trans": 0.2, "fback": 0.3}},
                 "l3_mixture": {"ecdna_proportions": None}},
    # a light true nested species, 6:1 on one haplotype (added 2026-11-01): what a leftover-type
    # prior (drop species below a fraction of the heaviest) would kill. num_ecdna_units 60 (demo7: 30)
    # keeps the light species near 5-9 copies; at 30 it would get 2.5-4.5 copies and its junctions fewer
    # than the 20 reads every seed must have (about 6 reads per copy). Last in the dict, so the other
    # scenarios keep their seed blocks; its block is 801-810.
    "nest_samehap_6to1": {"l2_structures": SAME_HAPLOTYPE,
                          "l3_mixture": {"ecdna_proportions": [6, 1], "num_ecdna_units": 60}},
}
# what bench_nested.py checks on each seed (besides the bulk ratio and >= 20 reads per junction):
# nested: >= 80% of each nested species' bases inside the first species; cross: >= 1 crossing
# ecDNA junction; samehap: no crossing and every species on one haplotype; separate: no shared
# bases; dup: some segment traversed twice by the species
NESTED_INTENT = {
    "nest_cross_2to1": {"nested", "cross"},
    "nest_samehap_2to1": {"nested", "samehap"},
    "nest_samehap_3to1": {"nested", "samehap"},
    "nest_cross_3sp": {"nested", "cross"},
    "nest_cross_1to1": {"nested", "cross"},
    "ctrl_separate": {"separate", "cross"},
    "ctrl_dup": {"dup", "cross"},
    "nest_samehap_6to1": {"nested", "samehap"},
}

# each scenario has its own block of candidate seeds (the walks depend on the seed alone, so shared
# seeds would give every nested scenario the same geometry); bench_nested.py takes them in order
# until two pass the intent checks, at most five tries per accepted seed
NESTED_SEEDS = {name: list(range(100 * i + 1, 100 * i + 11)) for i, name in enumerate(NESTED_SCENARIOS, start=1)}

# bench_IW: demo7's grid and clones, ecDNA drawn per seed (iw_draw). clone_seed 7 with demo7's
# realised tumor1 clone proportions reproduces demo7's clones exactly (both tumour clones present:
# u = 0.50 and 0.30), whatever random_seed is.
IW_CLONE_PROPORTIONS = [[0.2, 0.49981378091514816, 0.3001862190848519]]
IW_BASE = {
    "emit_reads": False,
    "clone_seed": 7,
    "l2_structures": {"origin": "episome", "hap_labels": "inherit", "p_cross": 0.2, "same_chromosome": True,
                      "mean_segment_size": 150000, "min_segment_size": 20000},
    "l3_mixture": {"clone_proportions": IW_CLONE_PROPORTIONS, "ecdna_positive_clones": None,
                   "ecdna_clone_weights": [1.0, 0.5], "abundance_mode": "per_sample", "per_cell_sampling": False},
}
DEMO7_SV = {"del": 0.2, "dup": 0.3, "inv": 0.5, "trans": 0.3}
IW_SCENARIOS = {
    # species share no reference base; dup stays on (a segment may repeat), at most 2 traversals
    "simple_S1": {"l2_structures": {"num_species": 1, "nest_species": False, "allow_interval_reuse": False,
                                    "sv_probs": dict(DEMO7_SV, fback=0.0)}},
    "simple_S2": {"l2_structures": {"num_species": 2, "nest_species": False, "allow_interval_reuse": False,
                                    "sv_probs": dict(DEMO7_SV, fback=0.0)}},
    "simple_S4": {"l2_structures": {"num_species": 4, "nest_species": False, "allow_interval_reuse": False,
                                    "sv_probs": dict(DEMO7_SV, fback=0.0)}},
    # one species with internal duplications or a fold-back (ctrl_dup-like), at most 3 traversals
    "hard_S1": {"l2_structures": {"num_species": 1, "nest_species": False, "allow_interval_reuse": True,
                                  "sv_probs": {"del": 0.0, "dup": 0.8, "inv": 0.3, "trans": 0.2, "fback": 0.1}}},
    # every species after the first drawn inside the first one's intervals, at most 3 traversals
    "hard_S2": {"l2_structures": {"num_species": 2, "nest_species": True, "allow_interval_reuse": True,
                                  "sv_probs": dict(DEMO7_SV, fback=0.1)}},
    "hard_S4": {"l2_structures": {"num_species": 4, "nest_species": True, "allow_interval_reuse": True,
                                  "sv_probs": dict(DEMO7_SV, fback=0.1)}},
}
# bench_IW.py's checks (besides bulk ratio and >= 20 reads per junction): separate / nested / dup as
# for bench_nested; capN: no segment traversed more than N times; footprint: union of the species'
# reference bases <= IW_MAX_FOOTPRINT; placed: S species, each with every interval it drew
IW_INTENT = {
    "simple_S1": {"separate", "cap2", "footprint", "placed"},
    "simple_S2": {"separate", "cap2", "footprint", "placed"},
    "simple_S4": {"separate", "cap2", "footprint", "placed"},
    "hard_S1": {"dup", "cap3", "footprint", "placed"},
    "hard_S2": {"nested", "cap3", "footprint", "placed"},
    "hard_S4": {"nested", "cap3", "footprint", "placed"},
}
IW_SEEDS = {name: list(range(10000 + 1000 * i + 1, 10000 + 1000 * i + 100)) for i, name in enumerate(IW_SCENARIOS, start=1)}
IW_MAX_FOOTPRINT = 8_000_000
# AmpliconRepository (2,963 human ecDNA features, AmpliconClassifier 2.0.1): size median 1.0 Mb,
# 25-75th percentile 0.35-2.2 Mb; copy number median 9.5 (about 7.5 above a background of 2);
# 87% of ecDNAs have max/median segment copy number <= 2, 96% <= 3; median interval 170 kb
IW_SIZE = (1e6, 1.3, 3e5, 3e6)          # lognormal median, sigma, kept within [lo, hi] bp
IW_OUTER_NESTED = (6e5, 3e6)            # outer species of hard S >= 2, so nested species are >= 180 kb
IW_NEST_FRACTION = (0.3, 0.7)
IW_COPIES = (8.0, 1.2, 4.0, 60.0)       # bulk copies per species: lognormal median, sigma, [lo, hi]
IW_MAX_RATIO = 8.0
IW_INTERVALS = {"simple": (1, 2), "hard": (2, 3)}
IW_MAX_BREAKPOINTS = {"simple": 8, "hard": 10}


def _truncated_lognormal(rng, median, sigma, lo, hi):
    """A lognormal draw redrawn until it lies within [lo, hi]."""
    while True:
        value = float(np.exp(rng.normal(np.log(median), sigma)))
        if lo <= value <= hi:
            return value


def iw_draw(name, seed):
    """The ecDNA settings of one bench_IW scenario and seed, from default_rng(seed).

    Draw order: sizes, copies, num_intervals, breakpoints. Sizes: simple, one per species, the set
    redrawn until it sums to <= IW_MAX_FOOTPRINT (the species are disjoint); hard, the outer
    species' size (0.6-3 Mb when S >= 2) and a nest_size_fraction per nested species. Copies: one
    per species, the set redrawn until max / min <= IW_MAX_RATIO; ecdna_burden is their sum and
    ecdna_proportions their shares (per_sample abundance, so tumor1's bulk copies equal them).
    Breakpoints: U{2 .. min(cap, ceil(size / mean_segment_size))} per species.
    """
    cls, count = name.split("_S")
    count = int(count)
    rng = np.random.default_rng(seed)
    median, sigma, lo, hi = IW_SIZE
    fractions = [None]
    if cls == "simple":
        while True:
            sizes = [_truncated_lognormal(rng, median, sigma, lo, hi) for _ in range(count)]
            if sum(sizes) <= IW_MAX_FOOTPRINT:
                break
        species_sizes = sizes
        target = [int(round(s, -3)) for s in sizes]
    else:
        outer = _truncated_lognormal(rng, median, sigma, *(IW_OUTER_NESTED if count > 1 else (lo, hi)))
        fractions += [round(float(rng.uniform(*IW_NEST_FRACTION)), 3) for _ in range(count - 1)]
        species_sizes = [outer] + [outer * f for f in fractions[1:]]
        target = int(round(outer, -3))
    c_median, c_sigma, c_lo, c_hi = IW_COPIES
    while True:
        copies = [_truncated_lognormal(rng, c_median, c_sigma, c_lo, c_hi) for _ in range(count)]
        if max(copies) / min(copies) <= IW_MAX_RATIO:
            break
    copies = [round(c, 3) for c in copies]
    total = round(sum(copies), 3)
    intervals = int(rng.integers(IW_INTERVALS[cls][0], IW_INTERVALS[cls][1] + 1))
    breakpoints = [int(rng.integers(2, max(2, min(IW_MAX_BREAKPOINTS[cls], int(np.ceil(s / 150000)))) + 1))
                   for s in species_sizes]
    l2 = {"target_size": target, "num_intervals": intervals, "num_breakpoints": breakpoints}
    if cls == "hard" and count > 1:
        l2["nest_size_fraction"] = fractions
    return {"l2_structures": l2,
            "l3_mixture": {"ecdna_burden": total, "ecdna_proportions": [round(c / total, 6) for c in copies]},
            # not read by the simulator: the drawn values, for the record
            "bench_iw": {"class": cls, "num_species": count, "species_size_bp": [int(round(s)) for s in species_sizes],
                         "copies": copies}}


# bench_IW_allelic (module docstring): hard_S2 with the nested species an allelic sibling of the outer one
IW_ALLELIC_HARD = IW_SCENARIOS["hard_S2"]["l2_structures"]
IW_MIRROR_WEIGHTS = [[1.0, 0.25], [0.25, 1.0]]  # outer, sibling; (tumour clone 1, tumour clone 2)
IW_ALLELIC_SCENARIOS = {
    # sibling opposite to the outer on every shared interval, the two in mirrored clones
    "sib_opp_mirror": {"l2_structures": dict(IW_ALLELIC_HARD, allelic_sibling=[None, 0], sibling_haplotype="opposite"),
                       "l3_mixture": {"ecdna_clone_weights_per_species": IW_MIRROR_WEIGHTS}},
    # control: the same haplotypes, both species at bench_IW's shared weights [1, 0.5]
    "sib_opp_shared": {"l2_structures": dict(IW_ALLELIC_HARD, allelic_sibling=[None, 0], sibling_haplotype="opposite")},
    # sibling opposite on some shared intervals and the same on others, mirrored clones
    "sib_mixed_mirror": {"l2_structures": dict(IW_ALLELIC_HARD, allelic_sibling=[None, 0], sibling_haplotype="mixed"),
                         "l3_mixture": {"ecdna_clone_weights_per_species": IW_MIRROR_WEIGHTS}},
}
# bench_nested.check_seed flags (module docstring there): sibling (inside the outer), opp / mixed (relative
# haplotype; mixed: each relation on >= 20% of shared bases), is_clean (cross-species: no breakpoint within a
# bin of the other species', no homologous / reciprocal IS violation, no extremity shared across species),
# minor (every species >= IW_MIN_BULK bulk copies), mirror (each species' larger psi in its intended clone)
IW_ALLELIC_BASE_INTENT = {"sibling", "is_clean", "minor", "cap3", "footprint", "placed"}
IW_ALLELIC_INTENT = {
    "sib_opp_mirror": IW_ALLELIC_BASE_INTENT | {"opp", "mirror"},
    "sib_opp_shared": IW_ALLELIC_BASE_INTENT | {"opp"},
    "sib_mixed_mirror": IW_ALLELIC_BASE_INTENT | {"mixed", "mirror"},
}
# blocks after bench_IW's six (11001-16099)
IW_ALLELIC_SEEDS = {name: list(range(10000 + 1000 * i + 1, 10000 + 1000 * i + 100))
                    for i, name in enumerate(IW_ALLELIC_SCENARIOS, start=len(IW_SCENARIOS) + 1)}
IW_MIN_BULK = 4.0
IW_ALLELIC_STRATA = {"clean": 2, "reuse": 2}


def iw_allelic_draw(name, seed):
    """bench_IW's hard_S2 draw for this seed (iw_draw), the nested fraction also as sibling_footprint (an
    allelic sibling reads sibling_footprint; nest_size_fraction stays, unused, so the config is hard_S2's
    plus the sibling keys)."""
    out = iw_draw("hard_S2", seed)
    out["l2_structures"]["sibling_footprint"] = list(out["l2_structures"]["nest_size_fraction"])
    out["bench_iw"]["scenario"] = name
    return out


SETS = {
    "bench": {"base": "simulation.yaml", "out": "configs/bench", "common": BASE, "scenarios": SCENARIOS,
              "seeds": [1, 2, 3]},
    "nested": {"base": NESTED_BASE_CONFIG, "out": os.path.join(HERE, "configs", "bench_nested"), "common": NESTED_BASE,
               "scenarios": NESTED_SCENARIOS, "seeds": {name: seeds[:2] for name, seeds in NESTED_SEEDS.items()},
               "intent": NESTED_INTENT, "seed_blocks": NESTED_SEEDS},
    "iw": {"base": NESTED_BASE_CONFIG, "out": os.path.join(HERE, "configs", "bench_IW"), "common": IW_BASE,
           "scenarios": IW_SCENARIOS, "seeds": {name: seeds[:2] for name, seeds in IW_SEEDS.items()},
           "intent": IW_INTENT, "seed_blocks": IW_SEEDS, "draw": iw_draw},
    # bench_IW with whole-number psi (module docstring); everything else shared with "iw"
    "iw_intpsi": {"base": NESTED_BASE_CONFIG, "out": os.path.join(HERE, "configs", "bench_IW_intpsi"),
                  "common": dict(IW_BASE, l3_mixture=dict(IW_BASE["l3_mixture"], integer_psi=True)),
                  "scenarios": IW_SCENARIOS, "seeds": {name: seeds[:2] for name, seeds in IW_SEEDS.items()},
                  "intent": IW_INTENT, "seed_blocks": IW_SEEDS, "draw": iw_draw},
    # allelic siblings (module docstring); bench_IW_intpsi's base with hard_S2's draws
    "iw_allelic": {"base": NESTED_BASE_CONFIG, "out": os.path.join(HERE, "configs", "bench_IW_allelic"),
                   "common": dict(IW_BASE, l3_mixture=dict(IW_BASE["l3_mixture"], integer_psi=True)),
                   "scenarios": IW_ALLELIC_SCENARIOS,
                   "seeds": {name: seeds[:2] for name, seeds in IW_ALLELIC_SEEDS.items()},
                   "intent": IW_ALLELIC_INTENT, "seed_blocks": IW_ALLELIC_SEEDS, "draw": iw_allelic_draw,
                   "seed_columns": ["sibling_inside", "sibling_opp_frac", "sibling_opp_bp", "sibling_same_bp",
                                    "breakpoint_gap_min", "is_truth", "is_ext_within", "is_ext_cross", "ext_stratum",
                                    "bulk_min", "psi"],
                   # per scenario: 2 cases whose truth is fully IS-clean and 2 with extremity reuse inside one
                   # species (harder outer walks); bench_nested.cmd_scenario_strata (Yubi, 2026-11-20)
                   "strata": {"column": "ext_stratum", "quota": IW_ALLELIC_STRATA}},
}


def merge(base, override):
    """Recursively override nested keys; lists and scalars are replaced, not merged."""
    out = copy.deepcopy(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def load_base(path):
    with open(path) as handle:
        default = yaml.safe_load(handle)
    missing = [k for k in ("l0_grid", "l1_clones", "l2_structures", "l3_mixture", "l4_counts") if k not in default]
    if missing:
        raise SystemExit("unexpected config layout, missing blocks: {m}".format(m=missing))
    return default


def scenario_config(default, set_name, name, seed):
    """The config of one scenario and seed of a set, from the set's base config."""
    spec = SETS[set_name]
    cfg = merge(merge(default, spec["common"]), spec["scenarios"][name])
    if "draw" in spec:
        cfg = merge(cfg, spec["draw"](name, seed))
    cfg["random_seed"] = seed
    return cfg


def write_config(cfg, out, name, seed):
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, "{n}_s{s}.yaml".format(n=name, s=seed))
    with open(path, "w") as handle:
        yaml.safe_dump(cfg, handle, sort_keys=False)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--set", choices=sorted(SETS), default="bench",
                        help="scenario set: bench (default), nested (bench_nested), iw (bench_IW), iw_intpsi "
                             "(bench_IW_intpsi: bench_IW with integer psi) or iw_allelic (allelic siblings), "
                             "the last four from the demo7 config")
    parser.add_argument("--base", default=None, help="default config to start from (default: the set's base config)")
    parser.add_argument("--out", default=None, help="directory for the generated configs (default: configs/bench, "
                                                   "configs/bench_nested or configs/bench_IW next to this script)")
    parser.add_argument("--seeds", type=int, nargs="+", default=None,
                        help="random_seed values, one config each (default: 1 2 3 for bench; for nested and iw the first two "
                             "of each scenario's NESTED_SEEDS or IW_SEEDS block)")
    parser.add_argument("--only", nargs="+", default=None, help="generate only these scenarios")
    args = parser.parse_args()

    spec = SETS[args.set]
    unknown = sorted(set(args.only or ()) - set(spec["scenarios"]))
    if unknown:
        parser.error("unknown scenario(s) for --set {s}: {u}; choose from {c}".format(
            s=args.set, u=", ".join(unknown), c=", ".join(sorted(spec["scenarios"]))))
    default = load_base(args.base or spec["base"])
    for name in args.only or sorted(spec["scenarios"]):
        seeds = args.seeds or spec["seeds"]
        for seed in seeds[name] if isinstance(seeds, dict) else seeds:
            print(write_config(scenario_config(default, args.set, name, seed), args.out or spec["out"], name, seed))


if __name__ == "__main__":
    main()
