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
"""

import argparse
import copy
import os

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

SETS = {
    "bench": {"base": "simulation.yaml", "out": "configs/bench", "common": BASE, "scenarios": SCENARIOS,
              "seeds": [1, 2, 3]},
    "nested": {"base": NESTED_BASE_CONFIG, "out": os.path.join(HERE, "configs", "bench_nested"), "common": NESTED_BASE,
               "scenarios": NESTED_SCENARIOS, "seeds": {name: seeds[:2] for name, seeds in NESTED_SEEDS.items()}},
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
                        help="scenario set: bench (default) or nested (bench_nested, from the demo7 config)")
    parser.add_argument("--base", default=None, help="default config to start from (default: the set's base config)")
    parser.add_argument("--out", default=None, help="directory for the generated configs (default: configs/bench, or configs/bench_nested next to this script)")
    parser.add_argument("--seeds", type=int, nargs="+", default=None,
                        help="random_seed values, one config each (default: 1 2 3 for bench; for nested the first two "
                             "of each scenario's NESTED_SEEDS block)")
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
