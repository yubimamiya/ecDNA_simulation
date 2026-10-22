#!/usr/bin/env python3
"""Write one simulation config per benchmark scenario and seed.

The simulator takes every numeric setting from its YAML (nothing numeric is settable on the
command line), so each scenario is the default simulation.yaml with a few keys overridden.

    python make_scenarios.py --base simulation.yaml --out configs/bench --seeds 1 2 3
    python make_scenarios.py --base simulation.yaml --out configs/bench --only lowcn negative

Each scenario changes one difficulty axis against an easy baseline, so a failure points at
its cause. Configs are written as configs/bench/<scenario>_s<seed>.yaml.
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


def merge(base, override):
    """Recursively override nested keys; lists and scalars are replaced, not merged."""
    out = copy.deepcopy(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--base", default="simulation.yaml", help="default config to start from")
    parser.add_argument("--out", default="configs/bench", help="directory for the generated configs")
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3], help="random_seed values, one config each")
    parser.add_argument("--only", nargs="+", choices=sorted(SCENARIOS), default=None, help="generate only these scenarios")
    args = parser.parse_args()

    with open(args.base) as handle:
        default = yaml.safe_load(handle)
    missing = [k for k in ("l0_grid", "l1_clones", "l2_structures", "l3_mixture", "l4_counts") if k not in default]
    if missing:
        raise SystemExit("unexpected config layout, missing blocks: {m}".format(m=missing))
    os.makedirs(args.out, exist_ok=True)
    for name in args.only or sorted(SCENARIOS):
        for seed in args.seeds:
            cfg = merge(merge(default, BASE), SCENARIOS[name])
            cfg["random_seed"] = seed
            path = os.path.join(args.out, "{n}_s{s}.yaml".format(n=name, s=seed))
            with open(path, "w") as handle:
                yaml.safe_dump(cfg, handle, sort_keys=False)
            print(path)


if __name__ == "__main__":
    main()