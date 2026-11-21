#!/usr/bin/env python3
"""bench_IW: simulate the bench_IW scenarios, check each seed, build and check subgraphs.

The scenarios are make_scenarios.py's `--set iw`: simple_S{1,2,4} (species share no reference
base) and hard_S{1,2,4} (species nested inside the first; S=1 is one species with repeats). All
runs share demo7's grid, clone tree, clone CNPs and clone proportions (clone_seed 7); the ecDNA
settings are drawn per seed (make_scenarios.iw_draw). This is bench_nested.py pointed at the iw
set (bench_nested.configure), so seeds are taken, checked and recorded the same way:

  separate / nested / dup   as for bench_nested (the classes, see make_scenarios.IW_INTENT)
  capN       no segment traversed more than N times (simple 2, hard 3)
  footprint  union of the species' reference bases <= 8 Mb
  placed     every species present, each with every interval it drew
  always     bulk copies per species within 10% of ecdna_proportions, every ecDNA junction >= 20 reads

Each accepted run gets the union subgraph (bench_nested's flags plus EXTRA_SUBGRAPH_FLAGS) for the
bulk route (subgraphs/bench_IW/) and, with
--cnp rebuild, the one for `rck-ecdna --model multiclone` (subgraphs/bench_IW_cnp/, built with
--clone-profiles truth --diag-labeling-groups block).

    python bench_IW.py scenario simple_S4 --accept 4 --candidates 20   # seeds 13001-13020
    python bench_IW.py seeds                     # configs/bench_IW/seeds.tsv
    python bench_IW.py report                    # subgraphs/bench_IW/subgraph_checks.tsv
    python bench_IW.py --cnp rebuild [RUN ...]   # multi-clone subgraphs of the accepted seeds
    python bench_IW.py check-shared              # clones identical across accepted runs

Variant: `--set iw_intpsi` (first argument) works on bench_IW_intpsi instead: make_scenarios.py's
`--set iw_intpsi`, bench_IW with l3_mixture.integer_psi true (whole-number psi per clone), in
configs/bench_IW_intpsi/, runs/bench_IW_intpsi/ (a link to /n/fs/yubi-iw/runs/bench_IW_intpsi/runs),
subgraphs/bench_IW_intpsi/ and subgraphs/bench_IW_intpsi_cnp/. Same seeds, draws and checks.

    python bench_IW.py --set iw_intpsi scenario hard_S4 --accept 4 --candidates 20

Variant: `--set iw_allelic` works on bench_IW_allelic, the allelic-sibling cases (make_scenarios.py's
`--set iw_allelic`: sib_opp_mirror, sib_opp_shared, sib_mixed_mirror; bench_IW_intpsi's hard_S2 with
the nested species an allelic sibling of the outer one), in configs/bench_IW_allelic/,
runs/bench_IW_allelic/ (a link to /n/fs/yubi-iw/runs/bench_IW_allelic/runs), subgraphs/bench_IW_allelic/
and subgraphs/bench_IW_allelic_cnp/. Clones, draws, bounds and subgraph flags are bench_IW_intpsi's; the
seed checks add sibling, opp / mixed, is_clean, minor and mirror (bench_nested.py's docstring). The
sibling checks import RCK's rck.ecdna from the RCK-cnp checkout beside this repository ($RCK_ROOT).

    python bench_IW.py --set iw_allelic scenario sib_opp_mirror --accept 4 --candidates 20

Layout (relative to simulations/; BENCH_IW_ROOT=<dir> puts all four under <dir> instead):
    configs/bench_IW/<scenario>_s<seed>.yaml   configs of every seed tried (tracked)
    configs/bench_IW/seeds.tsv                 accepted and rejected seeds (tracked)
    configs/bench_IW/shared_clones.tsv         check-shared result (tracked)
    runs/bench_IW/<scenario>_s<seed>/          simulator output (ignored; a link to /n/fs/yubi-iw/runs/bench_IW/runs)
    subgraphs/bench_IW/<scenario>_s<seed>/     union/ subgraph and its checks (tracked)
    subgraphs/bench_IW_cnp/<scenario>_s<seed>/ the same with union/rck_input/ for the multi-clone route (tracked)
"""

import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import bench_nested as bn  # noqa: E402

# --set (only as the first argument, before bn.main parses the rest): which make_scenarios set
SETS = {"iw": "bench_IW", "iw_intpsi": "bench_IW_intpsi", "iw_allelic": "bench_IW_allelic"}
SET = "iw"
if len(sys.argv) > 2 and sys.argv[1] == "--set":
    SET = sys.argv[2]
    if SET not in SETS:
        sys.exit("bench_IW.py: --set must be one of {s}".format(s=", ".join(SETS)))
    del sys.argv[1:3]
NAME = SETS[SET]

ROOT = os.environ.get("BENCH_IW_ROOT")
CONFIGS = os.path.join(ROOT, "configs") if ROOT else os.path.join(HERE, "configs", NAME)
RUNS = os.path.join(ROOT, "runs") if ROOT else os.path.join(HERE, "runs", NAME)
SUBGRAPHS = os.path.join(ROOT, "subgraphs") if ROOT else os.path.join(HERE, "subgraphs", NAME)
SUBGRAPHS_CNP = os.path.join(ROOT, "subgraphs_cnp") if ROOT else os.path.join(HERE, "subgraphs", NAME + "_cnp")
CNP_FLAGS = ["--clone-profiles", "truth", "--diag-labeling-groups", "block"]
# Discovery: an amplicon is any component of >= 2 breakpoint clusters joined by junctions with >= 20
# reads (bench_nested: >= 5 clusters, >= 5 reads). A one-interval species with two breakpoints has 4
# clusters, so the bench_nested default dropped one (simple_S4_s13004 ecdna2); every accepted ecDNA
# junction has >= 20 reads (the seed check), and the clone background's junctions here have <= 8.
# On the other 23 accepted runs the union subgraph is byte-identical either way.
EXTRA_SUBGRAPH_FLAGS = ["--min-component-nodes", "2", "--min-sv-support", "20"]


def clone_profile(run_dir):
    """truth/clones.tsv merged into maximal runs of equal (A, B) over every clone, so segment ids
    (which ecDNA breakpoints refine) drop out: [(chrom, start, end, copy numbers)]."""
    table = pd.read_csv(os.path.join(run_dir, "truth", "clones.tsv"), sep="\t")
    cols = [c for c in table.columns if c.startswith(("A_", "B_"))]
    merged = []
    for row in table.to_dict("records"):
        key = (row["#CHR"], tuple(int(row[c]) for c in cols))
        if merged and merged[-1][0] == key and merged[-1][2] == row["START"]:
            merged[-1][2] = row["END"]
        else:
            merged.append([key, row["START"], row["END"]])
    return [(k[0], s, e, k[1]) for k, s, e in merged]


def shared_state(run_dir):
    """What every bench_IW run must share: clone CNPs in bp, clone proportions, tree, phasing, seeds."""
    truth = os.path.join(run_dir, "truth")
    props = pd.read_csv(os.path.join(truth, "proportions.tsv"), sep="\t")
    props = props[props["KIND"] == "clone"][["SAMPLE", "ID", "U"]]
    seeds = pd.read_csv(os.path.join(truth, "seeds.tsv"), sep="\t").set_index("LAYER")["SEED"]
    return {"clone_cnp_bp": clone_profile(run_dir),
            "clone_proportions": [(s, i, round(float(u), 12)) for s, i, u in props.itertuples(index=False)],
            "clone_tree": open(os.path.join(truth, "clone_tree.nwk")).read(),
            "phasing": open(os.path.join(truth, "phasing.tsv")).read(),
            "grid_clone_seeds": (int(seeds["grid"]), int(seeds["clones"]))}


def cmd_check_shared(args):
    """Compare every accepted run with the first (or with --reference, a run of another set):
    CONFIGS/shared_clones.tsv; exit 1 on a difference."""
    runs = bn.accepted_runs()
    if not runs:
        bn.log("no accepted runs")
        return 1
    reference = args.reference or os.path.join(RUNS, runs[0][1])
    first = shared_state(reference)
    rows = []
    for scenario, run in runs:
        state = shared_state(os.path.join(RUNS, run))
        row = {"scenario": scenario, "run": run, "reference": os.path.basename(reference.rstrip("/"))}
        row.update({key: state[key] == first[key] for key in first})
        rows.append(row)
    frame = pd.DataFrame(rows)
    bn.write_atomic(frame, os.path.join(CONFIGS, "shared_clones.tsv"))
    keys = list(first)
    bad = frame[~np.logical_and.reduce([frame[k] for k in keys])]
    bn.log("shared clones: {n} runs, {b} differ{w}".format(n=len(frame), b=len(bad),
                                                          w="" if bad.empty else ": " + ", ".join(bad["run"])))
    return 0 if bad.empty else 1


def extra_commands(sub):
    p = sub.add_parser("check-shared", help="check that every accepted run shares the clones (shared_clones.tsv)")
    p.add_argument("--reference", default=None, metavar="RUN_DIR",
                   help="compare with this run (e.g. a bench_IW_intpsi run) instead of the first accepted one")
    p.set_defaults(func=cmd_check_shared)


if __name__ == "__main__":
    bn.configure(SET, NAME, CONFIGS, RUNS, SUBGRAPHS, SUBGRAPHS_CNP, CNP_FLAGS, EXTRA_SUBGRAPH_FLAGS)
    bn.main(doc=__doc__, extra=extra_commands)
