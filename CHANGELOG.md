# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
This file covers the `yubi_dev` branch relative to `main`.

## [Unreleased]

### Added

- `simulations/rck_inputs.py`: computes, from the simulation observations only (never
  `truth/`), everything RCK's ecDNA pipeline needs to run from a subgraph folder alone:
  - `scale.json` with the depth per copy and junction reads per copy, the purity and
    tumor-ploidy solution they come from, every ploidy class that was considered, the
    sample, and the sample the junction reads come from;
  - `CN_TOTAL`, `CN_A` and `CN_B` columns on segment (`reference`) edges and a `CN` column on
    junction (`extremity`, `variant`) edges of `edges.tsv`;
  - `cn_profile.tsv`, a 100 kb copy-number profile of every chromosome in the subgraph, for
    the background next to amplified regions;
  - `paths.tsv`, the long-read paths whose extremities all lie in the subgraph.
- Fitted depth per copy in `rck_inputs.py`, instead of assuming a diploid genome. Each
  chromosome is segmented on depth and phased allelic imbalance. A grid over purity and ploidy
  then scores how close allele copy numbers are to whole numbers, with a BAF check. The ploidy
  class is chosen jointly over the tumor samples.
- `subgraph_construct.py` options `--no-rck-inputs`, `--rck-ploidy`, `--rck-depth-per-copy`
  and `--rck-junction-reads-per-copy`.
- `simulations/subgraph_construct.py` and `simulations/subgraph_construct.md`: terminal
  version of the COLO320 graph-construction notebooks for simulated data:
  - SV discovery and per-amplicon breakpoint subgraphs;
  - imputed extremities and adjacencies, seeds and trimming;
  - allele annotation and phase-block orientation;
  - `--union` mode.
- `simulations/verify_subgraph.py`: scores subgraph construction against a run's `truth/`,
  covering segment and junction recall, allele calls and phase blocks; writes
  `verify_report.txt`.
- `simulations/make_scenarios.py`: writes one simulation config per benchmark scenario and
  seed: baseline, shared, chromothripsis, foldback, lowcn, highcn, lowcov, shortreads,
  phasing, subclonal and negative.
- `simulations/configs/bench/`: the generated benchmark configs.
- `simulations/analyze_ecsim.py`: summary of a simulator run's observations.
- `simulations/plot_rck_solution.py`: plots an RCK solution.
- `simulations/fix_scnt.py`: converts RCK `.scnt` coordinates.
- Git submodules `third_party/ecSimulator`, used for the AA-format truth, and
  `third_party/cnplot`.
- Simulated runs kept as validation fixtures, with observations, truth, RCK inputs and plots:
  - `simulations/runs/demo3_clone1_ecdna`: one clone, one ecDNA;
  - `simulations/runs/demo4_clone3_ecdna`: three clones, two ecDNA, two tumor samples;
  - `simulations/runs/demo5_cycle1_ecdna`: one tumor clone and one simple ecDNA cycle, about
    2 Mb on chr17 with one inversion and 20 copies per tumor cell, with a single tumor sample.
- Subgraphs:
  - `simulations/subgraphs/demo3` and `simulations/subgraphs/demo4`, with verification
    reports;
  - `simulations/subgraphs/bench/`, for the benchmark scenarios;
  - `simulations/runs/demo5_cycle1_ecdna/subgraph/`: the demo5 ecDNA subgraph, ready as RCK
    input. It covers all 4 true segments and holds the 3 true junctions plus 4 imputed ones.
    Built with `--amplicons 0 --observed-seeds-only --strong-sv-support 20
    --jump-sv-support 20 --rck-junction-reads-per-copy 6.5`. With only 3 background
    extremities, `rck_inputs.py` cannot estimate junction reads per copy (it needs 5), so the
    value is set by hand. The folder also holds `truth_segments.bed`, the true segments
    behind `truth_coverage.tsv`, and `estimate_junction_theta.py`, the script that chose 6.5.
    The simulator's own value is 6.50 and the ecDNA junctions alone give 6.58.
- GRCh38 reference files used by the simulator:
  `data/COLO320/COLO320DM_0911/GRCh38_reference/hg38.sizes` and `hg38.regions.bed`.
- RCK ecDNA results:
  - `results/rck_ecdna/`: demo3, and demo4 tumor1 and tumor2;
  - `results/rck_ecdna_plan1/`: demo4 with linear ends.

### Changed

- `simulations/subgraph_construct.py` moved from the repository root into `simulations/`.
- `simulations/simulation.yaml` defaults, now the settings of the demo5 run (one tumor clone,
  one simple ecDNA cycle):
  - `random_seed` 42 → 5;
  - `num_clones` 4 → 2;
  - `focal_gain` and `focal_loss` `[6, 4, 4]` → `[2, 2, 2]`;
  - `num_species` 2 → 1;
  - `same_chromosome` false → true;
  - `num_breakpoints` `"auto"` → 2;
  - `sv_probs` del 0.6 → 0, dup 0.5 → 0, inv 0.4 → 1.0, trans 0.4 → 0, fback 0.05 → 0, so
    the ecDNA gets exactly one inversion. Setting every `sv_probs` to 0 makes
    `structures.rearrange` loop forever, so one class must stay positive.

  The demo4 settings in between (`wgd` on the trunk, clone `p_cross` 0.4, four intervals, two
  tumor samples, `ecdna_clone_weights` `[1.0, 0.3, 0.0]`) are recorded in demo4's commit.
- `simulations/src/writers.py`: RCK truth files use RCK's 1-based, inclusive coordinates.
  `rck.acnt.tsv` adjacency coordinates are now shifted by 1, matching the `rck.scnt.tsv`
  segments (`start + 1`, `end`), so a `+` end equals the end of the segment it closes and a
  `-` end the start of the segment it opens. The convention is documented in the code and in
  `simulations/README.md`.
- `.gitignore` and `simulations/.gitignore`:
  - simulator runs stay ignored, except the demo3, demo4 and demo5 fixtures;
  - the GRCh38 reference files are tracked.
- `simulations/README.md`: documents the kept demo run and the RCK coordinate convention.

### Fixed

- `simulations/src/writers.py`: ecSimulator is now looked up in the repository's own
  `third_party/` folder (`parents[2]`). It was previously looked up one directory above the
  repository (`parents[3]`). Without the fix, `truth/aa/` was left empty, and
  `verify_subgraph.py` and the RCK evaluation could not read the truth.

[Unreleased]: https://github.com/RunpengLuo/amplicon-allele-analysis/compare/main...yubi_dev
