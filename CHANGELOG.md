# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
This file covers the `yubi_dev` branch relative to `main`.

## [yubi_CNP_ionic] - 2026-11-13

Branch `yubi_CNP_ionic`, made locally on the ionic cluster from `yubi_dev` @ `5447a99` (the
same commit as GitHub's `yubi_CNP`, which could not be fetched here: the host has no GitHub
credentials). It implements steps 1 and 2 of the multi-clone plan, RCK
`docs/multiclone_plan.md` (RCK branch `yubi_CNP_ionic`); what remains is in RCK
`docs/multiclone_NEXT_STEPS.md`. Everything is off by default: without `--clone-profiles`
every output is byte-identical to `yubi_dev` (checked on demo5, see below).

### Added (2026-11-20): allelic siblings, per-species clone weights, bench_IW_allelic

For RCK `results/bench_IW_allele/PLAN.md` item 1 (allelic-sibling benchmark, design decided by Yubi
on 2026-11-20). Every option is off by default; existing configs and runs are unchanged (below).
- **`l2_structures.allelic_sibling`** (`src/structures.py`): a per-species list of `null` or the
  0-based index of an earlier source species. A sibling is cut from its source's locus
  (`sibling_footprint` ≥ 1, default: the source's intervals; < 1: nested inside them with
  `select_nested_intervals`, target `target_size` × footprint) and draws its own breakpoints and
  rearrangement. Needs `hap_labels: inherit`.
- **`l2_structures.sibling_haplotype`**: `opposite` (default; every sibling segment takes the other
  haplotype than the source carries on the source interval containing it) or `mixed` (other on a
  random proper subset of the shared source intervals, the same on the rest; one uniform per shared
  interval from the structures stream, redrawn until both occur; fewer than two shared intervals
  falls back to opposite with a warning). `Species` records `interval_haps` and `sibling_of`;
  `inherit_haplotypes` can report its per-interval labels (no extra draws).
- **`l3_mixture.ecdna_clone_weights_per_species`** (`src/mixture.py::_abundance`): an optional
  per-species override of `ecdna_clone_weights` (`null` entries keep the shared ones). Each species
  is normalised on its own weights, so under `per_sample` its bulk copies stay `ecdna_burden` × its
  share; `integer_psi` still rounds every psi to a whole number.
- **`make_scenarios.py --set iw_allelic`** (bench_IW_allelic): `sib_opp_mirror`, `sib_opp_shared`
  (control), `sib_mixed_mirror`; bench_IW_intpsi's `hard_S2` (same clones, `iw_draw`, bounds,
  integer psi) plus the sibling keys; seed blocks 17001–19099. **`bench_IW.py --set iw_allelic`**:
  configs in `configs/bench_IW_allelic/`, runs in `/n/fs/yubi-iw/runs/bench_IW_allelic/runs`
  (link `runs/bench_IW_allelic`), subgraphs in `subgraphs/bench_IW_allelic{,_cnp}/`.
- **Seed checks** (`bench_nested.py::sibling_checks`): `sibling`, `opp` / `mixed`, `is_clean` (no
  sibling breakpoint within one bin of an outer one; RCK `rck_eval.score_truth` counts 0 on the
  truth), `minor` (every species ≥ 4 bulk copies) and `mirror`. They read the truth with RCK's
  `rck.ecdna.evaluate.load_truth` (imported only for this set). `seeds.tsv` gets extra columns for
  this set only (`seed_columns()`); the other sets keep `SEED_COLUMNS`.
- **Tests:** `tests/test_allelic_sibling.py` (26 tests; the options, the set, the check helpers).
  Unchanged defaults: explicit `null`s equal absent keys; an override equal to the shared weights
  gives the same psi; bench_IW_intpsi `hard_S2_s15003` in-process matches its existing run's psi and
  species; every tracked `configs/bench_IW*/` config is rewritten byte for byte by `make_scenarios`;
  with `SIM_FULL_TESTS=1`, the end-to-end rerun of `hard_S2_s15003` (71 s) writes every file of the existing run's `truth/` and `obs/` byte for byte (.gz by content, `truth/aa/` without its timestamp line).
- **`bench_nested.py dryrun`** (any set, so also `bench_IW.py --set ... dryrun`): simulate and check
  candidate seeds in parallel, no subgraphs, no `seeds.tsv`; rows in `configs/<set>/dryrun.tsv`.
  Dry run of iw_allelic (8 candidates per scenario, 2026-11-20): `configs/bench_IW_allelic/`.
- **Revised checks after the dry run** (Yubi, 2026-11-20): `is_clean` counts cross-species violations only
  (breakpoints within one bin; `is_hom_same`, `is_hom`, `is_recip`; an extremity shared by adjacencies of
  different species); reuse inside one species is allowed and sets the stratum: per scenario 2 `clean`
  (no reuse) + 2 `reuse` cases (`cmd_scenario_strata`). `mixed` needs each relation on ≥ 20% of the shared
  bases. `check-shared --reference RUN_DIR`. `bench_IW_allelic.sbatch` builds the set (no Gurobi).
  On the 24 dry-run seeds: 11 pass (4 / 4 / 3); both strata already full for the two `opp` scenarios.
- Docs: `simulations/README.md` §2 S3 (allelic siblings), S5 (per-species weights), §5.6
  (bench_IW_allelic); commented keys in `simulation.yaml`.

### Changed (2026-11-15): `simulations/subgraph_construct.md` checked against the code

Documentation only; no code or output changed. Every step of stage 2 was re-read against
`subgraph_construct.py`, `rck_inputs.py`, `clone_profiles.py` and `rck_diag.py`, and the notation
was aligned with RCK's paper (Aganezov & Raphael 2020, Methods, read from PMC7545144; the
Supplemental Methods were not available).
- **New section 0:**
  - the labelled DIAG in RCK's definition, and which element is built from which subgraph object;
  - where the DIAG is assembled: `rck_input/` for the multi-clone route, by RCK-ecDNA itself for
    the bulk route;
  - a notation table separating RCK's symbols from new ones;
  - the in-memory data structures, and the coordinate conventions.
- **Symbols renamed** where they reused an RCK letter or each other: `m` → $m_{\mathrm{snp}}$,
  block index `j` → `b`, γ-fit tumor ploidy ψ → $\Pi_T$, class `C` → `K`, `κ`/`β_k` of the γ fit →
  $\kappa_{\mathrm{BAF}}$/$e^{\mathrm{BAF}}_k$, `ρ^ref` → `REF(x)`, segmentation penalty β →
  $\Lambda_c$, clone index `k` → `i`.
- **Corrected:**
  - labelling groups are written with `read_hap_obs=`, not `junction_hap=`;
  - `--diag-labeling-groups` uses the per-end labels, not `junction_hap`;
  - the reference-join drop in `rck_diag.py` applies to any adjacency, not only imputed ones;
  - `allele_consistent` is empty unless the label is A, B or mixed.
- **Documented** behaviour the text left out:
  - missing bins count as 0 in bin aggregation;
  - NaN replacement happens per chromosome in `build_full_graph`;
  - Binseg is greedy, with a per-change-point penalty;
  - the snapping order for imputed extremities;
  - `anchor` and `inter` edges can duplicate a reference adjacency;
  - `CN_*`, the γ fit and θ use the raw 1 kb windows, not the aggregated or normal-corrected depth;
  - samples without usable SNP blocks get median depth / 2;
  - the PELT fit leaves chromosomes with fewer than 6 blocks unsegmented;
  - the steps of the DIAG writer in order, with the observed-frame LLR as an equation;
  - the per-end read-label input file and the `rck_input/` output in the appendices;
  - a one-base difference between the subgraph's SNP lookup and the DIAG's frame check.

### Added

- **`simulations/clone_profiles.py`, the HATCHet stand-in** (plan 3.1).
  - `load_truth_profiles(run_dir, sample)` reads `truth/rck/rck.scnt.tsv` and the `U` column of
    `truth/proportions.tsv`; `load_hatchet_profiles(best_seg_ucn, sample)` reads HATCHet's
    `best.seg.ucn` (format as in RCK `rck/ecdna/scale.py::_parse_hatchet`). Both return one long
    table `chrom, start, end, clone, u, cn_A, cn_B`, 1-based inclusive, tumor clones only.
    - *Why `rck.scnt.tsv` and not `clones.tsv`:* it is what HATCHet would report and what RCK
      consumes, every clone's ecDNA copies included (plan decision 1).
    - *Why `U`, not `V`:* `U` is the cell fraction; `V` is the read share after length correction.
    - *Why drop the normal clone:* RCK models tumor clones only. The normal is still loaded
      (`include_normal=True`) for the expected BAF below.
    - *Why this is allowed to read `truth/`:* it is the one deliberate exception to "stage 2
      reads only `obs/`", documented as such in the module docstring and in
      `subgraph_construct.md`.
  - `observed_frame_blocks()` and `to_observed_frame()` re-express the table in the observed
    phase frame of `obs/`. Per phase block, the observed SNP counts (a, b) are scored by
    Σ (b − a) logit p, where p is the expected bulk BAF of the block's segments in the true frame
    (normal and tumor clones weighted by `U`). A negative score swaps A and B in that block.
    - *Why:* `rck.scnt.tsv` is in the true haplotype frame. Handing it to RCK would leak the phase
      RCK's fragment flip is meant to infer (plan decision 1, "don't leak the true phase").
    - *Why from SNP counts, not `truth/phasing.tsv`:* HATCHet's allele labels come from its BAF,
      i.e. from the observed counts. This keeps `truth/` use to the copy-number profiles only.
      `verify_subgraph.py` checks the result against `truth/phasing.tsv` afterwards.
    - *Why not the junction-vote orientation of `phase_blocks.tsv`:* the plan asks for the frame
      before any junction-vote orientation; that is what RCK has to resolve.
    - Balanced copy numbers or a block without SNPs cannot be decided; the frame is kept and
      the block is marked `undetermined`.
- **`simulations/rck_diag.py`, the annotated DIAG writer** (plan 3.2, 3.3). It writes
  `<subgraph>/rck_input/` in RCK's native input formats:
  - `rck.scnt.tsv`, `rck.adj.tsv`, `rck.fragments.tsv`, `rck.telomeres.tsv`,
    `rck.adjgroups.tsv`, `rck.scnb.tsv`, `clone_proportions.tsv`;
  - `rck.adj.imputed.tsv`;
  - the diagnostics `diag_segments.tsv` and `diag.log`.
  - **Segments** come from the trimmed subgraph's segment edges.
    - *Why the reference adjacencies are not listed:* RCK derives them from consecutive segments
      (`get_ref_adjacencies_from_segments`), so a listed one would be a duplicate.
  - **Flank segments:** `--flank-bp` (1 Mb) on each side of every run of contiguous segments.
    Gaps of up to 2 × `--flank-bp` between runs are filled, split at the midpoint. A novel
    adjacency end lying on no segment gets a zero-length anchor that is flanked the same way.
    - *Why:* they pin the chromosome layer. A chromosomal copy must pass through a flank with its
      normal copy number. This replaces `region_flank_cn` and the background prior in a form RCK
      handles (plan 3.2; plan risk 1).
    - *Why the anchors:* RCK requires every adjacency end to be a segment extremity.
  - **Refinement:** every segment is cut
    - at novel-adjacency ends;
    - at phase-block ends;
    - at every clone copy-number change when both parts keep at least `--refine-min-bp` (500 bp).
    - *Why:* RCK assumes copy numbers constant within a segment (plan 3.2).
    - *Why also at phase-block ends:* the fragments are the phase blocks, and RCK requires
      fragment boundaries to align with segment boundaries
      (`get_segments_for_fragments_ids_dict`). The plan did not spell this out.
    - *Why the 500 bp minimum:* the simulator's copy-number rows sit on 1 kb bins, while
      breakpoints are at base resolution. Without the minimum, every region end would get a
      1 bp sliver. A sliver takes the copy number of the larger part.
  - **Novel adjacencies:**
    - Observed ones go to `rck.adj.tsv`, with `at=N`, `#NOV`, `#REF` (both ends), `junction_hap`,
      `imputed=0` and `edge_type`. Imputed ones go to **`rck.adj.imputed.tsv`** (`imputed=1`).
    - Dropped:
      - an imputed edge that is the reference join itself (`+` at p, `−` at p + 1);
      - an edge repeating an earlier edge's positions (observed edges are kept first).
    - *Why a separate file for imputed adjacencies (a change from plan 3.3, which had one file
      with an `imputed` field):* plain RCK would treat imputed candidates as observed SV calls.
      Its rule that at least 1 − fp of the novel adjacencies are used would then force them into
      the solution. The plan makes imputed adjacencies an ecDNA addition that is off by default
      (plan 4.2), so the native file holds only what an SV caller would report.
    - *Why drop reference-parallel edges:* RCK keys adjacencies by position, so such an edge
      would collide with the reference adjacency RCK derives itself.
  - **Fragments:** one per phase block. The junction-vote orientation is kept in `extra` for
    diagnostics only.
  - **Telomere positions:** segment ends with no segment beside them, i.e. the outer ends of the
    flanks (plan 3.3).
  - **Molecule groups** (`agt=M`): one per `paths.tsv` long-read path with at least 2 observed
    novel adjacencies. `fp` is left to RCK's default.
    - *Why at least 2:* a group of one adjacency constrains nothing (plan 3.3).
    - *Why observed only:* the group must refer to adjacencies in `rck.adj.tsv`, or RCK refuses
      the input (`adj_groups_concur`).
  - **Copy-number bounds:** RCK's `uniform-min-max` strategy with min 0 and
    max = max(10, 2 × the largest input copy number), or `--scnb-max`.
    - *Why not RCK's default max of 10:* it would cap a 20-copy ecDNA.
  - The bounds are also written into `rck.scnt.tsv` as a `cnb=` entry.
    - *Why:* unmodified RCK cannot read an `--scnb` file. `rck_run.py:224` passes a
      `SegmentCopyNumberBoundaries` object to `.update()`, which iterates it as a dict. RCK reads
      the same bounds from `--scnt` natively (`extract_scnb_from_segments`). The RCK bug is
      recorded in RCK's `docs/multiclone_NEXT_STEPS.md` and has not been fixed.
- **`subgraph_construct.py`:** new options in a new argument group (plan 3.3):
  - `--clone-profiles {none,truth,hatchet}` (default `none`);
  - `--truth-dir`, `--hatchet-seg` and `--clone-sample`;
  - `--flank-bp`, `--refine-min-bp` and `--scnb-max`.
  - New functions `load_clone_profiles()` and `write_rck_diag()`. `run_one()` calls the writer
    after the subgraph, the RCK inputs and `segment_blocks.tsv` are written. Nothing else in
    the stage changed (plan 3.2: phases 1–2, seeds, trimming and allele annotation unchanged).
  - `--clone-profiles` refuses `--no-alleles`, because the observed frame needs the SNP counts.
- **`verify_subgraph.py` check 6** (`check_diag`, plan 3.4). It reports the DIAG's segment,
  flank and copy-number-split counts. It then compares every segment's per-clone copy numbers
  with `truth/rck/rck.scnt.tsv` after undoing the observed frame with the truth block orientation
  (unordered pair for blocks without SNPs). A mismatch fails the run.
  - *Why:* it checks the refinement, the flanks and the frame conversion in one comparison.
- **`bench_nested.py --cnp`** builds the same accepted seeds into `subgraphs/bench_nested_cnp/`
  with `--clone-profiles truth` (plan 3.4). The existing `subgraphs/bench_nested/` stay untouched.
  Not run yet; the simulation runs are untracked and live only in the original checkout.
- **Tests:** `simulations/tests/test_clone_profiles.py`, 21 tests, no solver. They cover:
  - parsing (`rck.scnt.tsv`, `best.seg.ucn`, sample choice, `U`);
  - the frame decision and swap;
  - refinement, including slivers;
  - flanks, including filled and open gaps, anchors and the chromosome end;
  - dropped adjacencies and molecule groups;
  - the written files, read back the way RCK reads them;
  - `--clone-profiles` defaulting to `none`.
  The full suite has 53 tests and passes.
- **Docs:** `simulations/subgraph_construct.md`.
  - New section 5.6 "Clone copy-number profiles and the annotated DIAG".
  - The "Only `obs/` is read" statement now names the one deliberate exception.
  - Check 6 in section 6.2, a limitation in section 7, the argument table in Appendix D and the
    tests in Appendix I.

### Changed (2026-11-14, evening): whole-number psi; bench_IW_intpsi replaces bench_IW

Plan and status: RCK `results/bench_IW/NEXT_STEPS.md` ("Resume here"); RCK `CHANGELOG.md` has the
check of bench_IW's methods array (32267060). Design: `simulations/README.md` sections 2, 4 and 5.5.

- **The problem.** bench_IW's per-clone ecDNA copies (psi) are real numbers.
  - `per_sample` abundance sets psi_{s,k} = burden x share_s x w_k / sum_k u_k w_k, and the
    divisor (0.6499 for demo7's clones) makes psi fractional. Example: hard_S4_s16006 ecdna1 has
    16.26 and 8.13 copies in clone1 and clone2.
  - The reads, `truth/ecdna.tsv` and `truth/proportions.tsv` use psi as drawn. The bulk ecDNA
    copies are PHI_s = sum_k u_k psi_k (10.57).
  - `writers._clone_cn_with_ecdna` folds round(psi) into the clone karyotypes in `truth/rck/`,
    because RCK has no extrachromosomal element. Those karyotypes are the multi-clone route's
    input (`subgraph_construct.py --clone-profiles truth`): 1 + 16 = 17 copies in clone1, 9 in
    clone2.
  - So that route could at best report sum_k u_k round(psi_k) (10.40). RCK's `bench_metrics`
    scores it against PHI_s (10.57); the gap was up to 4.7% over the 24 runs (simple_S1_s11001:
    5.20 vs 4.97).
- **Decision (Yubi, 2026-11-14): make psi whole by construction**, so the reads, the multi-clone
  input and the scoring truth carry the same numbers, and all four methods are scored against
  one truth.
  - *Rejected:* rebuilding the truth from round(psi) for the multi-clone route only. No
    re-simulation, but the methods would share one table while being scored against truths up to
    4.7% apart.
  - *Also rejected:* the rounded truth for every method. Bulk RCK, CoRAL and CycleExtractor see
    only the reads, which carry the unrounded PHI, so they would be scored against copy numbers
    their data do not support.
  - *Accepted cost:* re-simulating the 24 cases, rebuilding the 48 subgraphs and rerunning every
    method (RCK `NEXT_STEPS`).
- **Simulator: `l3_mixture.integer_psi`** (`src/mixture.py::_abundance`), commit `2363469`.
  - true replaces each carrier's psi by max(1, round(psi)) before PHI and the mixture copy
    numbers are formed. A carrier keeps at least one copy, so rounding never removes a species
    from a clone.
  - Absent or false (the default) changes nothing: the full suite passes, including the
    `SIM_FULL_TESTS=1` demo8 rerun, and `--set iw` still writes byte-identical bench_IW configs.
  - It draws nothing, so every random stream is unchanged.
  - Under `per_sample`, the realised burden differs from `ecdna_burden` by the rounding.
  - Tests: `tests/test_integer_psi.py` (7). They cover rounding, the false default, unchanged
    layers, karyotypes equal to psi, PHI = sum_k u_k psi_k in the tumour copy numbers, the
    one-copy floor and a non-boolean value.
- **`make_scenarios.py --set iw_intpsi` and `bench_IW.py --set iw_intpsi`** (first argument):
  bench_IW's scenarios, seed blocks, draws, checks and subgraph flags, plus `integer_psi: true`.
  - Folders: `configs/bench_IW_intpsi/`, `subgraphs/bench_IW_intpsi{,_cnp}/` (tracked);
    `runs/bench_IW_intpsi` (a link to `/n/fs/yubi-iw/runs/bench_IW_intpsi/runs`, ignored).
  - bench_IW's configs, seeds, runs and subgraphs are not modified; they stay for the record.
- **Results (simulated locally, 6 scenarios at a time, about 7 min in total).**
  - The 30 candidates are bench_IW's. **The same 24 seeds are accepted**, and the 6 rejections
    have the same reasons. The one difference is that simple_S2_s12001's weakest junction now
    has 17 reads (bench_IW: 19).
  - Compared with bench_IW, run by run:
    - **identical:** clone CNPs, clone tree, phasing, events and every species walk (AA cycle
      segments as well), so `segment_max_traversals` and the species sizes are unchanged;
    - **changed, as intended:** psi (now whole numbers, 3–85), PHI, the mixture copy numbers in
      `truth/segments.tsv` and everything drawn from them (depth, junction and long-read path
      counts).
  - In every run psi is a whole number and PHI_s = sum_k u_k psi_k exactly.
  - Rounding moves a species' bulk share by at most 3.4% on the accepted runs, inside the 10%
    check. The weakest accepted junction still has 21 reads.
  - All 24 union subgraphs pass their checks.
  - All 24 multi-clone DIAGs (`--cnp rebuild`, about 10 min) pass theirs, including
    `verify_subgraph` check 6 (DIAG copy numbers vs `truth/rck/`).
  - `check-shared`: clones identical across all 24 runs (`configs/bench_IW_intpsi/shared_clones.tsv`).
  - **Multi-clone input against bench_IW.**
    - Because round(psi) did not change, `truth/rck/rck.scnt.tsv` and `rck.acnt.tsv` are
      byte-identical to bench_IW's in every run. The clone karyotypes were already right; it was
      the reads and the scoring truth that moved to them.
    - `rck.adjgroups.tsv` differs in 18 runs; it is built from the new reads.
    - The DIAGs carry the same per-clone copy numbers at every position both cover. Segment
      boundaries, imputed adjacencies, molecule groups and the outer extent (by at most 40 kb in
      7 runs) differ, because they follow the observed data.
    - One exception, one base: in hard_S2_s15005 the observed junction is at chr5:152,314,999,
      one base short of the truth breakpoint (152,315,000), in both builds. bench_IW's DIAG kept
      the 1-bp sliver at 152,315,000 as its own segment (B = 12 in clone1, correct); the new DIAG
      merged it into the flank (B = 1). The junction attaches at the same position in both, and
      check 6 tolerates slivers below `--refine-min-bp`. Not changed: an existing segmentation
      behaviour, not caused by integer psi.

### Added (2026-11-14): bench_IW

Status, results and how to resume (Slurm array 32267060 was still running at the end of the
session): RCK `results/bench_IW/NEXT_STEPS.md`. Design: `simulations/README.md` section 5.4.

- **`make_scenarios.py --set iw`.**
  - **Scenarios.** `simple_S{1,2,4}` and `hard_S{1,2,4}`.
    - simple: disjoint species; `dup` kept (Yubi: allow repeats); cap of 2 traversals.
    - hard: nested in the first species, outer 0.6–3 Mb for S >= 2 (Yubi: so that nested
      species are >= 180 kb); S = 1 is ctrl_dup-like, cap 3.
  - **Shared clones.** All configs share demo7's clones: `clone_seed: 7` and demo7's realised
    clone proportions.
  - **Drawn values.** `iw_draw` draws sizes, copies, intervals and breakpoints per species from
    `default_rng(random_seed)` and writes them into the config; a `bench_iw:` block keeps the
    drawn values. The 8 Mb footprint and 8x copy-ratio limits are enforced at draw time, so they
    never cost a simulation.
  - **Seed blocks.** 11001–16099.
- **`bench_nested.py`** works on any set:
  - `configure()` points it at another set and its folders, CNP flags and extra subgraph flags.
  - New checks `capN`, `footprint` and `placed`.
  - `seeds.tsv` gains `footprint_bp` and `intervals_placed`.
  - bench_nested's own scenarios behave as before.
- **`bench_IW.py`**: bench_nested pointed at the iw set, plus `check-shared`. Runs are on
  `/n/fs/yubi-iw/runs/bench_IW/runs`, linked as `runs/bench_IW`.
- **Results.**
  - 24 of 30 candidates accepted, 4 per scenario. The rejections: one junction with 19 reads, two
    over the traversal cap, two with an interval not placed, one nested species pushed outside
    the outer one by a deletion, and one hard_S1 with no repeated segment.
  - All 24 runs have identical clone CNPs (bp), proportions, tree and phasing.
  - Simulation took about 1.5 min per candidate and 2 GB, run locally 6 at a time.
- **Subgraph discovery deviates from bench_nested:** `--min-component-nodes 2 --min-sv-support 20`.
  - *Why:* the default (>= 5 breakpoint clusters, >= 5 reads) dropped `simple_S4_s13004`'s
    `ecdna2`, a one-interval species with 2 breakpoints, which gives 4 clusters.
  - With 2 clusters alone, low-support clone-background SVs (<= 8 reads) became amplicons. Every
    accepted ecDNA junction has >= 20 reads (the seed check), so >= 20 reads keeps exactly the
    truth chromosomes in all 24 unions.
  - The other 23 union subgraphs are byte-identical to the default build.
  - All 48 subgraphs (union and multi-clone DIAG) contain every truth segment and junction.
- **Local setup (not in git):** the `third_party/ecSimulator` (pinned `07a0e3c`) and
  `third_party/cnplot` (pinned `1e8bfef`) submodules were initialised in this checkout.
  - Without ecSimulator, `truth/aa/` is not written and the seed checker cannot count traversals.
  - With it, the tracked demo `truth/aa/ecdna*` files are reproduced except their timestamp line.
  - `tests/test_clone_seed.py`'s end-to-end comparison now skips that line (`6283c0e`).

### Removed (2026-11-14): old bench configs and subgraphs

- `simulations/configs/bench`, `configs/bench_nested` (with `seeds.tsv`), `subgraphs/bench` and
  `subgraphs/bench_nested` (1,246 files), on Yubi's request, to make way for bench_IW. They
  remain on `yubi_dev`.
- Kept: `make_scenarios.py`, `bench_nested.py` and its sbatch (reused), the demo runs, and
  `subgraphs/demo3` and `demo4`.
- README and CHANGELOG mentions of the old paths are left as history.

### Added (2026-11-14): per-species structure settings

- **Simulator:** `l2_structures.target_size`, `nest_size_fraction` and `num_breakpoints` may be
  lists, one entry per species (`src/structures.py::per_species`). bench_IW draws one size and one
  breakpoint count per species. A scalar gives the same draws as before; `num_breakpoints: auto`
  reads the species' own `target_size` entry, which for a scalar is the same value. Tests:
  `tests/test_per_species.py` (5); the full suite, including the end-to-end demo8 rerun, passes.

### Added (2026-11-14): `clone_seed`

- **Simulator: optional top-level `clone_seed`** (`src/io_utils.py::layer_seed`, `layer_rng`).
  When set, it seeds L0 grid and L1 clones (`clone_seed` + 0, + 1); `random_seed` keeps seeding
  structures, mixture, counts and the per-end labels (+ 2, + 3, + 4, + 41).
  - *Why:* bench_IW needs runs that share the clone tree, clone CNPs and clone proportions and
    differ only in their ecDNA. With one seed, a new ecDNA seed also redrew the clones.
  - Every generator, including the module fallbacks in `grid.py`, `clones.py`,
    `structures.py`, `mixture.py` and `emit_counts.py`, now goes through `layer_rng`; no layer
    reads `random_seed` directly. `simulation.py::_rng` is gone.
  - `load_config` accepts `clone_seed` (integer or null) and rejects other values; it also
    checks that `random_seed` is an integer.
  - New truth file `truth/seeds.tsv` (`LAYER SEED_KEY SEED`).
  - Clone proportions get no seed of their own: an explicit `l3_mixture.clone_proportions` draws
    nothing from the mixture stream (`mixture.py::_draw_proportions`), so bench_IW sets them.
  - Coupling checked: `build_clones` takes only the config, the grid and its generator, and no
    later layer modifies the grid or the clone set. `--clone-tree` is still unused (§7), so the
    tree always comes from the clones stream.
- **Unchanged without `clone_seed`:** default `simulation.yaml`, demo7, demo8 and
  `configs/bench_nested/ctrl_dup_s701.yaml` give the same `obs/` and `truth/` files as before
  (`.gz` compared by content), plus `truth/seeds.tsv`. The tracked demo7/demo8 tables are
  reproduced exactly.
- Tests: `tests/test_clone_seed.py` (14; the end-to-end demo8 rerun needs `SIM_FULL_TESTS=1`).
  Two demo8 configs with `clone_seed` 7, explicit proportions and `random_seed` 7 and 8 share the
  grid, phasing, tree, events, per-bin and per-bp clone CNPs and proportions; their segment
  tables and ecDNA walks differ.

### Changed (2026-11-13): per-end junction read labels

- **Simulator: `obs/adjacency_allele_ends.tsv`** (`src/emit_counts.py::_allele_end_table`). It
  gives the phased junction reads per junction end, in the observed phase frame of the end's
  block.
  - Each phased read of `adjacency_allele.tsv` is assigned to the end whose het site it reports,
    under the existing read model.
  - *Why:* a junction has two ends, which can sit on different haplotypes, and a long-read
    haplotagger tags each side of a split read in its own phase block. One label per junction
    cannot describe a junction that crosses haplotypes.
  - *Why the observed frame:* it is what a per-block haplotagger reports. It is the frame of the
    DIAG's allele copy numbers, and it reveals no phase between blocks.
  - A separate random generator keeps every other output identical. demo5 and demo7 regenerate
    their tracked `obs/` exactly, and the new file is added to both. Tests:
    `tests/test_allele_ends.py` (4).
- **Subgraph step:** with `--diag-labeling-groups block`, each end gets its own label
  (`junction_hap_obs_end1/2` and counts in `edges.tsv`; `hap_obs_end1/2` in `rck.adj.tsv`), and
  the labelling groups are built from the per-end labels. The option now requires the per-end
  file. Default outputs are byte-identical.
- **Correction to the earlier measurement.** The first labelling-group version gave a junction's
  `junction_hap` to both ends.
  - Measured against the tracked bench_nested subgraphs, 16 of 88 A/B labels were on junctions that
    cross haplotypes, plus 3 on the opposite haplotype.
  - Those subgraphs were built from simulation runs of 2026-10-25, before the 2026-10-27 change to
    how junction reads report haplotypes (`618697f`).
  - On runs regenerated with the current simulator, all 88 A/B labels are right, and crossing
    junctions are `mixed`, so the old version left them out rather than mislabelling them.
- **Accuracy of the per-end labels:** on demo5, demo7 and 10 regenerated bench_nested cases, all
  234 labelled ends are right, including the 58 ends of crossing junctions. The simulator's tags
  are exact.
- **Effect:**
  - demo7 gets 5 groups (before: 1), and RCK-ecDNA's multi-clone run scores 1.0 absolute and 1.0
    within blocks, with ψ 4/4 (before: 0.693 and 1.0).
  - demo5 is unchanged (1.0).

### Added (2026-11-13, after RCK step 4)

- **`--diag-labeling-groups block`** (`rck_diag.py::labeling_groups`, off by default). It writes
  RCK labelling groups (`agt=L`) into `rck.adjgroups.tsv`: per phase block, the ends of observed
  novel adjacencies whose `junction_hap` is A (or B) form one group. RCK then puts those ends on one
  shared haplotype in every clone, in its unmodified model.
  - *Why:* RCK fixes a junction's haplotype labelling only where the allele-specific copy numbers
    force it. Between phase blocks that only novel adjacencies connect, which is typical for
    ecDNA, the labelling is free at the same objective.
    - For RCK's output, a karyotype graph, that is acceptable. For RCK-ecDNA's decomposition into
      molecules it is not: on demo7 the inner species' junctions came out AB/BA and the species
      merged.
    - Labelling groups are RCK's own input for such evidence (its default preprocessing infers some
      itself), so RCK's model is unchanged.
  - *Why within phase blocks only:* read haplotags are comparable only within a block. Groups
    across blocks would use the true phase between blocks, which the observed frame keeps from RCK.
  - *Why some groups are dropped:* RCK's refinement merges groups that share an extremity or sit on
    the two sides of a reference adjacency. Merges across blocks or labels are dropped and logged.
  - **Effect:**
    - The default DIAG is byte-identical (checked on demo7).
    - demo5: 1 group, and its result stays exact.
    - demo7: 1 group. RCK-ecDNA's multi-clone run now recovers both nested species with exact
      per-clone copies (4 of 4, before 2 of 4) and scores 1.0 within phase blocks (RCK
      `docs/ecDNA.md` §11.4).
  - Tests: 4 more in `tests/test_clone_profiles.py` (57 in the suite, all pass). Docs:
    `subgraph_construct.md` section 5.6, the outputs table and Appendix D.

### Changed (2026-11-13, after RCK step 3)

- The two RCK issues worked around above are fixed on RCK `yubi_CNP_ionic`: `--scnb` is readable
  (60ca24d), and PyVCF is imported only where a VCF is read (18dd969), so no `vcf` stub is needed.
  `rck_diag.py`'s docstring and `subgraph_construct.md` 5.6 now say so. Outputs are unchanged.
- RCK step 3 (`OptModelMultiCloneEcDNA`, `rck-ecdna --model multiclone --rck-input`) reads the
  DIAG; see RCK `CHANGELOG.md` and `docs/multiclone_NEXT_STEPS.md`. It found that the
  chromosome/ecDNA layer split is not identified. The plan was revised the same day: RCK's model
  runs as is, and the decomposition separates circles from chromosomes, heaviest walk first. Linear
  walks may end only at the DIAG's telomere positions, the outer flank ends, so the flanks now pin
  the chromosomal walks rather than a chromosome layer (RCK `docs/multiclone_plan.md`, revised).

### Validation (2026-11-13, demo5)

- **`--clone-profiles none` is byte-identical to `yubi_dev`.** `diff -r` against a build with
  the `yubi_dev` checkout, both with `PYTHONHASHSEED=0`.
  - *Why the fixed seed:* without it, the key order of `discovered_amplicons.json` already varies
  between runs. That comes from set iteration in phase 1, not from this change.
- **`--clone-profiles truth`:** 18 segments (8 flank, 0 copy-number splits), 3 observed and
  3 imputed adjacencies (1 more imputed edge dropped as a reference join), 1 molecule group,
  4 telomeres and 9 fragments. `verify_subgraph.py` check 6 passes: 18/18 segments match the
  truth.
- **Unmodified RCK** (`rck/rck_run.py --no-pre`, RCK `yubi_CNP_ionic`, 120 s limit, 2 threads,
  `--post-check-all`):
  - optimal in 2 s, objective 0, every post-inference check passes;
  - the fragment flips recover the true phase (A = 21 across the amplicon);
  - the ecDNA comes out as a 20-copy cycle of the three junctions on haplotype A.
  - *Why `--no-pre`:* with RCK's preprocessing on, it merges same-copy-number segments and
    replaces `--fragments` with them.
  - `rck_run.py` imports PyVCF (`vcf`), which the gurobi env lacks. An empty `vcf` module on
    `PYTHONPATH` was used, since the run never calls it.

## [Unreleased]

### Added

- `simulations/truth_mixture.py`: the truth mixture graph of a simulator run, per amplicon, in
  AA format (`python simulations/truth_mixture.py RUN [--sample] [--outdir]`), for the
  method-agnostic scorer in RCK (`rck.ecdna.aa_eval`) and the AmpliconArchitect and CoRAL runs.
  The simulator writes one AA graph per species. A method sees the mixture: every species at its
  copies per cell (PHI) plus the background genome. The script builds it from `segments.tsv`,
  `clones.tsv`, `proportions.tsv`, the species' `truth/aa` files and the background junctions
  (`adjacency_clone.tsv`, `rck.acnt.tsv`).
  - Following ecSimulator, which writes one `_amplicon<N>_graph.txt` / `_cycles.txt` per
    amplicon and no joint graph, an amplicon is a group of species with overlapping or abutting
    intervals. Each gets `truth/aa/mixture_amplicon<N>_graph.txt`, `_cycles.txt` (one cycle per
    species, `Copy_count` = PHI) and `_segments.tsv` (allele copy numbers, which the AA graph
    cannot hold); `mixture_amplicons.tsv` indexes them.
  - Segment boundaries with no junction and no copy-number change are dropped, since no method
    can see them.
  - Concordant edges carry the copy number node balance leaves.
  - Alleles are given for the first tumor sample, which `segments.tsv` describes.
  - Species without a `_graph.txt` (demo4's truth) get their junctions from the walk, as
    `ecSim_IO.write_bpg_file` derives them.
  - Tests: `simulations/tests/test_truth_mixture.py`:
    - demo6: two amplicons, the species' junctions at PHI, segments.tsv totals reproduced, a
      silent boundary merged;
    - demo7: one nested amplicon, ecdna2's duplicated segment and tandem junction, node balance,
      species lengths kept, the duplicated extremity reused.
  - Written into the tracked demo5–demo8 runs (`simulations/runs/demo{5,6,7,8}_*/truth/aa/mixture_*`,
    2026-11-03), which RCK's bench now reads instead of the scratch copies under
    `/n/fs/scratch/$USER/bench_nested_aa/mixtures/` (byte-identical). The RCK bench writes the
    scratch bench simulations' mixtures in place.
  - Opt-in options for RCK's graph route (RCK `results/graph_route/`), defaults byte-identical:
    `--reads-per-copy R` (NumberOfReadPairs = round(CN x R) on breakpoint edges),
    `--depth-per-copy D` (AverageCoverage = CN x D) and `--path-constraints` (the run's long-read
    paths whose junctions are mixture discordant edges, as CoRAL 3.1.1 `path_constraint` lines in
    CoRAL's sort order, plus `mixture_amplicon<N>_path_constraints.tsv`). Checked with CoRAL 3.1.1's
    own parser on all 39 amplicons of demo5–demo8 and the bench. Tests: the defaults byte-identical
    on demo6 and demo7; demo7's 12 path constraints, reads and coverage; CoRAL's order.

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
- `simulations/subgraph_construct.py` writes `segment_blocks.tsv` in every subgraph folder: one
  row per (segment edge, phase block it overlaps), phantom edges excluded. Each row has the
  parent edge's keys as in `edges.tsv` and its row index, the piece span (half-open, the pieces
  tile the edge), SNPs and allele counts in the observed phase, the block orientation, the
  oriented counts and BAF, and `CN_TOTAL` / `CN_A` / `CN_B` computed as `rck_inputs.py` computes
  them for whole edges (`span_cn`, now shared by both). RCK reads it with `--block-flip
  unoriented` and chooses the A/B labelling of blocks left unoriented, the first cause in the
  demo7 diagnosis below. Documented in `simulations/README.md` and `subgraph_construct.md`.
- `simulations/check_segment_blocks.py`: checks a subgraph folder's `segment_blocks.tsv`. The
  pieces must tile each edge, and their summed counts must equal the edge's `n_snps`, `A_count` and
  `B_count`. Rebuilt demo5, demo6 (both amplicons and the union) and demo7 (union) subgraphs pass.
- `simulations/verify_subgraph.py`: scores subgraph construction against a run's `truth/`,
  covering segment and junction recall, allele calls and phase blocks; writes
  `verify_report.txt`.
- `simulations/make_scenarios.py`: writes one simulation config per benchmark scenario and
  seed: baseline, shared, chromothripsis, foldback, lowcn, highcn, lowcov, shortreads,
  phasing, subclonal and negative.
- `simulations/configs/bench/`: the generated benchmark configs.
- **bench_nested**, a minimum benchmark of `subgraph_construct.py` → RCK `rck-ecdna` on nested
  ecDNA species and haplotype-crossing junctions, also for choosing RCK's `--step-penalty`.
  Documented in `simulations/README.md` (Nested-ecDNA benchmark). The RCK runs and summaries are
  in RCK `results/bench_nested/`. The old `configs/bench/` and `subgraphs/bench/` are unchanged.
  - `simulations/make_scenarios.py --set nested`: seven scenarios from the demo7 config (3
    clones, 1 tumor sample, long-read counts, no reads; library size, read model and bin size
    unchanged, so junction reads per copy stay 6.5): `nest_cross_2to1`, `nest_samehap_2to1`,
    `nest_samehap_3to1`, `nest_cross_3sp` (two species nested in the first),
    `nest_cross_1to1` (0.55 / 0.45), and the controls `ctrl_separate` (no shared base, 1:1)
    and `ctrl_dup` (one species with duplications and fold-backs).
    - Each scenario has its own block of candidate seeds (`NESTED_SEEDS`, 101–110 to 701–710),
      because the walks depend only on the seed: with shared seeds, every nested scenario would
      have the same geometry.
    - The bulk copy ratio of two species equals their `ecdna_proportions` ratio whatever the
      clone weights: ψ<sub>s,k</sub> = scale × share<sub>s</sub> × w<sub>k</sub>.
  - `simulations/bench_nested.py`:
    - simulates a scenario's seeds in order and checks each from `truth/`: nested species ≥ 80%
      inside the outer one, crossings, one haplotype, no shared base or a duplicated segment
      as the scenario intends, bulk ratio within 10% of the target, and ≥ 20 reads per ecDNA
      junction;
    - rejects a seed that misses and tries the next, at most 5 per accepted seed, until 2
      pass, and records every seed in `configs/bench_nested/seeds.tsv`;
    - builds a union subgraph per accepted seed with the demo8 flags and runs
      `check_segment_blocks.py` and `verify_subgraph.py`;
    - writes `subgraph_check.json` and `subgraphs/bench_nested/subgraph_checks.tsv` with the
      segments and junctions recovered, phase blocks oriented right, wrong or not at all, and
      the junction reads per copy `rck_inputs.py` would have fitted next to the 6.5 used. On
      demo7 this gives the 4.55 recorded below.
    - Every step is skipped when its outputs exist. `subgraph_check.json` is written to a
      temporary file and renamed, and the report skips a file it cannot read. Concurrent tasks
      had read one another's half-written files.
  - `simulations/bench_nested.sbatch`: one Slurm array task per scenario, without Gurobi. It
    logs the driver's exit code, with unbuffered output.
  - Run on ionic (Slurm jobs 31981877 and 31981888). All 7 scenarios have 2 accepted seeds (14
    simulations), after 8 rejections recorded in `configs/bench_nested/seeds.tsv`:
    - `nest_cross_2to1_s102`: no crossing junction;
    - `nest_samehap_3to1_s302` and `s303`: nested species 74% and 61% inside the outer one;
    - `nest_cross_3sp_s401`, `s403`, `s404` and `s405`: a junction of the 0.2 species with
      16–18 reads. The 0.2 share at 30 copies per positive cell is borderline for the 20-read
      check.
  - Subgraph stage (`subgraphs/bench_nested/subgraph_checks.tsv`):
    - 12 of the 14 subgraphs cover every true segment and include every true junction.
    - `check_segment_blocks.py` passes on all 14.
    - No ecDNA phase block is oriented wrongly. Blocks left unoriented: 2 in
      `nest_cross_3sp_s406`, `ctrl_dup_s701` and `ctrl_dup_s702`.
    - Junction reads per copy that `rck_inputs.py` would fit: 2.6–5.9, against the 6.5 used.
    - **Subgraph-stage failures:** in `ctrl_separate_s601` and `s602`, the union subgraph
      includes all of `ecdna2`'s junctions but drops 3 of its 8 segments (s601: chr1
      210.98–212.42 Mb, 1.4 Mb, 0% covered).
      Fixed by `--max-extend` (see Fixed); the committed subgraphs predate it.
    - `verify_subgraph.py` also flags one ecDNA junction labelled `mixed` where the truth is
      pure, in `nest_cross_3sp_s402` and in `ctrl_dup_s702`.
  - **bench_nested with inherited haplotype labels** (`hap_labels: inherit`, `p_cross` 0.5; see
    Changed), built with `BENCH_NESTED_ROOT=/n/fs/scratch/$USER/bench_nested_v2` on spin (7
    scenarios in parallel, about 4 minutes in all). It is not committed: the tracked configs,
    `seeds.tsv` and subgraphs are still those of the first benchmark.
    - 14 accepted seeds out of 24 tried:
      - the same as before for `nest_samehap_2to1` (201, 202) and `nest_samehap_3to1` (301, 304),
        whose labels do not change at `p_cross` 0;
      - new for the others:
        - `nest_cross_2to1` 103, 104;
        - `nest_cross_3sp` 402, 403;
        - `nest_cross_1to1` 502, 505;
        - `ctrl_separate` 601, 603;
        - `ctrl_dup` 702, 703.
    - Rejections:
      - 6 seeds with no crossing: 101, 102, 501, 504, 602 and 701;
      - the 3 nesting or read-count rejections of before: 302, 303 and 401, plus 503 nested 72%.
    - No truth junction has several phasings and no fold-back crosses haplotypes, in any of the
      24 runs.
    - Every subgraph covers all true segments and includes all true junctions.
      `check_segment_blocks.py` passes, and no junction label and no oriented phase block is
      wrong.
    - `verify_subgraph.py` still reports 34 wrong segment calls, in 6 runs of the cross scenarios. They are
      limits of the check, not of the subgraph:
      - 33 lie in sequence shared by a nested species on one haplotype and an outer one on the
        other, scored against the nested species' haplotype alone (`nest_cross_2to1_s104`:
        BAF 0.66 for `ecdna2` on B inside `ecdna1` on A);
      - one lies in a phase block left unoriented by tied votes (`nest_cross_3sp_s402`
        chr7:133, 4 / 4).
      - The first benchmark showed none because its species were nearly all `mixed`, which the
        check skips.
    - RCK results of this new benchmark (ionic, Slurm 32000320; tables and `comparison.md` in
      `/n/fs/scratch/$USER/bench_nested_v2/rck_results/`, next to the committed RCK
      `results/bench_nested/` tables of the first benchmark, which are unchanged; see RCK
      `results/bench_nested/README.md`):
      - `ctrl_dup_s702`, one of the two cases with a simulator artifact, is fixed: composite
        0.744 → 0.997.
      - `nest_cross_3sp_s402`, the other, has clean junction labels. It is still merged at
        `--step-penalty` ≤ 0.1, and recovered at ≥ 0.2 (0.978).
      - `ctrl_separate_s601` is fixed by `--max-extend`: 0.759 → 0.982.
      - **Subgraph-stage scale error:** `rck_inputs.py` fits ploidy ≈ 6 for `nest_cross_3sp_s403`
        (purity 0.57, depth per copy 6.51; the others are about 13.8, and truth purity is 0.80).
        The scores are 0.114 against 0.122 for ploidy 2. Segment copy numbers come out about 2×
        the truth. The first benchmark's `nest_cross_1to1_s501`, `s502` and `nest_cross_3sp_s406`
        had the same error (ploidy ≈ 4, depth per copy 7.4–7.9). That explains s501's failure
        and the slow s406 and s502 runs. Rebuilt with `--rck-ploidy 2`, s403's copy numbers match
        the truth (0.93×), but RCK still fails on it (0.545; see RCK `results/bench_nested/README.md`,
        Follow-up checks). The ploidy fit needs a better tie-break: the scores were 0.114 against
        0.122, and s502's correct fit won by 0.002.
  - Simulation outputs (`runs/bench_nested/`, about 70 MB per seed) do not fit the 5 GB home
    quota. The first array filled it, and every task was killed while writing. On ionic,
    `runs/bench_nested` is a symlink to `/n/fs/scratch/$USER/bench_nested/sim_runs`. It is
    git-ignored like every run, and scratch is not backed up.
- `simulations/tests/test_hap_labels.py`: inherited haplotype labels keep one haplotype per
  segment and one phasing per junction, never cross at a fold-back, switch only between source
  intervals, and draw what `per_step` labels draw; `per_step` labels break both for some seed.
- `simulations/tests/test_verify_subgraph.py`: `PHASINGS` and `B_SHARE` from `rck.acnt.tsv` and
  the clone shares, the fallback to `PHASING`, and a `mixed` label scored correct on AA + BB and
  AA + BA junctions.
- `simulations/tests/test_subgraph_construct.py` (stdlib `unittest`, `python -m unittest
  tests/test_subgraph_construct.py` from `simulations/`): `trim_graph` on a synthetic chromosome
  with a 1.6 Mb amplified stretch between two junction ends. The whole stretch is included and the
  background on either side is not; `--max-extend 0` gives the old ±25 kb regions; a 400 kb cap
  stops each end after one segment and reports `CAP`.
- `simulations/analyze_ecsim.py`: summary of a simulator run's observations.
- `simulations/plot_rck_solution.py`: plots an RCK solution.
- `simulations/fix_scnt.py`: converts RCK `.scnt` coordinates.
- Git submodules `third_party/ecSimulator`, used for the AA-format truth, and
  `third_party/cnplot`.
- Simulated runs kept as validation fixtures, with observations, truth, RCK inputs and plots:
  - `simulations/runs/demo3_clone1_ecdna`: one clone, one ecDNA;
  - `simulations/runs/demo4_clone3_ecdna`: three clones, two ecDNA, two tumor samples;
  - `simulations/runs/demo5_cycle1_ecdna`: one tumor clone and one simple ecDNA cycle, about
    2 Mb on chr17 with one inversion and 20 copies per tumor cell, with a single tumor sample;
  - `simulations/runs/demo6_cycle2_ecdna`: the demo5 settings with two ecDNA cycles that share
    no reference interval. `ecdna1` is about 2 Mb on chr17 (3.906–5.786 Mb and
    61.941–62.060 Mb) and `ecdna2` about 2 Mb on chr15 (50.227–52.099 Mb and
    52.659–52.786 Mb). Each is a 4-segment circle with one inversion and 3 junctions, at 10
    copies per tumor cell (8.0 per cell in the bulk sample). The background events are
    demo5's, because the seed is the same. Plots are in `plots/`, including one
    `ecdna_structures.pdf` page per species. `simulation.yaml` is the config the run was
    made with.
  - `simulations/runs/demo7_nestedcycles_ecdna`: two nested ecDNA species on chr4 with more
    complex rearrangements, two tumor clones and one tumor sample. `simulation.yaml` is the
    config the run was made with.
    - `ecdna1` is 2,999,000 bp: 171.136–172.402 Mb and 185.494–187.227 Mb, 8 segments
      reordered by three translocations, and 5 junctions, 4 of them haplotype-crossing.
    - `ecdna2` is 1,540,000 bp: 171.429–172.388 Mb and 185.804–186.344 Mb, both inside
      `ecdna1`'s intervals. It has 8 segments and 9 steps, from two inversions and a tandem
      duplication of its first 41 kb segment, and 5 junctions on one haplotype.
    - The two species share reference sequence but no junction. Their 10 junctions carry 47–121
      reads.
    - Copies per ecDNA-positive cell: `ecdna1` 26 in clone1 and 13 in clone2, `ecdna2` 14 and
      7. Bulk copies per cell in tumor1: 16.90 and 9.10. The tumor is 20% normal, 50% clone1
      and 30% clone2.
    - Plots are in `plots/`. `ecdna_structures.pdf` has one page per species and shows the
      copy number stacking where the species overlap.
  - `simulations/runs/demo8_nestedcycles_ecdna`: demo7's two nested species on one
    haplotype, with no haplotype-crossing junction, at 3:1 copies. `simulation.yaml` is the
    config the run was made with.
    - Same seed and settings as demo7 except three (see Changed), so the intervals, segments,
      junction coordinates, rearrangements and background events are demo7's. Only the
      haplotype labels and the copy numbers differ.
    - Both species are entirely on haplotype B: all 10 ecDNA junctions are BB, and the junction
      reads are 100% B. In demo7, by contrast, `ecdna1` had 4 crossing junctions and the
      species sat on different haplotypes where they overlap.
    - Copies per ecDNA-positive cell: `ecdna1` 30 in clone1 and 15 in clone2, `ecdna2` 10 and
      5. Bulk copies per cell in tumor1: 19.50 and 6.50, exactly 3:1. Junction reads are
      121–134 on `ecdna1` and 40–43 on `ecdna2`.
    - This is the case demo7 did not test: correctly phased allele data cannot separate the
      species, so RCK must tell them apart from copy-number differences and long reads alone.
    - Plots are in `plots/`.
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
  - `simulations/runs/demo6_cycle2_ecdna/subgraph/`: one RCK-ready subgraph per demo6 ecDNA.
    Discovery ranks the chr17 cycle first (`amplicon_0`, strongest junction 67 reads) and the
    chr15 cycle second (`amplicon_1`, 62 reads). Ranks 2 and 3 are background components
    with at most 8 reads and are not built. Each subgraph covers all 4 of its cycle's true
    segments and holds its 3 true junctions, with 2 imputed edges in `amplicon_0` and 5 in
    `amplicon_1`. `amplicon_1` also spans the unamplified 52.099–52.656 Mb gap between the
    two chr15 intervals, 2.56 Mb in total. Built with `--amplicons 0 1 --observed-seeds-only
    --strong-sv-support 20 --jump-sv-support 20 --rck-junction-reads-per-copy 6.5
    --truth-segments truth_segments.bed`. Junction reads per copy is set by hand for the same
    reason as demo5: demo5's `estimate_junction_theta.py` gives 6.50 from the simulator and
    6.66 / 8.17 from the two cycles' junctions. Depth per copy is fitted at 13.81 (purity
    0.80, ploidy about 2). `truth_segments.bed` lists both cycles' segments, so each
    `truth_coverage.tsv` shows its own 4 segments at 100% and the other cycle's at 0%.
  - `simulations/runs/demo6_cycle2_ecdna/subgraph_union/union/`: one subgraph over every
    candidate amplicon of demo6. It tests whether RCK ecDNA separates the two cycles without
    being told that they are two. Built with `--union` and the same settings as `subgraph/`
    (`--observed-seeds-only --strong-sv-support 20 --jump-sv-support 20
    --rck-junction-reads-per-copy 6.5 --truth-segments ../subgraph/truth_segments.bed`).
    `--union` starts from every chromosome of every discovered component (chr5, chr7, chr8,
    chr15, chr16, chr17). The trimming keeps only chr15 and chr17, because the background
    junctions carry at most 8 reads. The result is 32 nodes and 42 edges (6 true junctions,
    7 imputed), 4.57 Mb, with all 8 true segments at 100% coverage. Its edges, weights and
    copy numbers are identical to `amplicon_0` and `amplicon_1` combined. Only the chr17
    imputed node numbers differ, and `scale.json` and `paths.tsv` cover both regions. The
    separate per-amplicon subgraphs in `subgraph/` are unchanged.
  - `simulations/runs/demo7_nestedcycles_ecdna/subgraph_union/union/`: one subgraph over every
    candidate amplicon of demo7, for RCK ecDNA to separate the nested cycles.
    - Built with `--union --observed-seeds-only --strong-sv-support 20 --jump-sv-support 20
      --rck-junction-reads-per-copy 6.5 --truth-segments ../truth_segments.bed`.
    - Discovery finds two chr4 components, one per species (10 nodes each, strongest junctions
      132 and 69 reads). `--union` builds one chr4 subgraph from them: 58 nodes and 94 edges,
      with all 10 true junctions and 27 imputed edges. All 16 true segments of both species
      are 100% covered.
    - The 16.09 Mb total length is mostly one 13.09 Mb reference edge across the unamplified
      gap between the two regions (172.402–185.492 Mb, copy number 1.98).
    - Depth per copy is fitted at 14.73 (purity 0.80, tumor ploidy 1.75, after demo7's
      whole-chromosome losses).
    - Junction reads per copy is set by hand. Unlike demo5 and demo6, `rck_inputs.py` could
      fit it here (14 background extremities), but the fit gave 4.55. That puts junction copy
      numbers about 40% above the segment copy numbers. The simulator's value is 6.50, and the
      data alone give about 6.6: ecdna1's 5 junctions average about 108 reads over about 16.3
      ecDNA copies on the segments only ecdna1 covers. With 6.5, ecdna1's junctions come out
      at 14.8–18.6 copies (truth 16.9) and ecdna2's at 7.2–9.7 (truth 9.1).
    - `truth_segments.bed` lists both species' segments. They overlap because the species are
      nested.
  - `simulations/runs/demo7_nestedcycles_ecdna/subgraph_union_blocks/union/`: the demo7 union
    subgraph rebuilt with the current `subgraph_construct.py` and the same flags as
    `subgraph_union/` (`--truth-segments ../subgraph_union/truth_segments.bed`). It adds
    `segment_blocks.tsv` and the full `phase_blocks.tsv`: 17 blocks, 14 of them unoriented.
    Every other file matches `subgraph_union/union/` byte for byte, and
    `check_segment_blocks.py` passes. Built on ionic, together with
    `rck_out_union_blockflip/` (below).
  - `simulations/runs/demo8_nestedcycles_ecdna/subgraph_union/union/`: one subgraph over every
    candidate amplicon of demo8 (both nested species on haplotype B, 3:1).
    - Built with demo7's flags: `--union --observed-seeds-only --strong-sv-support 20
      --jump-sv-support 20 --rck-junction-reads-per-copy 6.5 --truth-segments
      ../truth_segments.bed`. `truth_segments.bed` is written from `truth/aa` and is identical
      to demo7's, because the geometry is the same.
    - Discovery finds two chr4 components (10 nodes each, strongest junctions 141 and 53
      reads). The union subgraph has 58 nodes and 93 edges, with all 10 true junctions and
      26 imputed edges, over 16.10 Mb. All 16 true segments are 100% covered.
    - Depth per copy is fitted at 14.70 (purity 0.80, tumor ploidy 1.75). Junction copy
      numbers average 19.51 on `ecdna1` (truth 19.50) and 6.34 on `ecdna2` (truth 6.50).
    - Unlike demo7, every ecDNA phase block is oriented. All 10 junctions are pure B, so
      chr4:171, chr4:172 and chr4:185–187 get votes, and `verify_subgraph.py` finds all 5
      oriented correctly. The 12 unoriented blocks (chr4:173–184) are in the unamplified gap.
      Segment calls are 17 correct and 0 wrong, junction labels 10 correct and 0 wrong, and
      the verdict is PASS (`subgraph_union/verify_report.txt`, `verify_segments.tsv`).
    - `segment_blocks.tsv` passes `check_segment_blocks.py`.
    - The allele summary flags `sim00011` and `sim00012` as inconsistent, but their reads are
      right. Both are haplotype-crossing ecdna1 junctions (truth phasing AB and BA, reads about
      50/50 A/B). Their 185 and 186 Mb ends lie in phase blocks chr4:185 and chr4:186. No pure
      A or B junction votes in those blocks, so they keep the arbitrary observed A/B
      orientation (`phase_status = observed`), and the flanking BAF reads A on both sides.
      Only blocks chr4:171, chr4:172 and chr4:187 are oriented.
- GRCh38 reference files used by the simulator:
  `data/COLO320/COLO320DM_0911/GRCh38_reference/hg38.sizes` and `hg38.regions.bed`.
- RCK ecDNA results:
  - `results/rck_ecdna/`: demo3, and demo4 tumor1 and tumor2;
  - `results/rck_ecdna_plan1/`: demo4 with linear ends;
  - `simulations/runs/demo5_cycle1_ecdna/rck_out/`: RCK ecDNA (`python -m rck.ecdna_run
    --subgraph-dir .../subgraph/amplicon_0 --truth-dir .../demo5_cycle1_ecdna`), solved with
    a Gurobi academic WLS license. One circular species, called ecDNA: 1,998,998 bp on
    haplotype A, the 3 true junctions and no imputed ones, 16.82 copies per cell against a
    true 16.0. Composite score 0.99: segment, haplotype and junction scores 1.0, order match,
    copy-number error 5.1%;
  - `simulations/runs/demo6_cycle2_ecdna/rck_out_union/`: RCK ecDNA on the demo6 union
    subgraph (`python -m rck.ecdna_run --subgraph-dir .../subgraph_union/union --truth-dir
    .../demo6_cycle2_ecdna --threads 4`), solved with a Gurobi academic WLS license. Given one
    graph with both cycles and no hint of how many there are, the rank-1 (and only)
    decomposition has exactly two circular species, called ecDNA, with no imputed edges and
    no low-weight leftovers. `ec1` is the chr17 cycle on haplotype A, with junctions
    `sim00010–12` and 8.62 copies per cell (truth 8.0). `ec2` is the chr15 cycle on
    haplotype B, with `sim00005–07` and 8.22 copies (truth 8.0). Each is 1,998,998 bp. Both
    match their truth species one to one, with segment, haplotype, junction (phased and
    unphased) and phasing scores 1.0, matching order and topology, and each species'
    long-read path explained. Copy-number error is 7.8% and 2.8%, composite 0.984 and 0.994;
  - `simulations/runs/demo7_nestedcycles_ecdna/rck_out_union/`: RCK ecDNA on the demo7 union
    subgraph with default settings (`python -m rck.ecdna_run --subgraph-dir
    .../subgraph_union/union --truth-dir .../demo7_nestedcycles_ecdna --threads 8`), solved
    with a Gurobi academic WLS license. The nested cycles are **not** recovered.
    - The only decomposition is called ecDNA and has three species: a 200 kb self-loop at
      17.3 copies through an imputed edge, a 7.7 Mb circle at 7.2 copies that uses all 10
      junctions and an imputed edge, and a 0.9-copy linear leftover.
    - `ecdna1` matches the 7.7 Mb circle: composite 0.43, junction recall 1.0, precision 0.45,
      haplotype Jaccard 0.25, copy-number error 58%. `ecdna2` is unmatched (composite 0).
    - The flow fit is poor (objective 39.3) and uses two imputed edges.
  - `simulations/runs/demo7_nestedcycles_ecdna/rck_out_union_totalonly/`: the same RCK run
    with allele-specific segment observations turned off (`--min-snps-allele 100000000`), so
    every segment gets a total-only observation. This is a diagnostic: it removes the swapped
    allele observations described below. Junction haplotype labels still apply.
    - Flow objective 8.8 (39.3 with alleles), with no imputed edges.
    - Rank 1 is called ecDNA and has three circular species: 7.54 Mb at 8.17 copies, 224 kb at
      1.77 and 1.63 Mb at 0.69 (`low_weight`).
    - `ecdna1` matches the 7.54 Mb species: composite 0.51, segment and haplotype Jaccard
      0.40, junction F1 0.67, copy-number error 52%. The best alternative, rank 4, scores
      0.511.
    - `ecdna2` matches the 224 kb species: composite 0.33, Jaccard 0.15, junction F1 0.33,
      copy-number error 81%. The best alternative, rank 9, scores 0.515.
    - No ranked alternative has both species in order.
  - `simulations/runs/demo7_nestedcycles_ecdna/rck_out_union_blockflip/`: RCK ecDNA with
    phase-block flips on the rebuilt subgraph (`python -m rck.ecdna_run --subgraph-dir
    .../subgraph_union_blocks/union --truth-dir .../demo7_nestedcycles_ecdna --block-flip
    unoriented --threads 4`), solved on ionic with a Gurobi academic WLS license. Both nested
    cycles are recovered.
    - `block_flips.tsv`: chr4:185 and chr4:186 are flipped. chr4:171, chr4:172 and chr4:187
      keep the subgraph's orientation. The 12 blocks of the unamplified gap (chr4:173–184) are
      `unresolved` and stay as observed.
    - Flow objective 9.13 (39.3 without flips, 8.8 total-only), with no imputed edges.
    - Rank 1 is called ecDNA and has exactly two circular species. The refit drops one
      0.39-copy leftover.
    - `ecdna1` matches `ec1` (2,998,998 bp, junctions `sim00003`, `sim00009–12`): 16.43
      copies against 16.90, a copy-number error of 2.8%, composite 0.994.
    - `ecdna2` matches `ec2` (1,539,997 bp, junctions `sim00004–08`): 9.08 copies against
      9.10, a copy-number error of 0.2%, composite 0.9996.
    - Both have segment, haplotype, junction (phased and unphased) and phasing scores of 1.0,
      with matching order and topology. The mean composite is 0.997.
  - `simulations/runs/demo8_nestedcycles_ecdna/rck_out_union/`: RCK ecDNA on the demo8 union
    subgraph with default settings (`python -m rck.ecdna_run --subgraph-dir
    .../subgraph_union/union --truth-dir .../demo8_nestedcycles_ecdna --threads 4`), solved on
    ionic with a Gurobi academic WLS license. Both nested species are on haplotype B, at 3:1.
    - Flow objective 8.72, with no imputed edges. Junction flows are 18–20 copies on
      `ecdna1` (observed 18.6–20.6, truth 19.50) and 6–7 on `ecdna2` (observed 6.2–6.6, truth
      6.50).
    - Rank 1 is called ecDNA and recovers both species as separate circles. `ec1` is 2,998,998
      bp at 18.00 copies (truth 19.50, 7.7% error), composite 0.985. `ec2` is 1,539,997 bp at
      6.15 (truth 6.50, 5.4%), composite 0.989. Segment, haplotype, junction and phasing
      scores are all 1.0, with order matched.
    - A third, `low_weight` circle (4.86 Mb, 0.79 copies) uses junctions of both species. It
      absorbs the unevenness of the integer flow and takes about 1 copy from `ec1`, hence the
      low `ec1` weight.
    - The separation is a near-tie. Rank 2 has the same residual (0), the same number of
      significant species (2) and the same refit misfit (7.374). Its species are the outer
      circle at 11.85 and a merged 4.54 Mb walk (outer + nested) at 6.15. Rank 1 wins by
      0.004, only through the edge-traversal tie-break. Ranks 3–4 merge further. At 3:1 a
      merged answer cannot use fewer species than the separate one, because the outer cycle
      still needs a circle of its own. That differs from the merge seen in demo7's total-only
      run, where the merged answer used fewer species.
    - Long reads do not help: `reads_total` is 0. The subgraph's 3 paths each lie inside one
      species, as in demo7.
    - The result does not depend on `--max-multiplicity`: a diagnostic run with 4
      (`rck_out_union_mult4/`, `--no-plots`) gives the same rank 1.
    - RCK `--step-penalty` (added after this run) keeps the same answer at λ = 0.05–0.2, now
      decided by the step penalty rather than the tie-break. The sweep is in RCK
      `results/step_sweep/`.
  - Diagnosis of the demo7 result. Two causes:
    1. **Swapped allele observations from the subgraph.** `subgraph_construct.py` orients
       phase blocks only by votes from pure-haplotype junctions at segments that are clearly
       one haplotype. Blocks chr4:185 and chr4:186 get no vote. Their `ecdna1` junctions are
       haplotype-crossing (`mixed`). Their pure-A `ecdna2` junctions (`sim00007` at
       185.804 Mb, `sim00008` at 186.344 Mb) attach to segments where `ecdna1` (B) and
       `ecdna2` (A) overlap, which read as mixed (BAF about 0.36). The blocks keep the
       arbitrary observed A/B orientation, and
       against the truth every segment observation in them (185.49–187.11 Mb, about 1.6 Mb of
       `ecdna1`) has A and B swapped. Blocks chr4:171, chr4:172 and chr4:187 agree with the
       truth. RCK takes allele observations and junction labels as truly phased, so the
       swapped segments contradict the junction labels. The flow absorbs the conflict with
       wrong haplotype assignments (e.g. 171.98–172.39 Mb, observed A 25.6 / B 0.9, gets 16
       ecDNA copies on B) and imputed edges. The total-only diagnostic run
       (`rck_out_union_totalonly/`, above) fits much better (objective 8.8, no imputed
       edges). Its junction flows are close to the truth: 16–17 copies on `ecdna1`'s junctions
       (truth 16.9) and 8–10 on `ecdna2`'s (truth 9.1).
    2. **Nested cycles merge into one walk.** Even with that better flow, the
       minimum-species decomposition returns one 7.54 Mb circle at 8 copies. It traverses
       every `ecdna1` junction twice and every `ecdna2` junction once, i.e. both cycles merged
       into a single walk, plus small leftovers (composites 0.51 and 0.33). Because the
       species share reference segments, a merged walk reproduces the flow with fewer species
       and wins on `--species-penalty`. The long reads cannot break the tie: the subgraph has
       only 3 multi-junction paths, each inside one species, and the merged walk contains
       all of them.
    Both point to improvements: orienting unvoted phase blocks (e.g. from crossing-junction
    reads or BAF continuity), and penalizing walks that repeat a cycle, or using copy-number
    differences, so that nested species are kept apart.

    Outcome. Cause 1 is fixed by `segment_blocks.tsv` together with RCK's `--block-flip
    unoriented`, which lets the flow orient the unvoted blocks from the junction haplotype
    labels (`rck_out_union_blockflip/`, above). On demo7 that also removes cause 2. The species
    share 9 reference segments but, correctly phased, only one segment haplotype (`ecdna1` on
    B, `ecdna2` on A where they overlap). A merged walk then cannot reproduce the
    haplotype-specific flow, and the decomposition returns the two cycles. The merge seen in
    `rck_out_union_totalonly/` came from having no allele data. A repeat penalty may still be
    needed for nested species on the same haplotype, which demo7 does not test.

### Removed

- `simulations/runs/demo3_clone1_ecdna` and `simulations/runs/demo4_clone3_ecdna`, the first two
  validation fixtures, and their exceptions in `.gitignore` and `simulations/.gitignore`. Nothing
  in the pipeline reads them. RCK's tests and `results/bench_nested/` regression cases use RCK's own
  copies (`tests/ecdna/data/demo3_truth`, `amplicon_0`, `demo4`, `demo4_truth`).
  `simulations/plot_rck_solution.py` still defaults to `runs/demo3_clone1_ecdna`, and the
  "Results on `demo3_clone1_ecdna`" section of `subgraph_construct.md` describes the removed run.

### Changed

- **Environments and run outputs now live in project space, `/n/fs/yubi-iw`** (2026-11-04; home is
  a 5 GB quota and scratch purges after two weeks): `simulations/bench_nested.sbatch` uses
  `/n/fs/yubi-iw/conda/envs/gurobi-env`, and the README's `runs/bench_nested` link example points
  at `/n/fs/yubi-iw/runs/bench_nested/sim_runs`. The tracked subgraph-construction logs and
  `check_segment_blocks.txt` keep the scratch paths they were written with.
  - Outside the repository: the untracked `simulations/runs/bench_nested` link points at
    `/n/fs/yubi-iw/runs/bench_nested_v2/grow/runs`, whose per-seed links (24) were repointed
    from scratch to `/n/fs/yubi-iw/runs/` as well. The old `~/.conda/envs/gurobi-env` is removed.
  - Checked with `/n/fs/yubi-iw/conda/envs/gurobi-env/bin/python`:
    `simulations/tests/test_truth_mixture.py` (7 tests) passes, and `bench_nested.sbatch`
    resolves `python` and `make_scenarios` (dry check, not submitted).

- **ecDNA haplotype labels** (`src/structures.py`, new `l2_structures.hap_labels`): with
  `inherit`, the default in `simulation.yaml`, each source interval of a species gets one
  haplotype, switched between consecutive intervals with probability `p_cross`, and every step
  takes the haplotype of the original segment it copies (`inherit_haplotypes`).
  - Why: `per_step` labels (`label_haplotypes`, the only mode before) drew a haplotype for every
    step of the rearranged walk, so a duplicated or folded copy was labelled independently of
    its source.
    - One junction could then carry several phasings (AA on one copy, BB or BA on another), and a
      fold-back could join the two haplotypes (AB).
    - In a cell a junction forms once, and a duplication, inversion or fold-back copies it with
      its SNPs. A fold-back joins a sequence to its own inverted copy, from one haplotype. Both
      patterns would need one breakpoint to arise twice, independently, on both homologs.
    - The first bench_nested shows them in 3 of its 22 seeds:
      - `ctrl_dup_s702` `sim00014`, AA + BB;
      - `nest_cross_3sp_s402` `sim00008`, AA + BA, and fold-back `sim00009`, AB;
      - the rejected `s403`, two AB + BB junctions and an AB fold-back.
    - Over the 70 candidate seeds of the nested scenarios, `per_step` labels give 14 such
      junctions and 8 crossing fold-backs. `ctrl_dup` alone has 7 of the junctions.
    - These caused two of the RCK failures:
      - in s702 and s402, the junction's reads are about 50/50, so it is labelled `mixed`, and
        RCK allows one labelling per junction, AB or BA;
      - RCK also, rightly, never lets a fold-back cross haplotypes.
  - Both modes make the same random draws, so a seed gives the same walks, and only the
    haplotypes differ. Checked on all 70 candidate seeds (`tests/test_hap_labels.py` checks the
    draws).
  - A config without the key reads as `per_step`, so every committed run, including demo3–demo8
    and the first bench_nested, still reproduces.
  - Crossings now come from the switches between intervals and from rearrangements that join
    pieces of different haplotypes. A junction between reference neighbours never crosses.
  - Documented in `simulations/README.md` (S3).
- bench_nested scenarios (`make_scenarios.py`): every scenario sets `hap_labels: inherit` and
  `p_cross` 0.5 (the same-haplotype ones keep 0).
  - With inherited labels the haplotype switches only between source intervals, about once per
    species.
  - Over each scenario's 10 candidate seeds, 2–6 species crossed at 0.2 and 6–12 at 0.5. At 0.2
    most cross scenarios would run out of seeds.
  - The committed configs keep their `per_step` labels.
- `bench_nested.py`:
  - `BENCH_NESTED_ROOT` puts `configs/`, `runs/` and `subgraphs/` under another folder, so a new
    benchmark is built without touching the tracked ones;
  - the crossing check counts every phasing of a junction (`PHASINGS`, below).
- `simulations/subgraph_construct.py`: `phase_blocks.tsv` lists every phase block touched by a
  segment edge or junction-end flank of the trimmed subgraph, not only the voted ones. Blocks
  without votes have votes 0 / 0 and orientation 0. New columns `n_snps` (SNPs of the block
  inside the subgraph's spans) and `status` (`voted` / `no_votes`) follow the existing ones, and
  the voted rows are unchanged. Blocks are sorted numerically within a chromosome. Rebuilding
  demo5, demo6 and demo7 with their recorded flags gives byte-identical `edges.tsv`, `nodes.tsv`,
  `scale.json`, `cn_profile.tsv`, `paths.tsv`, `summary.txt` and `truth_coverage.tsv`. The
  committed subgraphs under `simulations/runs/` were not regenerated. On demo7 the new rows show
  14 unoriented blocks: chr4:173–184 in the unamplified gap, and chr4:185 and chr4:186.
- `simulations/subgraph_construct.py` moved from the repository root into `simulations/`.
- `simulations/simulation.yaml` defaults, now the settings of the demo7 run (two tumor clones,
  a 3 Mb ecDNA and a second ecDNA nested inside it). Each run from demo6 on keeps the exact
  config it was made with as `runs/<run>/simulation.yaml`. Changes relative to `main`, by
  run:
  - demo5 (one tumor clone, one simple cycle):
    - `random_seed` 42 → 5;
    - `num_clones` 4 → 2;
    - `focal_gain` and `focal_loss` `[6, 4, 4]` → `[2, 2, 2]`;
    - `num_species` 2 → 1;
    - `same_chromosome` false → true;
    - `num_breakpoints` `"auto"` → 2;
    - `sv_probs` del 0.6 → 0, dup 0.5 → 0, inv 0.4 → 1.0, trans 0.4 → 0, fback 0.05 → 0,
      so the ecDNA gets exactly one inversion. Setting every `sv_probs` to 0 makes
      `structures.rearrange` loop forever, so one class must stay positive.
  - demo6 (two unnested simple cycles), from demo5:
    - `num_species` 1 → 2;
    - `allow_interval_reuse` true → false, so a later species cannot use any bin of an
      earlier one and the two cycles share no segment or junction.
  - demo7 (two nested cycles, more complex), from demo6:
    - `random_seed` 5 → 7;
    - `num_clones` 2 → 3, so there are two tumor clones;
    - `target_size` 2 Mb → 3 Mb;
    - `allow_interval_reuse` false → true;
    - new `nest_species: true` and `nest_size_fraction: 0.5`;
    - `num_breakpoints` 2 → 6;
    - `min_segment_size` 1 kb → 20 kb, so every segment spans at least two of the
      subgraph's 10 kb depth bins;
    - `p_cross` 0.1 → 0.2;
    - `sv_probs` del 0 → 0.2, dup 0 → 0.3, inv 1.0 → 0.5, trans 0 → 0.3 (fback stays 0);
    - `ecdna_proportions` null → `[0.65, 0.35]`;
    - `num_ecdna_units` 20 → 30;
    - `ecdna_clone_weights` null → `[1.0, 0.5]`.
  - demo8 (two nested cycles on one haplotype), from demo7:
    - `l2_structures.p_cross` 0.2 → 0, so there are no haplotype-crossing ecDNA junctions;
    - new `nest_same_haplotype: true`, so the nested species starts on the first species'
      haplotype;
    - `ecdna_proportions` `[0.65, 0.35]` → `[3, 1]`, renormalised to 0.75 / 0.25.

  The demo4 settings in between (`wgd` on the trunk, clone `p_cross` 0.4, four intervals, two
  tumor samples, `ecdna_clone_weights` `[1.0, 0.3, 0.0]`) are recorded in demo4's commit.
- `simulations/src/structures.py`: new `l2_structures` options `nest_species` and
  `nest_size_fraction`. With `nest_species`, every species after the first draws its
  intervals inside the first species' intervals (`select_nested_intervals`), at
  `nest_size_fraction` × `target_size`. Its reference sequence is then a subset of the first
  species', as in Decoil's nested ecDNA. Its breakpoints and rearrangements are drawn
  independently. The options are read with `.get` and default to off, so older configs run
  unchanged: the demo6 config reproduces demo6's truth, observations and depth exactly.
  Documented in `simulations/README.md` (S3).
- `simulations/src/structures.py`: new `l2_structures` option `nest_same_haplotype`. A
  nested species then starts on the first species' starting haplotype; with `p_cross: 0` both
  species lie on one haplotype. The starting haplotype is still drawn from the random stream
  and then overridden, so every later draw is unchanged. The option is read with `.get` and
  defaults to off: the demo7 config reproduces demo7's walks, phasing, adjacencies, paths and
  depth exactly. Documented in `simulations/README.md` (S3).
- `simulations/src/writers.py`: RCK truth files use RCK's 1-based, inclusive coordinates.
  `rck.acnt.tsv` adjacency coordinates are now shifted by 1, matching the `rck.scnt.tsv`
  segments (`start + 1`, `end`), so a `+` end equals the end of the segment it closes and a
  `-` end the start of the segment it opens. The convention is documented in the code and in
  `simulations/README.md`.
- `.gitignore` and `simulations/.gitignore`:
  - simulator runs stay ignored, except the demo3, demo4, demo5, demo6, demo7 and demo8 fixtures;
  - the GRCh38 reference files are tracked.
- `simulations/README.md`: documents the kept demo run and the RCK coordinate convention.
- `simulations/make_scenarios.py`: `--set bench|nested` (default `bench`, whose configs are
  byte-identical to before). `--base`, `--out` and `--seeds` default to the set's own.
- `simulations/.gitignore`: `logs/` (Slurm logs).

- **bench_nested_v2 replaces the first benchmark** (2026-10-29). `configs/bench_nested/` (with
  `seeds.tsv`) and `subgraphs/bench_nested/` are now exactly the v2 ones from
  `/n/fs/scratch/$USER/bench_nested_v2/`. The first benchmark's configs `nest_cross_3sp_s404`–`s406`
  and subgraphs `ctrl_dup_s701`, `ctrl_separate_s602`, `nest_cross_1to1_s501`,
  `nest_cross_2to1_s101` and `nest_cross_3sp_s406` are removed (they remain in history). The RCK
  tables and the v1 / v2 comparison are in RCK `results/bench_nested/`.
  - `git gc` packed 380 MB of loose objects (mostly the removed demo3/demo4 fixtures) into a
    212 MB pack; history is unchanged.

### Fixed

- `simulations/verify_subgraph.py`: junctions the truth walk traverses with several phasings.
  - `load_truth_junctions` adds `PHASINGS`, every phasing with copies in some clone, from
    `truth/rck/rck.acnt.tsv`, and `B_SHARE`, the expected B share of the junction's phased reads,
    weighted by the tumor clone shares in `truth/proportions.tsv`. A crossing copy reports either
    end's haplotype, as the simulator draws them.
  - Without `rck.acnt.tsv`, `PHASING` is used alone, as before.
  - The junction read label is scored against the label `B_SHARE` predicts (`read_label`, new
    `--junction-purity`, default 0.8), not against `PHASING`. `PHASING` keeps only the most
    common phasing, broken by dictionary order on a tie.
  - The report lists every junction with several phasings.
  - On the first bench_nested, the two `mixed` junctions flagged wrong are now correct:
    `ctrl_dup_s702` `sim00014` (AA + BB, reads 183 / 188) and `nest_cross_3sp_s402` `sim00008`
    (AA + BA, 135 / 47, against 133 / 44 expected). No other label changes.
  - `species_haplotype` reads `PHASINGS`.
  - Tests: `simulations/tests/test_verify_subgraph.py`.
- `simulations/subgraph_construct.py` dropped amplified segments that lay more than about 1 Mb
  from every junction end, so a whole ecDNA species could be truncated while all its junctions
  were kept (bench_nested `ctrl_separate_s601` and `s602`, the two bench subgraph failures).
  - Cause: candidate regions were only ±`--local-buffer` (25 kb) around each seed, merged across
    gaps ≤ `--max-merge-gap` (1 Mb). In s602, `ecdna2`'s chr7 junction ends at 55.536, 56.620,
    56.656, 56.906 and 57.975 Mb left gaps of 1.034 Mb (55.561–56.595) and 1.019 Mb
    (56.931–57.950), and 4 of its 8 segments were lost. In s601 a 1.387 Mb gap on chr1
    (211.003–212.390) lost 3 segments. The 129.4 Mb part of s602's `ecdna2` was kept.
  - Depth seeds did not fill the gaps. `--seed-cn-mult` multiplies the median node depth, and the
    nodes sit at breakpoints, mostly inside the amplicons: the median is 129 (s602) and 176 (s601)
    against a chr7 background of 27. No node in either graph is a depth seed. This is unchanged
    and documented in `subgraph_construct.md` (step 10).
  - Fix: each structural seed's interval now grows along the contiguous run of reference edges
    whose depth is above the chromosome's amplification threshold (`--mad-mult` / `--cn-mult`, as
    for segments), to the run's ends plus `--local-buffer`, at most `--max-extend` bp on each side
    (new option, default 5,000,000; 0 gives the old regions). Merging and the structural-seed
    filter follow, unchanged. `summary.txt` gains an `Extended along amplified runs` block listing
    every run growth added sequence on, with `CAP` when no final region covers it whole, and the
    log an `[extend]` line per run. `build_full_graph` now also returns the per-chromosome
    threshold, and `trim_graph` returns the runs.
  - Rebuilt on ionic with the recorded flags, in scratch (the committed subgraphs are unchanged):
    - `ctrl_separate_s601`: segments 13/16 → 16/16, junctions 11/11, 39.31 Mb (37.87 before;
      the 33.31 Mb outside any ecDNA is unchanged, a reference edge across the unamplified
      chr5 42.8–76.1 Mb gap), 70 nodes and 109 edges (66 and 99). `verify_subgraph.py` PASS,
      `check_segment_blocks.py` passes.
    - `ctrl_separate_s602`: segments 12/16 → 16/16, junctions 10/10, 6.05 Mb (3.87), 0.05 Mb
      outside any ecDNA (0.02), 84 nodes and 141 edges (76 and 122). `verify_subgraph.py` PASS,
      `check_segment_blocks.py` passes.
    - The other 12 bench_nested subgraphs and demo5, demo6 (both amplicons and the union), demo7
      and demo8 union: `edges.tsv`, `nodes.tsv`, `phase_blocks.tsv`, `segment_blocks.tsv`,
      `scale.json`, `cn_profile.tsv`, `paths.tsv` and `truth_coverage.tsv` are byte-identical. In
      14 of these 18 folders `summary.txt` differs: candidate-region bounds move by a few kb, or
      two regions merge over a stretch whose nodes and edges were already kept, and growth is
      listed.
    - No region hit the cap. `--max-extend 0` reproduces every committed `edges.tsv` and
      `nodes.tsv`.
- `simulations/src/writers.py`: ecSimulator is now looked up in the repository's own
  `third_party/` folder (`parents[2]`). It was previously looked up one directory above the
  repository (`parents[3]`). Without the fix, `truth/aa/` was left empty, and
  `verify_subgraph.py` and the RCK evaluation could not read the truth.

- `simulations/rck_inputs.py`: long-read paths are clipped to the subgraph's resolution
  (`clip_path`). The simulator cuts paths at its own segment boundaries, and `subgraph_paths` dropped
  a path unless every boundary, read ends included, was a subgraph node. Under inherited haplotype
  labels the per-step labels' haplotype switches between adjacent bases are plain reference
  continuations with no node, so `paths.tsv` came out empty for bench_nested_v2 `ctrl_dup_s702`
  and `s703`, and most paths were dropped in every other case. Joins that are reference
  continuations without a node now merge into one traversal; every remaining join must be between
  subgraph nodes, and read ends need not be nodes (RCK compares paths junction by junction). NSTEP
  follows the clipped path. On v2: 0–10 → 6–23 paths per case, and 0–2 → 0–3 spanning ≥ 2 junctions
  (the ones RCK uses). Tests: `simulations/tests/test_rck_inputs.py`. The committed subgraphs
  predate the fix; s702, s703 and s301 are rebuilt in
  `/n/fs/scratch/$USER/bench_nested_v2/subgraphs_paths/` (graphs byte-identical, only
  `paths.tsv` changes). RCK runs on the rebuilt s703 and s301 (RCK `results/bench_nested/diag/rck_noise/`)
  are unchanged at `--path-weight` 0.5 and 2 and `--path-fraction 0.9`: their few multi-junction
  paths (3 and 5 reads) are already explained by the wrong rank-1 answers. RCK Slurm array 32025976
  (the step 2 diagnostic) was still running when this was committed: 5 of its 22 tasks, s403 and s505
  runs on the unchanged subgraphs. See RCK `results/bench_nested/NEXT_STEPS.md`, "Check first".
- `simulations/verify_subgraph.py`: segment calls are scored against the summed true A/B copies of
  every species covering the segment (`truth/rck/rck.scnt.tsv`, clone-weighted; the species labels
  without it), not the nested species' label alone. Truth B shares within 0.05 of the cutoff are
  `borderline` and not scored, and A and B count as the same call on unoriented phase blocks. New
  `--hap-baf-cutoff` (0.25). On v2: 34 → 0 wrong segment calls (the committed `verify_report.txt`
  and `subgraph_checks.tsv` still hold the old counts). `bench_nested.py` records
  `seg_calls_borderline`.
- Note (2026-10-31, no code change here): RCK `results/bench_nested/NEXT_STEPS.md`, "Assessment
  (2026-10-31)", recommends three changes for this repository; none is made yet.
  - ~~Ploidy class from the paired normal in `rck_inputs.py`~~: withdrawn the same day. Depth per
    copy × cell ploidy is the same for every ploidy class, so a matched normal cannot choose the
    class; the rule only encodes "prefer ploidy 2". The bench uses an explicit `--rck-ploidy 2`
    instead (below).
  - **Rebuild the 14 bench subgraphs** with the `clip_path` fix, then rerun RCK (done on scratch;
    below).
  - **A σ = 0 control** of s301, s703, s505 and s502 (the same seeds, simulator depth bias off,
    under `BENCH_NESTED_ROOT=/n/fs/scratch/$USER/bench_nested_sigma0`). More seeds for
    nest_samehap_3to1, nest_cross_1to1 and ctrl_dup, and a `nest_samehap_6to1` scenario.
- `simulations/bench_nested.py`, opt-in; defaults unchanged:
  - `BENCH_NESTED_RCK_PLOIDY=N` adds `--rck-ploidy N` to the subgraph flags (unset: the class is
    fitted, as before);
  - a `rebuild [RUN ...]` command builds and checks the subgraphs of the accepted seeds from their
    existing simulations, without re-simulating or re-checking seeds.

  Used 2026-10-31 to rebuild the 14 bench subgraphs with the `clip_path` fix and ploidy class 2, into
  `/n/fs/scratch/$USER/bench_nested_v2/rebuild/subgraphs/`:
  - graphs byte-identical to the tracked ones, and 6–23 paths per case (0–10 before);
  - `nest_cross_3sp_s403` gets segment copy numbers at ploidy 2 (auto fit: 6).

  The tracked subgraphs are unchanged until the RCK reruns (RCK Slurm 32041913) are reviewed.

  **Adopted 2026-11-01:**
  - `subgraphs/bench_nested/` is now the rebuild, a copy of
    `/n/fs/scratch/$USER/bench_nested_v2/rebuild/subgraphs/`.
  - Against the v2 subgraphs:
    - `paths.tsv` changes in all 14 cases;
    - `nest_cross_3sp_s403`'s `edges.tsv`, `segment_blocks.tsv` and `cn_profile.tsv` (copy
      numbers) change, from class 6 to class 2;
    - `scale.json`, the logs and the check reports change in all 14 cases;
    - `discovered_amplicons.json` changes in 3 cases, only in key order.
  - `subgraph_checks.tsv` gains `seg_calls_borderline`. Its verdicts are all PASS: 6 were
    CHECK, from the old segment-call scoring (see `verify_subgraph.py` above).
  - RCK on these subgraphs: rank 1 at λ = 0.2 is unchanged in 21 of 22 cases, and s403 goes from
    0.592 to 0.545 at the right scale (RCK `results/bench_nested/README.md`, "Re-baseline
    (2026-10-31)").
  - Reproduce with `BENCH_NESTED_RCK_PLOIDY=2 python bench_nested.py rebuild`.
- bench_nested step d, prepared (2026-11-01; RCK `results/bench_nested/NEXT_STEPS.md`,
  "Step d, prepared"):
  - Simulated and built on scratch the same day (Slurm 32049944, in
    `/n/fs/scratch/$USER/bench_nested_v2/grow/`): 6 accepted seeds each for nest_samehap_3to1,
    nest_cross_1to1, ctrl_dup and nest_samehap_6to1 (18 new runs, all `verify_verdict` PASS,
    no subgraph-stage failure). Nothing here is updated until RCK (Slurm 32050408) is in and
    reviewed.
  - `make_scenarios.py`: a new scenario, `nest_samehap_6to1`.
    - It has a light true nested species: 6:1 on one haplotype, with `num_ecdna_units` 60
      (demo7: 30), so that the light species keeps about 5–9 copies and its junctions keep ≥ 20
      reads.
    - It comes last in `NESTED_SCENARIOS`, so the other scenarios keep their seed blocks; its
      block is 801–810.
    - Intent: `nested`, `samehap`.
    - The 24 tracked configs regenerate byte-identically.
  - `bench_nested.py scenario --candidates N`: the first N seeds of the scenario's block of 100.
    The default, 10, is `NESTED_SEEDS` as before.
  - `bench_nested.sbatch`: `BENCH_NESTED_ARGS` passes options to `scenario` (unset: none), and
    `--array` is 0-7.
- bench_nested step d, done (2026-11-01; RCK Slurm 32050408, RCK `results/bench_nested/NEXT_STEPS.md`,
  "Step d2, result"): the grown bench is adopted.
  - `configs/bench_nested/`: 21 new configs (s305–s308, s506–s509, ctrl_dup s704–s710 including
    the rejected s704, s705 and s707, s801–s806) and `seeds.tsv` (rows added, none changed):
    32 accepted seeds, 6 each for nest_samehap_3to1, nest_cross_1to1, ctrl_dup and
    nest_samehap_6to1.
  - `subgraphs/bench_nested/`: the 18 new subgraph folders and `subgraph_checks.tsv`, copied from
    `/n/fs/scratch/$USER/bench_nested_v2/grow/subgraphs/` (now identical to it; 23 MB in all).
  - The untracked `runs/bench_nested` link points at `/n/fs/scratch/$USER/bench_nested_v2/grow/runs`.
  - Rebuilding the grown scenarios needs `BENCH_NESTED_ARGS="--accept 6 --candidates 30"` (array
    tasks 2, 4, 6 and 7). The sbatch's default, `--accept 2`, rewrites their seed records to 2
    slots.
  - The RCK results (40 cases, mean composite 0.8531 at λ = 0.2) are in RCK
    `results/bench_nested/README.md`.
  - ctrl_dup s708 and s710 traverse a segment 4 times, while `rck-ecdna --max-multiplicity`
    defaults to 3. `check_seed` does not compare the two; NEXT_STEPS weighs a seed rule against
    an RCK option.
- `simulations/plot_rck_solution.py`: the run folder is a required argument (it defaulted to the
  removed `runs/demo3_clone1_ecdna`), and the `cn=` parser reads nested dicts (it dropped every row).
  `subgraph_construct.md`: the quick start uses demo5, and "Results on demo3" is marked historical.

[Unreleased]: https://github.com/RunpengLuo/amplicon-allele-analysis/compare/main...yubi_dev
