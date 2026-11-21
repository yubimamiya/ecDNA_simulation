# Stage 1: allele- and clone-specific ecDNA simulator

The simulator (`src/`, driven by `src/simulation.py`) generates a tumour genome as a multiset of
haplotype-labelled walks. The background has copy-number aberrations and rearrangements
accumulated along a random clone phylogeny. Alongside it sit one or more circular ecDNA species.
From that single ground truth it emits observations at count level:
- bin read counts and heterozygous-SNP allele counts, for a tumour sample and its matched normal;
- novel-adjacency, extremity and long-read path tables;
- truth files in three formats: RCK's, AmpliconArchitect's (AA), and per-amplicon truth mixture
  graphs for graph-level scoring.

It is stage 1 of the pipeline. Stage 2, the breakpoint subgraph, is in
[subgraph_construct.md](subgraph_construct.md). Stage 3, the decomposition, is RCK
[`docs/ecDNA.md`](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/ecDNA.md). The overview,
glossary and references are in RCK
[`docs/pipeline/`](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/README.md).

Design history (not maintained): [simulator_design.md](simulator_design.md) gives the design
rationale and a gap analysis of AA's and CoRAL's simulators. [simulation.md](simulation.md) has the
early notes on the CoRAL and AA generative processes.

**Code versions.** The simulator was added on `main` in commit `2da6045` (2026-10-09). The
`yubi_dev` changes are listed per step below, each with its commit. Cited code is at amplicon-allele-analysis
`yubi_dev@eea71aa`. Vendored ecSimulator is the `third_party/ecSimulator` submodule, pinned at
`07a0e3c`. RCK upstream is `github.com/aganezov/RCK@4c6c288` [RCK code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#rck_upstream). CoRAL is version
3.1.1 [CoRAL 3.1.1 code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#coral_code).

**Terminology.** The simulator follows RCK [Aganezov & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#aganezov2020):
- an *extremity* is one end of a segment;
- a *novel adjacency* joins two extremities that are not reference neighbours (the code and its
  tables say *junction*, `AID`, `#NOV`);
- a *reference adjacency* joins neighbouring extremities on one haplotype;
- a *haplotype labelling* (phasing) of an adjacency is one of AA, AB, BA, BB.

A *species* is one ecDNA molecule type, and its *walk* is its ordered, oriented sequence of
segments. The full mapping from code names to published terms is in RCK
[`docs/pipeline/glossary.md`](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/glossary.md).

---

## Contents

1. [Provenance at a glance](#1-provenance-at-a-glance)
2. [Generative model](#2-generative-model) (S0–S11)
3. [Self-checks](#3-self-checks)
4. [Truth files and how they are derived](#4-truth-files-and-how-they-are-derived)
5. [Benchmark scenarios](#5-benchmark-scenarios) (`make_scenarios.py`, `bench_nested.py`, `bench_IW.py`)
6. [Demo runs](#6-demo-runs)
7. [Known limitations](#7-known-limitations)
- [Appendix A: install and run](#appendix-a-install-and-run)
- [Appendix B: inputs and options](#appendix-b-inputs-and-options)
- [Appendix C: output files](#appendix-c-output-files)
- [Appendix D: module layout](#appendix-d-module-layout)
- [Appendix E: bench_nested commands and layout](#appendix-e-bench_nested-commands-and-layout)

---

## 1. Provenance at a glance

Categories:
- **(a)** is taken from an existing method.
- **(b)** is a patch needed to run; it changes no results.
- **(c)** is new or modified for this pipeline.

`main@` and `yubi_dev@` give the commit that introduced the step.

| Step | Category | Source | Code |
|---|---|---|---|
| S0 grid inside a region whitelist | (c) new, main@2da6045 | the project's `build_adjacency_graph/plot_adjacency.py::_read_regions` convention | `src/grid.py::build_grid`, `::_tile` |
| S0 het sites | (c) modified from MASCoTE | MASCoTE `Genomics.HumanGenome.buildHaplotypes` [MASCoTE code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mascote) (not checked, see §7) | `src/grid.py::_place_snps` |
| S0 phase blocks and switch errors | (c) new, main@2da6045 | — | `src/grid.py::_phase` |
| S1 tree topology | (a) MASCoTE | uniform labelled tree from a Prüfer sequence, `Evolution.RandomTree.buildRandom` [MASCoTE code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mascote) | `src/clones.py::prufer_tree` |
| S1 branch lengths and classes | (c) new, main@2da6045 | — | `src/clones.py::build_clones` |
| S2 event classes | (c) modified from MASCoTE | MASCoTE `Mutation.py` event classes [MASCoTE code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mascote); balanced classes from ecSimulator [ecSimulator](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#ecsimulator) | `src/clones.py::_apply` |
| S2 Poisson rate matrix | (c) new, main@2da6045 | generalises MASCoTE's fixed event counts | `src/clones.py::build_clones` |
| S2 infinite-sites rejection | (c) modified from RCK | RCK's infinite sites assumption [Aganezov & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#aganezov2020) | `src/clones.py::_blocked`, `::_take` |
| S3 interval sizes | (a) ecSimulator | `ecSim_sv_gen.compute_interval_sizes` | `src/structures.py::interval_sizes` |
| S3 interval placement | (a) ecSimulator | `ecSim_sv_gen.select_interval_regions` | `src/structures.py::select_intervals` |
| S3 nested intervals (`nest_species`) | (c) new, yubi_dev@df53d6b | nested ecDNA as in Decoil [Giurgiu et al. 2024](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#giurgiu2024) | `src/structures.py::select_nested_intervals` |
| S3 breakpoints | (a) ecSimulator | `ecSim_sv_gen.assign_bps` | `src/structures.py::assign_breakpoints` |
| S3 rearrangement loop | (a) ecSimulator | `ecSim_sv_gen.conduct_EC_SV`; its fixed guards become config keys | `src/structures.py::rearrange` |
| S3 haplotype labels, `per_step` | (c) new, main@2da6045 | — | `src/structures.py::label_haplotypes` |
| S3 haplotype labels, `inherit` | (c) new, yubi_dev@618697f | — | `src/structures.py::inherit_haplotypes` |
| S3 `nest_same_haplotype` | (c) new, yubi_dev@b566528 | — | `src/structures.py::build_structures` |
| S3 allelic siblings | (c) new, `yubi_CNP_ionic` 2026-11-20 | motivated by mirrored-subclonal allelic imbalance (CHISEL, Alleloscope); no ecDNA report | `src/structures.py::sibling_haplotypes`, `::build_structures` |
| S4 common refinement | (c) new, main@2da6045 | RCK's segments versus fragments (`docs/Segments.md`) [RCK code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#rck_upstream) | `src/segments.py::build_segments` |
| S5 clone proportions | (a) HATCHet / MASCoTE | clone proportion vector `u` [Zaccaria & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zaccaria2020) | `src/mixture.py::_draw_proportions` |
| S5 ecDNA abundance $\psi$, $\varphi$ | (c) new, main@2da6045 | — | `src/mixture.py::_abundance`, `::build_mixture` |
| S5 per-cell sampling | (c) new, main@2da6045 | motivated by random ecDNA segregation [Lange et al. 2022](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#lange2022) | `src/mixture.py::_abundance` |
| S6 length correction $u \to v$ | (a) MASCoTE | `MixBAMs.computeLengths`, `computeMixing` [MASCoTE code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mascote) (not checked) | `src/mixture.py::build_mixture` |
| S7 bin read counts | (c) modified from CoRAL | CoRAL's sequence-edge model `coral/breakpoint/breakpoint_graph.py::BreakpointGraph.compute_cn_lr` [CoRAL 3.1.1 code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#coral_code); negative binomial [MacKay 2003](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mackay2003) | `src/emit_counts.py::_bin_reads`, `::_coverage_bias` |
| S8 allele counts | (c) modified from HATCHet | beta-binomial B-allele counts [Zaccaria & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zaccaria2020) (claim not checked, see §7) | `src/emit_counts.py::_snp_counts` |
| S9 novel-adjacency counts | (a) CoRAL | $\mathrm{Poisson}(\theta \cdot \mathrm{CN})$ per breakpoint edge, `compute_cn_lr` [CoRAL 3.1.1 code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#coral_code) | `src/emit_counts.py::_adjacency_tables` |
| S9 derived $\theta_{bp}$, $\pi_{phase}$, path counts | (c) new, main@2da6045 | — | `src/emit_counts.py::build_counts`, `::_path_table` |
| S10 reads | not implemented | NanoSim [Yang et al. 2017](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#yang2017) / ART planned | `src/simulation.py::run_reads` raises |
| S11 figures | (c) new, main@2da6045 | `cnplot` [cnplot](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#cnplot) and `build_adjacency_graph/plot_adjacency.py` | `src/plots.py` |
| RCK truth files | (a) RCK formats | `rck.scnt.tsv`, `rck.acnt.tsv`, adjacency groups [RCK code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#rck_upstream) | `src/writers.py::_write_rck` |
| ecDNA folded into RCK clone karyotypes | (c) new, main@2da6045 | — | `src/writers.py::_clone_cn_with_ecdna` |
| RCK 1-based coordinates | (c) fix, yubi_dev@8cd63f4 (comments 1c62ede) | — | `src/writers.py::_write_rck` |
| AA truth per species | (a) ecSimulator | `ecSim_IO.write_bpg_file`, `write_cycles_file`, called unchanged | `src/writers.py::_write_aa` |
| ecSimulator path | (b) patch, yubi_dev@5bdb8e5 | — | `src/writers.py` `ECSIM_SRC` |
| Truth mixture graph | (c) new, yubi_dev@40c6c73; read options yubi_dev@5e2da37 | amplicons as ecSimulator writes them [ecSimulator](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#ecsimulator) | `truth_mixture.py::build` |
| Benchmark scenarios | (c) new, yubi_dev@785159e (bench), @d1a1dce (nested), @f1b09b6 (6to1) | — | `make_scenarios.py` |
| Seed acceptance checks | (c) new, yubi_dev@d1a1dce; crossings over all phasings yubi_dev@618697f | — | `bench_nested.py::check_seed` |

---

## 2. Generative model

Steps run in the fixed order grid → clones → structures → segments → mixture → counts → (reads) →
plots (`src/simulation.py::STEPS`). Each step has its own random stream, seeded with
`random_seed` + 0, 1, 2, 3, 4 (`src/io_utils.py::layer_seed`; the per-end junction labels of S9
use + 41). So when one layer changes, the earlier layers' draws stay the same. The optional
top-level `clone_seed` replaces `random_seed` for grid (+ 0) and clones (+ 1) only; see
`clone_seed` in Appendix B. Each run's seeds are in `truth/seeds.tsv`. Only `chromosomes` (autosomes, `chr1`–`chr22`) are simulated. Every
number comes from `simulation.yaml`; `(.)` names the config block a step reads.

Notation used throughout:

| Symbol | Meaning | Config key |
|---|---|---|
| $\Delta$ | bin size, bp | `bin_size` |
| $i = 1..N$ | grid bins | — |
| $h \in \lbrace A, B\rbrace$ | haplotype | `haplotypes` |
| $k$ | clone; $k = 0$ is the normal clone | — |
| $s$ | ecDNA species | — |
| $G_k$ | clone $k$'s genome: a multiset of linear walks | — |
| $W_s$ | species $s$'s circular walk | — |
| $m_X(x)$ | multiplicity of element $x$ (a bin on a haplotype, an adjacency, or a path) in walk set $X$ | — |

### S0. Grid and germline (`l0_grid`)

> **Provenance:**
> - Grid: (c) new, main@2da6045.
> - Het sites: (c) modified from MASCoTE [MASCoTE code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mascote).
> - Phase blocks: (c) new.
>
> **Code:** `src/grid.py::build_grid`, `::_place_snps`, `::_phase`.

**Grid.**
- The regions of `region_bed` (a whitelist, e.g. chromosome arms) are tiled into bins of $\Delta$ bp.
  With `restrict_to_regions: false`, whole chromosomes are tiled instead (debugging only).
- With `--mappability-bed`, bins whose score is below `min_mappability` are dropped. Without it the
  filter is skipped, and a log line says so.

The whitelist follows this project's `build_adjacency_graph/plot_adjacency.py::_read_regions` and
the `region_id` column of `window.tsv.gz`. It is not an exclusion mask. The exclusion masks
(ecSimulator's centromere and mappability-excludable BEDs) apply in S3.

**Het sites.**
- *With `--snp-vcf`:* panel sites with $\min(\mathrm{AF}, 1-\mathrm{AF}) \ge$ `panel_af_min` are
  kept, and in each bin the first `snps_per_bin` of them by position.
- *Without a panel:* the number of sites in bin $i$ is
  $n_i = \min\big(\mathrm{Binomial}(\Delta, r_{het}),\ \texttt{snps\_per\_bin}\big)$, with
  $r_{het}$ = `het_snp_rate`, at uniform positions inside the bin.

**Phasing.** Each site $t$ in bin $i(t)$ gets:

```math
H_t \sim \mathrm{Uniform}\lbrace A, B\rbrace,\qquad
\beta(t) = \big(\mathrm{chrom}(t),\ \lfloor \mathrm{start}_{i(t)} / \ell_{pb} \rfloor\big),\qquad
\xi_t = \sigma_{\beta(t)} \cdot (-1)^{\epsilon_t}
```

```math
\sigma_\beta \sim \mathrm{Uniform}\lbrace -1, +1\rbrace \ \text{independently per block},\qquad
\epsilon_t \sim \mathrm{Bernoulli}(r_{sw})
```

where:
- $H_t$ is the true haplotype of the ALT allele (written as `ALT_HAP` in `truth/phasing.tsv`; no
  count depends on it);
- $\beta(t)$ is the site's phase block: fixed tiles of length
  $\ell_{pb} = \max(\texttt{phase\_block\_length}, \Delta)$ per chromosome;
- $\sigma_\beta$ is the block's orientation;
- $\epsilon_t$ is a per-site switch error with rate $r_{sw}$ = `switch_error_rate`;
- $\xi_t \in \lbrace -1, +1 \rbrace$ is the *latent* phase indicator. It is $+1$ when the
  observed B count is the true B haplotype's count (S8).

The A/B labels are fixed once and shared by every clone and every species. Phase blocks are
fixed-length tiles, and their orientations are independent: they do not alternate.

### S1. Clone tree (`l1_clones`)

> **Provenance:**
> - Topology: (a) MASCoTE, a uniform labelled tree from a Prüfer sequence
>   (`Evolution.RandomTree.buildRandom`) [MASCoTE code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mascote).
> - Branch lengths and classes: (c) new, main@2da6045.
>
> **Code:** `src/clones.py::prufer_tree`, `::build_clones`.

A tree on $K$ = `num_clones` nodes is decoded from a uniform random Prüfer sequence of length
$K-2$ and rooted at node 0, the normal clone. Branch lengths are Dirichlet, rescaled to mean 1, so
a rate-matrix entry reads as "events on a branch of average length":

```math
(t_1, \dots, t_{K-1}) = (K-1)\cdot \mathrm{Dirichlet}(\alpha_t \mathbf{1}_{K-1})
```

where:
- $t_e$ is the length of the branch into clone $e$;
- $\alpha_t$ is `branch_length_dirichlet_alpha`.

Each branch has a class $\kappa(e)$: `trunk` if its parent is the normal clone, otherwise `leaf`
if the clone has no children, otherwise `internal`.

`--clone-tree` (a fixed Newick tree) is parsed as a file argument but **not used** (§7).

### S2. Somatic events (`l1_clones`)

> **Provenance:**
> - Event classes: (c) modified from MASCoTE [MASCoTE code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mascote). MASCoTE has whole-genome
>   duplication, whole-chromosome, arm and focal classes with fixed counts, and only tandem
>   duplications and deletions. The balanced classes (inversion, translocation, fold-back) are
>   taken from ecSimulator's SV set [ecSimulator](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#ecsimulator).
> - Rate matrix: (c) new.
> - Infinite-sites rejection: (c) modified from RCK's infinite sites assumption [Aganezov & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#aganezov2020).
>
> **Code:** `src/clones.py::build_clones`, `::_apply`, `::_blocked`, `::_take`.

Clones are processed breadth-first from the root. Each clone starts from a copy of its parent's
walks. The normal clone has one linear walk per chromosome per haplotype. For branch $e$ and event
type $m$:

```math
n_{e,m} \sim \mathrm{Poisson}\big(\lambda_{m,\kappa(e)}\, t_e\big)
```

where:
- $\lambda_{m,c}$ is the entry of `event_rate_matrix` for event $m$ and branch class $c$ (columns in
  `branch_classes` order).

The $\sum_m n_{e,m}$ events of a branch are applied in a uniformly random order. Each event works
as follows:

1. **Pick a walk.** WGD acts on every walk. `whole_chrom_loss` picks any walk. Every other class
   picks a walk of at least 2 bins. The pick is proportional to walk length in bins, which is
   uniform over the active haplotype-specific sequence.
2. **Pick a span.**
   - Arm events take the first or the second half of the walk, with probability 1/2 each. The
     split is at the walk's midpoint, not at a centromere.
   - Focal events take
     $\max\big(1, \mathrm{round}(\max(\mathcal N(\mu_f, \sigma_f), \ell_f^{min}) / \Delta)\big)$ bins,
     capped at the walk length − 1, at a uniform start. Here $\mu_f, \sigma_f, \ell_f^{min}$ are
     `focal_size_mean`, `focal_size_sd`, `focal_size_min`.
3. **Edit.** Write the walk as prefix · middle · suffix.

   | Event | Result |
   |---|---|
   | `wgd` | every walk duplicated |
   | `whole_chrom_loss` | the walk removed |
   | `arm_loss`, `focal_loss` | prefix · suffix |
   | `arm_gain`, `focal_gain` | prefix · middle · middle · suffix (tandem duplication) |
   | `inversion` | prefix · rc(middle) · suffix |
   | `foldback` | prefix · middle · rc(middle) · suffix |
   | `translocation` | the middle is removed and inserted at a uniform step position of another walk |

   Here rc is the reverse complement. For a translocation, with probability `l1_clones.p_cross` the
   destination is drawn from walks on the other haplotype, which makes the novel adjacency AB or
   BA. Otherwise it is drawn from walks on the same haplotype.
4. **Accept or redraw.** An edit is accepted only if it passes the two checks below. Otherwise it
   is redrawn, up to `max_event_attempts` times, and then abandoned.
   - *Infinite sites*, when `enforce_generalized_is` is set. Let $U$ be the set of bins already
     taken, each extremity widened by $\pm d$ bins with $d$ = `is_neighbour_bins`. Let $F$ be the
     edit's novel-adjacency extremity bins that are not already in $U$. The edit is rejected if
     $\exists f \in F,\ \exists o \in [f-d, f+d]: o \in U$. This is meant to be RCK's infinite sites
     assumption, under which no locus takes part in more than one rearrangement
     [Aganezov & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#aganezov2020). As written, though, a new extremity that lands in a bin already in $U$
     passes (see §7).
   - *Copy cap*, for gains and WGD: the largest per-haplotype per-bin copy number must be at most
     `cna_max_copy`.

**Irreversible LOH** needs no rule. Every gain copies sequence that exists in the walk set, so a
haplotype segment at copy number 0 can never come back. `loh_irreversible: false` only logs a
warning. `check_loh_irreversible` verifies the property (§3).

After the events, each clone's allele-specific copy numbers $a_{ik}, b_{ik}$ are read off its walks
(`src/genome.py::cn_per_bin`), together with its novel adjacencies and their multiplicities
(`::novel_multiset`) and its reference-adjacency multiplicities (`::reference_per_junction`).

### S3. ecDNA structures (`l2_structures`)

> **Provenance:**
> - Interval sizes, placement, breakpoints and the rearrangement loop: (a) ecSimulator
>   [ecSimulator](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#ecsimulator), ported from `third_party/ecSimulator/src/ecSim_sv_gen.py` (checked against
>   the vendored copy).
> - Nesting: (c) new, yubi_dev@df53d6b.
> - `nest_same_haplotype`: (c) new, yubi_dev@b566528.
> - Allelic siblings (`allelic_sibling`, `sibling_footprint`, `sibling_haplotype`): (c) new,
>   `yubi_CNP_ionic`, 2026-11-20.
> - Haplotype labels: (c) new: `per_step` main@2da6045, `inherit` yubi_dev@618697f.
>
> **Code:** `src/structures.py::build_structures` and the functions named below.

For each of `num_species` species:

1. **Interval sizes** (`interval_sizes`, a port of `compute_interval_sizes`).
   - The target $T$ = `target_size` is split into `num_intervals` sizes by repeated uniform cuts:
     $x \sim \mathrm{U}\lbrace \ell^{min}, \dots, R - \ell^{min}\rbrace$, size $= \min(x, R - x, \ell^{max})$,
     $R \leftarrow R - \text{size}$. The last size is the remainder.
   - When $R - \ell^{min} < 2\ell^{min}$, $R$ grows by $3\ell^{min}$, as ecSimulator does.
   - `origin: chromothripsis` forces 10 intervals; `two-foldback` and `bfb` force 1.
   - A nested species uses $T \cdot$ `nest_size_fraction`.
   - `target_size`, `nest_size_fraction` and `num_breakpoints` may each be a list with one entry
     per species (`per_species`); a scalar applies to every species, with the same draws as before.
     `num_breakpoints: auto` uses the species' own `target_size` entry.
2. **Placement.**
   - *Unnested* (`select_intervals`, a port of `select_interval_regions`): a whitelist region is drawn
     with probability proportional to its length, then a uniform start inside it. The interval is
     rejected if it overlaps a mask bin (`--blacklist-bed`), a bin used by another species (unless
     `allow_interval_reuse`), or this species' own intervals, or if `same_chromosome` is set and it
     lies on another chromosome. With `require_oncogene_overlap` it must also overlap
     `--oncogene-bed`. There are up to 2000 draws per interval.
   - *Nested* (`nest_species: true`, every species after the first; `select_nested_intervals`): a host
     interval is drawn uniformly among the first species' intervals that are longer than the size,
     and a uniform start inside it. Only overlap with the species' own intervals is rejected. The
     nested species' reference sequence is therefore a subset of the first species', as for nested
     ecDNA in Decoil [Giurgiu et al. 2024](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#giurgiu2024). Its breakpoints and rearrangements are drawn independently.
3. **Breakpoints** (`assign_breakpoints`, a port of `assign_bps`).
   - The count is $b$ = `num_breakpoints`. With `auto` it is
     $\max\big(0,\ \mathrm{U}\lbrace 1..\lceil T/\bar\ell_{seg}\rceil\rbrace - n_{int}\big)$, where
     $\bar\ell_{seg}$ is `mean_segment_size` and $n_{int}$ the number of intervals.
   - Each breakpoint is uniform over the concatenated intervals, rejected if it leaves a piece shorter
     than `min_segment_size`.
   - The segments are joined in order into a circular walk. `two-foldback` appends the walk's reverse
     complement.
4. **Rearrangement** (`rearrange`, a port of `conduct_EC_SV`). Let $L_0$ be the walk length at the
   start, $L$ the current length and $n$ the current number of steps. The loop repeats until
   $\lceil \max(b, 2)/2 \rceil$ operations have been applied:
   - **Run.** Start $\sim \mathrm{U}\lbrace 0..n-1\rbrace$, length
     $r = \min\big(1 + \mathrm{Poisson}(\lceil \log_2 \max(n, 2)\rceil - 1),\ n\big)$, taken
     circularly. Let $\ell_r$ be the run's length.
   - **Deletion**, if all of the following hold:
     - a draw with probability $p_{del}$ succeeds;
     - $(\ell_r - (L - L_0))/L_0 <$ `del_max_run_mass`;
     - the fraction of unique segments retained is $>$ `del_min_unique_retention`;
     - $r/n \le$ `del_max_run_fraction`.
   - **Otherwise:**
     - with probability $p_{fback}$, duplicate and invert;
     - else draw trans $\sim \mathrm{Bern}(p_{trans})$, dup $\sim \mathrm{Bern}(p_{dup})$ (allowed
       only if $(L + \ell_r)/L_0 <$ `dup_max_length_factor`) and inv $\sim \mathrm{Bern}(p_{inv})$.
   - **Apply** the inversion (reverse complement of the run) first, then:
     - a translocation moves the run, or a copy of it if dup, to a uniform position;
     - else a duplication inserts a copy right after the run (tandem);
     - else the run is put back unchanged.
   - Each applied operation counts as one.

   The $p$'s are `sv_probs`. ecSimulator hard-codes the four guards as 0.2, 0.4, 0.4 and 1.3; here
   they are config keys with those defaults. ecSimulator's "preserve" segment rule is not ported.
5. **Haplotype labels.** The haplotypes turn the walk's novel adjacencies into RCK phasings
   AA/AB/BA/BB.
   - `hap_labels: per_step` (`label_haplotypes`; the default when the key is missing): the first
     step's haplotype is uniform, and each later step switches haplotype with probability $p_\times$
     = `l2_structures.p_cross`.
   - `hap_labels: inherit` (`inherit_haplotypes`; the default in `simulation.yaml` since
     yubi_dev@618697f): label the *original* segments $1..n$ in order. Let $I(j)$ be the source
     interval of segment $j$:

     ```math
     h_1 \sim \mathrm{Uniform}\lbrace A,B\rbrace,\qquad
     h_{j} = \begin{cases} \bar h_{j-1} & \text{if } I(j) \ne I(j-1) \text{ and } u_j < p_\times \\ h_{j-1} & \text{otherwise}\end{cases}
     ```

     Each step of the rearranged walk then takes the label of the original segment it copies. Here
     $\bar h$ is the other haplotype and $u_j \sim \mathrm{U}(0,1)$ is one of the draws
     `label_haplotypes` would have made. Both modes make the same random draws, so a seed gives the
     same walks under either mode, and only the haplotypes differ (`tests/test_hap_labels.py`).
   - `nest_same_haplotype: true` sets a nested species' first haplotype to the first species' first
     step's haplotype. The draw still happens, so later draws are unchanged.
   - **Allelic siblings** (`yubi_CNP_ionic`, 2026-11-20; `hap_labels: inherit` only).
     `allelic_sibling` is a per-species list of `null` or the 0-based index $j$ of an earlier
     **source** species. A sibling of $j$:
     - is cut from the same locus. With `sibling_footprint` $\ge 1$ (default) it takes $j$'s intervals
       (no draws). With `sibling_footprint` $= f < 1$ its target is $T f$ and its intervals are drawn
       inside $j$'s by `select_nested_intervals`, with the same draws a nested species makes. Nesting
       (`nest_species`) does not apply to a sibling.
     - draws its own breakpoints and rearrangement, as every species does.
     - gets haplotypes relative to $j$ (`sibling_haplotypes`). Each sibling segment lies in one source
       interval $J$, where $j$ carries $h_j(J)$ (`Species.interval_haps`). With `sibling_haplotype:
       opposite` (default) the segment takes $ar h_j(J)$. With `mixed`, a uniform draw per shared
       source interval (redrawn until both outcomes occur) picks the intervals that take
       $ar h_j(J)$; the rest take $h_j(J)$. `mixed` needs two shared intervals; with one, every
       segment is opposite and a warning is logged.
     Every copy of a segment keeps its label, as under `inherit`. Absent or all-`null`
     `allelic_sibling` draws nothing new (`tests/test_allelic_sibling.py`).

**Why `inherit` (c):**
- *Cause.* `per_step` labels a duplicated or folded copy independently of its source. One novel
  adjacency then carries several phasings (AA on one copy, BB on another), and a fold-back joins the
  two haplotypes (AB).
- *Why that is wrong.* A breakpoint forms once in a cell, and a duplication, inversion or fold-back
  copies it together with its SNPs. A fold-back joins a sequence to its own inverted copy, from one
  haplotype.
- *Evidence.* The first bench_nested had such adjacencies in 3 of 22 seeds (`ctrl_dup_s702`
  `sim00014` AA+BB; `nest_cross_3sp_s402` `sim00008` AA+BA and fold-back `sim00009` AB). They caused
  two RCK failures: the reads were about 50/50, so the adjacency was labelled `mixed`. Over the 70
  candidate nested seeds there were 14 such adjacencies and 8 crossing fold-backs (`CHANGELOG.md`).
- *Effect.* With `inherit` labels, the bench_nested_v2 truths have no adjacency with several
  phasings and no crossing fold-back (24 runs). In RCK, `ctrl_dup_s702` went from composite 0.744 to
  0.997 (RCK `results/bench_nested/README.md`).

**Infinite sites for ecDNA.** The S2 locus set is **not** applied when ecDNA breakpoints are
drawn. Collisions between clone and ecDNA extremities are only reported afterwards by
`check_infinite_sites` (§3).

### S4. Segmentation (`l2b_segments`)

> **Provenance:** (c) new, main@2da6045. The segment/fragment distinction follows RCK
> `docs/Segments.md` [RCK code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#rck_upstream). **Code:** `src/segments.py::build_segments`.

The grid is cut at:
- every region boundary;
- every bin where any clone's copy number of either haplotype changes;
- the start and end of every ecDNA walk step.

Cuts closer than `min_segment_bins` to the previous kept cut are dropped, except at region starts.
The result is segments $j = 1..J$ of length $\ell_j$. All clone changes and ecDNA breakpoints sit on
one grid, so overlap between species, or between an ecDNA and a CNA, falls out of shared segment
indices.

The segmentation is truth only: observations are on the bins.

### S5. Mixture (`l3_mixture`)

> **Provenance:**
> - Clone proportions: (a) HATCHet / MASCoTE clone proportion vector [Zaccaria & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zaccaria2020).
> - ecDNA abundance and per-cell sampling: (c) new, main@2da6045. Random ecDNA segregation
>   [Lange et al. 2022](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#lange2022) motivates the per-cell option.
>
> **Code:** `src/mixture.py::_draw_proportions`, `::_abundance`, `::build_mixture`.

**Clone proportions.** Each tumour sample $n$ = 1..`num_tumor_samples` gets
$u^{(n)}_0 = f_N$ (= `normal_fraction`), and the tumour clones get
$(1 - f_N)\cdot\mathrm{Dirichlet}(\alpha_u \mathbf{1})$ (`proportion_dirichlet_alpha`), unless
`clone_proportions` gives them. The matched normal is $u = e_0$.

**ecDNA abundance.** For species $s$ with share $\pi_s$ (`ecdna_proportions`, renormalised;
uniform if null) and ecDNA-positive clones $P$ (`ecdna_positive_clones`, default all tumour clones)
with weights $w_k$ (`ecdna_clone_weights`, default 1):

```math
\psi_{s,k} = c\,\pi_s\,w_k \quad (k \in P),\qquad
c = \begin{cases}
I \,/\, \operatorname{mean}_{k\in P} w_k & \texttt{per\_positive\_cell}\\[2pt]
\Phi \,/\, \sum_{k\in P} u^{(1)}_k w_k & \texttt{per\_sample}
\end{cases}
```

```math
\varphi^{(n)}_s = \sum_{k \in P} u^{(n)}_k\,\psi_{s,k}
```

where:
- $\psi_{s,k}$ is the expected copies of $s$ per cell of clone $k$;
- $\varphi^{(n)}_s$ is the sample's ecDNA burden, its copies per cell in the bulk, and the only
  abundance that depth constrains;
- $I$ is `num_ecdna_units`;
- $\Phi$ is `ecdna_burden`, normalised against the first tumour sample.

With `per_cell_sampling`, each $\psi_{s,k}$ is replaced by the mean of `num_cells` draws from a
negative binomial with that mean and size $r$ = `per_cell_dispersion`. Under `per_positive_cell`
without per-cell sampling, $\varphi_s/\varphi_{s'} = \pi_s/\pi_{s'}$ whatever the $w_k$ and
$u_k$. The bench scenarios rely on this (§5).

**Per-species clone weights** (`ecdna_clone_weights_per_species`, `yubi_CNP_ionic`, 2026-11-20). An
optional list with one entry per species: `null` keeps the shared $w_k$, a list gives that species its
own $w_{s,k}$ (in clone order, as `ecdna_clone_weights`). Then $\psi_{s,k} = c_s\,\pi_s\,w_{s,k}$, with
$c_s$ computed as $c$ above from the species' own weights. Under `per_sample` each species therefore
keeps $\varphi^{(1)}_s = \Phi\,\pi_s$, the drawn bulk copies, whatever its weights. bench_IW_allelic
(§5.6) uses it to put an outer species mostly in tumour clone 1 and its allelic sibling mostly in
clone 2. Absent, or every entry `null`, gives the same $\psi$ bit for bit.

With `integer_psi: true` (default false; `yubi_CNP_ionic`, 2026-11-14), each $\psi_{s,k}$ is then
replaced by $\max(1, \mathrm{round}(\psi_{s,k}))$ for a carrier ($\psi_{s,k} > 0$), before
$\varphi$ and the mixture multiplicities below are formed. The reads, `truth/ecdna.tsv`,
`truth/proportions.tsv` and the RCK clone karyotypes (§4, which always fold in
$\mathrm{round}(\psi_{s,k})$) then carry the same per-clone copies. Under `per_sample` the realised
burden then differs from $\Phi$ by the rounding. Nothing else is drawn differently.

**Mixture multiplicity.** For any element $x$ (bin $i$ on haplotype $h$, novel adjacency, or path):

```math
M^{(n)}(x) = \sum_k u^{(n)}_k\, m_{G_k}(x) + \sum_s \varphi^{(n)}_s\, m_{W_s}(x)
```

From this:
- $c_{ih} = M(i, h)$ and $c_i = c_{iA} + c_{iB}$;
- the bin's true BAF is $\beta_i = c_{iB}/c_i$.

### S6. Library budget and length correction (`l3_mixture`, `l4_counts`)

> **Provenance:**
> - Length correction: (a) MASCoTE `MixBAMs.computeLengths` / `computeMixing` [MASCoTE code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mascote).
> - $\gamma$ from the budget: (c) new.
>
> **Code:** `src/mixture.py::build_mixture`, `src/emit_counts.py::_bin_reads`.

```math
L_k = \Delta \sum_i (a_{ik} + b_{ik}),\qquad
L_s = \Delta \sum_i m_{W_s}(i),\qquad
v_k = \frac{u_k L_k}{\sum_{k'} u_{k'} L_{k'} + \sum_s \varphi_s L_s}
```

```math
\gamma = \frac{R\,\bar L}{\Delta \sum_i c_i}
```

where:
- $L_k$ is clone $k$'s genome length, and $L_s$ is species $s$'s length;
- $v_k$ is clone $k$'s share of reads (with `length_correction: false`, $v = u$);
- $R$ is the read budget: `library_size`, or `normal_library_size` for the normal;
- $\bar L$ is the mean read length (S7);
- $\gamma$ is the expected depth per copy per base.

$v_k$ is written to `truth/proportions.tsv` (`V`). It is **not** used to draw counts. Those are
drawn directly from the mixture's copy-number mass (S7), which applies the same correction
implicitly. Because the ecDNA mass is in the denominator, the clones' $v_k$ sum to slightly less
than 1. The config key `gamma` is not read.

### S7. Bin read counts (`l4_counts`)

> **Provenance:** (c) modified from CoRAL [Zhu et al. 2024](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zhu2024). CoRAL's estimator
> (`coral/breakpoint/breakpoint_graph.py::BreakpointGraph.compute_cn_lr`, CoRAL 3.1.1
> [CoRAL 3.1.1 code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#coral_code)) models the nucleotides on a sequence edge as
> $\mathcal N(\mu = \sigma^2 = \theta\cdot\mathrm{CN}\cdot\mathrm{len})$. The default here is an
> over-dispersed negative binomial on read counts, with a correlated bias field [MacKay 2003](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mackay2003).
>
> **Code:** `src/emit_counts.py::read_length_model`, `::_coverage_bias`, `::_bin_reads`.

**Read lengths.**
- For `read_type: long`, the read-length distribution is a lognormal with mean $\mu_L$
  (`read_length_mean`) and N50 $\nu$ (`read_length_n50`). The length-weighted median of a lognormal
  is $e^{\mu + s^2}$, so $s^2 = 2\ln(\nu/\mu_L)$ and $\mu = \ln\mu_L - s^2/2$. It is represented by
  20 equally spaced quantiles, so every expectation below is deterministic. `read_length_dist` is
  not read.
- For `read_type: short`, every length is `short_fragment_mean`: the fragment, not the read, spans
  a junction.

$\bar L$ is the mean of the grid.

**Bias field.**

```math
\rho_i = \exp(\sigma z'_i),\qquad z' = z * g,\qquad z_i \overset{iid}{\sim}\mathcal N(0,1)
```

where:
- $g$ is a Gaussian kernel of width $w = \max(\ell_{bias}/\Delta, 1)$ bins, truncated at $\pm 3w$
  and scaled to unit $L_2$ norm, so each $z'_i$ has unit variance;
- $\sigma$ is `sigma`;
- $\ell_{bias}$ is `bias_correlation_length`. With 0 the bias is i.i.d.

The field is correlated because an i.i.d. bias shrinks as $1/\sqrt{n}$ when bins are aggregated,
while real GC and mappability bias does not.

**Counts.**

```math
\omega_i = \frac{\rho_i c_i}{\sum_{i'} \rho_{i'} c_{i'}},\qquad
R_i \sim \mathrm{NB}\big(\text{mean } R\,\omega_i,\ \mathrm{Var} = \mu(1 + \phi\mu)\big)
\quad(\texttt{depth\_model: negbinomial})
```

```math
R_i = \max\big(0, \mathrm{round}(\mathcal N(\mu_i, \mu_i))\big),\quad \mu_i = \gamma c_i \Delta / \bar L
\quad(\texttt{depth\_model: normal})
```

where:
- $\phi$ is `nb_dispersion`; $\phi = 0$ gives Poisson.

The `normal` model has **no** bias field. Its mean and variance are on the read-count scale,
whereas CoRAL's model is on the nucleotide scale. They agree in form, not in units. With
`renormalise_to_budget`, $R_i \leftarrow \mathrm{round}(R_i R / \sum R)$. The bin depth is
$d_i = R_i \bar L / \Delta$.

### S8. Allele counts (`l4_counts`)

> **Provenance:** (c) modified from HATCHet's allele model [Zaccaria & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zaccaria2020). HATCHet's model was
> not checked against its code (§7). The latent phase indicator from S0 is new.
>
> **Code:** `src/emit_counts.py::_snp_counts`.

At het site $t$ in bin $i = i(t)$:

```math
D_t \sim \mathrm{Poisson}(d_i),\qquad
p_t = \begin{cases}\beta_i & \xi_t = +1\\ 1 - \beta_i & \xi_t = -1\end{cases},\qquad
f_t \sim \mathrm{Beta}\big(p_t\tau,\ (1 - p_t)\tau\big),\qquad
B_t \sim \mathrm{Binomial}(D_t, f_t),\quad A_t = D_t - B_t
```

where:
- $d_i$ is the bin's *realised* depth from S7, so the allele depth inherits the bias field;
- $\tau$ is `bb_precision`;
- $p_t$ is clipped to $[10^{-6}, 1 - 10^{-6}]$, and a non-finite $\beta_i$ is set to 0.

The pair $(B_t, D_t)$ is beta-binomial [MacKay 2003](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mackay2003). Because $\xi_t$ is latent, the reported
B count follows the observed phase. Recovering the true phase is part of the inference problem.

### S9. Novel-adjacency, extremity and path counts (`l4_counts`)

> **Provenance:**
> - Per-adjacency Poisson: (a) CoRAL, $\mathrm{Poisson}(\theta\cdot\mathrm{CN})$ per breakpoint edge
>   (`compute_cn_lr`) [CoRAL 3.1.1 code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#coral_code).
> - The derived $\theta_{bp}$, $\pi_{phase}$, the allele split and the path model: (c) new,
>   main@2da6045.
>
> **Code:** `src/emit_counts.py::build_counts`, `::_adjacency_tables`, `::_path_table`.

These tables are emitted for the **first tumour sample only**. Novel adjacencies are collapsed
over haplotype labels, so $M(e) = \sum_{\text{phasings}} M(e, \cdot)$.

```math
\theta_{bp} = \gamma_{fr}\,\mathbb E\big[(L - 2a)_+\big],\qquad
\pi_{phase} = 1 - \exp\!\Big(-\frac{n_{snp}}{N\Delta}\,\mathbb E\big[(L - 2a)_+\big]\Big)
```

```math
N_e \sim \mathrm{Poisson}\big(\theta_{bp} M(e)\big),\qquad
(N_e^A, N_e^B, N_e^U) \sim \mathrm{Multinomial}\Big(N_e;\ \pi_{phase}\frac{S_A(e)}{M(e)},\ \pi_{phase}\frac{S_B(e)}{M(e)},\ 1 - \pi_{phase}\Big)
```

```math
\mathrm{REF}_v \sim \mathrm{Poisson}\big(\theta_{bp} \textstyle\sum_h r_h(v)\big),\qquad
\mathrm{NOV}_v = \sum_{e \ni v} N_e,\qquad
\mathrm{VAF}_v = \frac{\mathrm{NOV}_v}{\mathrm{NOV}_v + \mathrm{REF}_v}
```

```math
N_p \sim \mathrm{Poisson}\Big(\gamma_{fr}\,\mathbb E\big[(L - \ell_{int}(p) - 2a)_+\big]\, M(p)\Big)
```

where:
- $\gamma_{fr}$ is `gamma_frag`, fragments starting per base per copy;
- $a$ is `min_anchor`, the minimum anchor on each side;
- $L$ is a read length from the S7 model, and $\mathbb E$ is over that model;
- `theta_bp` and `pi_phase` override the two derived values when they are set;
- $n_{snp}$ is the number of het sites;
- $S_h(e)$ is the copies of $e$ that report haplotype $h$: a pure AA or BB copy counts fully for its
  haplotype, and a crossing copy (AB/BA) counts ½ for each, since an informative fragment reports
  the haplotype of the SNP it covers;
- $\mathrm{NOV}_v$ sums the counts of the novel adjacencies incident to extremity $v$;
- $r_h(v)$ is the multiplicity of the reference adjacency next to extremity $v$ on haplotype $h$
  (`src/genome.py::reference_per_junction`);
- $p$ is a *path*: a run of 1 to `max_path_junctions` consecutive adjacencies of a walk, containing
  at least one novel adjacency, identified with its reverse complement (`src/mixture.py::enumerate_paths`);
- $\ell_{int}(p)$ is the length of the path's interior steps (all but the first and last).

Multi-adjacency paths are therefore rarer than single adjacencies, and read-length N50 matters.
`emit_unphased_counts: false` drops the $N^U$ column.

### S10. Reads (`l5_reads`) — not implemented

`run_reads` raises `NotImplementedError`, and `--reads` is off by default. The plan was to apply
the phased germline SNPs to the reference, realise every clone genome and every walk, and run
NanoSim [Yang et al. 2017](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#yang2017) (long reads, `-dna_type circular` for walks) or ART / Mason (short reads),
as ecSimulator's `run_nanosim.py` / `run_mason.py` and MASCoTE do. The `l5_reads` block, `emit_reads`
and `--reference-fasta` are unused.

### S11. Figures (`l6_plots`)

> **Provenance:** (c) new, main@2da6045, drawn with `cnplot` [cnplot](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#cnplot) through
> `build_adjacency_graph/plot_adjacency.py`. **Code:** `src/plots.py`.

The bin read-depth ratio against the matched normal is library-size normalised:

```math
\mathrm{RDR}_i = \frac{R^{T}_i/\sum_{i'} R^{T}_{i'}}{R^{N}_i/\sum_{i'} R^{N}_{i'}}
```

It is NaN where the normal count is 0. Bin BAF is pooled over the bin's sites, $\sum_t B_t / \sum_t D_t$,
and never folded, so its scatter between $\beta$ and $1-\beta$ across phase blocks is visible. Arcs
are coloured by the clone each novel adjacency arose in (`truth/adjacency_clone.tsv`), with one
reserved hue for adjacencies in more than one clone; `arc_color_by: orient` colours by orientation
instead.

---

## 3. Self-checks

> **Provenance:** (c) new, main@2da6045. **Code:** `src/checks.py::run_checks`.

These run after the count layer on every run. A failure is logged as a **warning** and does not
stop the run (`strict=False`):

| Check | Condition | Function |
|---|---|---|
| Adjacency support | $\sum_{\text{adj at } (i,h)} \le 2\,\mathrm{CN}_k(i,h)$ for every clone, bin and haplotype (reference continuations on both sides plus novel adjacencies) | `check_node_balance` |
| Irreversible LOH | no bin with parent copy number 0 and child copy number > 0 on one haplotype | `check_loh_irreversible` |
| Infinite sites | no two novel-adjacency extremity bins within `is_neighbour_bins` that belong to different owners (clones or species); at most 5 messages | `check_infinite_sites` |
| Path support | for each path instance, $\gamma_{fr}\mathbb E[(L - \ell_{int} - 2a)_+] \le \theta_{bp}$ | `check_path_support` |
| Mass | $\lvert \Delta\sum_i d_i - \gamma\Delta\sum_i c_i \rvert \le 0.02\,\gamma\Delta\sum_i c_i$ per sample | `check_mass` |

The path check is per instance, not per path shape. A fold-back can put a window and its reverse
complement in one walk; the two share one key and one adjacency, so a shape can be expected more
often than its rarest adjacency.

---

## 4. Truth files and how they are derived

File layouts are in [Appendix C](#appendix-c-output-files). This section gives the rules.

### 4.1 RCK format (`truth/rck/`)

> **Provenance:**
> - Formats: (a) RCK [RCK code](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#rck_upstream) (`docs/Segments.md`, `docs/Adjacencies.md`,
>   `docs/AdjacencyGroups.md`).
> - ecDNA folding: (c) new, main@2da6045.
> - 1-based coordinates: (c) fix, yubi_dev@8cd63f4.
>
> **Code:** `src/writers.py::_write_rck`, `::_clone_cn_with_ecdna`.

RCK has no extrachromosomal element: a clone is one karyotype. So every ecDNA-positive clone $k$
gets $\mathrm{round}(\psi_{s,k})$ extra copies of each species $s$, on the species' segments and
adjacencies. Without them the ecDNA's novel adjacencies would have no copy number to balance
against. `truth/clones.tsv` keeps the chromosome-only profile, and `truth/ecdna.tsv` keeps $\psi$.

> **Unless `integer_psi` is true, these karyotypes do not match the reads.** The reads and
> `truth/ecdna.tsv` use the real-valued $\psi$ and its $\varphi$; the karyotypes use the rounded
> one. A method given these karyotypes as input (RCK `--model multiclone` via `subgraph_construct.py
> --clone-profiles truth`) can at best report $\sum_k u_k\,\mathrm{round}(\psi_{s,k})$, which was up
> to 4.7% away from $\varphi_s$ on bench_IW. bench_IW_intpsi (§5.5) sets `integer_psi: true`.

The values written are:
- *Segment copy numbers:* the rounded mean over the segment's bins.
- *Adjacency copy numbers:* per clone and per phasing.
- *Adjacency groups:* each observed path with $N_p > 0$ that spans at least 2 novel adjacencies
  becomes an RCK molecule group (`agt=M`).

**Coordinates.** RCK is 1-based and inclusive; the simulator is 0-based and half-open.
- A segment $[s, e)$ is written as `start` = $s+1$, `end` = $e$.
- An adjacency end is the 0-based breakpoint base + 1. A `+` end then equals the `end` of the
  segment it closes, and a `-` end the `start` of the segment it opens.

*Why the fix (c):* before 8cd63f4 the adjacency coordinates were 0-based and did not line up with
the segments.

### 4.2 AA format per species (`truth/aa/<species>_{graph,cycles}.txt`)

> **Provenance:** (a) ecSimulator `ecSim_IO.write_bpg_file` and `write_cycles_file`, called
> unchanged [ecSimulator](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#ecsimulator). Path fix: (b) patch, yubi_dev@5bdb8e5. **Code:** `src/writers.py::_write_aa`.

One graph and one cycles file per species, in AA's 1-based coordinates. CoRAL's scorer and
`parse_breakpoint_graph` read them positionally, so no allele columns are added. Allele-specific
truth lives in the RCK files and the mixture sidecars.

*Why the patch (b):* `ECSIM_SRC` pointed one directory above the repository. The import then
failed, `truth/aa/` stayed empty, and only a warning was logged. The walks and counts were not
affected.

### 4.3 Truth mixture graph (`truth/aa/mixture_amplicon<N>_*`)

> **Provenance:** (c) new, yubi_dev@40c6c73; the read and path options are yubi_dev@5e2da37.
> Amplicons are defined as ecSimulator writes them (one graph per amplicon, no joint graph)
> [ecSimulator](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#ecsimulator). **Code:** `truth_mixture.py::build`, `::merge_silent`, `::write_amplicon`.

A method run on the sample sees every species at $\varphi_s$ plus the background. Graph-level
metrics need that mixture. These include:
- AA's error-free reconstruction [Deshpande et al. 2019](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#deshpande2019);
- CoRAL's breakpoint-graph accuracy [Zhu et al. 2024](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zhu2024);
- segment copy-number error.

They are defined in RCK [`docs/pipeline/evaluation.md`](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/evaluation.md).
The mixture is built for one sample $n$ (default the first tumour sample) as follows.

1. **Amplicons.** These are the connected groups of species whose intervals overlap or abut
   (gap ≤ 1 bp) (`group_amplicons`). Nested species are one amplicon.
2. **Segments.** The amplicon's merged intervals are cut at every species segment boundary, every
   `truth/segments.tsv` boundary, and every breakend of a background novel adjacency with an end
   inside the amplicon.
3. **Copy numbers.** For segment $\sigma$:

   ```math
   \mathrm{CN}(\sigma) = \sum_k u_k\big(\bar a_k(\sigma) + \bar b_k(\sigma)\big) + \sum_{s} \varphi_s\, \mathrm{cov}_s(\sigma)
   ```

   ```math
   D(e) = \sum_s \varphi_s\, \tau_s(e) + \sum_k u_k\, n_k(e),\qquad
   C(\sigma_j, \sigma_{j+1}) = \max\Big(0,\ \min\big(\mathrm{CN}(\sigma_j) - D(\sigma_j^{+}),\ \mathrm{CN}(\sigma_{j+1}) - D(\sigma_{j+1}^{-})\big)\Big)
   ```

   where:
   - $\bar a_k, \bar b_k$ are clone $k$'s length-weighted mean background copy numbers over
     $\sigma$ (`truth/clones.tsv`);
   - $\mathrm{cov}_s(\sigma)$ is how often walk $s$ covers $\sigma$;
   - $\tau_s(e)$ is how often walk $s$ traverses discordant edge $e$, taken from the species' AA
     graph, or derived from the walk as `write_bpg_file` does when the graph file is missing;
   - $n_k(e)$ is the copies of background novel adjacency $e$ in clone $k$, over all phasings
     (`truth/rck/rck.acnt.tsv`);
   - $D(x)$ at a breakend $x$ sums $D(e)$ over discordant edges ending at $x$;
   - $C$ is the concordant (reference) edge between abutting segments: what node balance leaves.
4. **Silent boundaries.** A boundary is merged away when no discordant edge ends there and the
   total and allele copy numbers agree on both sides (relative tolerance $10^{-9}$). No method can
   see such a boundary.
5. **Allele copy numbers.** These go to `_segments.tsv`, for the primary tumour sample only (from
   `truth/segments.tsv`). A warning is logged if $\mathrm{CN}_A + \mathrm{CN}_B$ disagrees with
   $\mathrm{CN}(\sigma)$.
6. **Cycles.** One per species, over the mixture segments, with `Copy_count` $= \varphi_s$ and
   `Species=`.

**Opt-in options** for RCK's graph route (defaults are byte-identical):
- `--reads-per-copy R`: NumberOfReadPairs $= \mathrm{round}(\mathrm{CN}\cdot R)$ on concordant and
  discordant edges.
- `--depth-per-copy D`: AverageCoverage $= \mathrm{CN}\cdot D$ on sequence edges.
- `--path-constraints`: `obs/path.tsv` reads whose novel adjacencies are all discordant edges of
  the mixture become CoRAL 3.1.1 `path_constraint` lines, with steps placed on the amplicon's
  breakends within 1 bp. The graph is then written in CoRAL's sort order
  (`truth_mixture.py::coral_order`, after `coral/core_types.py::chr_sort_key`), because `coral cycle`
  re-sorts sequence and concordant edges without renumbering path constraints.

*Why (c):* the simulator writes one AA graph per species, with a single molecule's copy counts.
Graph-level metrics compared against that would count every other species and the background as
errors. The tests are in `tests/test_truth_mixture.py`:
- demo6: two amplicons, the `segments.tsv` totals reproduced, and a silent boundary merged;
- demo7: one nested amplicon, a duplicated segment, and node balance.

---

## 5. Benchmark scenarios

### 5.1 `make_scenarios.py --set bench` (yubi_dev@785159e)

> **Provenance:** (c) new. **Code:** `make_scenarios.py::SCENARIOS`, `::scenario_config`.

Each scenario is `simulation.yaml` plus a common override (one species, `episome`, 20 units),
with one difficulty axis changed. There are seeds 1–3 each, written to
`configs/bench/<scenario>_s<seed>.yaml`.

| Scenario | Change | Axis |
|---|---|---|
| `baseline` | — | easy reference |
| `shared` | chr8 only, 3 species, interval reuse, same chromosome, 2 intervals | species sharing segments |
| `chromothripsis` | `origin: chromothripsis`, 20 breakpoints | many breakpoints |
| `foldback` | `origin: two-foldback` | fold-backs, repeated segments |
| `lowcn` / `highcn` | 4 / 40 units | copy number |
| `lowcov` | library 1.5 M reads | coverage |
| `shortreads` | `read_type: short` | no multi-adjacency paths |
| `phasing` | switch error 0.01, `p_cross` 0.3 | phasing difficulty |
| `subclonal` | weights [1, 0, 0], per-cell sampling | subclonal ecDNA |
| `negative` | no species; more focal gains and fold-backs | no ecDNA (expect `none` or `linear`) |

### 5.2 `make_scenarios.py --set nested` (bench_nested; yubi_dev@d1a1dce, 6to1 @f1b09b6)

> **Provenance:** (c) new. **Code:** `make_scenarios.py::NESTED_SCENARIOS`, `::NESTED_INTENT`,
> `::NESTED_SEEDS`.

The base is demo7's config (`runs/demo7_nestedcycles_ecdna/simulation.yaml`: 3 clones, 1 tumour
sample, long-read counts) plus `emit_reads: false`, `hap_labels: inherit` and `p_cross` 0.5. Library
size, read model and bin size stay demo7's, so the junction reads per copy stay 6.5.

| Scenario | Change from the base | Intent |
|---|---|---|
| `nest_cross_2to1` | `ecdna_proportions` [2, 1] | nested, cross |
| `nest_samehap_2to1` | `p_cross` 0, `nest_same_haplotype`, [2, 1] | nested, samehap |
| `nest_samehap_3to1` | as above, [3, 1] | nested, samehap |
| `nest_cross_3sp` | 3 species, [0.5, 0.3, 0.2] | nested, cross |
| `nest_cross_1to1` | [0.55, 0.45] | nested, cross |
| `ctrl_separate` | `nest_species` false, `allow_interval_reuse` false, [1, 1] | separate, cross |
| `ctrl_dup` | 1 species, no nesting, `sv_probs` del 0, dup 0.8, inv 0.3, trans 0.2, fback 0.3, uniform shares | dup, cross |
| `nest_samehap_6to1` | `p_cross` 0, `nest_same_haplotype`, [6, 1], 60 units | nested, samehap |

**Why these values (c):**
- *Bulk ratio.* Under `per_positive_cell` without per-cell sampling,
  $\varphi_s/\varphi_{s'} = \pi_s/\pi_{s'}$ (S5). The bulk ratio therefore equals the
  `ecdna_proportions` ratio, and demo7's clone weights [1.0, 0.5] are kept.
- *`p_cross` 0.5.* Under `inherit` labels the haplotype switches only between source intervals,
  about once per species. Over each scenario's 10 candidate seeds, 2–6 species crossed at 0.2 and
  6–12 at 0.5.
- *60 units for 6to1.* This keeps the light species near 5–9 copies, so its junctions reach the
  20-read check.

**Seed blocks.** The walks depend only on the seed, so each scenario has its own block:
`NESTED_SEEDS` is $100q+1 .. 100q+10$ for the $q$-th scenario (101–110, …, 801–810). `--candidates N`
in `bench_nested.py` takes the first $N$ of the block of 100.

### 5.3 Seed acceptance checks (`bench_nested.py check-seed`)

> **Provenance:** (c) new, yubi_dev@d1a1dce. Crossings count every phasing since yubi_dev@618697f.
> **Code:** `bench_nested.py::check_seed`; constants `MIN_INSIDE` = 0.80, `MIN_READS` = 20,
> `MAX_RATIO_ERR` = 0.10.

All checks read `truth/` only (truth segments and novel adjacencies via
`verify_subgraph.py::load_truth_segments` / `::load_truth_junctions`). Let:
- $S$ be the species, with $s_1$ the first (outer) species;
- $V_s$ be the merged reference intervals of $s$, and $\lvert\cdot\rvert$ their length in bp;
- $E$ be the ecDNA novel adjacencies, each with its set of phasings $\Pi(e)$ (`PHASINGS`, from
  `truth/rck/rck.acnt.tsv`) and reads $N_e$ (`#NOV`).

| Check | Applies to | Accept when |
|---|---|---|
| nested | intent `nested` | $\min_{s \ne s_1} \lvert V_s \cap V_{s_1}\rvert / \lvert V_s\rvert \ge 0.80$ |
| cross | intent `cross` | $\lvert\lbrace e \in E : \Pi(e) \cap \lbrace AB, BA\rbrace \ne \emptyset\rbrace\rvert \ge 1$ |
| samehap | intent `samehap` | no crossing adjacency, and every species has the same single haplotype, A or B (`verify_subgraph.py::species_haplotype`) |
| separate | intent `separate` | $\sum_{s<s'} \lvert V_s \cap V_{s'}\rvert = 0$ |
| dup | intent `dup` | some segment id appears $\ge 2$ times in the species' AA cycle (`max_traversals`) |
| ratio | always | $\max_s \lvert \varphi_s/\sum_{s'}\varphi_{s'} - \pi_s \rvert / \pi_s \le 0.10$, with $\varphi$ from `truth/proportions.tsv` for `tumor1` and $\pi$ from the config |
| reads | always | $E \ne \emptyset$ and $\min_{e\in E} N_e \ge 20$ |

`scenario` takes the candidate seeds in order. A rejected seed is recorded with its reasons, and
the next one is tried, at most `--max-tries` (5) per slot, until `--accept` seeds pass (default 2;
the grown bench used 6). Every seed tried is recorded in `configs/bench_nested/seeds.tsv`.

Accepted seeds then get a union subgraph and its checks. That is stage 2; see
[subgraph_construct.md](subgraph_construct.md) and [Appendix E](#appendix-e-bench_nested-commands-and-layout).

On `yubi_CNP_ionic`, bench_nested's configs and subgraphs were removed on 2026-11-14 (they remain on
`yubi_dev`). The code stays, because bench_IW reuses it.

### 5.4 `make_scenarios.py --set iw` (bench_IW; `yubi_CNP_ionic`, 2026-11-14)

> **Superseded by bench_IW_intpsi (5.5)** for the benchmark itself: bench_IW's per-clone ecDNA
> copies are real-valued, so its multi-clone input and its scoring truth disagree. bench_IW is kept
> unchanged for the record.

- **Design.** Two classes x S in {1, 2, 4} x 4 accepted seeds = 24 runs. Status, results and how
  to resume are in RCK `results/bench_IW/NEXT_STEPS.md`.
  - `simple`: species share no reference base. Segment repeats are allowed, at most 2 traversals.
  - `hard`: every species nested in the first (outer 0.6–3 Mb); S = 1 is one species with
    repeats or a fold-back, 2–3 traversals.
- **Shared clones.** Every run shares demo7's grid, phasing, clone tree, clone CNPs and clone
  proportions: `clone_seed: 7` plus demo7's realised `clone_proportions`.
  `bench_IW.py check-shared` verifies this (`configs/bench_IW/shared_clones.tsv`).
- **ecDNA settings** are drawn per seed by `iw_draw` from `default_rng(random_seed)` and written
  into the config:
  - per-species sizes, nest fractions and breakpoint counts (lists; see S3);
  - copies per species, as `ecdna_proportions` and `ecdna_burden` under `abundance_mode:
    per_sample`;
  - `num_intervals`.

  The bounds are AmpliconRepository statistics and are listed in `make_scenarios.py`.
- **Seed checks.** `bench_nested.check_seed` with `IW_INTENT`: separate / nested / dup as in 5.3,
  plus:
  - `capN`: no segment traversed more than N times;
  - `footprint`: union of species bases <= 8 Mb;
  - `placed`: every species with every interval it drew.
- **Subgraphs** use bench_nested's flags plus `--min-component-nodes 2 --min-sv-support 20`. The
  default of >= 5 breakpoint clusters drops a one-interval species, which has 4.
  - `--cnp rebuild` also builds the multi-clone DIAG with `--clone-profiles truth
    --diag-labeling-groups block`.

```bash
cd simulations
python bench_IW.py scenario simple_S4 --accept 4 --candidates 20   # resumable; seeds 13001-13020
python bench_IW.py seeds; python bench_IW.py report; python bench_IW.py --cnp rebuild; python bench_IW.py check-shared
```

Layout:
- `configs/bench_IW/` (tracked): configs, `seeds.tsv`, `shared_clones.tsv`.
- `runs/bench_IW` (ignored): a link to `/n/fs/yubi-iw/runs/bench_IW/runs`.
- `subgraphs/bench_IW/` and `subgraphs/bench_IW_cnp/` (tracked).

### 5.5 `make_scenarios.py --set iw_intpsi` (bench_IW_intpsi; `yubi_CNP_ionic`, 2026-11-14)

bench_IW (5.4) with one change, `l3_mixture.integer_psi: true` (§2): every clone's ecDNA copies are
whole numbers before the reads are simulated. It replaces bench_IW as the benchmark; bench_IW is
kept unchanged for the record.

- **Why.** In bench_IW, $\psi$ is real-valued (`per_sample` divides the drawn burden by
  $\sum_k u_k w_k$). The reads and the scoring truth carry it, but the multi-clone route's input
  (`--clone-profiles truth`, from `truth/rck/`) carries $\mathrm{round}(\psi)$ (§4). Scoring that
  route against $\varphi$ charged it up to 4.7% for its input. Rounding $\psi$ before the reads
  makes the reads, that input and the scoring truth agree, so every method is scored against one
  truth. The alternative, rounded truth for the multi-clone route only, would score the methods
  against different truths. Yubi's decision; the reasoning is in the CHANGELOG (2026-11-14).
- **Same seeds and draws.** Scenarios, seed blocks, `iw_draw`, checks and subgraph flags are
  bench_IW's. A seed gives the same structures and clones as in bench_IW. Only $\psi$, $\varphi$
  and everything drawn from them (depth, junction and path reads) change. The accepted seeds can
  differ, because the read-based checks see new counts.
- **Copies.** The drawn `ecdna_burden` / `ecdna_proportions` are the target. The realised
  $\varphi_s = \sum_k u_k\,\mathrm{round}(\psi_{s,k})$ moves each species' share by at most 5.7%
  over bench_IW's 30 candidates, inside the 10% bulk check.

```bash
cd simulations
python bench_IW.py --set iw_intpsi scenario simple_S4 --accept 4 --candidates 20
python bench_IW.py --set iw_intpsi seeds; python bench_IW.py --set iw_intpsi report
python bench_IW.py --set iw_intpsi --cnp rebuild; python bench_IW.py --set iw_intpsi check-shared
```

`--set` must come first. Layout as 5.4 with `bench_IW_intpsi` in place of `bench_IW`:
`configs/bench_IW_intpsi/`, `runs/bench_IW_intpsi` (a link to
`/n/fs/yubi-iw/runs/bench_IW_intpsi/runs`), `subgraphs/bench_IW_intpsi/` and
`subgraphs/bench_IW_intpsi_cnp/`.

### 5.6 `make_scenarios.py --set iw_allelic` (bench_IW_allelic; `yubi_CNP_ionic`, 2026-11-20)

The allelic-sibling cases of RCK `results/bench_IW_allele/PLAN.md` (item 1). Each case has two
species: an outer species and a nested **allelic sibling** (§2 S3) built from the same locus with its
own breakpoints, its haplotype set relative to the outer species'. It is a modelled case motivated by
mirrored-subclonal allelic imbalance (different subclones amplifying opposite alleles of one region;
CHISEL, Alleloscope). No report of ecDNA built from both alleles of one locus is known.

| scenario | sibling vs outer haplotype, per shared interval | $w_{s,k}$ (tumour clone 1, clone 2) | seeds |
|---|---|---|---|
| `sib_opp_mirror` | opposite on every one | outer [1, 0.25], sibling [0.25, 1] | 17001–17099 |
| `sib_opp_shared` (control) | opposite on every one | both [1, 0.5] (the shared weights) | 18001–18099 |
| `sib_mixed_mirror` | opposite on some, the same on others (≥ 1 each) | outer [1, 0.25], sibling [0.25, 1] | 19001–19099 |

- **Everything else is bench_IW_intpsi's `hard_S2`:** the clones (`clone_seed` 7, the same
  proportions), `integer_psi`, `iw_draw` for seed $n$ (sizes, copies, intervals, breakpoints), the
  checks below, the read model and the subgraph flags. `sibling_footprint` is the drawn nested
  fraction (0.3–0.7). A config is the hard_S2 config of the same seed plus `allelic_sibling
  [null, 0]`, `sibling_haplotype`, `sibling_footprint` and, for the mirror scenarios,
  `ecdna_clone_weights_per_species` (`tests/test_allelic_sibling.py`).
- **Why relative haplotypes:** scoring is within phase blocks (one unknown A/B swap per block), so
  only the relative haplotype of species sharing a block can be scored.
- **Why the control:** with mirrored weights the clone karyotypes in `truth/rck/` (the multi-clone
  route's input) already show allele A amplified in one clone and B in the other; the control has
  no such signal.

**Seed checks** (`bench_nested.py::sibling_checks`, on top of `cap3`, `footprint`, `placed`, ratio and
reads of §5.3–5.4). They read the truth cycles with RCK's `rck.ecdna.evaluate.load_truth`, as the
scoring does, from the RCK-cnp checkout beside this repository (`$RCK_ROOT` overrides it):

| Check | Scenarios | Accept when |
|---|---|---|
| sibling | all | ≥ 80% of the sibling's bases on the outer species' walk |
| opp | `sib_opp_*` | the sibling on the other haplotype on ≥ 90% of the shared bases |
| mixed | `sib_mixed_mirror` | each relation (other haplotype, same haplotype) on ≥ 20% of the shared bases |
| is_clean | all | cross-species only: no sibling segment boundary within 1 bin (≤ 1 kb) of an outer one; `is_hom_same` = `is_hom` = `is_recip` = 0 over the whole truth (`rck_eval`); no extremity whose distinct novel adjacencies come from different species. Reuse inside one species is allowed |
| minor | all | every species ≥ 4 bulk copies ($\varphi$ of tumor1, after rounding) |
| mirror | `*_mirror` | each species' largest $\psi_{s,k}$ is in the clone of its largest weight, and only there |

**Strata** (Yubi, 2026-11-20: some hard cases pretty hard, the simple ones simple): per scenario `scenario`
accepts 2 `clean` cases (no extremity reused at all: the truth is fully IS-clean) and 2 `reuse` cases (an
extremity reused inside one species by ecSimulator's duplication / translocation loop, the harder outer
walks), taking candidates in order and rejecting a passing seed whose stratum is full
(`bench_nested.py::cmd_scenario_strata`).

`seeds.tsv` gains `sibling_inside`, `sibling_opp_frac`, `sibling_opp_bp`, `sibling_same_bp`,
`breakpoint_gap_min`, `is_truth`, `is_ext_within`, `is_ext_cross`, `ext_stratum`, `bulk_min` and `psi` for
this set. `check-shared --reference RUN_DIR` compares the clones with a run of another set (here
bench_IW_intpsi `hard_S2_s15003`). The whole set is built by one CPU job, `bench_IW_allelic.sbatch`.

`bench_nested.py dryrun` (any set) simulates and checks the first `--candidates` seeds of each scenario in
parallel (`--jobs`), with no subgraphs and no `seeds.tsv`, into `configs/<set>/dryrun.tsv`; a later
`scenario` reuses those simulations. One iw_allelic simulation takes ~105 s and ~2 GB.

```bash
cd simulations   # /n/fs/yubi-iw/conda/envs/gurobi-env/bin/python
python bench_IW.py --set iw_allelic dryrun --candidates 8 --jobs 24      # dry run, 2026-11-20
python bench_IW.py --set iw_allelic scenario sib_opp_mirror --accept 4 --candidates 20
python bench_IW.py --set iw_allelic seeds; python bench_IW.py --set iw_allelic report
python bench_IW.py --set iw_allelic --cnp rebuild; python bench_IW.py --set iw_allelic check-shared
```

Layout as 5.4 with `bench_IW_allelic`: `configs/bench_IW_allelic/`, `runs/bench_IW_allelic` (a link to
`/n/fs/yubi-iw/runs/bench_IW_allelic/runs`), `subgraphs/bench_IW_allelic/` and
`subgraphs/bench_IW_allelic_cnp/`.

---

## 6. Demo runs

These are the tracked validation fixtures under `runs/`, each with observations, truth, subgraphs,
RCK output and plots. All were made **before** `hap_labels` existed, so they use `per_step` labels.
From demo6 on, each run keeps its config as `runs/<run>/simulation.yaml`. demo3 and demo4 are no
longer tracked here; RCK keeps their truth in `tests/ecdna/data/`.

| Run | Species | Settings changed from the previous demo | Bulk copies per cell (tumor1) |
|---|---|---|---|
| `demo5_cycle1_ecdna` | 1 simple cycle, ~2 Mb on chr17, one inversion | seed 5, 2 clones, 1 species, 2 breakpoints, inversion only | 16.0 |
| `demo6_cycle2_ecdna` | 2 unnested cycles, chr17 and chr15, 4 segments each | 2 species, no interval reuse | 8.0 and 8.0 |
| `demo7_nestedcycles_ecdna` | `ecdna1` 3.0 Mb on chr4, `ecdna2` 1.54 Mb nested inside it | seed 7, 3 clones, 3 Mb, nesting, 6 breakpoints, `p_cross` 0.2, del/dup/inv/trans, [0.65, 0.35], 30 units, weights [1.0, 0.5] | 16.90 and 9.10 |
| `demo8_nestedcycles_ecdna` | demo7's geometry, both species on haplotype B | `p_cross` 0, `nest_same_haplotype`, [3, 1] | 19.50 and 6.50 |

The full change list per demo is in `CHANGELOG.md` ("`simulations/simulation.yaml` defaults"). The
current `simulation.yaml` is demo7's config with `hap_labels: inherit` added.

---

## 7. Known limitations

- **S10 reads are not implemented.** Everything is count-level.
- **`--clone-tree` is accepted but not used.** It is checked for existence (`required_aux`), but
  `build_clones` always draws a Prüfer tree.
- **Infinite-sites rejection lets through extremities that reuse a taken bin.** In S2, `_blocked`
  is applied only to the fresh loci ($F$ excludes loci already in $U$). A new extremity in a bin
  already in $U$ (the same bin as, or within `is_neighbour_bins` of, an existing extremity) passes,
  while one $d+1 .. 2d$ bins away is rejected. ecDNA breakpoints (S3) are not checked against $U$
  at all. Both cases are only reported afterwards by `check_infinite_sites`, as warnings.
- **Self-checks warn, they do not fail** (`run_checks(strict=False)`).
- **SV tables are for the first tumour sample only.** `obs/adjacency.tsv`, `extremity.tsv`,
  `path.tsv` and `adjacency_allele.tsv` come from the first tumour sample, even with
  `num_tumor_samples` > 1.
- **The truth mixture's alleles are known for the first tumour sample only** (`segments.tsv`
  describes it).
- **Unused config keys:** `gamma`, `emit_reads`, `tree_model`, `flanking_length`,
  `read_length_dist`, `ploidy` (except as documentation), and the `l5_reads` block. `origin: bfb`
  only sets one interval; no breakage-fusion-bridge process is simulated.
- **Every `sv_probs` at 0 makes `rearrange` loop forever.** An iteration counts only applied
  operations, so at least one class must stay positive.
- **`normal_library_size` also applies to tumour samples when it is set.** The expression in
  `emit_counts.py::_bin_reads` parses as `normal_library_size or (library_size if normal else
  library_size)`. The default `null` hides this.
- **`per_step` labels** (every run before `hap_labels`, including demo5–demo8 and the first
  bench_nested) can give one novel adjacency several phasings and crossing fold-backs (S3). RCK's
  evaluation and `verify_subgraph.py` read every phasing from `rck.acnt.tsv` for this reason.
- **Unchecked attributions.** MASCoTE is not vendored, so the MASCoTE function names in this README
  (`HumanGenome.buildHaplotypes`, `RandomTree.buildRandom`, `Mutation.mutate`, `MixBAMs.computeLengths`,
  `computeMixing`) are carried over from the previous README and were not checked against its code.
  The same applies to the HATCHet allele-model attribution in S8.
- **Vendored ecSimulator.** `third_party/ecSimulator` is a plain copy of the files; `git submodule
  status` reports it as not initialised, while the gitlink pins `07a0e3c`. The ported functions were
  checked against this copy.

---

## Appendix A: install and run

```bash
mamba create -n ecsim -c conda-forge -c bioconda \
    python=3.11 numpy scipy pandas pyyaml matplotlib pysam intervaltree
mamba activate ecsim
```

The read layer would need NanoSim (`mamba install -c bioconda nanosim`) or ART
(`mamba install -c bioconda art`), but it is not implemented. Two dependencies are imported by
path, not installed:
- `cnplot` (`third_party/cnplot`), for the figures;
- [build_adjacency_graph/](../build_adjacency_graph/), for the adjacency panels.

`intervaltree` is needed because ecSimulator's AA writers import it. `pysam` is needed only to read
a panel VCF. On Princeton ionic, use `/n/fs/yubi-iw/conda/envs/gurobi-env/bin/python`. There is no
build step.

```bash
cd simulations
REF=../data/COLO320/COLO320DM_0911/GRCh38_reference

# 1. count-level simulation (seconds; no reference FASTA needed)
python src/simulation.py \
    -c simulation.yaml \
    -g $REF/hg38.sizes \
    -b $REF/hg38.regions.bed \
    --snp-vcf aux/1kGP_highcov_3202.GRCh38.common.vcf.gz \
    -o runs/demo \
    -v

# 2. one layer at a time while developing
python src/simulation.py -c simulation.yaml -g $REF/hg38.sizes -b $REF/hg38.regions.bed \
    -o runs/demo --only grid clones structures segments -v

# truth mixture graph of a run (section 4.3)
python truth_mixture.py runs/demo [--sample tumor1] [--outdir DIR]
python truth_mixture.py runs/demo --outdir DIR --reads-per-copy 6.5 --depth-per-copy D --path-constraints
```

`--reads` (with `--reference-fasta`) selects the unimplemented read layer and raises. The SNP panel
in the example is the 1000 Genomes high-coverage GRCh38 panel [Byrska-Bishop et al. 2022](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#byrskabishop2022), filtered
to common bi-allelic SNVs.

Names are GRCh38 with `chr` prefixes throughout (`hg38.sizes`, `window.tsv.gz`, ecSimulator's
`GRCh38_chroms.txt` and `GRCh38_centromere.bed`). The `reference: "GRCh38"` key names ecSimulator's
resource set, which ships `GRCh37`, `GRCh38` and `hg19` (no `hg38`).

Nothing numeric is settable from the command line, so a run is reproducible from (config, aux
files, step set). The sweeps where identifiability breaks are:
- `l2_structures.p_cross`: with no haplotype-crossing adjacency, an allele-specific caller cannot be
  told apart from a total-copy-number caller;
- `l4_counts.pi_phase`, through `l0_grid.snps_per_bin` and `l4_counts.read_length_mean`.

Tests (stdlib `unittest`, from `simulations/`): `python -m unittest tests/test_hap_labels.py
tests/test_truth_mixture.py tests/test_clone_seed.py`. `SIM_FULL_TESTS=1` adds the ~70 s end-to-end
rerun of demo8 in `test_clone_seed.py`.

## Appendix B: inputs and options

| CLI | Required | Content |
|---|---|---|
| `-c/--config` | yes | hyper-parameter YAML, the only source of parameters |
| `-g/--genome-size` | yes | chromosome sizes, two columns (`.fai` or `.genome`); only `chromosomes` in the config are used |
| `-b/--region-bed` | yes | whitelist of regions the grid covers (chromosome arms in our runs); a 4th column becomes `region_id` |
| `--snp-vcf` | no | germline SNP panel; absent means het sites at `het_snp_rate` |
| `--mappability-bed` | no | 4-column BED of mappability; bins below `min_mappability` are dropped |
| `--blacklist-bed` | no | one or more masks for S3 interval placement (ecSimulator's `low_comp_regions/<ref>_centromere.bed`, `<ref>_wgMapabilityExcludable.bed`) |
| `--oncogene-bed` | no | oncogene intervals; required with `require_oncogene_overlap` |
| `--clone-tree` | no | Newick tree; **checked for existence but unused** (§7) |
| `--reference-fasta`, `--viral-fasta` | no | for the unimplemented read layer |
| `--<step>` / `--no-<step>`, `--only STEP...` | no | step toggles: grid, clones, structures, segments, mixture, counts, reads (default off), plots |
| `-o/--outdir` | yes | output directory |
| `-v` | no | verbose log |

Options that change the model rather than the inputs:
- `read_type` (`long`/`short`) picks the read-length model;
- `depth_model` (`negbinomial`/`normal`);
- `per_cell_sampling`;
- `length_correction`;
- `abundance_mode`;
- `hap_labels`, `nest_species`, `nest_same_haplotype`;
- `enforce_generalized_is`;
- `wgd` and every other event class, through its row of the rate matrix (a zero row removes the
  class).

Seeds (top-level keys):
- `random_seed` (required) seeds every layer as `random_seed` + offset: grid 0, clones 1,
  structures 2, mixture 3, counts 4, per-end junction labels 41.
- `clone_seed` (optional, integer or null) seeds grid and clones instead, as `clone_seed` + 0 and
  + 1. Grid and clones read nothing from later layers, so configs with the same `clone_seed` and
  global and `l0_grid`/`l1_clones` blocks have the same het sites, phasing, phase blocks, clone
  tree, events and per-bin clone CNPs, whatever their `random_seed` and `l2_structures`.
  - Clone proportions come from the mixture stream (`random_seed`) when
    `l3_mixture.clone_proportions` is null. Set them explicitly to share them as well; an explicit
    value draws nothing.
  - `truth/clones.tsv` is still indexed by the S4 segments, which include ecDNA breakpoints, so
    its rows differ between such runs while its copy numbers per base pair do not.
  - Absent or null, every output is identical to a run made before the key existed.
  - `truth/seeds.tsv` records the seed and the key each layer used.

## Appendix C: output files

### Observations, UGP `.npz` layout

These match the `bulk_genotyping` output byte for byte, so
[scripts/read_ugp_outputs.py](../scripts/read_ugp_outputs.py) loads a simulated run unchanged.
Matrices are bins × samples in `sample_ids.tsv` order, with the matched normal and the tumour
samples as columns.

```
<OUTDIR>/obs/windows/sample_ids.tsv      SAMPLE sample_id dataset_id sample_type assay_type rdr_base_dataset_id
<OUTDIR>/obs/windows/window.tsv.gz       #CHR START END region_id seg_id is_loh
<OUTDIR>/obs/windows/window.rdcount.npz  mat: int32, reads per bin (R_i)
<OUTDIR>/obs/windows/window.depth.npz    mat: float32, mean depth per bin (d_i)
<OUTDIR>/obs/windows/window.rdr.npz      mat: float32, library-size normalised RDR, tumour columns only
<OUTDIR>/obs/windows/snp.tsv.gz          #CHR POS POS0 START END GT PHASE region_id seg_id ...
<OUTDIR>/obs/windows/snp.Tallele.npz     mat: int32, D_t
<OUTDIR>/obs/windows/snp.Ballele.npz     mat: int32, B_t
<OUTDIR>/obs/windows/snp.Aallele.npz     mat: int32, A_t
```

Coordinates are 0-based half-open (`START`/`END`; `POS0` beside the 1-based `POS`). At 1 kb with
the long-read model most bins hold few reads, so many RDR bins divide by a zero normal count and
are NaN. Use `window.depth.npz` and aggregate before taking a ratio, as the figures do
(`l6_plots.cnp_bin_size`).

### Observations, SV tables

The columns are those of [build_adjacency_graph/schema.py](../build_adjacency_graph/schema.py),
the same as a GRIDSS2 run's tables [Cameron et al. 2021](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#gridss2):

```
<OUTDIR>/obs/adjacency.tsv         AID EID-1 #CHR-1 START-1 END-1 ORIENT-1 EID-2 #CHR-2 START-2 END-2 ORIENT-2 #NOV
<OUTDIR>/obs/extremity.tsv         EID #CHR START END POS0 #REF #NOV VAF
<OUTDIR>/obs/path.tsv              PID PATH NSTEP #NOV
<OUTDIR>/obs/adjacency_allele.tsv  AID #NOV_A #NOV_B #NOV_U
<OUTDIR>/obs/adjacency_allele_ends.tsv  AID EID-1 #NOV_A-1 #NOV_B-1 EID-2 #NOV_A-2 #NOV_B-2
```

- `AID` is a novel adjacency, and `#NOV` its spanning reads $N_e$.
- `EID` is an extremity (`chr:pos+` or `chr:pos-`, a 1 bp window).
- `adjacency_allele.tsv` splits `#NOV` into phase-informative reads on haplotype A or B (true
  frame) and uninformative ones (`#NOV_U`). An informative read reports the haplotype of the het
  site it covers at *one* end, so a junction that crosses haplotypes reports either end's
  haplotype with equal probability.
- `adjacency_allele_ends.tsv` (added on `yubi_CNP_ionic`, 2026-11-13) gives the same phased reads
  **per junction end**, in the **observed phase frame of that end's phase block**, as a long-read
  haplotagger working per phase block would report them.
  - Each phased read is assigned to the end whose site it covers: for a true phasing $(h, x)$ the
    $h$ reads are at end 1, for $(x, h)$ at end 2, and for $(h, h)$ at either end with equal
    probability (binomial).
  - Its haplotype is then swapped where the end's block is observed flipped (the majority
    orientation $\xi$ of the block's het sites; per-site switch errors are ignored).
  - Ends in a block without het sites get no tagged reads.
  - It is drawn from its own generator (seed + 41), so every other output is unchanged: demo5
    and demo7 regenerate their tracked `obs/` exactly.
  - Code: `src/emit_counts.py::_allele_end_table`; tests: `tests/test_allele_ends.py`.
- `PATH` serialises a walk as `EID@ORIENT` steps joined by `,`. `ORIENT` is `-` at a segment's
  low-coordinate extremity and `+` at its high one. A walk of $k$ segments has $2k$ steps:
  $(2i, 2i+1)$ are one segment, and $(2i+1, 2i+2)$ are one adjacency. The same `EID` twice with
  different `ORIENT` is a fold-back, not an error.

### Truth, structures and paths

```
<OUTDIR>/truth/walks.walk
>ecdna1  psi=12.0  circular=true  support=184
seg0012+,seg0013-,seg0117+,seg0012+
>path0007  support=21  spans=2
seg0117+,seg0012+,seg0013-
```

`+` is the reference orientation and `-` the reverse complement. A circular record closes from the
last step back to the first.

### Truth, RCK format

```
<OUTDIR>/truth/rck/rck.scnt.tsv       chr start end extra; extra carries cn={'c1':{'A':int,'B':int},...}
<OUTDIR>/truth/rck/rck.acnt.tsv       aid chr1 coord1 strand1 chr2 coord2 strand2 extra;
                                      extra carries at=N;cn={'c1':{'AA':int,'AB':int,'BA':int,'BB':int},...}
<OUTDIR>/truth/rck/rck.adjgroups.tsv  gid aids extra; extra carries agt=M;fp=0.0;support=N (molecule group)
```

Balanced rearrangements that change no copy number can fall inside an `rck.scnt.tsv` segment;
RCK's preprocessing splits segments at adjacency positions. The three files are a complete RCK input:

```bash
python -m rck.rck_run \
    --scnt            <OUTDIR>/truth/rck/rck.scnt.tsv \
    --adjacencies     <OUTDIR>/truth/rck/rck.acnt.tsv \
    --adjacency-groups <OUTDIR>/truth/rck/rck.adjgroups.tsv \
    --clone-ids clone1,clone2,clone3 --workdir rck_out
```

Upstream RCK does not import on a current Python stack. Use the `rck/version-fix` branch of
`RunpengLuo/RCK` (commit `0b41976`, a (b) patch). It provides the `gurobipy` `addLConstr` calls, a
`connected_component_subgraphs` helper for networkx ≥ 2.4, and `pyvcf3`. The previous workaround was
a `gurobi.py` alias and a `sitecustomize.py` on `PYTHONPATH`.

Feeding RCK the simulator's own `rck.scnt.tsv` is the perfect-input case: exact segment copy
numbers, with only the adjacency copy numbers to recover. For an end-to-end test, run a segment
caller on `obs/` and convert with `rck-scnt-x2rck`.

### Truth, AA format

```
<OUTDIR>/truth/aa/<species>_graph.txt
SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped
sequence    chr1:1000-    chr1:5000+    8.0    4    4001    0
BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, ...
discordant  chr1:5000+->chr1:1000-    2.0    2    None    None

<OUTDIR>/truth/aa/<species>_cycles.txt
```

Do not add allele columns to these files. CoRAL's `parse_breakpoint_graph`
(`coral/breakpoint/parse_graph.py`) and `coral/scoring/score_simulation.py` parse them positionally.

### Truth, mixture graph

```
<OUTDIR>/truth/aa/mixture_amplicons.tsv                 amplicon species intervals sample ... files
<OUTDIR>/truth/aa/mixture_amplicon<N>_graph.txt         sequence / concordant / discordant edges of the mixture
<OUTDIR>/truth/aa/mixture_amplicon<N>_cycles.txt        intervals, segments, one cycle per species (Copy_count = PHI, Species=)
<OUTDIR>/truth/aa/mixture_amplicon<N>_segments.tsv      chrom start end cn cn_a cn_b
<OUTDIR>/truth/aa/mixture_amplicon<N>_path_constraints.tsv   (with --path-constraints) each constraint's read and junctions
```

AA coordinates are 1-based and inclusive: a 0-based simulator position $p$ is AA $p+1$ at both
ends. AverageCoverage repeats the copy number, and the read columns are 0, unless the opt-in
options are given. The tracked demo5–demo8 runs include their mixtures (2026-11-03). RCK's bench
reads them from there.

### Truth, events and profiles

```
<OUTDIR>/truth/events.tsv       VERTEX_S VERTEX_T ORDER EVENT TYPE #CHR START END HAP
                                DELTA_A DELTA_B SIZE BRANCH_CLASS EID SHARED_CLONES IS_ECDNA SPECIES
<OUTDIR>/truth/clone_tree.nwk   the sampled tree, branch lengths t_e
<OUTDIR>/truth/seeds.tsv        LAYER SEED_KEY SEED: the seed of each layer's generator (clone_seed or random_seed)
<OUTDIR>/truth/clones.tsv       per clone k and segment j: a_jk, b_jk; genome length L_k
<OUTDIR>/truth/segments.tsv     the S4 segmentation with CN_A, CN_B of the mixture (first tumour sample)
<OUTDIR>/truth/proportions.tsv  SAMPLE KIND ID U V GENOME_LENGTH CLONE PSI PHI;
                                KIND clone (u_k, v_k, L_k), ecdna_psi (pi_s, psi_{s,k}), ecdna_burden (phi_s per sample)
<OUTDIR>/truth/ecdna.tsv        SPECIES ORIGIN N_INTERVALS N_SEGMENTS N_STEPS N_BREAKPOINTS EVENTS SIZE PSI_MEAN PHI
                                (PHI = mean phi_s over tumour samples)
<OUTDIR>/truth/phasing.tsv      #CHR POS ALT_HAP XI BLOCK   (H_t, xi_t, phase block)
<OUTDIR>/truth/adjacency_clone.tsv  AID ORIGIN_CLONE SHARED_CLONES N_CLONES PHASING IS_ECDNA SPECIES
```

- **`adjacency_clone.tsv`** maps every `AID` to the clone the adjacency arose in. `PHASING` is
  its most common phasing. Under `per_step` labels one adjacency can have several phasings;
  `truth/rck/rck.acnt.tsv` has all of them per clone, and `verify_subgraph.py` and RCK's evaluation
  read them from there.
- **`events.tsv`** has one row per event, keyed by its tree edge and ordered within it.
  - `EVENT` renders as `<chr>:<s>-<t>:a+2|b-1`; a balanced event names its type instead.
  - ecDNA gains appear as `ecdna_insertion` rows carrying the species' operation sequence, on the
    edge into the first clone that carries it.
  - `SHARED_CLONES` lists every clone that inherits the event.

### Reports

```
<OUTDIR>/plots/clone_tree.pdf        the tree; each edge carries its events in applied order, and the
                                     footer each ecDNA species' operation sequence
<OUTDIR>/plots/clone_cnp.pdf         every clone's integer CNP stacked, coloured by joint (a, b) state,
                                     proportions beside each row, ecDNA footprint marked
<OUTDIR>/plots/ecdna_structures.pdf  one page per species: segment copy number above its arcs,
                                     restricted to its intervals (collapse_gaps=True)
<OUTDIR>/plots/rdr_baf_1d.pdf        per tumour sample: genome-wide RDR and BAF with the arc panel
                                     beneath (collapse_gaps=False), arcs coloured by origin clone
<OUTDIR>/plots/rdr_baf_2d.pdf        per tumour sample: bins in (BAF, RDR), each adjacency a link
```

### Stage 2 files that use simulator concepts

`subgraph_construct.py` writes `phase_blocks.tsv` and `segment_blocks.tsv`. They use the
`--phase-block-size` grid (default 1 Mb, matching `phase_block_length`), and RCK reads them with
`--block-flip unoriented`. The `--max-extend` region growth is also a stage 2 option. All three are
documented in [subgraph_construct.md](subgraph_construct.md). `segment_blocks.tsv` columns, for
reference:

| Column | Meaning |
|---|---|
| `NODE_1`, `NODE_2`, `CHROM_1`, `POS_1`, `POS_2` | the parent edge, exactly as in `edges.tsv` |
| `edge_index` | the parent edge's 0-based row in `edges.tsv` |
| `phase_block`, `piece_start`, `piece_end`, `piece_length` | the block and the piece, half-open; the pieces of an edge tile it exactly |
| `n_snps`, `A_count_obs`, `B_count_obs` | SNPs and allele reads in the observed phase, before any flip |
| `orientation` | the block's orientation from `phase_blocks.tsv` |
| `A_count`, `B_count`, `BAF` | after applying the orientation (unchanged when it is 0) |
| `CN_TOTAL`, `CN_A`, `CN_B` | the piece's copy number, computed as `rck_inputs.py` computes an edge's; `CN_A`/`CN_B` empty below 5 SNPs, all three empty with `--no-rck-inputs` |

`python check_segment_blocks.py <subgraph folder>` checks the tiling and the counts. The unit tests
for region growth run with `python -m unittest tests/test_subgraph_construct.py` from `simulations/`.

## Appendix D: module layout

```
src/simulation.py    pipeline order, random streams and the command line
src/genome.py        the shared object: oriented haplotype steps, SV operators, and the
                     walk-to-adjacency derivation every layer reads truth from
src/grid.py          S0          src/mixture.py      S5, S6
src/clones.py        S1, S2      src/emit_counts.py  S7, S8, S9
src/structures.py    S3          src/plots.py        S11
src/segments.py      S4          src/checks.py       self-checks
src/writers.py       the UGP .npz layout, the schema tables, RCK and AA files
src/io_utils.py      config loading, aux paths, output directories
truth_mixture.py     truth mixture graphs (section 4.3)
make_scenarios.py    benchmark configs (section 5)
bench_nested.py      bench_nested driver (section 5.3, Appendix E)
```

A genome is a multiset of walks. Segment copy number is the multiplicity of an interval in that
multiset, and an adjacency is a consecutive pair of steps. This walk-first representation follows
ecSimulator [ecSimulator](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#ecsimulator). Nothing is tracked during event generation and read back
afterwards, so copy-number balance and irreversible LOH hold by construction.

## Appendix E: bench_nested commands and layout

```bash
cd simulations
python bench_nested.py scenario nest_samehap_3to1                      # simulate, check seeds, subgraphs
python bench_nested.py scenario nest_cross_1to1 --accept 6 --candidates 30   # more seeds, from 501-530
python bench_nested.py check-seed runs/bench_nested/nest_samehap_3to1_s301 nest_samehap_3to1
python bench_nested.py seeds                                          # configs/bench_nested/seeds.tsv
python bench_nested.py report                                         # subgraphs/bench_nested/subgraph_checks.tsv
BENCH_NESTED_RCK_PLOIDY=2 python bench_nested.py rebuild [RUN ...]    # rebuild accepted seeds' subgraphs, no simulation
mkdir -p logs && sbatch bench_nested.sbatch                           # one array task per scenario (--array 0-7), no Gurobi
```

The grown scenarios (array tasks 2, 4, 6 and 7) need `BENCH_NESTED_ARGS="--accept 6 --candidates 30"`.
The sbatch default `--accept 2` rewrites their seed records to 2 slots.

**Subgraph flags** for accepted seeds: `--union --observed-seeds-only --strong-sv-support 20
--jump-sv-support 20 --rck-junction-reads-per-copy 6.5 --no-plot`. `--truth-segments` is written from
`truth/aa`, and `--rck-ploidy N` is added with `BENCH_NESTED_RCK_PLOIDY` (the tracked subgraphs use 2).

**Checks** written per accepted seed:
- `check_segment_blocks.txt`;
- `verify_report.txt` and `verify_segments.tsv` (`verify_subgraph.py`);
- `subgraph_check.json`, with:
  - true segments covered (≥ 80%) and true junctions included;
  - phase blocks over ecDNA segments oriented right, wrong or not at all;
  - the junction reads per copy `rck_inputs.py` would have fitted, beside the 6.5 used;
  - `subgraph_fail`.

These checks are defined in [subgraph_construct.md](subgraph_construct.md).

**Layout** (relative to `simulations/`). With `BENCH_NESTED_ROOT=<dir>`, these folders are under
`<dir>` instead; RCK's `run_case.py` and `collect.py` read the same variable.

```
configs/bench_nested/<scenario>_s<seed>.yaml    every seed tried (tracked)
configs/bench_nested/seeds.tsv                  accepted and rejected seeds (tracked)
runs/bench_nested/<scenario>_s<seed>/           simulator output (ignored, about 70 MB per seed)
subgraphs/bench_nested/<scenario>_s<seed>/      union/ subgraph and its checks (tracked)
subgraphs/bench_nested/subgraph_checks.tsv      one row per accepted seed
```

Every step is skipped when its outputs exist. `subgraph_check.json` is written to a temporary file
and renamed, because concurrent tasks read each other's files.

On ionic the simulation outputs do not fit the 5 GB home quota. Link them to project space first:
`ln -s /n/fs/yubi-iw/runs/bench_nested/sim_runs runs/bench_nested` (the current link points at
`/n/fs/yubi-iw/runs/bench_nested_v2/grow/runs`). The RCK runs and summaries are in RCK
[`results/bench_nested/`](https://github.com/RunpengLuo/RCK/blob/yubi_dev/results/bench_nested/README.md).
