# Allele-specific ecDNA simulator: design

What AmpliconArchitect (AAsim) and CoRAL (ecSimulator) simulate, exactly where they stop,
and a layered design that carries their structural core into an allele- and clone-specific
mixture, with the clone phylogeny and the genome-length correction taken from MASCoTE
(HATCHet) and the data model and file formats from RCK. Companion to
[simulation.md](simulation.md) (the generative spec) and [README.md](README.md) (the
user-facing spec: install, get started, the sampling steps S0-S11, and every output format).

Scope: internal tool for developing an allele-specific ecDNA caller. Not a released
simulator. Realism is spent only where it changes whether the caller is identifiable.

---

## Part A. What AA and CoRAL actually do

### A.1 The one architectural idea both share

Neither tool assigns segment copy numbers or adjacency copy numbers directly. Both build a
**walk** - an ordered, oriented sequence of reference segments, closed into a cycle - and
*derive* everything else from it:

| Derived quantity | Derivation |
|---|---|
| segment copy number | multiplicity of that `seg_id` in the walk |
| adjacency | each consecutive pair around the cycle |
| adjacency copy number | multiplicity of that endpoint pair |
| adjacency class | concordant if same chrom and 1 bp apart, else discordant |

This is why their ground truth is always internally consistent: copy-number balance at each
node holds by construction, never by constraint. **Keep this. It is the single rule worth
inheriting unchanged.**

### A.2 ecSimulator (the simulator behind the CoRAL benchmarks)

Code: [../../third_party/ecSimulator/src/](../../third_party/ecSimulator/src/).

1. `compute_interval_sizes` splits `target_size` into `num_intervals` pieces by repeated
   uniform cuts, clamped to `[min_interval_size=10kb, max_interval_size=20Mb]`.
2. `select_interval_regions` rejection-samples reference intervals uniformly over the
   concatenated genome, rejecting centromere / `wgMapabilityExcludable` overlap, `N` runs,
   and (unless `allow_interval_reuse`) previously used coordinates. `origin` fixes the
   interval count: `episome` = 1-2, `chromothripsis` = 10 sorted intervals on one
   chromosome, `two-foldback` = 1 interval later concatenated with its own reverse
   complement.
3. `assign_bps` cuts those intervals at uniform positions, each at least
   `min_segment_size` from a piece end. Result: reference segments `seg_id` 1..k.
4. `conduct_EC_SV` iterates `ceil(num_breakpoints/2)` times. Each iteration picks a
   contiguous run: uniform start, length `Poisson(ceil(log2 n) - 1) + 1`. Then either a
   deletion (gated by `manipLen/origLength < 0.2`, unique-segment retention > 0.4, run
   <= 40% of the structure) or an independent Bernoulli combination of translocation
   (p=0.4), duplication (p=0.5, gated at 1.3x original length) and inversion (p=0.4);
   foldback (p=0.05) forces dup+inv. Every intermediate walk is kept.
5. `write_bpg_file` / `write_cycles_file` emit AA-format `_graph.txt`, `_cycles.txt` and the
   amplicon FASTA. `PredictedCopyCount = 2.0 * occurrences`; `AverageCoverage` holds the raw
   occurrence count.
6. Optional reads: `run_nanosim.py` (Promethion R10.4.1 model trained on COLO320-DM) or
   `run_mason.py` (Illumina; pseudo-circularises the FASTA first), plus a separately
   simulated diploid background merged in.

CoRAL benchmark scale: 75 cyclic structures, 1-20 breakpoints, three origins; 50 datasets
each drawing 1-5 structures at 50x / 100x / 250x amplicon coverage, merged with one of five
simulated diploid genomes at ~13x.

### A.3 AAsim (AmpliconArchitect)

Code: [../../third_party/AmpliconArchitect/src/AAsim/](../../third_party/AmpliconArchitect/src/AAsim/),
Python 2. Same skeleton, older: pick an HPV16 integration site uniformly at random, take
exponential-length flanks to reach the target episome size, circularise, then `conductSV`
runs the same run-selection + del/dup/inv/transloc loop. Reads via ART_illumina, with the
episome FASTA concatenated ~50x to emulate circularity and per-thread coverage set to
`coverage * copy_number / n_extensions`; background at copy number 1, coverage 32.
Benchmark grid: coverage {1,4,16,32} x CN {4,16,32} x breakpoints {0,4,8,16,32} x size
{40kb,160kb,640kb,2.4Mb} x del-prob {0,0.25,0.5,0.75} = 960 amplicons.

### A.4 The count model on the *inference* side

This is the part missing from [README.md](README.md) and it is the part that matters most
for a count-level simulator. CoRAL's `BreakpointGraph.compute_cn_lr`
([breakpoint_graph.py:250](../../third_party/CoRAL/coral/breakpoint/breakpoint_graph.py#L250))
estimates edge copy numbers by maximising a joint likelihood with exactly three ingredients:

| Graph element | Observable | Model |
|---|---|---|
| sequence edge `e` | nucleotide mass `lr_nc` mapped to it | `Normal(mean = var = theta * CN(e) * len(e))` |
| concordant / discordant edge | spanning read count `lr_count` | `Poisson(lambda = theta * CN(e))` |
| every non-telomere node | - | hard balance: seq-edge CN = sum of incident breakpoint-edge CNs |

`theta` is `--normal-cov`, the diploid long-read coverage. Path constraints
(`PathConstraint.path`, `.support`) enter the later cycle-decomposition MILP as
read-supported walks, not into CN estimation.

> [!IMPORTANT]
> A simulator that emits `(nucleotide mass per segment, spanning read count per adjacency,
> support count per path)` can drive CoRAL's estimator and the MILP **without simulating a
> single read**. That is the whole justification for the count-first layering.

### A.5 What is missing for our problem

| Gap | ecSimulator today | Consequence |
|---|---|---|
| haplotype label | absent everywhere | no ground-truth BAF, no allele-specific CN, nothing to score an allele-aware caller against |
| background CNAs | `CN = 2 * occurrences` hardcodes a flat diploid background | the caller never has to separate amplicon signal from a background gain/loss |
| clone mixture | one structure, copy count 1, emulated by scaling coverage | no subclonality, no proportion vector, no deconvolution to test |
| co-existing ecDNA species | amplicons generated independently, scored independently | overlapping ecDNAs sharing segments, the hard case, never appears |
| count-layer noise | none; all noise comes from the read simulator | cannot test the estimator in isolation, and every run costs a read simulation |
| path support | not emitted; CoRAL derives it from reads | long-read multi-junction evidence, the only direct allele evidence, is untestable |
| segmentation | truth segmentation only | no bin-level observation for a segmenter to consume |
| matched normal | absent | nothing to estimate the germline baseline or the bias track from, which is what every real caller does first |
| library budget | coverage is a per-FASTA argument | read counts are not drawn from a shared budget, so the genome-length correction `u -> v` cannot even be expressed |
| event rate | fixed counts per run | no way to sweep mutational burden, and no branch-dependent rate |

Decoil's simulator has the same structural scope and the same two blind spots (no
haplotypes, no clone mixture), so there is nothing to borrow there either.

---

## Part B. The extension

### B.1 One object: a multiset of allele-labeled walks

Fix a segmentation `j = 1..J` (Part B.2, L2b) with lengths `l_j`. Haplotypes `h` in `{A,B}`.

* **Vertex**: `(j, h)`. Two extremities, `(j,h,-)` at the low coordinate and `(j,h,+)` at the
  high one - the same convention as [schema.py](../build_adjacency_graph/schema.py)
  `ORIENT-i`, as CoRAL's `Node(chr, pos, Strand)` with `start_node = REVERSE` /
  `end_node = FORWARD`, and as RCK's `Segment` (START from the RC strand, END from the F
  strand).
* **Reference adjacency**: `(j,h,+) - (j+1,h,-)` for grid-consecutive segments, same `h`.
* **Novel adjacency**: any other extremity pair, carrying an RCK-style `Phasing` label in
  `{AA, AB, BA, BB}` ([structures.py:251](../../third_party/RCK/rck/core/structures.py#L251)).
  A junction lives on one haplotype at each end; `AB`/`BA` is a haplotype-crossing join.
* **Genome**: a multiset of walks, circular (ecDNA) or linear (chromosome), over oriented
  vertices. Multiplicity function `m_G(x)` for any `x` in {vertex, adjacency, path}.

Everything downstream is `m_G` composed with a mixture, then an emission. The A/B label is a
property of the **germline** genome, so it is assigned once at L0 and reused by every clone
and every ecDNA species. This is the assumption AA and ecSimulator have no way to express.

### B.2 Layers

Each layer consumes the previous layer's typed object and returns the next. Any layer can be
swapped for real data - real HATCHet3 CNPs at L1, a real CoRAL `_cycles.txt` at L2 - without
touching the others.

| Layer | Produces | Key parameters |
|---|---|---|
| **L0** grid + germline | 1 kb grid over the `region_bed` whitelist, filtered by mappability; het-SNP positions; one global A/B phasing; phase blocks | SNP density (default 1 per site), phase-block length, switch-error rate |
| **L1** clones | clone tree; per clone `k` an allele-specific CNP `(a_jk, b_jk)` and the novel adjacencies its CNA boundaries imply | `K`, somatic event rate matrix (event type x branch class), event sizes, `u_clones` |
| **L2** ecDNA structures | `S` allele-labeled circular walks `W_s` | ecSimulator parameters + `p_cross` (haplotype-crossing join probability), oncogene target BED |
| **L2b** segmentation | segments = grid cells merged at the union of all L1 and L2 event boundaries | - |
| **L3** mixture | mixture multiplicity `M(x)` over vertices, adjacencies, paths | `u_clones`, `u_ecdna`, `I`, `N`, ecDNA-positive clone set |
| **L4** counts | bin/segment depth, het-SNP allele counts, adjacency `#REF`/`#NOV`, path `#NOV` | `gamma`, `sigma`, `tau`, `theta_bp`, read-length distribution |
| **L5** reads | haplotype-resolved FASTA + NanoSim (long) / ART or Mason (short) | coverage, model |
| **L6** plots | clone-tree page with ordered branch events; one allele-specific CNP page per clone; genome-wide RDR/BAF rows with the adjacency arc panel, and the (BAF, RDR) scatter with adjacency links | bin size, label budget, arc colouring |

L2b matters: because all clone CNAs and all ecDNA breakpoints are placed on the same grid,
"ecDNA overlaps a CNA" and "ecDNA overlaps another ecDNA" need no special handling - every
walk indexes the same segment set and overlap falls out of shared indices.

> [!NOTE]
> The caller does not get the true segmentation. Emit L4 counts on the **1 kb bins** as the
> observation, and the L2b segmentation only as truth. A segmenter is then a thing under
> test, not an input.

### B.3 Mixture algebra

Cell composition: a cell of clone `k` carries genome `G_k` plus `n_s` copies of each ecDNA
species. Write `psi_s` for the expected copies of species `s` per cell; the simple
deterministic form is `psi_s = I * u_ecdna[s]`, restricted to the ecDNA-positive clones.

For any graph element `x` (vertex, adjacency, or path):

```
M(x) = sum_k u_k * [ m_{G_k}(x) + sum_{s in ec(k)} psi_s * m_{W_s}(x) ]
```

Per segment `j`:  `cA_j = M(j,A)`, `cB_j = M(j,B)`, `c_j = cA_j + cB_j`,
`beta_j = cB_j / c_j` (the mixture B-allele fraction in copy-number space).

**Samples.** A run emits one or more tumor samples and always one matched normal. A tumor
sample fixes `u_normal = normal_fraction` and draws the remaining `K-1` entries from
`Dirichlet(alpha)`; the matched normal is `u = e_normal`, so its `M(x)` is the germline genome
and it carries no ecDNA. Both share one L0 phasing and one L2b segmentation, which is what
makes the pair usable the way a real tumor/normal pair is.

### B.3a What ecDNA abundance means, and what it is confounded with

Three quantities multiply before anything is observed. For a segment `j` traversed by
species `s`, the ecDNA contribution to the mixture copy number is

```
  ( sum_{k in ec} u_k )  *  psi_{s,k}  *  m_{W_s}(j)
      cell fraction        copies per      multiplicity of j
      carrying ecDNA       such cell       inside one molecule
```

Bulk depth sees only the product, so the three are not separately identifiable and the
simulator must say which one it is holding fixed.

| Confounded pair | Identifiable combination | What breaks it |
|---|---|---|
| ecDNA-positive cell fraction against copies per positive cell | `phi_s = sum_k u_k * psi_{s,k}`, the mean copies per cell of the *sample* | nothing in bulk depth. Only single-cell counts, or the across-cell variance that random segregation produces (`per_cell_sampling`), separate them |
| `psi_s` against walk multiplicity `m_{W_s}` | `psi_s` up to the walk's primitive scaling | the *relative* multiplicity pattern across segments of one amplicon is identifiable, the global scale is not: one molecule with every segment twice at `psi/2` is indistinguishable from one with every segment once at `psi`. This is the cycle-multiplicity ambiguity AA and CoRAL also have |
| ecDNA copies against a background amplification of the same locus | total copy number only | the junction set, which is circular and balanced for an ecDNA, and the allele-specific pattern. This is the separation the whole project is about |
| per-clone `psi_{s,k}` against clone proportions `u_k` | `phi_s` again, one number per species against `K` unknowns | long reads. A path that uses an ecDNA junction *and* a clone-private junction ties that species to that clone. This is exactly RCK's molecule adjacency group and our `obs/path.tsv`, and it is the only bulk signal that does it |

**The definition.** `psi_{s,k}` is the expected copies of species `s` in a cell of clone
`k`, the biological quantity. `phi_s = sum_k u_k * psi_{s,k}` is the ecDNA burden of the
sample, the observable one. `l3_mixture.abundance_mode` picks which is pinned:
`per_positive_cell` sets `psi` through `num_ecdna_units` and lets `phi` float with the
clone proportions, `per_sample` sets `phi` through `ecdna_burden` and lets `psi` float.
Both are written to `truth/proportions.tsv`, under `KIND` of `ecdna_psi` and
`ecdna_burden`.

> [!IMPORTANT]
> Sweep these one at a time. Varying `num_ecdna_units` changes the observable, so a method
> that looks sensitive to ecDNA abundance may only be sensitive to depth. Varying
> `ecdna_clone_weights` under `per_sample` holds the observable fixed and moves only the
> latent per-clone split, which is the sweep that tells you whether a method recovers
> ecDNA *heterogeneity* or just total amplification. In `per_sample` mode the target is
> exact for the first tumor sample and approximate for any further sample whose clone
> proportions differ, since one `psi` cannot hit a burden target in several mixtures at
> once.

**Length correction.** `u` is a proportion of *cells*, but reads come from genomes, and a clone
with a doubled genome contributes twice the reads at the same cell fraction. With clone genome
length `L_k = sum_j (a_jk + b_jk) * l_j` and `L_normal = 2 * sum_j l_j`, the read proportions
are

```
v_k = u_k * L_k / sum_{k'} u_{k'} * L_{k'}
```

This is MASCoTE's correction
([MixBAMs.py](../../third_party/MASCoTE/src/MixBAMs.py), `computeLengths` and
`computeMixing`), and it is a prerequisite for any fixed total-read budget: without it a
budget spent proportionally to `u` misattributes depth whenever clone ploidies differ. It is
the one thing MASCoTE has that neither AA nor CoRAL models, and it is why `u` and `v` are both
written to `proportions.tsv`.

`N` (number of cells) only enters if you draw per-cell ecDNA counts instead of using `psi_s`
directly: `n_{i,s} ~ NegBinomial(mean = psi_s, dispersion)` over `i = 1..N`, then average.
Do that when you want the over-dispersion that random ecDNA segregation actually produces
(Lange et al. 2022), or when a single-cell layer is wanted later. For the first milestone
the deterministic form is enough and `N` is unused.

### B.4 Emissions

**(a) Segment / bin depth.** With `gamma` = expected read depth per unit copy number per
base, per-base depth on segment `j`:

```
r_j ~ Normal(mean = gamma * c_j, var = gamma * c_j / l_j)
```

which is exactly [simulation.md](simulation.md) step 2, and is the length-aware Gaussian
approximation to averaging `l_j` per-base Poisson draws. Multiplying through by `l_j` gives
nucleotide mass `R_j ~ Normal(gamma*c_j*l_j, gamma*c_j*l_j)` - **the identical model CoRAL
fits**, so emitting `(R_j, l_j)` yields a CoRAL-compatible `lr_nc` for free. Add a
per-bin multiplicative bias `rho_j ~ LogNormal(0, sigma)` for GC/mappability structure; it
is one line and it is the difference between a caller that works on simulated data and one
that works on real data.

**(a') Fixed library budget, over-dispersed.** The Gaussian above is the right emission when
the point of the run is to drive CoRAL's own estimator, but it does not respect a total-read
budget and it has no free dispersion. The default emission therefore spends a budget. With
expected share `w_i = rho_i * c_i * l_i / sum_{i'} rho_{i'} * c_{i'} * l_{i'}`, a point process
that spends exactly `R` reads over `B` bins is a multinomial, `(R_1..R_B) ~ Multinomial(R, w)`,
whose marginals are `Binomial(R, w_i)` and, because `w_i` is `O(1/B)`, `Poisson(R * w_i)`.
Mixing that rate over a Gamma yields the negative binomial:

```
R_i ~ NegBinomial(mean = R * w_i, dispersion = phi)        # Var = mu * (1 + phi * mu)
```

and `gamma` is then *derived*, `gamma = R * E[L] / sum_j c_j * l_j`, not set independently.
The two emissions are the same model at `phi -> 0` up to the Gaussian approximation, so
`depth_model` switches between them without changing anything upstream. The Gamma-Poisson and
beta-binomial mixtures are MacKay, *Information Theory, Inference, and Learning Algorithms*,
Ch. 23 and Ch. 3.

**(b) Het-SNP allele counts.** At het site `t` in segment `j`, with `xi_t` in `{+1,-1}` the
phase indicator (constant within a phase block, flipped at block boundaries and with
per-SNP probability `epsilon`):

```
d_t   ~ Poisson(gamma * c_j)                       # or binomial thinning of r_j
p_t   = beta_j        if xi_t = +1  else 1 - beta_j
b_t   ~ BetaBinomial(d_t, mean = p_t, precision = tau)
```

This is the HATCHet emission, and `xi_t` is what makes the downstream phase-switch posterior
a real inference problem rather than a given.

**(c) Adjacency counts.** For adjacency `e` with mixture multiplicity `M(e)`:

```
#NOV_e   ~ Poisson(theta_bp * M(e))
#REF_v   ~ Poisson(theta_bp * M(ref(v)))           # per extremity v, ref(v) = its reference continuation
```

`theta_bp` is the expected junction-spanning fragments per copy. Derive it rather than
setting it blind: with fragment rate `gamma_frag` per base per copy, minimum anchor `a`, and
read length `L ~ F`, `theta_bp = gamma_frag * E[(L - 2a)_+]`. Under this,
`VAF_v = #NOV/(#NOV + #REF)` has expectation `M(e)/(M(e) + M(ref(v)))`, so the binomial
asserted in [schema.py](../build_adjacency_graph/schema.py) is literally the generative one.

Allele resolution: a spanning fragment is phase-informative only if it also covers a het SNP
with enough overhang. Split by multinomial thinning into `#NOV_A`, `#NOV_B`, `#NOV_U` with
informative probability `pi_phase(e)`, a function of SNP density and read length. **This
single quantity decides whether allele-specific ecDNA calling is identifiable at all, so it
must be a first-class, sweepable parameter.**

**(d) Path support.** For an ordered run `p = (e_1..e_m)` of adjacencies inside a walk, with
genomic span `len(p)`:

```
#NOV_p ~ Poisson(theta_base * M(p) * E[(L - len(p) - 2a)_+])
```

Only reads longer than the span contribute, so multi-junction paths are automatically rarer
than single junctions and read-length N50 becomes a first-class simulator parameter.
Enumerate `p` by sliding a window along each `W_s` up to the read-length support. Paths that
cover a junction *and* a het SNP are the ones that phase a junction directly - emit them
tagged.

### B.5 Constraints and self-checks

Enforced by construction (never as a post-hoc fix):

* **Copy-number balance** at every non-telomere extremity, for every clone and every walk.
* **Generalized infinite sites** as stated in [simulation.md](simulation.md): an extremity
  locus and its grid-adjacent neighbour carry at most one novel adjacency. Implement as a
  used-locus set with rejection during L1/L2 generation. This is RCK's extremity-exclusivity
  constraint.
* **Irreversible LOH**: once a haplotype's copy number at a locus reaches zero it stays zero
  in every descendant clone. Implement by rejecting a gain whose target haplotype is already
  lost at that locus, which is cheaper and less error-prone than repairing the CNP afterwards.
* **Autosomes only**: `chr1 .. chr22`. Sex chromosomes break the two-haplotype vertex
  `(j, h)` and buy nothing for an ecDNA caller, so they are excluded at L0 and never appear.

> [!IMPORTANT]
> Three different region files, easy to conflate. `region_bed` is the **whitelist** the L0
> grid is built on, the same object `plot_adjacency._read_regions` and the
> Universal-Genotyping-Pipeline's `window.tsv.gz:region_id` use. `min_mappability` is a
> per-bin filter applied inside that whitelist. ecSimulator's `low_comp_regions/`
> (`centromere.bed`, `wgMapabilityExcludable.bed`) are **blacklists** and are used only at L2
> to reject candidate amplicon intervals.

Asserted every run (cheap, catches most bugs):

* `c_j` recomputed from the walk multiset equals `c_j` from the clone CNP table;
* `E[#NOV_p] <= min_e E[#NOV_e]` for every `e` in `p`, **per path instance**. It does
  not hold summed over instances of a path *shape*: a foldback can put a window and
  its own reverse complement both into a walk, and since the two are observationally
  identical they share one canonical key while sharing a junction, so the shape's
  multiplicity is twice that junction's. Checking the per-instance form is what
  verifies the span penalty; checking the summed form reports a false positive on
  every foldback;
* total simulated nucleotide mass equals `gamma * sum_j c_j * l_j`;
* every novel adjacency's `Phasing` label is consistent with the haplotypes of the two
  vertices it joins.

### B.6 What to sweep, because it is where identifiability breaks

1. `pi_phase` (SNP density x read length). Below some value, a junction's haplotype is
   unidentifiable from junction-spanning evidence alone and only node balance can recover it.
2. `p_cross`. If no ecDNA has a haplotype-crossing join, an allele-specific caller and a
   total-CN caller are indistinguishable, and the whole project has no signal to find.
3. Proportion geometry: `u_clones` and `u_ecdna` near-uniform, or `psi_s` close between two
   species that share segments, is where deconvolution becomes non-identifiable. Ship a
   config that produces that regime deliberately.
4. Background CNA burden. The stated limitation of AA/CoRAL is a flat diploid background;
   sweeping background CNA fraction from 0 upward reproduces their easy case as a boundary.

---

## Part C. Module layout

```
simulations/src/
  simulation.py   # pipeline policy and the CLI only; one run_* wrapper per layer
  genome.py       # the shared object: Step, Walk, the SV operators, and the
                  #   walk -> (copy number, adjacency, path) derivation
  grid.py         # L0: whitelisted 1 kb grid, het-SNP placement, global A/B phasing
  clones.py       # L1: clone tree -> per-clone CNP + the adjacencies its events imply
  structures.py   # L2: allele-labeled circular walks (ecSimulator logic, ported)
  segments.py     # L2b: common refinement of all event boundaries
  mixture.py      # L3: walks + proportions -> M(x) over vertices, adjacencies, paths
  emit_counts.py  # L4: depth, allele counts, #REF/#NOV, path support
  plots.py        # L6: clone-tree page, per-clone CNP pages, RDR/BAF 1D and 2D panels
  writers.py      # truth and observation writers: UGP .npz, schema tables, RCK, AA
  checks.py       # B.5 assertions, run on every simulation
  io_utils.py     # config loading, aux paths, output directories
simulation.yaml
```

`genome.py` carries no layer logic and is where the inherited idea lives, so L1 and L2
share one definition of what an edit to a genome is and one definition of what an
adjacency is. There is no `config.py`: the YAML is passed around as a plain mapping and
`io_utils.load_config` checks that the blocks the selected steps need are present, which
is enough and keeps the parameter list in exactly one place. The read layer, L5, is the
only one not written; `simulation.run_reads` raises.

Outputs, split so downstream dev can only ever see observations. [README.md](README.md)
gives every column; the point here is which format each file borrows and why:

| | File | Format borrowed from |
|---|---|---|
| obs | `windows/window.tsv.gz`, `window.{rdcount,depth}.npz` | the Universal-Genotyping-Pipeline bulk layout, matrices `bins x samples`, so [read_ugp_outputs.py](../scripts/read_ugp_outputs.py) loads a simulated run unchanged |
| obs | `windows/snp.tsv.gz`, `snp.{Aallele,Ballele,Tallele}.npz` | same, with the matched normal and the tumor samples as columns |
| obs | `adjacency.tsv`, `extremity.tsv`, `path.tsv` | exactly `schema.py` `ADJACENCY_COLUMNS` / `EXTREMITY_COLUMNS` / `PATH_COLUMNS`, the same files GRIDSS2 produces |
| obs | `adjacency_allele.tsv` | `[AID, #NOV_A, #NOV_B, #NOV_U]` sidecar |
| truth | `events.tsv` | one row per somatic event with its branch, its order on that branch, its origin clone and the clones that inherit it |
| truth | `clone_tree.nwk`, `clones.tsv`, `segments.tsv`, `proportions.tsv`, `ecdna.tsv`, `phasing.tsv` | per-clone `(a_jk, b_jk)` and `L_k`; `u`, `v`, `u_ecdna`, `psi_s`; the true phase indicator |
| truth | `walks.walk` | FASTA-like, `>name` then oriented `SID+/-` steps; the readable form of each `W_s` and of each read-supported path |
| truth | `rck/rck.scnt.tsv`, `rck.acnt.tsv`, `rck.adjgroups.tsv` | RCK, so a clone- and haplotype-specific baseline runs on our truth; each path is one molecule adjacency group (`agt=M`) |
| truth | `aa/*_graph.txt`, `*_cycles.txt` | AA format, unchanged, per ecDNA species |
| truth | `adjacency_clone.tsv` | `AID` to its origin clone, the clones sharing it, `PHASING`, and its ecDNA species; the join key the arc colouring needs |
| plots | `clone_tree.pdf`, `clone_cnp.pdf` | one tree page with ordered branch events, one CNP page per clone |
| plots | `rdr_baf_1d.pdf`, `rdr_baf_2d.pdf` | `plot_adjacency_1d` / `plot_adjacency_2d` over `cnplot`, library-size normalised RDR and pooled BAF, arcs coloured by ground-truth clone with one hue reserved for adjacencies in more than one clone |

> [!WARNING]
> Do not add allele columns to `_graph.txt` or `_cycles.txt`. CoRAL's
> `parse_breakpoint_graph` and `score_simulation.py` parse those positionally and will break.
> Allele-specific truth goes in sidecar files, which also keeps CoRAL usable as a
> total-CN baseline on the same simulated data.

---

## Part D. Milestones

**M1 - count layer, no reference genome, no FASTA. Done.** Every table in Part C is
emitted and every assertion in B.5 passes. Deterministic under a seed, and fast enough on
the full autosomal 1 kb grid that a parameter sweep is a loop rather than a cluster job,
because no reads are simulated.

**M2 - generators. Done, with two optional inputs still unwired to data.** L1 and L2 both
generate, on the real GRCh38 grid, with ecSimulator's own GRCh38 masks passed in as
`--blacklist-bed`. `--mappability-bed` and `--snp-vcf` are implemented and optional: with
no mappability track `min_mappability` is not applied and the simulator says so, and with
no panel VCF het sites are drawn at `het_snp_rate`. The per-bin LogNormal bias is applied
unconditionally.

**M3 - reads. Not started.** Build two haplotype FASTAs by applying the phased germline SNPs to hg38,
realise each walk from the correct haplotype, set per-species coverage from `psi_s`, and run
NanoSim / Mason. The same L0-L3 objects remain the truth, so the read pipeline and the count
pipeline are scored against one ground truth by construction.

---

## Part E. Reuse

* **Port, do not import**, ecSimulator's `select_interval_regions`, `assign_bps` and
  `conduct_EC_SV`. 330 lines, script-style with module-level state; the haplotype label has
  to thread through `gInterval` anyway.
* **Reuse verbatim** the AA `_graph.txt` / `_cycles.txt` writers (`ecSim_IO.py`), so CoRAL's
  scorer runs on our output unchanged.
* **Reuse the low-complexity masks** in `ecSimulator/low_comp_regions/` and the oncogene GFFs
  in `ecSimulator/oncolists/`.
* **Ignore AAsim entirely.** Python 2, hardcoded absolute paths, HPV-integration-specific.
* **Port MASCoTE's three ideas**, not its code: `RandomTree` (uniform labelled tree from a
  Prufer sequence, rooted at the normal clone), `Mutation.py`'s event classes (WGD,
  whole-chromosome, arm, focal, applied in a uniformly random order per branch), and
  `MixBAMs.py`'s `computeLengths` / `computeMixing` length correction. It is Python 2 and it
  shells out to BWA, samtools and ART, so none of it is importable. Note that MASCoTE's event
  model takes fixed *counts* split into clonal and subclonal, not rates, and emits only
  tandem duplications and deletions; the Poisson rate matrix generalises the former and
  ecSimulator's SV set supplies the balanced events.
* **RCK ships no simulator.** Verified against `third_party/RCK`: no simulation module, and
  none of its sixteen `console_scripts` generates data. Take its model and its formats.
* **Borrow RCK's vocabulary, not its code**: `Haplotype`, `Phasing` in `{AA,AB,BA,BB,*U}`,
  diploid interval adjacency graph, extremity exclusivity. RCK is the only published method
  that is both clone- and haplotype-specific, so matching its terms keeps the truth files
  legible to anyone who knows it.

---

## Part F. Extending RCK to allele-specific ecDNA cycles

Read off `third_party/RCK/rck/core/ilp_gurobi.py` directly, because the papers do not
state these as restrictions and two of them are absences rather than prohibitions.

### F.1 What RCK's ILP actually is

| Element | Form |
|---|---|
| objective | `min sum_{k,j} len_j * (abs(c^A_jk - a_jk) + abs(c^B_jk - b_jk))` (`define_objective`) |
| variables | per clone: integer segment CN per haplotype; integer CN per adjacency; binaries selecting one `Phasing` and one allele orientation per fragment |
| node constraint | `define_constraints_on_nodes`: segment CN minus incident adjacency CN is `== 0` at a non-telomere vertex and `>= 0` at a declared telomere |
| labeling constraint | `define_constraints_for_novel_labeling`: `sum_ph PP[aid][ph] <= 1` |
| locus constraint | `define_constraints_on_each_location`: reciprocal-location exclusivity, the generalized infinite-sites rule |

### F.2 The two things that are missing, not forbidden

* **A circular component is feasible.** Balance is `== 0` at every non-telomere vertex, and
  nothing requires a component to contain a telomere; telomeres only *permit* excess. An
  ecDNA is a set of vertices that all balance, which the model accepts. Confirmed by
  grep: the ILP contains no cycle, subtour, connectivity, component or Eulerian
  constraint of any kind.
* **No adjacency copy number appears in the objective.** Zero terms. Among all labelings
  that balance and fit the input segment copy numbers, the solver returns whichever it
  reaches first, because the junction copy numbers are unconstrained by data. This is why
  a high-copy amplicon is systematically under-called: parsimony has no reason to put
  copy number on a junction.

So the work is additive. RCK does not have to be weakened to admit ecDNA; it has to be
given (i) a reason to prefer the right junction copy numbers and (ii) a decomposition
step. Neither conflicts with its existing constraints.

### F.3 What genuinely restricts the model

* **One phasing per novel adjacency, globally.** `pp-nov-uniq-dip` caps
  `sum_ph PP[aid][ph]` at 1, and `PP` is the OR over clones, so a junction is `AA`, `AB`,
  `BA` or `BB` and every clone carrying it uses the same one. A junction realised as `AA`
  in some copies and `AB` in others is inexpressible. Our generator never produces that,
  since `p_cross` decides once per junction, but a real BFB or a post-amplification
  recombination can.
* **Self-loops cannot cross haplotypes**, `AB` and `BA` are forced to zero for them.
* **At most one reference adjacency per vertex**, asserted in
  `get_lin_expr_for_node_haplotype`, so the reference backbone is a simple path.
* **Adjacency copy number is capped by the segment bounds**, through the big-M `c_max` in
  `define_big_m_constraints_for_adjacencies_copy_numbers`. An amplicon absent from the
  input segment copy numbers therefore cannot acquire junction copy number either, which
  is why the ecDNA burden has to be folded into the clone karyotypes on export (Part C).
* **No clone proportions.** RCK takes per-clone copy numbers as input and never
  deconvolves, so any count-based term needs `u_k` supplied alongside.

### F.4 The extension, in the order it should be built

1. **Add a count term to the objective.** Keep the ILP linear by fitting junction copy
   number to `#NOV_e / theta_bp` under an L1 deviation, exactly as the segment term
   already does: add `sum_{k,e} w_e * abs(N_ke - #NOV_e / theta_bp)` with `w_e` an inverse
   variance. The exact Poisson log-likelihood CoRAL maximises is concave but not linear,
   so it needs a piecewise-linear approximation or a quadratic objective; the L1 form is
   the cheap first version and reuses the `delta` variable pattern verbatim.
2. **Decompose.** After labeled copy numbers, each clone's labeled interval adjacency
   graph is a copy-number-weighted multigraph whose balanced components are cycles. This
   is the cycle-decomposition MILP CoRAL already solves, run per clone and per haplotype
   rather than on an unphased graph.
3. **Constrain the decomposition with long reads.** RCK's molecule adjacency groups
   (`agt=M`) already encode "these junctions are on one molecule in one clone". They
   currently constrain only the labeling; the same groups constrain which cycles are
   admissible, which is where our `obs/path.tsv` enters.
4. **Relax one phasing per junction**, last and only if needed. Replacing the cap of 1 by
   a per-clone phasing multiset is what admits BFB-style structures, and it is the one
   change that touches an existing assumption rather than adding to it.

---

## References

* Deshpande V, Luebeck J, Nguyen ND, et al. Exploring the landscape of focal amplifications
  in cancer using AmpliconArchitect. Nat Commun 10:392 (2019).
  doi:[10.1038/s41467-018-08200-y](https://doi.org/10.1038/s41467-018-08200-y)
* Zhu K, Jones MG, Luebeck J, et al. CoRAL accurately resolves extrachromosomal DNA genome
  structures with long-read sequencing. Genome Res 34(9):1344 (2024).
  doi:[10.1101/gr.279131.124](https://doi.org/10.1101/gr.279131.124)
* Giurgiu M, et al. Reconstructing extrachromosomal DNA structural heterogeneity from
  long-read sequencing data using Decoil. Genome Res 34(9):1355-1364 (2024).
  doi:[10.1101/gr.279123.124](https://doi.org/10.1101/gr.279123.124)
* Aganezov S, Raphael BJ. Reconstruction of clone- and haplotype-specific cancer genome
  karyotypes from bulk tumor samples. Genome Res 30(9):1274-1290 (2020).
  doi:[10.1101/gr.256701.119](https://doi.org/10.1101/gr.256701.119)
* Zaccaria S, Raphael BJ. Accurate quantification of copy-number aberrations and
  whole-genome duplications in multi-sample tumor sequencing data. Nat Commun 11:4301 (2020).
  doi:[10.1038/s41467-020-17967-y](https://doi.org/10.1038/s41467-020-17967-y)
* Lange JT, et al. The evolutionary dynamics of extrachromosomal DNA in human cancers.
  Nat Genet 54:1527-1533 (2022).
  doi:[10.1038/s41588-022-01177-x](https://doi.org/10.1038/s41588-022-01177-x)
* Yang C, et al. NanoSim: nanopore sequence read simulator based on statistical
  characterization. Bioinformatics 33:1114 (2017).
  doi:[10.1093/bioinformatics/btw753](https://doi.org/10.1093/bioinformatics/btw753)
* ecSimulator: https://github.com/AmpliconSuite/ecSimulator
