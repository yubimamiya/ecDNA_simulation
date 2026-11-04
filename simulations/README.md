# ecsim: allele- and clone-specific ecDNA and SV simulator

![status](https://img.shields.io/badge/status-design%20%2B%20CLI%20template-orange)
![python](https://img.shields.io/badge/python-3.10%2B-blue)
![style](https://img.shields.io/badge/style-ruff-black)
![license](https://img.shields.io/badge/license-internal-lightgrey)

One standalone pipeline that generates a tumor genome as a multiset of haplotype-labelled walks - background CNAs and structural variants accumulated along a random clone phylogeny, plus co-existing circular ecDNA species - and emits, from that single ground truth, 1 kb bin-level read counts and het-SNP allele counts for a tumor sample and its matched normal in Universal-Genotyping-Pipeline `.npz` format, SV adjacency/extremity/path tables in our own `schema.py` format, RCK-formatted clone- and haplotype-specific karyotypes, AA-format breakpoint graphs and cycles that CoRAL's scorer reads unchanged, and PDF reports of the clone tree and every clone's copy-number profile.

## Where this comes from

| Borrowed | From | What exactly |
|---|---|---|
| walk-first structure model | ecSimulator (CoRAL) | segment CN = multiplicity in an oriented circular walk, adjacency = consecutive pair, so copy-number balance holds by construction |
| ecDNA generation loop | ecSimulator (CoRAL) | `compute_interval_sizes`, `select_interval_regions`, `assign_bps`, `conduct_EC_SV`, and the AA-format writers in `ecSim_IO.py` |
| viral-seeded amplicon, read-level grid | AAsim (AmpliconArchitect) | the benchmark design (size x CN x breakpoints x coverage); the code itself is Python 2 and is not reused |
| clone phylogeny + event classes | MASCoTE (HATCHet) | uniform labelled tree from a Prufer sequence, WGD / whole-chromosome / arm / focal event classes applied in random order per branch |
| genome-length correction | MASCoTE (HATCHet) | clone proportions `u` to read proportions `v`, required for any fixed library-size budget |
| data model and file formats | RCK | `Haplotype`, `Phasing` in `{AA, AB, BA, BB}`, extremity exclusivity, `rck.scnt.tsv` / `rck.acnt.tsv` / adjacency groups |
| count likelihood | CoRAL | `Normal(mean = var = theta * CN * len)` per sequence edge, `Poisson(theta * CN)` per breakpoint edge |
| allele emission | HATCHet | `Poisson` site depth, `BetaBinomial` B-allele counts, latent phase indicator |

> [!IMPORTANT]
> RCK ships no simulator. Verified against `third_party/RCK`: no simulation module and no
> simulation entry point among its sixteen `console_scripts`. What RCK contributes here is
> its model and its formats, which is the part worth matching - it is the only published
> method that is both clone- and haplotype-specific, so its vocabulary keeps our truth
> files legible. The SV *generation* comes from ecSimulator (balanced and unbalanced,
> inside a walk) and from MASCoTE's event classes (chromosome, arm, focal).

> [!NOTE]
> MASCoTE has no rate matrix either: `Mutation.py` takes fixed event *counts* split into
> clonal and subclonal, and only produces tandem duplications and deletions. The Poisson
> rate matrix below is a strict generalisation of it, and inversion / translocation /
> foldback are added from ecSimulator's SV set so that novel adjacencies span all four
> orientation signatures.

## Install

```bash
mamba create -n ecsim -c conda-forge -c bioconda \
    python=3.11 numpy scipy pandas pyyaml matplotlib pysam intervaltree
mamba activate ecsim
```

The read layer is optional and only needed with `--reads`:

```bash
# long reads
mamba install -c bioconda nanosim
# short reads
mamba install -c bioconda art
```

Two further dependencies are already in this project and are imported by path, not
installed: `cnplot` for the figures and [build_adjacency_graph/](../build_adjacency_graph/)
for the adjacency panels. `intervaltree` is needed only because ecSimulator's AA-format
writers are reused unchanged and import it; `pysam` only to read a panel VCF.

No build step; the simulator is a package of plain modules under [src/](src/).

## Get started

```bash
cd simulations
REF=../data/COLO320/COLO320DM_0911/GRCh38_reference

# 1. count-level simulation: everything except reads, seconds, no reference FASTA needed
python src/simulation.py \
    -c simulation.yaml \
    -g $REF/hg38.sizes \
    -b $REF/hg38.regions.bed \
    --snp-vcf aux/1kGP_highcov_3202.GRCh38.common.vcf.gz \
    -o runs/demo \
    -v

# 2. same truth, with reads
python src/simulation.py -c simulation.yaml -g $REF/hg38.sizes -b $REF/hg38.regions.bed \
    -o runs/demo_reads --reference-fasta $REF/GRCh38.fa --reads -v

# 3. one layer at a time while developing
python src/simulation.py -c simulation.yaml -g $REF/hg38.sizes -b $REF/hg38.regions.bed \
    -o runs/demo --only grid clones structures segments -v
```

Chromosome naming is GRCh38 with UCSC-style `chr` prefixes throughout, which is what every
file in this project already uses: `hg38.sizes`, `window.tsv.gz`, and ecSimulator's own
`GRCh38_chroms.txt` and `GRCh38_centromere.bed`. `reference: "GRCh38"` is the key those
ecSimulator resources are named by - it ships `GRCh37`, `GRCh38` and `hg19` sets and has no
`hg38` set, so that string is not interchangeable with `hg38`.

Everything numeric lives in [simulation.yaml](simulation.yaml); nothing numeric is settable
from the command line, so a run is reproducible from `(config, aux files, step set)` alone.
Two sweeps are worth running first, because they are where identifiability breaks:
`l2_structures.p_cross` (with no haplotype-crossing join, an allele-specific caller is
indistinguishable from a total-CN caller) and `l4_counts.pi_phase` via `l0_grid.snps_per_bin`
and `l4_counts.read_length_mean`.

## Inputs

| CLI | Required | Content |
|---|---|---|
| `-c/--config` | yes | hyper-parameter YAML, the only source of parameters |
| `-g/--genome-size` | yes | chromosome sizes, two columns, as `.fai` or `.genome`; only `chromosomes` in the config are used |
| `-b/--region-bed` | yes | whitelist of the regions the grid covers, chromosome arms in our runs; a 4th column, when present, becomes `region_id` in `window.tsv.gz` |
| `--snp-vcf` | no | germline SNP panel, e.g. 1kGP phase-3 high-coverage GRCh38 (3202 samples), filtered to common bi-allelic SNVs; absent means het sites are drawn at `het_snp_rate` |
| `--clone-tree` | no | fixed clone tree in Newick, in place of the random Prufer tree |
| `--oncogene-bed` | no | oncogene intervals an amplicon must overlap; required with `require_oncogene_overlap` |
| `--reference-fasta` | no | reference sequence; required only for the read layer |
| `--viral-fasta` | no | viral genome for a human-viral hybrid amplicon |
| `-o/--outdir` | yes | directory for every observation and truth file |

Options that change the model rather than the inputs: `read_type` in `{long, short}` picks the
read-length model (`read_length_mean` / `read_length_n50` against `short_read_length` /
`short_fragment_mean`) and, with `--reads`, NanoSim against ART; `depth_model` in
`{negbinomial, normal}` picks the over-dispersed point process against the Gaussian that CoRAL
itself fits; `per_cell_sampling` picks random ecDNA segregation over a deterministic `psi_s`;
`length_correction` toggles MASCoTE's `u -> v`; `wgd`, `loh_irreversible` and
`enforce_generalized_is` toggle the evolutionary constraints. The rest of the useful
switchboard is the event rate matrix itself: a row set to zero removes that event class.

## Where each sampling step comes from

Every step below is either lifted from an existing simulator, generalised from one, or
new. This table is the audit trail; the step descriptions that follow repeat the pointer
inline.

| Step | Taken from | Exact source | What is new here |
|---|---|---|---|
| S0 grid | - | the `region_bed` whitelist convention of [plot_adjacency.py](../build_adjacency_graph/plot_adjacency.py) `_read_regions` and of the pipeline's `window.tsv.gz:region_id` | autosome-only filter, per-bin mappability filter |
| S0 germline | MASCoTE | `Genomics.HumanGenome.buildHaplotypes`, which inserts germline SNPs into two haplotypes at a given SNP ratio | only het sites are kept, and the A/B label is fixed once and reused by every clone and every ecDNA species |
| S0 phasing | HATCHet | the phase-block and switch-error model behind its BAF emission | the indicator is latent truth, written to `truth/phasing.tsv` rather than assumed known |
| S1 tree | MASCoTE | `Evolution.RandomTree.buildRandom`: a uniform labelled tree decoded from a random Prufer sequence, rooted at the normal clone | branch lengths from a Dirichlet rescaled to mean 1, and a branch class per edge |
| S2 event classes | MASCoTE | `Mutation.mutate` and `Mutation.mutation`; `Genomics.Clone.wgd`, `.wcl`, `.tandemDuplicate`, `.delete`; random within-branch order | the Poisson rate matrix replaces MASCoTE's fixed clonal and subclonal event counts |
| S2 balanced events | ecSimulator | the inversion, translocation and foldback arms of `ecSim_sv_gen.conduct_EC_SV` | applied to chromosome walks, not only to amplicons, because MASCoTE emits only tandem duplications and deletions |
| S2 constraints | RCK | extremity exclusivity, its generalized infinite-sites assumption | a used-locus set with rejection; irreversible LOH needs no code, the walk representation gives it |
| S3 intervals | ecSimulator | `ecSim_sv_gen.compute_interval_sizes` and `select_interval_regions` | bin coordinates, confined to one whitelist region, on the same grid as S2 |
| S3 breakpoints | ecSimulator | `ecSim_sv_gen.assign_bps` | ported as is |
| S3 rearrangement | ecSimulator | `ecSim_sv_gen.conduct_EC_SV`, its run selection, its three deletion guards and the duplication length gate | a haplotype per source interval, switched between intervals with probability `p_cross` and inherited by every copy a rearrangement makes, which is what assigns an RCK Phasing |
| S3 masks | ecSimulator | `low_comp_regions/GRCh38_centromere.bed`, `GRCh38_wgMapabilityExcludable.bed` | passed in as `--blacklist-bed`, used as data |
| S4 segmentation | RCK | `docs/Segments.md`, segments versus fragments; `rck-scnt-process refine` is the inverse | one common refinement over clone CNAs and ecDNA breakpoints at once |
| S5 mixture | HATCHet | the clone proportion vector `u` | the ecDNA term `psi_s`, restricted to a clone subset |
| S5 per-cell ecDNA | Lange et al. 2022 | random ecDNA segregation at mitosis | NegBinomial per-cell counts averaged over `num_cells` |
| S6 length correction | MASCoTE | `MixBAMs.computeLengths` and `MixBAMs.computeMixing` | reused as is; it is what makes a fixed read budget correct |
| S7 bin counts | CoRAL | `breakpoint_graph.compute_cn_lr`, `Normal(mean = var = theta * CN * len)` per sequence edge | the fixed-budget multinomial and its Gamma-Poisson over-dispersion, offered as the default |
| S8 allele counts | HATCHet | Poisson site depth and a beta-binomial B-allele count | the latent phase indicator from S0 enters here |
| S9 adjacency counts | CoRAL | `compute_cn_lr`, `Poisson(theta * CN)` per breakpoint edge | `theta_bp` derived from fragment rate, anchor and read length rather than set |
| S9 paths | RCK | `utils/adj/long_reads.infer_labeling_constraints` and `docs/AdjacencyGroups.md` molecule groups | the span penalty, so a multi-junction path is automatically rarer than a single junction |
| S10 reads | ecSimulator, MASCoTE | `run_nanosim.py`, `run_mason.py`; MASCoTE's ART interface | not implemented |
| S11 plots | cnplot, this project | [plot_adjacency.py](../build_adjacency_graph/plot_adjacency.py) `plot_adjacency_1d` and `plot_adjacency_2d` | arcs coloured by ground-truth origin clone |
| AA output | ecSimulator | `ecSim_IO.write_bpg_file` and `write_cycles_file` | called unchanged, so CoRAL's scorer reads our truth as is |

> [!NOTE]
> Only two things are reused as running code: ecSimulator's AA writers and, in spirit,
> MASCoTE's length correction. Everything else is ported. ecSimulator's SV generator is
> script-style with module-level state and its `gInterval` has nowhere to put a
> haplotype; MASCoTE is Python 2 and shells out to BWA, samtools and ART. The function
> names above are where to look when a behaviour here needs checking against the
> original.

## Generative model

Sampling proceeds in the order below. `(.)` names the config block that parameterises the
step. Only autosomes `chr1 .. chr22` are simulated.

**S0. Grid and germline** (`l0_grid`). Tile the intervals of `region_bed` into `bin_size`
bins, keeping only chromosomes listed in `chromosomes`, and drop bins whose mappability is
below `min_mappability`.

> [!IMPORTANT]
> `region_bed` is a **whitelist**: the grid exists only inside it, exactly as in
> `plot_adjacency._read_regions` and in the Universal-Genotyping-Pipeline, whose
> `window.tsv.gz:region_id` names the whitelisted region each bin came from. It is not an
> exclusion mask. The blacklists are separate and are applied inside S3, where ecSimulator's
> own `centromere.bed` and `wgMapabilityExcludable.bed` reject candidate amplicon intervals;
> `min_mappability` is a third, per-bin filter. Setting `restrict_to_regions: false` tiles
> whole chromosomes instead and is only for debugging.

Take het sites from the SNP panel, keeping bi-allelic SNVs with `min(AF, 1-AF) >= panel_af_min`, and
thin to `snps_per_bin` per retained bin. Assign each site a *true* haplotype label, so that
`A` and `B` are fixed once, globally, and reused by every clone and every ecDNA species.
Partition the genome into phase blocks of mean length `phase_block_length`; the phase
indicator `xi_t` in `{+1,-1}` is constant inside a block, flips between blocks, and flips
again per site with probability `switch_error_rate`.

**S1. Clone tree** (`l1_clones`). Draw a uniform labelled tree on `num_clones` nodes from a
random Prufer sequence and root it at the normal clone; branch lengths
`t ~ Dirichlet(branch_length_dirichlet_alpha)` over the `K-1` edges. Classify each edge as
`trunk` (incident to the root), `leaf`, or `internal`.

**S2. Somatic events** (`l1_clones`). For branch `e` and event type `m`, draw the count from
the rate matrix:

```
n_{e,m} ~ Poisson( lambda[m][class(e)] * t_e )
```

and apply the `sum_m n_{e,m}` events of that branch in a uniformly random order to the parent
clone's genome, in preorder from the root. Focal event lengths are
`max(focal_size_min, Normal(focal_size_mean, focal_size_sd))`; targets are drawn uniformly
over the active haplotype-specific sequence. `wgd` doubles every chromosome copy;
`whole_chrom_loss` / `arm_loss` / `focal_loss` delete, `arm_gain` / `focal_gain`
tandem-duplicate, `inversion` reverse-complements an interval (two reciprocal novel
adjacencies, `++` and `--`), `translocation` moves an interval to another locus - crossing to
the other haplotype with probability `p_cross`, which is what makes a `Phasing` of `AB` or
`BA` - and `foldback` is a duplication composed with an inversion. Every candidate event must
pass, or be redrawn up to `max_event_attempts` times:

- **generalized infinite sites**: neither new extremity locus, nor its `is_neighbour_bins`
  grid neighbours, may already carry a novel adjacency. This is RCK's extremity-exclusivity
  constraint.
- **irreversible LOH** (`loh_irreversible`): a locus whose haplotype copy number has reached
  zero can never be regained, so gains targeting a lost haplotype are rejected.
- **copy cap**: no per-haplotype background copy number above `cna_max_copy`.

**S3. ecDNA structures** (`l2_structures`). For each of `num_species` species, run the ported
ecSimulator loop: split `target_size` into `num_intervals` interval sizes clamped to
`[min_interval_size, max_interval_size]`; rejection-sample reference intervals, rejecting mask
overlap, `N` runs, chromosome-boundary crossings and (unless `allow_interval_reuse`) already
used coordinates (with `nest_species`, every species after the first is instead drawn inside
the first species' intervals at `nest_size_fraction` of `target_size`, so its reference
sequence is a subset of the first one's: a nested ecDNA; `nest_same_haplotype` also starts each
nested species on the first species' starting haplotype); cut them at `num_breakpoints`
uniform positions at least `min_segment_size`
from a piece end; circularise into a walk `W`; then iterate `ceil(num_breakpoints/2)` times,
each time taking a contiguous run (uniform start, length `1 + Poisson(ceil(log2 |W|) - 1)`)
and applying a deletion under the three `del_*` guards, or an independent Bernoulli
combination of `trans`, `dup` (gated by `dup_max_length_factor`) and `inv`, with `fback`
forcing `dup + inv`. Then label the walk, which assigns every novel adjacency a `Phasing` in
`{AA, AB, BA, BB}`. With `hap_labels: inherit` (the default in `simulation.yaml`), the
haplotype belongs to the source interval: draw the first interval's haplotype uniformly and
switch it between consecutive intervals with probability `p_cross`; every step then takes the
haplotype of the original segment it copies. A molecule is cut from one haplotype per piece,
and a duplication, inversion or fold-back copies a segment together with its SNPs, so each
junction has one phasing however often the walk traverses it, and a fold-back joins a
segment to its own inverted copy (AA or BB). Crossings come from the switches between
intervals and from rearrangements that join pieces of different haplotypes. With
`hap_labels: per_step`, the labels of runs made before this key existed (a config without it
reads as `per_step`), the opening haplotype is flipped at every step of the rearranged walk
with probability `p_cross`. A duplicated or folded copy is then labelled afresh, which gives
one junction several phasings (AA on one copy, BB on another) and fold-backs across the
haplotypes (AB): both need the same breakpoint to arise twice, independently, which a cell
almost never does. Both modes make the same random draws, so a seed gives the same walks
under either and only the haplotypes differ. The same infinite-sites locus set as S2 applies,
so a clone CNA boundary and an ecDNA breakpoint can never collide.

**S4. Segmentation** (`l2b_segments`). Cut the grid at the union of every S2 and S3 event
boundary; merge pieces shorter than `min_segment_bins`. This gives segments `j = 1..J` with
lengths `l_j`. Because all clone CNAs and all ecDNA breakpoints are placed on one grid,
"ecDNA overlaps a CNA" and "ecDNA overlaps another ecDNA" need no special handling - every
walk indexes the same segment set and overlap falls out of shared indices.

> [!NOTE]
> The true segmentation is truth, never input. Observations are emitted on the 1 kb bins, so
> a segmenter is a thing under test rather than something the simulator hands over.

**S5. Mixture** (`l3_mixture`). ecDNA abundance is two numbers, not one, because three
quantities multiply before anything is observed: the fraction of cells carrying ecDNA, the
copies each such cell carries, and the multiplicity of a segment inside one molecule.
`psi_{s,k}` is the expected copies of species `s` in a cell of clone `k`, the biological
quantity; `phi_s = sum_k u_k * psi_{s,k}` is the sample's ecDNA burden, and is the only one
bulk depth constrains. `abundance_mode` picks which is pinned - `per_positive_cell` sets
`psi` via `num_ecdna_units` and lets `phi` follow the clone proportions, `per_sample` sets
`phi` via `ecdna_burden` and lets `psi` follow. `ecdna_clone_weights` makes `psi` differ
between clones, which is what ecDNA heterogeneity is. Both are written to
`truth/proportions.tsv`. See simulator_design.md B.3a for the full confounding table.

Per tumor sample draw clone proportions `u` with
`u_normal = normal_fraction` and the remaining `K-1` entries from
`Dirichlet(proportion_dirichlet_alpha)`; the matched normal sample is `u = e_normal`. ecDNA
abundance per ecDNA-positive cell is `psi_s = num_ecdna_units * u_ecdna[s]`, or
`n_{i,s} ~ NegBinomial(psi_s, per_cell_dispersion)` averaged over `num_cells` cells when
`per_cell_sampling` is set. For any graph element `x` - a vertex `(j,h)`, an adjacency, or a
path:

```
M(x) = sum_k u_k * [ m_{G_k}(x) + sum_{s in ec(k)} psi_s * m_{W_s}(x) ]
```

Per segment: `cA_j = M(j,A)`, `cB_j = M(j,B)`, `c_j = cA_j + cB_j`, `beta_j = cB_j / c_j`.

**S6. Library budget** (`l3_mixture`, `l4_counts`). Clone `k` has genome length
`L_k = sum_j (a_jk + b_jk) * l_j`, with `L_normal = 2 * sum_j l_j`. Reads are drawn from
genomes, not from cells, so the clone proportions must be corrected to read proportions:

```
v_k = u_k * L_k / sum_{k'} u_{k'} * L_{k'}
```

which is MASCoTE's correction and is exactly what makes a fixed total-read budget consistent.
The expected depth per copy per base then follows from the budget rather than being set blind:
`gamma = library_size * read_length_mean / sum_j c_j * l_j`.

**S7. Total read counts** (`l4_counts`). Per bin `i`, draw a multiplicative GC/mappability bias
`rho_i ~ LogNormal(0, sigma)` and set the expected share of the budget

> [!IMPORTANT]
> That bias is a *spatially correlated* field, white noise smoothed to
> `bias_correlation_length` and renormalised so its marginal sd stays `sigma`. The correlation
> matters more than the magnitude. An i.i.d. per-bin bias shrinks as `1/sqrt(n)` when bins are
> aggregated, so at 1 Mb a `sigma` of 0.1 laid down i.i.d. at 1 kb contributes a third of one
> percent and is invisible at the scale anyone segments or plots at; real coverage bias is a
> smooth wave in GC, replication timing and mappability and survives aggregation. Raising
> `nb_dispersion` does not fix this, because at a few reads per 1 kb bin the negative binomial
> is already within ten percent of Poisson and that excess averages away too. Set
> `bias_correlation_length: 0` for the i.i.d. behaviour.

```
w_i = rho_i * c_i * l_i / sum_{i'} rho_{i'} * c_{i'} * l_{i'}
```

A point process that spends a fixed budget `R = library_size` is a multinomial,
`(R_1..R_B) ~ Multinomial(R, w)`, whose marginals are `Binomial(R, w_i)` and, since `w_i` is
tiny, `Poisson(R * w_i)`. Mixing that rate over a Gamma gives the over-dispersed form the
simulator uses by default:

```
R_i ~ NegBinomial( mean = R * w_i, dispersion = nb_dispersion )     # Var = mu * (1 + phi * mu)
```

With `renormalise_to_budget` the realised counts are rescaled so the total is exactly `R`.
Setting `depth_model: normal` instead gives `R_j ~ Normal(gamma*c_j*l_j, gamma*c_j*l_j)`, the
identical model CoRAL's `compute_cn_lr` fits, which is the right choice when the point of the
run is to drive CoRAL's estimator. Bin depth is `R_i * read_length / l_i`.

**S8. Allele counts** (`l4_counts`). At het site `t` in segment `j`:

```
d_t ~ Poisson( gamma * c_j )                       # or binomial thinning of R_i
p_t = beta_j            if xi_t = +1  else  1 - beta_j
b_t ~ BetaBinomial( d_t, mean = p_t, precision = bb_precision )
a_t = d_t - b_t
```

`xi_t` from S0 is latent, so recovering the phase is part of the inference problem rather
than something the simulator gives away.

**S9. Adjacency, extremity and path counts** (`l4_counts`). The expected number of
junction-spanning fragments per copy is derived, not set: with fragment rate `gamma_frag` per
base per copy, anchor `min_anchor = a` and read length `L` from the `read_type` model,
`theta_bp = gamma_frag * E[(L - 2a)_+]`. Then

```
#NOV_e ~ Poisson( theta_bp * M(e) )                        # per novel adjacency
#REF_v ~ Poisson( theta_bp * M(ref(v)) )                   # per extremity, reference continuation
#NOV_p ~ Poisson( gamma_frag * M(p) * E[(L - len(p) - 2a)_+] )   # per path, span len(p)
```

so `VAF_v = #NOV / (#NOV + #REF)` has expectation `M(e) / (M(e) + M(ref(v)))`, and
multi-junction paths are automatically rarer than single junctions - read-length N50 becomes a
first-class parameter. Paths are enumerated by sliding a window of up to
`max_path_junctions` junctions along each walk. A spanning fragment resolves the haplotype
only if it also covers a het SNP with enough overhang, so each `#NOV_e` is split by
multinomial thinning into `#NOV_A`, `#NOV_B`, `#NOV_U` with informative probability
`pi_phase(e)`.

**S10. Reads, optional** (`l5_reads`). Build two haplotype FASTAs by applying the phased
germline SNPs to the reference, realise each clone genome and each walk from the correct
haplotype, set per-genome coverage from `v_k` and `psi_s`, and run NanoSim (`read_type: long`,
`-dna_type circular` for the walks) or ART / Mason (`read_type: short`). The S0-S5 objects
remain the truth, so the read pipeline and the count pipeline are scored against one ground
truth by construction.

**S11. Plots** (`l6_plots`). Drawn with `cnplot` 0.1.1 primitives through
[build_adjacency_graph/plot_adjacency.py](../build_adjacency_graph/plot_adjacency.py), not a
new plotter, so a simulated run and a real GRIDSS2 run produce the same figure. Bin-level
RDR is library-size normalised against the matched normal,

```
RDR_i = (R_i^tumor / sum_i R_i^tumor) / (R_i^normal / sum_i R_i^normal)
```

and bin BAF is pooled over the het sites in the bin, `BAF_i = sum_t b_t / sum_t d_t`, never
folded to the minor fraction: the B count is taken under the latent phase indicator, so its
scatter between `beta` and `1 - beta` across phase blocks is exactly what an allele-specific
caller has to resolve. Arcs
are coloured by the ground-truth origin clone of each adjacency, joined from
`truth/adjacency_clone.tsv` on `AID`, with one reserved hue for any adjacency carried by more
than one clone; `arc_color_by: orient` falls back to the four orientation signatures.

## Outputs

The demo runs `runs/demo5_cycle1_ecdna/` to `runs/demo8_nestedcycles_ecdna/`, including
observations, truth, subgraphs, RCK outputs and plots, are kept in version control as
validation fixtures. demo3 and demo4 are no longer tracked; RCK keeps their truth (and demo3's
subgraph) in its `tests/ecdna/data/`. Other generated runs and `.DS_Store` files remain ignored.

### Observations, UGP `.npz` layout

Byte-compatible with `bulk_genotyping` output, so [scripts/read_ugp_outputs.py](../scripts/read_ugp_outputs.py)
loads a simulated run with no changes. Matrices are `bins x samples` in `sample_ids.tsv`
order, with the matched normal and the tumor samples as columns.

```
<OUTDIR>/obs/windows/sample_ids.tsv      SAMPLE sample_id dataset_id sample_type assay_type rdr_base_dataset_id
<OUTDIR>/obs/windows/window.tsv.gz       #CHR START END region_id seg_id is_loh
<OUTDIR>/obs/windows/window.rdcount.npz  mat: int32, starting reads per bin
<OUTDIR>/obs/windows/window.depth.npz    mat: float32, mean depth per bin
<OUTDIR>/obs/windows/window.rdr.npz      mat: float32, library-size normalised RDR, tumor columns only
<OUTDIR>/obs/windows/snp.tsv.gz          #CHR POS POS0 START END GT PHASE region_id seg_id ...
<OUTDIR>/obs/windows/snp.Tallele.npz     mat: int32, d_t
<OUTDIR>/obs/windows/snp.Ballele.npz     mat: int32, b_t
<OUTDIR>/obs/windows/snp.Aallele.npz     mat: int32, a_t
```

Coordinates are 0-based half-open, as in the pipeline: `START`/`END` in `window.tsv.gz`,
`POS0` beside the 1-based `POS` in `snp.tsv.gz`.

> [!WARNING]
> `window.rdr.npz` is a per-bin ratio of read *starts*, and at 1 kb with a long-read
> length model most bins hold very few reads, so a sizeable fraction of bins divide by a
> normal count of zero and come back NaN. That is the same sparsity real data has, which
> is why the pipeline itself only reports RDR on merged bins. Use `window.depth.npz` at
> 1 kb and aggregate before taking a ratio; the simulator's own figures aggregate to
> `l6_plots.cnp_bin_size` first for exactly this reason.

### Observations, SV tables

Exactly the columns of [build_adjacency_graph/schema.py](../build_adjacency_graph/schema.py),
the same files a GRIDSS2 run produces, so downstream code cannot tell a simulated input from
a real one:

```
<OUTDIR>/obs/adjacency.tsv         AID EID-1 #CHR-1 START-1 END-1 ORIENT-1 EID-2 #CHR-2 START-2 END-2 ORIENT-2 #NOV
<OUTDIR>/obs/extremity.tsv         EID #CHR START END POS0 #REF #NOV VAF
<OUTDIR>/obs/path.tsv              PID PATH NSTEP #NOV
<OUTDIR>/obs/adjacency_allele.tsv  AID #NOV_A #NOV_B #NOV_U
```

`PATH` serialises an ordered walk as `EID@ORIENT` steps joined by `,`, where `ORIENT` is `-`
at a segment's low-coordinate extremity and `+` at its high one. A walk of `k` segments has
`2k` steps: steps `(2i, 2i+1)` are the two extremities of one traversed segment, steps
`(2i+1, 2i+2)` are one adjacency. The same `EID` twice with different `ORIENT` is a foldback,
not an error.

### Truth, structures and paths

The long-read supported walks are also written in the compact assembly-graph form, over
segment ids rather than extremity ids:

```
<OUTDIR>/truth/walks.walk
>ecdna1  psi=12.0  circular=true  support=184
seg0012+,seg0013-,seg0117+,seg0012+
>path0007  support=21  spans=2
seg0117+,seg0012+,seg0013-
```

`+` is the segment in reference orientation, `-` is its reverse complement; a circular record
closes from the last step back to the first.

### Truth, RCK format

```
<OUTDIR>/truth/rck/rck.scnt.tsv    chr start end extra, extra carries cn={'c1':{'A':int,'B':int},...}
<OUTDIR>/truth/rck/rck.acnt.tsv    aid chr1 coord1 strand1 chr2 coord2 strand2 extra,
                                   extra carries cn={'c1':{'AA':int,'AB':int,'BA':int,'BB':int},...}
<OUTDIR>/truth/rck/rck.adjgroups.tsv  gid aids extra, extra carries agt=M (molecule group)
```

RCK files use 1-based, inclusive coordinates; the simulator's are 0-based, half-open.
A segment `[start, end)` is written to `rck.scnt.tsv` as `start + 1`, `end` (the 1-based
inclusive range `[start + 1, end]`, equivalently half-open `[start + 1, end + 1)`), so
neighbouring segments satisfy `next.start == previous.end + 1`. Each `coord1` / `coord2` in
`rck.acnt.tsv` is the 0-based breakpoint base plus 1: a `+` end then equals the `end` of the
segment it closes and a `-` end the `start` of the segment it opens. Balanced
rearrangements (inversions, translocations) that do not change copy number can fall inside
an `rck.scnt.tsv` segment; RCK's preprocessing splits segments at adjacency positions.

Each path from S9 is one RCK molecule adjacency group: the set of novel adjacencies a single
long read spans, which must be realised in one clone. That is the direct analogue of our
`path.tsv` and the reason the two formats carry the same information.

> [!IMPORTANT]
> In `truth/rck/` the ecDNA burden is folded into the clone karyotypes: an ecDNA-positive
> clone carries `round(psi_s)` extra copies of each species it holds, on the segments that
> species traverses and on the junctions it uses. RCK has no notion of an extrachromosomal
> element, so a clone is one karyotype and every copy a cell carries must appear in that
> clone's copy numbers. Leaving the amplicon out makes its junctions unsupportable, since
> node balance then has no copy number to attach them to. The unfolded, chromosome-only
> clone profile is still available in `truth/clones.tsv`, and `truth/ecdna.tsv` keeps
> `psi_s` separately.

These three files are a complete RCK input set:

```bash
python -m rck.rck_run \
    --scnt            <OUTDIR>/truth/rck/rck.scnt.tsv \
    --adjacencies     <OUTDIR>/truth/rck/rck.acnt.tsv \
    --adjacency-groups <OUTDIR>/truth/rck/rck.adjgroups.tsv \
    --clone-ids clone1,clone2,clone3 --workdir rck_out
```

RCK as published does not import on a current scientific-Python stack, through no fault of
the input. Three shims are needed, all applied from outside so RCK's source stays
untouched: `pyvcf3` supplies the `vcf` module PyVCF no longer provides;
`networkx.connected_component_subgraphs` was removed in networkx 2.4 and must be restored
with the replacement networkx's own deprecation note gives; and modern `gurobipy` ships no
top-level `gurobi` module and moved `addConstr(lhs, sense, rhs, name)` to `addLConstr`.
Putting a `gurobi.py` alias and a `sitecustomize.py` carrying the other two patches on
`PYTHONPATH` is enough.

> [!NOTE]
> Feeding RCK the simulator's own `rck.scnt.tsv` is the perfect-input case: it asks
> whether RCK can recover haplotype-specific *adjacency* copy numbers given exact segment
> copy numbers. For an end-to-end benchmark, run a segment caller on `obs/` first and feed
> its output through `rck-scnt-x2rck` instead.

### Truth, AA format

One pair per ecDNA species, unchanged, so `third_party/CoRAL/coral/scoring/score_simulation.py`
scores a reconstruction against it at its usual 100 bp endpoint tolerance:

```
<OUTDIR>/truth/aa/<species>_graph.txt
SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped
sequence    chr1:1000-    chr1:5000+    8.0    4    4001    0
BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, ...
discordant  chr1:5000+->chr1:1000-    2.0    2    None    None

<OUTDIR>/truth/aa/<species>_cycles.txt
```

> [!WARNING]
> Do not add allele columns to `_graph.txt` or `_cycles.txt`. CoRAL's
> `parse_breakpoint_graph` and `score_simulation.py` parse them positionally and will break.
> Allele-specific truth goes in the RCK files and the sidecars, which also keeps CoRAL usable
> as a total-CN baseline on the same simulated data.

### Truth, mixture graph (AA format)

`truth/aa/<species>_graph.txt` describes one molecule. A method run on the sample sees the
amplicon's mixture: every species at its copies per cell plus the background genome. Graph-level
benchmark metrics (AA's error-free reconstruction, CoRAL's breakpoint-graph accuracy, segment
copy-number error) need that mixture. [truth_mixture.py](truth_mixture.py) builds it from the
truth tables:

```
python simulations/truth_mixture.py <OUTDIR> [--sample tumor1] [--outdir DIR]

<OUTDIR>/truth/aa/mixture_amplicons.tsv           amplicon species intervals sample ... files
<OUTDIR>/truth/aa/mixture_amplicon<N>_graph.txt   sequence / concordant / discordant edges of the mixture
<OUTDIR>/truth/aa/mixture_amplicon<N>_cycles.txt  intervals, segments, one cycle per species (Copy_count = PHI)
<OUTDIR>/truth/aa/mixture_amplicon<N>_segments.tsv  chrom start end cn cn_a cn_b
```

- **Amplicons** follow ecSimulator, which simulates each amplicon on its own and writes one
  `_amplicon<N>_graph.txt` and `_cycles.txt` per amplicon, with no joint graph. An amplicon here
  is a group of species whose intervals overlap or abut: demo6's two species are two amplicons,
  demo7's nested pair is one.
- **Segments** are the amplicon's intervals, cut at every species segment boundary, every
  `segments.tsv` boundary and every background breakend inside them. A boundary with neither a
  junction nor a copy-number change is dropped, since no method could find it.
- **Copy numbers.**
  - Sequence edges carry the mixture total per cell: Σ_clones U × (a + b) + Σ_species PHI ×
    coverage.
  - Discordant edges carry Σ_species PHI × traversals, plus the background junctions with an end
    inside the amplicon (Σ_clones U × copies, from `rck.acnt.tsv`).
  - Concordant edges carry what node balance leaves.
  - `_segments.tsv` has the allele copy numbers, which the AA graph cannot hold (see the warning
    above). They are known for the first tumor sample only, because `segments.tsv` describes that
    sample.

The graph keeps the AA layout and coordinates (1-based, inclusive), so AmpliconArchitect's and
CoRAL's tools read it as they read the per-species truth.

For RCK's graph route (every decomposer on the same graph; RCK `results/graph_route/`) three
opt-in options give the oracle graph the read information an inferred graph has. Without them
the files are byte-identical:

```
python simulations/truth_mixture.py <OUTDIR> --outdir DIR [--reads-per-copy 6.5] [--depth-per-copy D] [--path-constraints]
```

- `--reads-per-copy R`: NumberOfReadPairs = round(CN × R) on concordant and discordant edges.
- `--depth-per-copy D`: AverageCoverage = CN × D on sequence edges.
- `--path-constraints`: the long reads of `obs/path.tsv` whose junctions are all discordant edges
  of the mixture become CoRAL 3.1.1 `path_constraint` lines (steps placed on the amplicon's
  breakends within 1 bp; a read starting or ending off the graph keeps the segment it leaves or
  enters by). The graph is then written in CoRAL's sort order, because `coral cycle` re-sorts
  sequence and concordant edges without renumbering path constraints.
  `mixture_amplicon<N>_path_constraints.tsv` lists each constraint's read and junctions.

### Truth, events and profiles

```
<OUTDIR>/truth/events.tsv       VERTEX_S VERTEX_T ORDER EVENT TYPE #CHR START END HAP
                                DELTA_A DELTA_B SIZE BRANCH_CLASS EID SHARED_CLONES
                                IS_ECDNA SPECIES
<OUTDIR>/truth/clone_tree.nwk   the sampled tree, branch lengths t_e
<OUTDIR>/truth/clones.tsv       per clone k and segment j: a_jk, b_jk, genome length L_k
<OUTDIR>/truth/segments.tsv     the L2b segmentation with CN_A, CN_B of the mixture
<OUTDIR>/truth/proportions.tsv  per sample: u_k, corrected v_k, u_ecdna, psi_s
<OUTDIR>/truth/ecdna.tsv        per species: origin mode, segment count, breakpoint count, psi_s
<OUTDIR>/truth/phasing.tsv      per het site: true haplotype of the ALT allele, xi_t, phase block
<OUTDIR>/truth/adjacency_clone.tsv  AID ORIGIN_CLONE SHARED_CLONES N_CLONES PHASING
                                IS_ECDNA SPECIES
```

`adjacency_clone.tsv` is the join key the plots use: it maps every `AID` in `obs/adjacency.tsv`
to the clone the junction arose in, so an arc can be coloured by its true origin and an
adjacency with `N_CLONES > 1` can be drawn in the shared hue. `PHASING` is the junction's most
common phasing. A run made with `hap_labels: per_step` can traverse one junction with several
phasings; `truth/rck/rck.acnt.tsv` has all of them, per clone, and `verify_subgraph.py` and RCK's
evaluation read them from there.

One row per event, keyed by the tree edge `VERTEX_S -> VERTEX_T` it sits on and ordered within
that edge, so this table is the complete record the tree figure deliberately does not try to
be. `EVENT` renders as `<chr>:<s>-<t>:a+2|b-1`, meaning the A allele gains two copies and the B
allele loses one; a balanced event names its type instead, since it changes no copy number.
ecDNA gains appear as `ecdna_insertion` rows carrying that species' own operation sequence, on
the edge into the first clone to carry it. `SHARED_CLONES` lists every clone that inherits the
event, so an event private to one clone and an event on the trunk are distinguishable without
walking the tree.

### Reports

```
<OUTDIR>/plots/clone_tree.pdf        one page, root at the top; each edge carries that branch's
                                     events in applied order as <chr>:<s>-<t>:a+2|b-1, with a
                                     balanced event naming its type in place of the deltas, and
                                     each ecDNA species' operation sequence in the footer
<OUTDIR>/plots/clone_cnp.pdf         one page, every clone stacked as one row of cnplot's
                                     integer CNP, coloured by joint (a, b) state, proportions
                                     beside each row, ecDNA footprint marked above
<OUTDIR>/plots/ecdna_structures.pdf  one page per ecDNA species, segment copy number above its
                                     junction arcs on one axis, restricted to the reference
                                     intervals that species draws on, chr positions in Mb
<OUTDIR>/plots/rdr_baf_1d.pdf        per tumor sample; genome-wide RDR and BAF rows on one
                                     shared cnplot.GenomeAxis with the adjacency arc panel
                                     aligned beneath, arcs coloured by ground-truth clone
<OUTDIR>/plots/rdr_baf_2d.pdf        per tumor sample; bins in (BAF, RDR) space, each adjacency
                                     a link between the two bins its extremities fall in
```

Every page is drawn through `cnplot` and
[plot_adjacency.py](../build_adjacency_graph/plot_adjacency.py), never a bespoke plotter, so a
simulated run and a real GRIDSS2 run give the same figure.

> [!IMPORTANT]
> The amplicon pages pass `collapse_gaps=True`, which drops the space between whitelisted
> regions so the axis spans only the intervals themselves. The genome-wide pages keep
> `collapse_gaps=False`, where true genomic spacing is what makes distances comparable. A 2 Mb
> amplicon on a non-collapsed whole-chromosome axis is a sliver, which is the whole reason the
> zoomed pages exist.

### Subgraph phase blocks (`subgraph_construct.py`)

`subgraph_construct.py` builds RCK-ready breakpoint subgraphs from a run's `obs/` (see
[subgraph_construct.md](subgraph_construct.md) for every output). Two of its files describe the
phase blocks, the `--phase-block-size` grid (default 1 Mb, the simulator's
`phase_block_length`) at whose boundaries the observed A/B labels may flip:

```
<out-dir>/<amplicon>/phase_blocks.tsv    one row per phase block touched by a segment edge or a
                                         junction-end flank of the subgraph: phase_block, votes_same,
                                         votes_flip, orientation (1 as observed, -1 flipped, 0 no
                                         votes), n_snps (SNPs inside the subgraph's spans),
                                         status (voted / no_votes)
<out-dir>/<amplicon>/segment_blocks.tsv  one row per (segment edge, phase block it overlaps),
                                         phantom 1 bp segments (seg_hap no_span) excluded
```

`segment_blocks.tsv` columns:

| Column | Meaning |
|---|---|
| `NODE_1`, `NODE_2`, `CHROM_1`, `POS_1`, `POS_2` | the parent edge, exactly as in `edges.tsv` |
| `edge_index` | the parent edge's 0-based row in `edges.tsv` |
| `phase_block`, `piece_start`, `piece_end`, `piece_length` | the block and the piece, half-open `[piece_start, piece_end)`; the pieces of an edge tile `[min(POS_1, POS_2), max(POS_1, POS_2))` exactly |
| `n_snps`, `A_count_obs`, `B_count_obs` | SNPs and allele reads in the observed phase, before any flip |
| `orientation` | the block's orientation from `phase_blocks.tsv` |
| `A_count`, `B_count`, `BAF` | after applying the orientation (unchanged when it is 0) |
| `CN_TOTAL`, `CN_A`, `CN_B` | the piece's copy number, computed as `rck_inputs.py` computes the edge's (mean depth over the piece / depth per copy, split by the oriented BAF; the last piece includes the edge's end base, as the edge does). `CN_A` / `CN_B` are empty below 5 SNPs, and all three without RCK inputs (`--no-rck-inputs`) |

Summed over an edge's pieces, `n_snps`, `A_count` and `B_count` equal the edge's own columns in
`edges.tsv`. RCK reads the file with `--block-flip unoriented`, which lets its flow choose the
A/B labelling of the blocks left with orientation 0. `python check_segment_blocks.py
<subgraph folder>` checks the tiling and the counts.

### Subgraph candidate regions (`--max-extend`)

The subgraph keeps the reference sequence of its candidate regions: an interval of
±`--local-buffer` (25 kb) around each strong junction end, merged with its neighbours within
`--max-merge-gap` (1 Mb). Each junction end's interval also grows along the contiguous amplified
reference sequence it touches (reference edges above the chromosome's amplification threshold,
`--mad-mult` / `--cn-mult`) and stops where the depth drops back to background, at most
`--max-extend` (default 5 Mb) on each side. Without it (`--max-extend 0`), an amplified stretch
more than about 1 Mb from every junction end was dropped: in bench_nested `ctrl_separate`, two
junction ends of one ecDNA lay 1.03 Mb apart and the segments between them were lost. Runs that
growth added sequence on are listed in `summary.txt` (`Extended along amplified runs`), with
`CAP` when one is longer than `--max-extend`. Details are in
[subgraph_construct.md](subgraph_construct.md) (section 3, steps 10–11). The unit tests run with
`python -m unittest tests/test_subgraph_construct.py` from `simulations/`.

## Nested-ecDNA benchmark (`bench_nested`)

A minimum benchmark of `subgraph_construct.py` → RCK `rck-ecdna` on nested ecDNA species and
haplotype-crossing junctions, also used to choose RCK's `--step-penalty`. It sits alongside the
older `configs/bench/` and `subgraphs/bench/`, which are unchanged.

`python make_scenarios.py --set nested` writes its configs: demo7's `simulation.yaml` (3 clones,
1 tumor sample, long-read counts, `emit_reads: false`) with one or two keys changed. Library size,
read model and bin size stay demo7's, so junction reads per copy stay 6.5. Every scenario also
sets `hap_labels: inherit` and `p_cross` 0.5 (0 for the same-haplotype ones). The first
bench_nested, whose configs and subgraphs are committed, used demo7's `per_step` labels at
`p_cross` 0.2, and 3 of its 22 seeds (`ctrl_dup_s702`, `nest_cross_3sp_s402` and the rejected
`s403`) have junctions with several phasings or a fold-back across the haplotypes, both artifacts
of those labels (see `CHANGELOG.md`). With inherited labels the
haplotype switches only between source intervals, about once per species, so at 0.2 most cross
scenarios' seeds would have no crossing: over each scenario's 10 candidate seeds, 2–6 species
crossed at 0.2 and 6–12 at 0.5.

| scenario | change from demo7 | purpose |
|---|---|---|
| `nest_cross_2to1` | `ecdna_proportions` [2, 1] | demo7-like, new seeds |
| `nest_samehap_2to1` | `p_cross` 0, `nest_same_haplotype`, [2, 1] | merging saves a species |
| `nest_samehap_3to1` | `p_cross` 0, `nest_same_haplotype`, [3, 1] | demo8-like, a tie decided by λ |
| `nest_cross_3sp` | `num_species` 3, [0.5, 0.3, 0.2] | two species nested inside the first |
| `nest_cross_1to1` | [0.55, 0.45] | close, non-integer copy numbers |
| `ctrl_separate` | `nest_species` false, `allow_interval_reuse` false, [1, 1] | demo6-like control, no shared base |
| `ctrl_dup` | 1 species, `sv_probs` del 0, dup 0.8, inv 0.3, trans 0.2, fback 0.3 | duplications and fold-backs, not to be split |

With `per_positive_cell` abundance and no per-cell sampling, ψ<sub>s,k</sub> = scale ×
share<sub>s</sub> × w<sub>k</sub>, so the bulk copy ratio of two species equals the
`ecdna_proportions` ratio whatever `ecdna_clone_weights` are (demo7's [1.0, 0.5] are kept).

The walks depend only on the seed: the proportions do not change them. Each scenario
therefore takes its seeds from its own block (`NESTED_SEEDS`: 101–110, 201–210, …, 701–710).
`bench_nested.py scenario <name>` takes them in order: it simulates a seed (`--no-plots`), checks
it from `truth/` (`check-seed`), and moves to the next seed if it is rejected, at most 5 tries per
accepted seed, until 2 pass. The checks:

- nested scenarios: every nested species has ≥ 80% of its bases inside the first species;
- crossing scenarios: ≥ 1 haplotype-crossing ecDNA junction, counting every phasing a junction
  is traversed with;
- same-haplotype scenarios: no crossing, and every species on one haplotype;
- `ctrl_separate`: no shared base; `ctrl_dup`: a segment traversed at least twice;
- every scenario: bulk copies within 10% of the target ratio, every ecDNA junction ≥ 20 reads.

Every seed tried, accepted or not and why, goes to `configs/bench_nested/seeds.tsv`.

For each accepted seed it then builds one union subgraph in
`subgraphs/bench_nested/<scenario>_s<seed>/` with demo8's flags (`--union --observed-seeds-only
--strong-sv-support 20 --jump-sv-support 20 --rck-junction-reads-per-copy 6.5`, `--truth-segments`
written from `truth/aa`, and `--no-plot`) and checks it:

- `check_segment_blocks.txt` (`check_segment_blocks.py`);
- `verify_report.txt` and `verify_segments.tsv` (`verify_subgraph.py`). A junction's read label
  is scored against the B share of all its truth phasings (`truth/rck/rck.acnt.tsv`), so `mixed`
  is correct for a junction traversed as AA and BB; the report lists such junctions;
- `subgraph_check.json`: true segments covered (≥ 80%) and true junctions included, allele calls,
  phase blocks over ecDNA segments oriented correctly, wrongly or left unoriented, the junction
  reads per copy `rck_inputs.py` would have fitted (same extremities and excluded spans) next to
  the 6.5 used, and `subgraph_fail` when a true junction is missing or a true segment is covered
  under 80%.

The committed subgraphs were built before `--max-extend` existed. Rebuilt with it, the two
`ctrl_separate` subgraphs cover all 16 true segments (13 and 12 before), and the other 12 are
unchanged except for the region bounds in `summary.txt`.

`subgraphs/bench_nested/subgraph_checks.tsv` has one row per accepted seed. Every step is
skipped when its outputs exist. Simulation outputs (`runs/bench_nested/`) stay untracked; the
configs, `seeds.tsv` and the subgraphs are tracked. Each seed's output is about 70 MB, which a
5 GB home quota cannot hold for 22 seeds. On ionic, make `runs/bench_nested` a symlink to
project space first: `ln -s /n/fs/yubi-iw/runs/bench_nested/sim_runs runs/bench_nested`.

```bash
cd simulations
python bench_nested.py scenario nest_samehap_3to1     # one scenario, locally
mkdir -p logs && sbatch bench_nested.sbatch           # all 7 as a Slurm array (no Gurobi)
```

`BENCH_NESTED_ROOT=<dir>` builds a benchmark elsewhere, with `configs/`, `runs/` and `subgraphs/`
under `<dir>` instead of the tracked folders. RCK's `run_case.py` and `collect.py` read the same
variable.

The RCK runs, the offline λ sweep and the summaries are in RCK `results/bench_nested/`.

## Module layout

```
src/simulation.py    pipeline policy and the command line only
src/genome.py        the one shared object: oriented haplotype steps, SV operators,
                     and the walk-to-adjacency derivation every layer reads truth from
src/grid.py          S0    src/mixture.py      S5, S6
src/clones.py        S1, S2
src/structures.py    S3    src/emit_counts.py  S7, S8, S9
src/segments.py      S4    src/plots.py        S11
src/writers.py       the UGP .npz layout, the schema tables, RCK and AA files
src/checks.py        the invariants, asserted on every run
src/io_utils.py      config loading, aux paths, output directories
```

`genome.py` is where the inherited architectural idea lives. A genome is a multiset of
walks; segment copy number is the multiplicity of an interval in that multiset and an
adjacency is a consecutive pair. Nothing is tracked during event generation and read back
afterwards, which is why copy-number balance and irreversible LOH hold by construction
instead of being repaired.

## Self-checks

Asserted on every run, because they are cheap and catch most bugs:

- copy-number balance at every non-telomere extremity, for every clone and every walk;
- `c_j` recomputed from the walk multiset equals `c_j` from the clone CNP table;
- `E[#NOV_p] <= min_e E[#NOV_e]` for every adjacency `e` in path `p`, per path instance.
  Not summed over instances of a path *shape*: a foldback can put a window and its own
  reverse complement both into a walk, and since the two are observationally identical
  they share one key while sharing a junction, so the shape's multiplicity is twice that
  junction's. The per-instance form is what verifies the span penalty;
- total simulated nucleotide mass equals `gamma * sum_j c_j * l_j`;
- every novel adjacency's `Phasing` is consistent with the haplotypes of the two vertices it
  joins;
- no locus violates generalized infinite sites or irreversible LOH.

## Status

| Layer | State |
|---|---|
| CLI, config loading, step ordering | done |
| S0 - S9 count-level simulation | done; runs in well under a minute on the full autosomal 1 kb grid, because no reads are simulated |
| S11 plots | done |
| S10 reads | not implemented; `run_reads` raises, and `--reads` is off by default |

Every count-level output in the table above is produced and every invariant in
[Self-checks](#self-checks) passes on a default run. The read layer is the only
unimplemented step, and it is the only one that needs a reference FASTA.

Design rationale, the layer-by-layer object types, and a gap analysis of what AA and CoRAL do
and where they stop are in [simulator_design.md](simulator_design.md); the generative spec and
the two upstream procedures transcribed in full are in [simulation.md](simulation.md).

## Reuse map

- ecSimulator: `third_party/ecSimulator/src/` - `ecSim_sv_gen.py`
  (`select_interval_regions`, `assign_bps`, `conduct_EC_SV`) is ported, not imported, because
  it is script-style with module-level state and the haplotype label has to thread through
  `gInterval`; `ecSim_IO.py` (`write_bpg_file`, `write_cycles_file`) is reused verbatim; the
  masks in `low_comp_regions/` and the oncogene GFFs in `oncolists/` are reused as data.
- MASCoTE: `third_party/MASCoTE/src/` - `Evolution.py` (`RandomTree`), `Mutation.py` (event
  classes) and `MixBAMs.py` (`computeLengths`, `computeMixing`) are ported; the code is
  Python 2 and shells out to BWA and samtools, so none of it is imported.
- RCK: `third_party/RCK/` - formats and vocabulary only, per `docs/Segments.md`,
  `docs/Adjacencies.md`, `docs/AdjacencyGroups.md`.
- CoRAL: `third_party/CoRAL/coral/scoring/score_simulation.py` scores our AA-format truth.
- Plots: [build_adjacency_graph/plot_adjacency.py](../build_adjacency_graph/plot_adjacency.py)
  (`plot_adjacency_1d`, `plot_adjacency_2d`) over `cnplot` 0.1.1 primitives. Only one
  extension is needed: `_arc_colors` currently keys on `color_by_orient` alone and gains a
  clone mode. Everything else - the shared `GenomeAxis`, arc geometry, opacity weighting,
  whitelist handling - is reused as is.
- AAsim: `third_party/AmpliconArchitect/src/AAsim/` is not used - Python 2, hardcoded
  absolute paths, HPV-integration-specific, and superseded by ecSimulator.

## References

- Deshpande V, Luebeck J, Nguyen ND, et al. Exploring the landscape of focal amplifications in
  cancer using AmpliconArchitect. Nat Commun 10:392 (2019).
  doi:[10.1038/s41467-018-08200-y](https://doi.org/10.1038/s41467-018-08200-y)
- Zhu K, Jones MG, Luebeck J, et al. CoRAL accurately resolves extrachromosomal DNA genome
  structures with long-read sequencing. Genome Res 34(9):1344 (2024).
  doi:[10.1101/gr.279131.124](https://doi.org/10.1101/gr.279131.124)
- Zaccaria S, Raphael BJ. Accurate quantification of copy-number aberrations and whole-genome
  duplications in multi-sample tumor sequencing data. Nat Commun 11:4301 (2020).
  doi:[10.1038/s41467-020-17967-y](https://doi.org/10.1038/s41467-020-17967-y) - HATCHet and
  the MASCoTE simulation framework.
- Aganezov S, Raphael BJ. Reconstruction of clone- and haplotype-specific cancer genome
  karyotypes from bulk tumor samples. Genome Res 30(9):1274-1290 (2020).
  doi:[10.1101/gr.256701.119](https://doi.org/10.1101/gr.256701.119) - RCK.
- Lange JT, et al. The evolutionary dynamics of extrachromosomal DNA in human cancers.
  Nat Genet 54:1527-1533 (2022).
  doi:[10.1038/s41588-022-01177-x](https://doi.org/10.1038/s41588-022-01177-x)
- Byrska-Bishop M, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes
  Project cohort including 602 trios. Cell 185(18):3426-3440 (2022).
  doi:[10.1016/j.cell.2022.08.004](https://doi.org/10.1016/j.cell.2022.08.004) - the 3202-sample
  GRCh38 panel used for het-SNP positions.
- MacKay DJC. Information Theory, Inference, and Learning Algorithms. CUP (2003).
  Ch. 3 (beta-binomial predictive) and Ch. 23 (Poisson, gamma, beta and Dirichlet
  distributions, from which the Gamma-Poisson negative binomial and the beta-binomial used in
  S7 and S8 follow). https://www.inference.org.uk/mackay/itila/
- Yang C, et al. NanoSim: nanopore sequence read simulator based on statistical
  characterization. Bioinformatics 33:1114 (2017).
  doi:[10.1093/bioinformatics/btw753](https://doi.org/10.1093/bioinformatics/btw753)
- ecSimulator: https://github.com/AmpliconSuite/ecSimulator
- MASCoTE: https://github.com/raphael-group/mascote
- RCK: https://github.com/aganezov/RCK
