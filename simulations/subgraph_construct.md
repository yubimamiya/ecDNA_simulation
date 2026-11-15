# Stage 2: breakpoint subgraph and labelled DIAG construction (`subgraph_construct.py`, `rck_inputs.py`, `clone_profiles.py`, `rck_diag.py`)

Stage 2 of the pipeline turns the observations of one simulated tumor (stage 1,
[`simulations/README.md`](README.md)) into an **ecDNA breakpoint subgraph** with allele-specific
observations, and from it the **labelled diploid interval adjacency graph (DIAG)** that RCK-ecDNA
(stage 3, [RCK `rck-ecdna`](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/ecDNA.md)) takes
as input. Section 0 defines the DIAG and says which part of it is written here. The overview of
the whole pipeline, the provenance table, the glossary and the references are in RCK
[`docs/pipeline/`](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/README.md).

```
obs/ (stage 1)  ──► Phase 1: discovery ──► candidate amplicons (discovered_amplicons.json)
                          │
                          ▼
                 Phase 2: construction per amplicon (or --union)
                 depth segmentation ─► imputed extremities and adjacencies ─► full graph
                          │                                    │
                          │                 allele annotation (BAF, junction labels,
                          │                 phase-block orientation)
                          ▼                                    │
                 seeds ─► candidate regions (grown along amplified runs) ─► trimming
                          │
                          ▼
                 rck_inputs.py: depth per copy γ (purity/ploidy fit), junction reads per copy θ,
                 CN columns, cn_profile.tsv, paths.tsv (clipped), segment_blocks.tsv
                          │
                          ▼
                 subgraph folder (nodes.tsv, edges.tsv, scale.json, segment_blocks.tsv, ...)
                          │
             ┌────────────┴─────────────────────────────┐
             ▼                                          ▼
   with --clone-profiles: rck_diag.py          bulk route: RCK-ecDNA builds the
   writes the labelled DIAG, rck_input/        DIAG from the folder itself
   (RCK's own formats; section 5.6)            (RCK docs/ecDNA.md §2, subgraph_io.py)
             │                                          │
             ▼                                          ▼
   rck-ecdna --model multiclone / rck_run.py   rck-ecdna --subgraph-dir (default model)

   verify_subgraph.py / check_segment_blocks.py (checks against truth, simulations only)
```

Only `obs/` is read. Nothing in this stage reads `truth/`, except the optional checks
(`--truth-segments`, `verify_subgraph.py`), which never feed back into the subgraph, and **one
deliberate exception**: `--clone-profiles truth` (section 5.6) reads the per-clone copy numbers of
`truth/rck/rck.scnt.tsv` and the clone fractions `U` of `truth/proportions.tsv` as a stand-in for
HATCHet, whose output RCK's multi-clone model takes as input. It is off by default, and with it
off every output is byte-identical to `yubi_dev`.

**Terminology.** This document uses RCK's terms and symbols [Aganezov & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#aganezov2020) wherever the concept is the
same, and gives the code's name on first use. A *junction* in the code (`variant` edge, row of
`adjacency.tsv`) is a **novel adjacency**. A code `extremity` edge, which joins the two sides of
one breakpoint position along the reference, is a **reference adjacency**, and its two nodes are
**extremities**. A code `reference` edge is a **segment** (AA calls it a *sequence edge*
[Deshpande et al. 2019](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#deshpande2019)). Section 0.2 lists every symbol and whether it is RCK's or new here. The full
code-name mapping is in
[`docs/pipeline/glossary.md`](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/glossary.md).

**Where the code comes from.** Phases 1 and 2 began as two Colab notebooks written by Yubi
Mamiya for the COLO320 data, `colo320_graphconstruction_run1_chrdiscovery` and
`colo320_graphconstruction_run1_multichr`. They are not published. The script ports them to a
terminal program for the simulator's files (yubi_dev@aacc399, 2026-10-16). Appendix G lists
what the port changed. Everything in this stage is therefore category **(c) new**. Where a
step borrows a published technique (a segmentation algorithm, a confidence interval, the ASCAT
purity/ploidy idea), the step says so.

---

## Contents

0. [Output, notation, data structures and coordinates](#0-output-notation-data-structures-and-coordinates)
1. [Phase 1: discovery](#1-phase-1-discovery)
2. [Phase 2: graph construction](#2-phase-2-graph-construction)
3. [Allele annotation](#3-allele-annotation)
4. [Seeds, candidate regions and trimming](#4-seeds-candidate-regions-and-trimming)
5. [Inputs for RCK ecDNA (`rck_inputs.py`)](#5-inputs-for-rck-ecdna-rck_inputspy), including
   [5.6 clone copy-number profiles and the annotated DIAG](#56-clone-copy-number-profiles-and-the-annotated-diag-clone_profilespy-rck_diagpy)
6. [Checks against the truth (`verify_subgraph.py`, `check_segment_blocks.py`, `--truth-segments`)](#6-checks-against-the-truth)
7. [Known limitations](#7-known-limitations)
- Appendices: [A quick start](#a-quick-start) · [B input files](#b-input-files) ·
  [C running modes](#c-running-modes) · [D argument reference](#d-argument-reference) ·
  [E outputs](#e-outputs) · [F recipes and troubleshooting](#f-recipes-and-troubleshooting) ·
  [G changes from the notebooks](#g-changes-from-the-original-notebooks) ·
  [H historical results on demo3](#h-historical-results-on-demo3_clone1_ecdna) · [I tests](#i-tests)

---

## 0. Output, notation, data structures and coordinates

### 0.1 The labelled DIAG

**RCK's definition** (Aganezov & Raphael 2020, Methods, "Diploid interval adjacency graph").
- **Segments.** The reference genome $R$ is cut into $m$ segments $j\in\{1,\dots,m\}$.
- **Extremities.** Segment $j$ has a copy $j^H=[j^H_t,j^H_h]$ on each haplotype $H\in\{A,B\}$, with
  tail $j^H_t$ (start) and head $j^H_h$ (end).
- **The graph.** The DIAG is $D(R,\tilde A_N)=(V,E)$ with:
  - vertices $V=\{j^H_\sigma \mid j\in\{1..m\},\ \sigma\in\{t,h\},\ H\in\{A,B\}\}$;
  - edges $E=E_S\cup E_A$.
- **Edge sets.**
  - Segment edges: $E_S=\{\{j^H_t,j^H_h\}\}$.
  - Reference adjacency edges $E_R\subseteq E_A$: $\{j^H_h,(j+1)^H_t\}$, always on one haplotype.
  - Novel adjacency edges: $E_N=E_A\setminus E_R$.
- **Novel adjacencies.** Each measured novel adjacency $a=\{j_\sigma,k_{\sigma'}\}$ has no haplotype
  label. The set of them is $\tilde A_N$. Each contributes its four labelled versions
  $h(a)=\{\{j^H_\sigma,k^{H'}_{\sigma'}\}\mid H,H'\in\{A,B\}\}$. RCK's code names these labellings
  AA, AB, BA and BB (`rck/core/structures.py::Phasing`); the paper does not name them.
- **Telomeres.** $T(R)$ is the set of extremities that begin and end chromosomes. Only there may an
  inferred genome have copy-number excess.

**"Labelled"** means the graph carries, besides its topology, the evidence RCK-ecDNA needs:
- per segment, observed copy numbers:
  - for the bulk route, cell-averaged `CN_TOTAL`, `CN_A`, `CN_B` (section 5.3);
  - for the multi-clone route, per-clone allele-specific copy numbers, which are RCK's input
    $\tilde C$ (section 5.6);
- the fragments $\mathcal F$ (here the phase blocks), inside which A/B is one unknown flip;
- per novel adjacency:
  - read support $\mathrm{NOV}(a)$;
  - the read-based haplotype labels: $h_{\mathrm{junc}}$, and the per-end labels;
  - whether it is observed or imputed;
- telomere positions, molecule groups $\mathcal U$ (long-read paths), and optionally labelling
  groups.

It does **not** carry inferred copy numbers ($\mu_i$ in RCK) or chosen labellings. Stage 3 infers
those.

| DIAG element (RCK term) | Built here from | Multi-clone input (`rck_input/`, section 5.6) | Bulk-route input (subgraph folder) |
|---|---|---|---|
| segment $j$ | `reference` edge; flanked and refined in `rck_diag.py` | `rck.scnt.tsv` | `edges.tsv` `reference` rows, `segment_blocks.tsv` |
| extremities $j_t$, $j_h$ | the ends of segment edges: node `<EID>_-` is the tail of the segment to its right, `<EID>_+` the head of the segment to its left | implicit in `rck.scnt.tsv` | `nodes.tsv` |
| reference adjacency ($E_R$) | `extremity` edge | not listed: RCK derives it from consecutive segments | `edges.tsv` `extremity` rows (`#REF`) |
| novel adjacency $a\in\tilde A_N$ | `variant` edge | `rck.adj.tsv` | `edges.tsv` `variant` rows |
| candidate novel adjacency (**new**, not in RCK) | `imputed_variant` edge (section 2.4) | `rck.adj.imputed.tsv` | `edges.tsv` `imputed_variant` rows |
| haplotype labelling ($h(a)$; AA/AB/BA/BB) | not chosen here; evidence only: $h_{\mathrm{junc}}$, per-end labels (section 3.3) | `extra` of `rck.adj.tsv`; labelling groups | `junction_hap` columns |
| fragment $f\in\mathcal F$ | phase block (section 3.1) | `rck.fragments.tsv` | `phase_blocks.tsv`, `segment_blocks.tsv` |
| telomere positions (extend $T(R)$) | segment ends with no neighbouring segment | `rck.telomeres.tsv` | none: RCK-ecDNA derives its own *terminals* |
| molecule group $u\in\mathcal U$ | long-read path with ≥ 2 observed novel adjacencies | `rck.adjgroups.tsv` (`agt=M`) | `paths.tsv` |
| labelling group (RCK **code**, not in the paper) | per-end read labels within one phase block | `rck.adjgroups.tsv` (`agt=L`) | none |

**Where the DIAG is assembled.**
- *Multi-clone route.* `rck_diag.py` writes the labelled DIAG in RCK's own formats (section 5.6).
  The unmodified `rck_run.py --no-pre` reads it, as does `rck-ecdna --model multiclone --rck-input`.
- *Bulk route.* This stage writes the subgraph folder. RCK-ecDNA's `subgraph_io.py::build_graph`
  turns it into its normalised DIAG. That step:
  - contracts phantom segments;
  - merges parallel adjacencies;
  - sets terminals;
  - derives the allowed labellings from `junction_hap`.

  It is documented in RCK `docs/ecDNA.md` §2, not here.

### 0.2 Notation

Symbols are **RCK's** (Aganezov & Raphael 2020, Methods) when the concept is the same, and **new**
otherwise. A new symbol never reuses an RCK letter for a different meaning. Read counts and options
are written by their column or flag name.

*RCK (paper).*

| Symbol | Meaning | Used in |
|---|---|---|
| $m$, $j$ | number of segments, segment index (DIAG segments only) | 0.1, 5.6 |
| $j^H$, $j^H_t$, $j^H_h$; $H\in\{A,B\}$, $\sigma\in\{t,h\}$ | haplotype-specific segment, its tail and head | 0.1 |
| $D=(V,E)$, $E_S$, $E_R$, $E_N$ | DIAG, its segment, reference-adjacency and novel-adjacency edges | 0.1 |
| $a$, $\tilde A_N$, $h(a)$ | unlabelled novel adjacency, the set of them, its four labelled versions | 0.1, 1, 2 |
| $T(R)$ | reference telomeres | 0.1, 5.6 |
| $f$, $\mathcal F$ | fragment, set of fragments (one allele flip each) | 0.1, 3, 5.6 |
| $L(j)$ | length of segment $j$ in bp | 5.6 |
| $n$, $i$, $G_i$ | number of clones (derived genomes), clone index, clone $i$ | 5.6, 6.2 |
| $a_{i,j}$, $b_{i,j}$ | haplotype-specific (A, B) copy number of segment $j$ in clone $i$ | 5.6, 6.2 |
| $\hat c_{i,j}$, $\check c_{i,j}$ | allele-specific (unlabelled) input copy numbers; $\tilde C=(\hat C,\check C)$ | 5.6 |
| $\mu_i$ | inferred copy number of every edge in clone $i$ (stage 3; not computed here) | 0.1 |
| $u$, $\mathcal U$ | molecule group (novel adjacencies from one derived genome), set of them | 5.6 |
| $P$ | adjacency utilisation: at least a fraction $P$ of $\tilde A_N$ must be present. RCK's code takes `fp` = $1-P$ (`--run-nas-fp`, default 0.1) | 5.6 |

*RCK (code, not in the paper):* the labelling names AA/AB/BA/BB; labelling groups (`agt=L`); a
group's `fp`; the per-fragment flip variable `FRAGMENT_ALLELE`; the `--telomere-positions` input,
which adds telomeres to $T(R)$.

*New in this pipeline.*

| Symbol | Meaning | Section |
|---|---|---|
| $\mathrm{NOV}(a)$, $\mathrm{REF}(x)$ | read support of novel adjacency $a$ (`#NOV`), reads continuing along the reference at extremity $x$ (`#REF`) | 1, 2.5, 5.2 |
| $d_i$, $d^T_i$, $d^N_i$ | depth of bin $i$; tumor and normal depth | 2.1 |
| $T_c$, $\tilde d_c$, $\operatorname{MAD}_c$, $k_{\mathrm{mad}}$, $k_{\mathrm{cn}}$ | amplification threshold of chromosome $c$ and its parts | 2.2 |
| $x_1..x_{N_c}$, $s$, $\bar x_s$, $\mathcal S_c$, $\Lambda_c$, $\lambda_{\mathrm{pen}}$ | bin depths of chromosome $c$, a depth segment, its mean, the set of depth segments, the segmentation penalty and its scale | 2.3 |
| $D_v$, $S_v$, $Z_v$, $p_v$, $\Delta_v$, $q_v$, $\mathbf m_{\mathrm{bg}}$, $\Sigma_{\mathrm{bg}}$ | node depth, novel-adjacency support, robust z-score and p-value, Mahalanobis distance and p-value, background mean and covariance | 2.6 |
| $L_{\mathrm{pb}}$, $b$ | phase-block length, phase-block index | 3.1 |
| $N^A$, $N^B$, $\mathrm{BAF}$, $\bar d_e$, $m_{\mathrm{snp}}$, $\kappa$, $h_{\mathrm{seg}}$ | phased SNP counts, B-allele fraction, segment edge depth (`WEIGHT`), minimum SNPs, haplotype cut-off, segment haplotype call | 3.2 |
| $r_A$, $r_B$, $r_U$, $f_B$, $m_{\mathrm{ph}}$, $\pi$, $h_{\mathrm{junc}}$ | junction reads by haplotype, B share, minimum phased reads, purity, junction label | 3.3 |
| $o_b$, $V^{\mathrm{same}}_b$, $V^{\mathrm{flip}}_b$ | phase-block orientation and its votes | 3.4 |
| $X_{\max}$, $\mathrm{buf}$ | region growth limit (`--max-extend`), seed padding (`--local-buffer`) | 4.2–4.3 |
| $\gamma$, $\theta$ | depth per copy, junction reads per copy | 5 |
| $g$, $q$, $N_q$, $x_q$, $\delta_q$, $c_{\mathrm{od}}$, $D_g$, $\bar d_g$, $r_g$, $\tilde d$ | 1 Mb block, 100 kb sub-block, its SNP count and BAF, corrected squared imbalance, over-dispersion, block imbalance, block depth, relative depth, median block depth | 5.1 |
| $k$, $R_k$, $M_k$, $w_k$ | PELT segment of the γ fit, its relative depth, minor-allele BAF, weight | 5.1 |
| $\rho$, $c_{\mathrm{med}}$, $\tau_k$, $n^{\mathrm{maj}}_k$, $n^{\mathrm{min}}_k$, $\hat n^{\mathrm{maj}}_k$, $\hat n^{\mathrm{min}}_k$, $e_k$, $\hat m_k$, $e^{\mathrm{BAF}}_k$, $\kappa_{\mathrm{BAF}}$, $\mathcal S(\rho,c_{\mathrm{med}})$ | purity, copy number at median depth, cell-averaged copy number, tumor allele copy numbers and their rounded values, lattice distance, predicted mBAF, BAF term and its weight, grid score | 5.1 |
| $\Pi_T$, $\Pi_C$, $K$, $\gamma_K$ | tumor ploidy, cell ploidy, ploidy class, depth per copy of class $K$ | 5.1 |
| $\mathcal X_{\mathrm{bg}}$, $\bar d_x$, $\gamma_1$ | background extremities, local depth at extremity $x$, γ of the first tumor sample | 5.2 |
| $\mathrm{CN}^{\mathrm{tot}}$, $\mathrm{CN}^A$, $\mathrm{CN}^B$, $\mathrm{CN}$ | observed segment and adjacency copy numbers | 5.3 |
| $u_i$, $\bar p_j$, $\mathrm{LLR}_b$ | cell fraction of clone $i$, expected bulk BAF of DIAG segment $j$, observed-frame log-likelihood ratio of block $b$ | 5.6 |

### 0.3 Data structures

| Step | Structure | Contents | Code |
|---|---|---|---|
| inputs | pandas tables `adj`, `ext` | `obs/adjacency.tsv`, `obs/extremity.tsv`; chromosome names normalised to `chr*`, EIDs as strings | `load_svs` |
| inputs | window table | `#CHR START END DEPTH [NDEPTH]` after bin aggregation (section 2.1) | `load_windows`, `aggregate_windows` |
| discovery | link list, `eid_pos` | `(EID_a, EID_b, NOV)` from `path.tsv`; EID → (chromosome, position) | `load_paths` |
| discovery | undirected `networkx.Graph` | nodes = breakpoint clusters `chrom:anchor`; one edge per joined cluster pair, weight = largest support | `discover_amplicons` |
| full graph | node dict → `nodes_df` | `NODE_ID → {EID, #CHR, POS, ORIENT, SOURCE}` | `build_full_graph` |
| full graph | edge list → `edges_df` | one row per edge, parallel edges allowed (an edge *list*, not a simple graph): `NODE_1 NODE_2 EDGE_TYPE WEIGHT CHROM_1 POS_1 CHROM_2 POS_2`, plus `AID ORIENT_1 ORIENT_2` on adjacencies | `build_full_graph` |
| full graph | `amp_threshold` | chromosome → $T_c$ | `build_full_graph` |
| alleles | SNP prefix-sum index | `{chrom: (sorted POS0, cumA, cumB)}`; counts in $[lo,hi)$ by two binary searches | `load_snps`, `allele_counts` |
| alleles | block pieces, votes, orientation, spans | `[(block, n_snps, A, B)]` per span; `block → [same, flip]`; `block → {1, −1, 0}`; edge → its spans | `block_pieces`, `annotate_alleles` |
| trimming | seed sets, intervals, runs | node-ID sets; chromosome → `[s, e]` list; chromosome → amplified runs `[(lo, hi)]`; `networkx` graph for connected pieces | `trim_graph`, `amplified_runs` |
| RCK inputs | `Observations` | raw window depth of every sample, per-chromosome `(starts, ends, row index)` arrays, SNP matrices | `rck_inputs.py` |
| RCK inputs | γ grid | per purity, a 1401 × (number of segments) array of candidate states | `_fit` |
| DIAG | clone-profile table | long table `chrom start end clone u cn_A cn_B` (1-based inclusive), and its per-chromosome index | `clone_profiles.py` |
| DIAG | pieces, cut points | `(chrom, start, end, kind)`; chromosome → set of forced segment ends | `rck_diag.py` |
| DIAG | adjacency records, `node_aid` | RCK columns plus `extra`; `frozenset(NODE_1, NODE_2) → aid` for the molecule groups | `novel_adjacencies` |
| DIAG | union–find over (block, label) keys | reproduces RCK's labelling-group merge | `labeling_groups` |

### 0.4 Coordinates

- **Windows and SNPs** (`obs/`): 0-based half-open bins $[\mathrm{START},\mathrm{END})$; SNP
  positions `POS0` are 0-based.
- **Extremities.** A simulator extremity row `chr:p±` has `START` = `POS0` = $p$ and `END` =
  $p+1$. It gives two nodes, `<EID>_+` at `START` and `<EID>_-` at `END`, joined by its `extremity`
  edge. The two sides of one breakpoint are two rows, `p+` and `(p+1)-`. The segment edge between
  them is 0–1 bp long: a phantom segment (section 3.2).
- **Segment edges.** A segment edge between consecutive extremities $x_1<x_2$ spans
  $[\mathrm{POS\_1},\mathrm{POS\_2}]=[x_1.\mathrm{END},\,x_2.\mathrm{START}]$.
  - SNP counts use $[\mathrm{POS\_1},\mathrm{POS\_2})$ on `POS0`.
  - Depth for $\mathrm{CN}^{\mathrm{tot}}$ uses $[\mathrm{POS\_1},\mathrm{POS\_2}+1)$ (section 5.3).
- **Novel adjacency ends** sit at `START` for a `+` end and at `END` for a `-` end.
- **DIAG** (`rck_diag.py`). A segment edge becomes RCK's 1-based inclusive segment
  $(\mathrm{chr},\mathrm{POS\_1},\mathrm{POS\_2})$.
  - A `+` adjacency end at $p$ is the head of the segment ending at $p$; a `-` end at $p$ is the
    tail of the segment starting at $p$.
  - Reference adjacencies are $\{(\mathrm{chr},p,+),(\mathrm{chr},p+1,-)\}$, as in RCK
    `docs/Adjacencies.md`.
  - These coordinates line up with `truth/rck/` (`verify_subgraph.py` check 6).
  - The observed-frame check of section 5.6 counts SNPs with `POS0` in
    $[\mathrm{start}-1,\mathrm{end})$. That is one base more, at the start, than the subgraph's
    lookup over the same segment.

---

## 1. Phase 1: discovery

> **Provenance:** (c) new: Yubi Mamiya's notebook `colo320_graphconstruction_run1_chrdiscovery`
> (unpublished). Breakpoint snapping and long-read path links were added in the port,
> yubi_dev@aacc399. **Code:** `simulations/subgraph_construct.py::load_paths`,
> `::discover_amplicons`.

Discovery finds groups of breakpoints that belong together. Each group is one candidate amplicon.

**Input:** `adjacency.tsv`, `extremity.tsv`, optionally `path.tsv`. **Output:**
`discovered_amplicons.json`, one record per amplicon (`amplicon_id`, `node_count`, `max_support`,
`target_chromosomes`, `breakpoint_spans`).

1. Keep the novel adjacencies $a$ with read support $\mathrm{NOV}(a)\ge$ `--min-sv-support`
   (column `#NOV` of `adjacency.tsv`). Each contributes a link between its two breakpoint
   positions `(#CHR-1, START-1)` and `(#CHR-2, START-2)`. `START` is used for both orientations.
2. If `path.tsv` exists and `--no-paths` is not given, read it.
   - Keep the long-read paths whose `#NOV` $\ge$ `--min-path-support` (default:
     `--min-sv-support`).
   - Every pair of consecutive, distinct extremity tokens in a path becomes a link with the path's
     `#NOV` as weight. This connects the two ends of one segment, which the novel-adjacency table
     alone never connects.
   - A token's position comes from `extremity.tsv` (`START`), else from `adjacency.tsv`, else from
     the token itself (`chr:pos`). A link with an unplaceable end is dropped.
3. Snap breakpoints on one chromosome into clusters. Positions are sorted, and a position starts
   a new cluster when it is more than `--snap-dist` bp after the current cluster's first
   position (its *anchor*). The cluster is named `chrom:anchor`. The two sides of one junction,
   for example `chr4:6344999+` and `chr4:6345000-`, are 1 bp apart and fall into one cluster.
4. Build an undirected simple graph on the clusters, with one edge per adjacency or path link.
   When several links join the same two clusters, the edge keeps the largest weight. Its
   connected components with at least `--min-component-nodes` clusters are the candidate
   amplicons.
   - `target_chromosomes`: the chromosomes of a component's clusters.
   - `breakpoint_spans`: the lowest and highest anchor per chromosome.
5. Rank the amplicons by cluster count, then by their strongest edge weight (`max_support`), both
   descending. Rank 0 is the largest. `amplicon_id` is the component's index before ranking.

**Why steps 2 and 3 exist.** Without them the original notebook split the demo3 ecDNA into
separate 2-node pieces and found nothing (Appendix G).

**Related work.** AmpliconArchitect and CoRAL also start from amplified seed intervals
[Deshpande et al. 2019](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#deshpande2019) [Zhu et al. 2024](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zhu2024). Discovery here instead starts from clusters of well-supported
junctions, and amplified depth enters only in Phase 2.

---

## 2. Phase 2: graph construction

> **Provenance:** (c) new: Yubi Mamiya's notebook `colo320_graphconstruction_run1_multichr`
> (unpublished), ported in yubi_dev@aacc399. Bin aggregation and `--depth-mode` were added in the
> port. **Code:** `simulations/subgraph_construct.py::load_windows`, `::aggregate_windows`,
> `::build_full_graph`, `::avg_depth_local`.

Phase 2 runs once per amplicon on the amplicon's target chromosomes, or once on the union of
all of them with `--union`. The output is the **full graph**, before trimming.

### 2.1 Depth signal

The tumor depth per 1 kb bin (`window.depth.npz`) is taken from the column(s) chosen by
`--sample`, averaged over columns for `mean-tumor`. Every `--agg-bins` consecutive bins of a
chromosome are then merged into one bin, with a length-weighted mean in which a missing (NaN) bin
counts as depth 0 (`aggregate_windows`).

With `--depth-mode normal-corrected`, depth is replaced by a library-normalised tumor/normal
ratio, expressed in tumor-depth units:

```math
d_i \;\leftarrow\; \frac{d^{T}_i / \sum_j d^{T}_j}{d^{N}_i / \sum_j d^{N}_j}\;\cdot\;\operatorname{median}_j\, d^{T}_j
```

where:
- $d^{T}_i$ is the tumor depth of aggregated bin $i$ and $d^{N}_i$ the matched normal's;
- the sums and the median run over all aggregated bins of the genome, ignoring missing values.

Computed by `subgraph_construct.py::load_windows`, after aggregation. Then, per chromosome in
`build_full_graph`, any missing or infinite value is replaced by that chromosome's median.

### 2.2 Amplification threshold

For each chromosome $c$:

```math
T_c \;=\; \min\!\Big(\tilde d_c + k_{\mathrm{mad}}\cdot 1.4826\,\operatorname{MAD}_c,\;\; k_{\mathrm{cn}}\,\tilde d_c\Big)
```

where:
- $\tilde d_c$ is the median of the chromosome's aggregated bin depths (missing values ignored);
- $\operatorname{MAD}_c$ is their median absolute deviation (after the replacement above), which scipy's
  `median_abs_deviation(..., scale='normal')` multiplies by $1.4826$, so the term is a robust
  estimate of the standard deviation [Rousseeuw & Croux 1993](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#rousseeuw1993);
- $k_{\mathrm{mad}}$ is `--mad-mult` (1.5) and $k_{\mathrm{cn}}$ is `--cn-mult` (1.5).

$T_c$ is stored per chromosome and reused by region growth (section 4.3). Computed by
`subgraph_construct.py::build_full_graph`.

### 2.3 Depth segmentation

> **Provenance:** (a) existing technique: binary segmentation with an L2 cost, as implemented in
> `ruptures` [Truong et al. 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#truong2020) [Scott & Knott 1974](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#scott1974). It is used inside (c) new code. The penalty is a
> BIC-type penalty [Yao 1988](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#yao1988) with a free scale. **Code:**
> `subgraph_construct.py::build_full_graph` (`rpt.Binseg(model="l2", min_size=--min-seg-bins)`).

These *depth segments* are intervals of bins, not yet DIAG segments: the DIAG's segments are the
segment edges of section 2.5.

Each chromosome's bin depth vector $x_1,\dots,x_{N_c}$ is cut into depth segments by greedy
binary segmentation (`ruptures.Binseg`, `jump=1`, `min_size` = `--min-seg-bins`). At each step the
split with the largest decrease in L2 cost is made, and splitting stops when the best decrease is
below $\Lambda_c$. This approximately minimises

```math
\sum_{s\in\mathcal S_c}\sum_{i\in s}\big(x_i-\bar x_s\big)^2 \;+\; \Lambda_c\,\big(|\mathcal S_c|-1\big),
\qquad
\Lambda_c \;=\; \widehat{\operatorname{Var}}(x)\,\ln N_c\,\cdot\,\lambda_{\mathrm{pen}}
```

where:
- $\mathcal S_c$ is the set of depth segments $s$ and $\bar x_s$ is the mean of segment $s$;
- $\widehat{\operatorname{Var}}(x)$ is the population variance (`np.var`) of the chromosome's
  bins, including any amplified bins;
- $\lambda_{\mathrm{pen}}$ is `--penalty-scale` (1.0).

A chromosome with fewer than 2 bins, or with zero variance, is one depth segment. A depth segment
is **amplified** when $\bar x_s > T_c$.

### 2.4 Extremities, imputed extremities and imputed adjacencies

An amplified depth segment $s$ spans $[\ell_s, h_s]$: $\ell_s$ is the `START` of its first bin
and $h_s$ the `END` of its last bin. Each end is snapped in this order:
1. to the observed extremity (row of `extremity.tsv` on that chromosome) whose `START` is nearest,
   if it is within `--tolerance` bp;
2. otherwise to an imputed extremity already created on that chromosome within `--tolerance` bp;
3. otherwise to a new **imputed extremity** `imputed_ext_<chr>_<n>`, with `START` = the position,
   `END` = position + 1 and reference read count `#REF = 0`.

Three kinds of **imputed adjacency** (`EDGE_TYPE = imputed_variant`, `AID`
`imputed_adj_<kind>_<chr>_<n>`) are proposed for each amplified depth segment $s$, with mean depth
$\bar x_s$. In the table, $s+1$ is the next amplified depth segment on the chromosome:

| kind | joins | weight |
|---|---|---|
| `intra` | $s$'s end (+) to $s$'s start (−): a candidate circularising junction | $\bar x_s$ |
| `inter` | $s$'s end (+) to the start (−) of the next amplified segment on the chromosome | $(\bar x_s+\bar x_{s+1})/2$ |
| `anchor` | $s$'s start (−) to the nearest observed extremity (+), if within `--max-anchor-dist` | $\bar x_s/2$ |

The weight of an imputed adjacency is a **depth, not a read count**. This matters for seeds
(section 4.1). Imputed adjacencies are this pipeline's own (they have no counterpart in RCK's
$\tilde A_N$). They stand for junctions the SV caller may have missed, and stage 3 charges a
penalty for each one it uses.

The `anchor` target is the nearest *observed* extremity by `START`. That can be the extremity $s$'s
start was snapped to, in which case the anchor joins that extremity's own `+` and `-` nodes and
duplicates its reference adjacency. `inter` edges between two adjacent depth segments can do the
same. Such duplicates are left in `edges.tsv`. `rck_diag.py` drops them (section 5.6), and
RCK-ecDNA merges them into the reference adjacency (RCK `docs/ecDNA.md` §2.3).

### 2.5 The full graph

Built per target chromosome from **every** extremity on it (observed and imputed), not only those
near an amplicon; trimming (section 4.4) removes the rest.

- **Nodes.** Each extremity $x$ gives two nodes, $x_+$ at `START` and $x_-$ at `END`, with IDs
  `<EID>_+` and `<EID>_-` and `SOURCE = extremity`.
  - In RCK's terms, $x_+$ is the head of the segment to its left and $x_-$ the tail of the segment
    to its right.
  - An adjacency end whose EID is not in `extremity.tsv` creates a node with `SOURCE = adjacency`
    and no extremity edge.
- **Extremity edges** (reference adjacencies) join $x_+$ and $x_-$, with weight $\mathrm{REF}(x)$
  (`#REF`): reads that continue along the reference across the breakpoint. Imputed extremities
  have weight 0, which is not a measurement (RCK-ecDNA ignores it, RCK `docs/ecDNA.md` §2.1).
- **Reference edges** (segments) join consecutive extremities along the chromosome, $x_{k,-}$ to
  $x_{k+1,+}$, with sorting by `START`.
  - The weight is `avg_depth_local`: the mean of the bins overlapping
    $(x_k.\mathrm{END},\,x_{k+1}.\mathrm{START})$. When no bin overlaps, it is the bin containing
    $x_k.\mathrm{END}$, else 0.
  - Boundary nodes `<chr>_START_None` (position 0) and `<chr>_END_None` (the last bin's `END`),
    with `SOURCE = chromosome_boundary`, close each chromosome with two more reference edges.
- **Variant edges** (novel adjacencies) are the rows of `adjacency.tsv` with both ends on target
  chromosomes.
  - Each joins `<EID-1>_<ORIENT-1>` and `<EID-2>_<ORIENT-2>` with weight $\mathrm{NOV}(a)$.
  - An end sits at `START` if its orientation is `+` and at `END` if `-`.
  - The imputed adjacencies are added the same way, with `EDGE_TYPE = imputed_variant`.

The result is an edge list in which parallel edges are kept (section 0.3).

### 2.6 Node statistics

> **Provenance:** (c) new: Yubi Mamiya's notebook. It applies a robust z-score
> [Rousseeuw & Croux 1993](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#rousseeuw1993) and a Mahalanobis distance [Mahalanobis 1936](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#mahalanobis1936). **Code:**
> `subgraph_construct.py::node_statistics`.

Computed on the full graph, before trimming. For each node $v$, $D_v$ (`node_depth`) is the
largest weight among its reference and extremity edges, and $S_v$ (`var_support`) is the sum of
its variant and imputed-variant edge weights (0 when it has none). The medians and MAD run over all
nodes of the full graph.

```math
Z_v=\frac{D_v-\operatorname{median}_u D_u}{\max\!\big(1.4826\,\operatorname{MAD}_u(D_u),\,10^{-6}\big)},
\qquad p_v = 1-\Phi(Z_v)
```

```math
\Delta_v=\sqrt{(\mathbf f_v-\mathbf m_{\mathrm{bg}})^{\top}\,(\Sigma_{\mathrm{bg}}+10^{-6}I)^{-1}\,(\mathbf f_v-\mathbf m_{\mathrm{bg}})},
\qquad q_v=1-F_{\chi^2_2}\!\big(\Delta_v^2\big)
```

where:
- $\Phi$ is the standard normal CDF;
- $\mathbf f_v=(D_v,S_v)$;
- $\mathbf m_{\mathrm{bg}}$ and $\Sigma_{\mathrm{bg}}$ are the mean and sample covariance of
  $\mathbf f$ over the nodes with $D_u$ at or below the median depth (the *background*), and are
  computed only if at least 3 such nodes exist;
- $F_{\chi^2_2}$ is the $\chi^2$ CDF with 2 degrees of freedom.

$Z_v$ and $p_v$ are `strat1_Z` and `strat1_pval`; $\Delta_v$ and $q_v$ are `strat2_DM` and
`strat2_pval`. Only $p_v$ is used, for depth seeds. $\Delta_v$ is reported and nothing reads it.

---

## 3. Allele annotation

> **Provenance:** (c) new: added in the port, yubi_dev@aacc399. Whole-chromosome phase blocks in
> `phase_blocks.tsv` and the per-piece `segment_blocks.tsv` were added in yubi_dev@8720eaf.
> **Code:** `subgraph_construct.py::annotate_alleles`, `::baf_stats`, `::hap_call`,
> `::block_bounds`, `::block_pieces`, `::orient_sum`, `::phase_block_table`,
> `::segment_block_table`.

Allele annotation runs on the full graph, before trimming. It only adds columns and never
changes which nodes or edges are kept. `--no-alleles` turns it off. The inputs are the phased
heterozygous-SNP counts of the tumor column(s) (`snp.Aallele.npz`, `snp.Ballele.npz`) and the
junction reads split by haplotype (`adjacency_allele.tsv`).

### 3.1 Observed vs true phase

The SNP counts follow the **observed** phasing. Its A/B orientation is arbitrary within each
phase block and may flip at every block boundary. The simulator puts blocks on a fixed grid of
`phase_block_length`, 1 Mb (stage 1, step S0 phasing). Junction reads report the **true**
haplotype. Every span is therefore split at multiples of `--phase-block-size`. Block $b$ of
chromosome $c$ is `c:b`, covering $[bL_{\mathrm{pb}},(b+1)L_{\mathrm{pb}})$ in `POS0` coordinates,
with $L_{\mathrm{pb}}$ = `--phase-block-size` (`0`: one block per chromosome, named `c`). A span's
pieces are half-open and tile it exactly (`block_bounds`).

In RCK's terms each phase block is a **fragment** $f\in\mathcal F$: a span whose A/B labels are
consistent with each other but whose orientation against the other fragments is unknown. Section
3.4 orients some blocks from junction reads; RCK resolves the rest with its per-fragment flip
(section 5.6, and RCK-ecDNA `--block-flip unoriented`).

### 3.2 Segment BAF and haplotype call

For a segment edge $e$ over $[\mathrm{POS\_1},\mathrm{POS\_2})$, the SNP counts of each block
piece are summed after swapping A and B in pieces whose block has $o_b=-1$ (section 3.4). With
$N^A$ and $N^B$ the summed phased counts:

```math
\mathrm{BAF}=\frac{N^B}{N^A+N^B},\qquad
\big[\mathrm{BAF}_{\mathrm{lo}},\mathrm{BAF}_{\mathrm{hi}}\big]=\Big[\,Q_{\mathrm{Beta}(N^B+\frac12,\,N^A+\frac12)}(0.025),\;Q_{\mathrm{Beta}(N^B+\frac12,\,N^A+\frac12)}(0.975)\Big]
```

```math
\mathrm{depth}_A = \bar d_e\,(1-\mathrm{BAF}),\qquad \mathrm{depth}_B = \bar d_e\,\mathrm{BAF}
```

where:
- $Q_{\mathrm{Beta}(\cdot,\cdot)}$ is the Beta quantile function, so the interval is the 95%
  Jeffreys interval for a binomial proportion [Brown et al. 2001](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#brown2001);
- $\bar d_e$ is the segment edge's `WEIGHT` (mean depth, section 2.5);
- all of these are NaN when $N^A+N^B=0$.

The columns are `n_snps`, `A_count` ($N^A$), `B_count` ($N^B$), `BAF`, `BAF_lo`, `BAF_hi`,
`depth_A`, `depth_B`, `BAF_observed` (the same BAF without orientation) and `n_blocks` (number of
pieces).

Pooling heterozygous-SNP counts over a segment to estimate its BAF is standard in
allele-specific copy-number callers [Van Loo et al. 2010](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#vanloo2010) [Zaccaria & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zaccaria2020).

The haplotype call `seg_hap`, written $h_{\mathrm{seg}}$, is `hap_call(BAF, n_snps)`:

```math
h_{\mathrm{seg}}=\begin{cases}
\mathrm{unknown} & n_{\mathrm{snps}}<m_{\mathrm{snp}} \text{ or no allele reads}\\
\mathrm{A} & \mathrm{BAF}\le \kappa\\
\mathrm{B} & \mathrm{BAF}\ge 1-\kappa\\
\mathrm{AB} & \text{otherwise}
\end{cases}
```

where:
- $m_{\mathrm{snp}}$ is `--min-snps` (3);
- $\kappa$ is `--hap-baf-cutoff` (0.25).

A segment edge with $|\mathrm{POS\_2}-\mathrm{POS\_1}|\le 1$, i.e. the 0–1 bp edge between the two
sides of one junction, is `no_span` (a *phantom* segment) and gets no allele columns. A segment
that spans more than one block piece with SNPs, where some block with SNPs is unoriented
($o_b=0$), is `unknown`, because its pooled BAF mixes two arbitrary frames. `phase_status` is
`oriented` when every piece with SNPs lies in an oriented block, else `observed`.

An amplified segment never reaches BAF 0 or 1, because the unamplified chromosome copies still
contribute both alleles. On demo3, ecDNA segments on one haplotype read about 0.05 or 0.95.

### 3.3 Junction read label

For an observed junction with phased reads $r_A$ and $r_B$ and unphased reads $r_U$:

```math
f_B=\frac{r_B}{r_A+r_B},\qquad
h_{\mathrm{junc}}=\begin{cases}
\mathrm{unphased} & r_A+r_B<m_{\mathrm{ph}}\\
\mathrm{B} & f_B\ge \pi\\
\mathrm{A} & f_B\le 1-\pi\\
\mathrm{mixed} & \text{otherwise}
\end{cases}
```

where $h_{\mathrm{junc}}$ is the column `junction_hap`, $m_{\mathrm{ph}}$ is `--min-phased-reads` (5) and $\pi$ is `--junction-purity` (0.8). Imputed adjacencies get `imputed`, and junctions without
allele data get `no_data`. The column `phased_frac` is $(r_A+r_B)/(r_A+r_B+r_U)$.

**Per-end read labels** (`--diag-labeling-groups block` only; added 2026-11-13). With
`obs/adjacency_allele_ends.tsv` (the simulator's per-end phased reads, README "Observations"), each
end of an observed junction gets its own label from the reads attributed to that end:
`junction_hap_obs_end1/2` (A, B, mixed or unphased, with the same $m_{\mathrm{ph}}$ and $\pi$) and
the counts `NOV_A_obs_end1/2`, `NOV_B_obs_end1/2`.
- Ends are matched by junction (`AID`) and extremity (the `EID` in `NODE_1` / `NODE_2`), not by
  column order.
- The labels are in the **observed** phase frame of the end's block, the frame of the DIAG's allele
  copy numbers (section 5.6). They are meant for relations within a block.
- They separate a junction that crosses haplotypes, which $h_{\mathrm{junc}}$ above can only call
  `mixed`.
- On demo5, demo7 and 10 regenerated bench_nested cases, all 234 labelled ends agree with the truth
  (the truth haplotype in the block's observed frame), including the 58 ends of crossing
  junctions. The simulator's haplotags are exact, so real data would do worse.
- Without the option, these columns are not written and `edges.tsv` is unchanged.

Each junction end also gets a **flank**: the segment beside it, up to `--allele-flank` bp, and
stopping at the nearest other observed breakpoint more than `--bp-pair-gap` bp away. A `+` end is
a segment's high end, so its flank lies to the left; a `-` end's flank lies to the right. The
flank's oriented BAF and call give `BAF_end1/2`, `n_snps_end1/2` and `hap_end1/2` (`unknown`, as
for segments, when the flank spans several SNP-bearing pieces and one is unoriented). They combine
into `expected_hap`:

- `unknown` if either end is `unknown`;
- else `ambiguous` if either end is `AB`;
- else the shared haplotype if both ends agree;
- else `crossing`.

`allele_consistent` is set only when the read label is `A`, `B` or `mixed`:
- if `expected_hap` is `A` or `B`, it is true when the label equals it (so `mixed` is false);
- if `expected_hap` is `crossing`, it is true when the label is `mixed`, since the simulator draws
  a crossing read's haplotype from either end with equal probability;
- otherwise it is empty.

### 3.4 Phase-block orientation by junction votes

> **Provenance:** (c) new: this pipeline's idea. Pure-haplotype junctions orient the phase blocks
> of the segments they attach to. **Code:** `annotate_alleles` (votes), `::orient_sum`.
> [citation needed: published method that orients phase blocks with SV-junction reads, if any]

Each observed junction labelled $h_{\mathrm{junc}}\in\{A,B\}$ votes once in every block piece of
its two flanks whose own call, $h_{\mathrm{seg}}$ computed from the piece's **observed**
(unoriented) counts, is `A` or `B`. The vote is "same" if that call equals the junction label and
"flip" otherwise. Votes come from the **full** graph's junctions, before trimming.

```math
o_b=\operatorname{sign}\big(V^{\mathrm{same}}_b - V^{\mathrm{flip}}_b\big)\in\{1,-1,0\}
```

where:
- $V^{\mathrm{same}}_b$ and $V^{\mathrm{flip}}_b$ are the vote counts of block $b$;
- $o_b=1$ keeps the observed frame and $o_b=-1$ swaps A and B in every count of the block before
  any BAF or call is made;
- $o_b=0$ (tied, or no votes) keeps the observed frame, and the affected rows get
  `phase_status = observed`.

`BAF_observed` keeps the unoriented value. `used_for_phase_orient` marks the junctions whose
flanks touch an oriented block. The summary reports how many consistent junctions were not used
to orient blocks, which is the only independent part of the consistency check: the voting
junctions are consistent by construction. `--no-phase-orient` turns voting off.

**Known gap.** A block gets no vote when no pure junction attaches to a clearly one-haplotype
segment inside it. This happened in **demo7**: blocks chr4:185 and chr4:186 hold only
haplotype-crossing `ecdna1` junctions and pure-A `ecdna2` junctions on segments where `ecdna1`
(B) and `ecdna2` (A) overlap, which read as mixed (BAF ≈ 0.36). Those blocks kept an arbitrary
frame, A and B were swapped over about 1.6 Mb of `ecdna1`, and RCK's flow objective rose to
39.3. `segment_blocks.tsv` (section 3.5) lets stage 3 choose the frame of such blocks instead
(RCK `--block-flip unoriented`).

### 3.5 `phase_blocks.tsv` and `segment_blocks.tsv`

> **Provenance:** (c) new, yubi_dev@8720eaf (2026-10-25). **Code:**
> `subgraph_construct.py::phase_block_table`, `::segment_block_table`; copy numbers from
> `rck_inputs.py::span_cn`.

**Why.** Before 8720eaf, `phase_blocks.tsv` listed only voted blocks, and segments carried a
single pooled BAF. Stage 3 could not see that a segment straddled an unoriented block, nor
re-orient one.

- `phase_blocks.tsv` lists every block that a segment or junction-end flank of the **trimmed**
  subgraph touches, plus every voted block. Unvoted blocks get 0/0 votes, orientation 0 and
  `status = no_votes`. `n_snps` counts each SNP once, over the union of the subgraph's spans
  inside the block. Sorting is numeric within a chromosome. On demo7 the new rows show 14
  unoriented blocks: chr4:173–184 in the unamplified gap, plus chr4:185 and chr4:186.
- `segment_blocks.tsv` has one row per (segment, block piece). Phantom segments are excluded.
  Each row gives the observed-phase counts, the orientation, the oriented counts and BAF, and
  `CN_TOTAL`, `CN_A` and `CN_B` computed as for whole segments (section 5.3). The last piece
  includes the segment's end base, as the segment does.

**Effect.** demo7's union subgraph, rebuilt with this file, was otherwise byte-identical to the
committed one. RCK with `--block-flip unoriented` flipped chr4:185 and chr4:186. Its flow
objective fell from 39.26 to 9.13, and both nested species were recovered (composites
0.43 / 0 → 0.994 / 0.9996; amplicon-allele-analysis `CHANGELOG.md`, demo7 entries).

---

## 4. Seeds, candidate regions and trimming

> **Provenance:** (c) new: Yubi Mamiya's notebook, ported in yubi_dev@aacc399.
> `--observed-seeds-only` was added in the port; region growth (`--max-extend`) in yubi_dev@27f6232
> (2026-10-27). **Code:** `subgraph_construct.py::trim_graph`, `::amplified_runs`,
> `::grow_interval`.

### 4.1 Seeds

Seeds are chosen on the full graph.

- **Structural seeds:** both nodes of every adjacency edge (`variant` or `imputed_variant`) with
  weight $\ge$ `--strong-sv-support`. The edge may be observed or imputed. With `--observed-seeds-only`,
  imputed adjacencies are excluded: their weight is a depth (often 30 or more), so without the
  flag every depth-amplified region seeds itself, including ordinary copy-number gains.
- **Depth seeds:** nodes $v$ with $D_v \ge$ `--seed-cn-mult` $\times \operatorname{median}_u D_u$
  and $p_v <$ `--seed-pval` ($D_v$, $p_v$ of section 2.6).

The median runs over the graph's nodes, which sit at breakpoints and so mostly inside the
amplicons. It is therefore near the amplified depth, not the background. In bench_nested
`ctrl_separate` the median was 129 (s602) and 176 (s601) against a chr7 background of about 27,
and **no node was a depth seed**.

### 4.2 Candidate regions

Each seed node at position $x$ gets the interval $[x-\mathrm{buf},\,x+\mathrm{buf}]$, where
$\mathrm{buf}$ is `--local-buffer` (25 kb). Structural seeds then grow (section 4.3). On each
chromosome, intervals are sorted by start and an interval is merged into the previous one when it
starts at most `--max-merge-gap` (1 Mb) after the previous one's end. Only merged regions that
contain the position of a structural seed are kept: these are the **candidate regions**.

### 4.3 Region growth along amplified runs (`--max-extend`)

> **Provenance:** (c) new, yubi_dev@27f6232. **Motivating failure:** bench_nested
> `ctrl_separate_s601` and `s602`.

An **amplified run** on chromosome $c$ is a maximal sequence of consecutive reference edges of
the full graph, sorted by start, each with weight $\bar d_e > T_c$ (section 2.2). Consecutive reference edges are
joined by one extremity edge, so a run is contiguous reference sequence. A structural seed's
interval $[s,e]$ grows along every run $R=\{[l_r,h_r]\}$ (its edges' spans) that it touches:

```math
e' = \max\!\Big(e,\; \max\{h_r : e<h_r\le e+X_{\max}\} + \mathrm{buf}\Big),\qquad
s' = \min\!\Big(s,\; \min\{l_r : s-X_{\max}\le l_r< s\} - \mathrm{buf}\Big)
```

where:
- $X_{\max}$ is `--max-extend` (5,000,000) and $\mathrm{buf}$ is `--local-buffer`;
- a run touches $[s,e]$ when its first edge starts at or before $e$ and its last edge ends at or
  after $s$;
- a term is skipped when its set is empty;
- each touched run is applied to the original $[s,e]$, and $e'$, $s'$ keep the furthest result.

Growth therefore stops at the last whole edge of the run within $X_{\max}$ of the interval. It does not
cut an edge at exactly $X_{\max}$. Depth seeds do not grow. A run that growth added sequence on is
listed under `Extended along amplified runs` in `summary.txt` (and as `[extend]` in the log). It
is marked `CAP` when no final region covers it whole.

**Why.** Candidate regions used to be only $\pm b$ around each seed, merged across gaps of at
most 1 Mb. An amplified stretch more than about 1 Mb from every junction end was dropped even
when its depth was clearly amplified. Depth seeds did not fill the gaps (section 4.1).

- In s602, `ecdna2`'s chr7 junction ends at 55.536, 56.620, 56.656, 56.906 and 57.975 Mb left
  gaps of 1.034 Mb and 1.019 Mb, and 4 of its 8 segments were lost.
- In s601, a 1.387 Mb gap on chr1 (211.003–212.390 Mb) lost 3 segments.

**Effect.** Rebuilt with growth, the two subgraphs went from 13/16 (s601) and 12/16 (s602) true
segments to 16/16, with all junctions kept. Both pass `verify_subgraph.py`. On the other 12
bench_nested subgraphs and demo5–demo8, `edges.tsv`, `nodes.tsv`, `phase_blocks.tsv`,
`segment_blocks.tsv`, `scale.json`, `cn_profile.tsv`, `paths.tsv` and `truth_coverage.tsv` were
byte-identical. Only `summary.txt` changed, in 14 of these 18 folders. No region hit the cap, and
`--max-extend 0` reproduces the old regions. In stage 3, `ctrl_separate_s601` went from composite
0.759 to 0.982 (RCK `results/bench_nested/README.md`).

**Related work.** AA and CoRAL also start their search from amplified seed intervals
[Deshpande et al. 2019](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#deshpande2019) [Zhu et al. 2024](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zhu2024). This growth rule, along contiguous above-threshold reference
sequence from junction seeds, is this pipeline's own.

### 4.4 Trimming

1. A node is a *candidate* when its position lies in a candidate region of its chromosome
   (inclusive). Keep the edges whose two nodes are both candidates: segment, reference-adjacency
   and adjacency edges alike.
2. Also keep adjacency edges with weight $\ge$ `--jump-sv-support` even when they leave the
   regions. Imputed adjacencies count only without `--observed-seeds-only`.
3. Drop connected pieces (of the kept edges, as an undirected graph) with fewer than
   `--min-island-nodes` nodes.

The trimmed nodes are the nodes of the kept edges. The trimmed nodes and edges, with the allele
columns of section 3, are `nodes.tsv` and `edges.tsv`. A kept segment edge can span a gap between
two candidate regions when no extremity lies between them, because segment edges join consecutive
extremities.

---

## 5. Inputs for RCK ecDNA (`rck_inputs.py`)

> **Provenance:** (c) new, yubi_dev@bf79d23 (2026-10-23). Path clipping was added in
> yubi_dev@e3fcba5 (2026-10-29). **Code:** `simulations/rck_inputs.py::RCKInputs`, called from
> `subgraph_construct.py::main` / `::run_one`.

**Why.** RCK `rck-ecdna` first needed windows, extremities and HATCHet input next to the
subgraph. Writing the scales and copy numbers into the subgraph folder lets RCK run from the
folder alone (`--subgraph-dir`, RCK `--inputs subgraph`). Everything here is computed from
`obs/`. Two scales convert counts to copy numbers:

- $\gamma$ (`depth_per_copy`): tumor depth contributed by one copy per cell, averaged over cells;
- $\theta$ (`junction_reads_per_copy`): reads spanning one copy of an adjacency.

### 5.1 Depth per copy γ: purity and ploidy fit

> **Provenance:** (c) modified from ASCAT [Van Loo et al. 2010](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#vanloo2010). Borrowed from ASCAT: a grid over
> tumor purity, scoring each candidate by how close the implied allele-specific tumor copy
> numbers are to non-negative integers. New here:
> - parameterising the grid by the copy number at median depth;
> - segment allelic imbalance from *phased* SNP sums with the binomial variance removed;
> - a BAF consistency term;
> - per-ploidy-class optima;
> - choosing the class jointly over tumor samples. HATCHet also infers copy numbers jointly over
>   several samples and decides between solutions with and without a whole-genome duplication
>   [Zaccaria & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zaccaria2020); here only the ploidy class is shared, not the copy numbers.
>
> **Code:** `rck_inputs.py::_blocks`, `::_segments`, `::_fit`, `::estimate_scales`.

**Why.** Bulk depth gives copy number only up to a scale. "Mean depth / 2" is wrong as soon as
the tumor is not diploid: with a whole-genome doubling every copy number comes out about half.

This is computed once per run, for **every** sample column, from the raw 1 kb windows of `obs/`
(not the aggregated or normal-corrected depth of section 2.1).

**Step 1: blocks.** The genome is cut into 1 Mb blocks $g$ (by window `START`) with mean depth
$\bar d_g$ over the windows with finite depth. Blocks with fewer than half their windows are
dropped. Phased SNP counts (every SNP of the sample column) are summed in 100 kb sub-blocks $q$,
and sub-blocks with $N_q=N^A_q+N^B_q\ge 200$ are kept. Phase flips are rare at that size. The
squared imbalance of a sub-block, with the sampling variance removed, is

```math
\delta_q=\Big(x_q-\tfrac12\Big)^2-c_{\mathrm{od}}\,\frac{x_q(1-x_q)}{N_q},\qquad x_q=\frac{N^B_q}{N_q},
```

and $D_g$ is the mean of $\delta_q$ over the kept sub-blocks of block $g$. A block needs at least
5 such sub-blocks. A sample without SNP files, or with no block left, is treated like the normal
sample in step 5.

- $c_{\mathrm{od}}=1.15$ (`OVERDISPERSION`) inflates the binomial variance for beta-binomial
  allele counts. [citation needed: source of the 1.15 over-dispersion factor]

**Step 2: segments.** With $\tilde d$ the median depth of the blocks kept in step 1 and
$r_g=\bar d_g/\tilde d$, blocks with $r_g\ge 2.5$ are dropped, since amplified blocks would only
add noise. Each chromosome's blocks are segmented with PELT [Killick et al. 2012](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#killick2012) (ruptures, L2
cost, minimum 3 blocks, penalty 20) on the 2-D signal
$\big(r_g/0.05,\ \sqrt{\max(D_g,0)}/0.02\big)$. A chromosome with fewer than 6 blocks is one
segment. These segments $k$ exist only inside this fit. Segment $k$ has $|k|$ blocks and

```math
R_k=\operatorname{mean}_{g\in k} r_g,\qquad
M_k=\tfrac12-\sqrt{\max\big(\operatorname{mean}_{g\in k}D_g,\,0\big)},\qquad
w_k=\frac{|k|}{\sum_{k'} |k'|}
```

where $M_k$ is the segment's minor-allele BAF (mBAF).

**Step 3: grid score.** For each purity $\rho\in\{0.20,0.21,\dots,1.00\}$ and each cell-averaged
copy number at median depth $c_{\mathrm{med}}\in\{1.000,1.005,\dots,8.000\}$ (1401 values):

```math
\tau_k=R_k\,c_{\mathrm{med}},\qquad
n^{\mathrm{maj}}_k=\frac{\tau_k(1-M_k)-(1-\rho)}{\rho},\qquad
n^{\mathrm{min}}_k=\frac{\tau_k M_k-(1-\rho)}{\rho}
```

```math
\hat n^{\mathrm{maj}}_k=\max\!\big(0,\operatorname{round}(n^{\mathrm{maj}}_k)\big),\qquad
\hat n^{\mathrm{min}}_k=\max\!\big(0,\operatorname{round}(n^{\mathrm{min}}_k)\big)
```

```math
e_k=\min\!\Big(|n^{\mathrm{maj}}_k-\hat n^{\mathrm{maj}}_k|+|n^{\mathrm{min}}_k-\hat n^{\mathrm{min}}_k|,\ \tfrac12\Big)+\tfrac12\,\mathbf 1\big[n^{\mathrm{min}}_k<-0.3\big]
```

```math
\hat m_k=\frac{\rho\,\min(\hat n^{\mathrm{maj}}_k,\hat n^{\mathrm{min}}_k)+(1-\rho)}{\rho\,(\hat n^{\mathrm{maj}}_k+\hat n^{\mathrm{min}}_k)+2(1-\rho)},\qquad
e^{\mathrm{BAF}}_k=\min\!\Big(\frac{|M_k-\hat m_k|}{0.01},\ 6\Big)
```

```math
\mathcal S(\rho,c_{\mathrm{med}})=\sum_k w_k\,e_k\;+\;\kappa_{\mathrm{BAF}}\sum_k w_k\,e^{\mathrm{BAF}}_k,\qquad \kappa_{\mathrm{BAF}}=0.03
```

where:
- $\tau_k$ is the segment's cell-averaged total copy number;
- $n^{\mathrm{maj}}_k$ and $n^{\mathrm{min}}_k$ are the tumor's major and minor allele copy
  numbers, after removing the normal cells' one copy of each allele, and
  $\hat n^{\mathrm{maj}}_k$, $\hat n^{\mathrm{min}}_k$ the nearest non-negative integers;
- $e_k$ is the distance to the nearest integer state (the ASCAT idea), capped at ½, plus a
  penalty for clearly negative minor copy numbers;
- $\hat m_k$ is the mBAF that the integer state predicts;
- $e^{\mathrm{BAF}}_k$ is the BAF consistency term. It separates, for example, a pure diploid tumor from an
  impure tetraploid one: copy-neutral LOH reads BAF 0 in the first and $(1-\rho)/2$ in the second.

**Step 4: ploidy classes.** Each grid point has a tumor ploidy
$\Pi_T=\sum_k w_k(\hat n^{\mathrm{maj}}_k+\hat n^{\mathrm{min}}_k)$ and a cell ploidy
$\Pi_C=\sum_k w_k\tau_k$. Points with $\Pi_T\in[1.5,6.5]$ fall into class
$K=2\operatorname{round}(\Pi_T/2)\in\{2,4,6\}$. The point of lowest $\mathcal S$ in each class is
kept, with its $c^{*}_{\mathrm{med},K}$ and $\rho^{*}_K$, and it gives

```math
\gamma_K=\tilde d / c^{*}_{\mathrm{med},K} .
```

**Step 5: joint class.** A whole-genome doubling is truncal, so the class is chosen once for all
tumor samples:

```math
K^{*}=\arg\min_{K}\ \sum_{s\in\text{tumors}} \mathcal S_s(K),
```

over the classes every tumor sample has, where $\mathcal S_s(K)$ is sample $s$'s best score in
class $K$.
- Each sample then takes its own $\gamma$ and purity within $K^{*}$.
- `--rck-ploidy {2,4,6}` sets $K^{*}$ directly. A sample that lacks that class uses its own best
  class.
- The normal sample, and any sample without usable SNP blocks (step 1), gets
  $\gamma=\tilde d/2$ (class 2, purity 1).
- With several tumor columns (`--sample mean-tumor`), $\gamma$ is the mean of their $\gamma$s,
  since mean depth scales linearly. `scale.json` then reports the first column's purity and
  ploidy.
- `--rck-depth-per-copy` overrides $\gamma$.

`scale.json` keeps every class's solution (`alternatives`), so a wrong call is easy to spot.

Checked on:
- demo3: 13.76, truth about 13.8;
- demo4: 13.68, truth about 13.7;
- a run with a whole-genome doubling: 7.29 at purity 0.80, truth 7.29 at 0.80.

**Known failure: bench_nested `nest_cross_3sp_s403`** (bench_nested_v2). The fit chose class 6
(purity 0.57, γ = 6.51; the other cases are about 13.8, and the truth purity is 0.80) by a score
of 0.114 against 0.122 for class 2. Segment copy numbers came out about 2× the truth. The first
benchmark's `nest_cross_1to1_s501`, `s502` and `nest_cross_3sp_s406` had the same error (class 4,
γ 7.4–7.9), and s502's correct fit had won by only 0.002.

A rule that chose the class from the matched normal was proposed and withdrawn on 2026-10-31.
Across classes, $\gamma\times$ cell ploidy is the tumor's mean depth, so a normal cannot pick
the class; the rule only encoded "prefer ploidy 2". The bench subgraphs are therefore built with
an explicit `--rck-ploidy 2` (`BENCH_NESTED_RCK_PLOIDY=2`). s403's copy numbers then match the
truth (0.93×), but RCK still fails on it (0.545), so that failure lies in the decomposition, not
the scale. See amplicon-allele-analysis `CHANGELOG.md` and RCK `results/bench_nested/README.md`.

### 5.2 Junction reads per copy θ

> **Provenance:** (c) new. **Code:** `rck_inputs.py::junction_scale`.

```math
\theta=\frac{\sum_{x\in\mathcal X_{\mathrm{bg}}}\ \mathrm{REF}(x)}{\sum_{x\in\mathcal X_{\mathrm{bg}}}\ \bar d_x/\gamma_1}
```

where:
- $\mathrm{REF}(x)$ is extremity $x$'s reference read count `#REF`;
- $\mathcal X_{\mathrm{bg}}$ is the set of **background extremities**: rows of `extremity.tsv`
  (the whole genome, not only the subgraph) whose position (`POS0`, else `START`) is more than
  1 Mb outside every discovered amplicon's breakpoint span on its chromosome, with local copy
  number $\bar d_x/\gamma_1\in[0.5,8]$;
- $\bar d_x$ is the mean raw window depth of the first tumor column over
  $[x-25\,\mathrm{kb},\,x+25\,\mathrm{kb})$;
- $\gamma_1$ is the depth per copy of the **first tumor sample**: the γ in use when `--sample`
  selects that sample alone (so `--rck-depth-per-copy` applies), else that sample's own fitted γ.
  The simulator writes SV tables for that sample only, so $\theta$ and every junction copy number
  refer to it (`junction_sample` in `scale.json`).

$\theta$ is not estimated with fewer than 5 background extremities, and must then be given with
`--rck-junction-reads-per-copy`. With `--chroms`, no amplicon is excluded.

**Observed bias.** The fitted $\theta$ is below the simulator's value:
- demo7: 4.55 against 6.50, which put junction copy numbers about 40% above segment copy
  numbers;
- bench_nested: 2.6–5.9 against 6.5.

demo5 and demo6 had fewer than 5 background extremities. Every tracked demo and bench subgraph
is therefore built with `--rck-junction-reads-per-copy 6.5` (`bench_nested.py::SUBGRAPH_FLAGS`),
the simulator's own value. The data alone give about 6.6: on demo5, the ecDNA junctions give
6.58, and demo5's `estimate_junction_theta.py` reproduces 6.50 from the simulator settings.
Section 7 gives a possible cause.

### 5.3 Copy-number columns

> **Code:** `rck_inputs.py::span_cn`, `::annotate_edges`.

For a segment edge over $[l,h]$ (inclusive end) with oriented BAF and $n_{\mathrm{snps}}$ SNPs:

```math
\mathrm{CN}^{\mathrm{tot}}=\frac{\bar d_{[l,h+1)}}{\gamma},\qquad
\mathrm{CN}^{A}=\mathrm{CN}^{\mathrm{tot}}\,(1-\mathrm{BAF}),\qquad
\mathrm{CN}^{B}=\mathrm{CN}^{\mathrm{tot}}\,\mathrm{BAF}
```

where:
- $\mathrm{CN}^{\mathrm{tot}}$, $\mathrm{CN}^{A}$ and $\mathrm{CN}^{B}$ are the columns `CN_TOTAL`, `CN_A` and `CN_B`;
- $\bar d$ is the mean depth of the `--sample` column(s) over the raw 1 kb windows overlapping
  $[l,h+1)$, falling back to the edge's `WEIGHT` when no window has depth. It is **not** the
  aggregated or normal-corrected depth of section 2.1, so with `--depth-mode normal-corrected`,
  `CN_TOTAL` and `WEIGHT` come from different depth signals;
- `CN_A` and `CN_B` are left empty below 5 SNPs (`MIN_SNPS_ALLELE`).

These are **observed** cell-averaged segment copy numbers of the bulk sample, normal cells
included. They are not RCK's input: RCK's input is per-clone, integer and allele-specific
($\tilde C$, section 5.6). RCK-ecDNA's bulk route uses them as its segment observations. For an
`extremity` or `variant` edge with weight $\mathrm{REF}(x)$ or $\mathrm{NOV}(a)$:

```math
\mathrm{CN}=\mathrm{REF}(x)/\theta \quad\text{or}\quad \mathrm{NOV}(a)/\theta .
```

This is the **observed adjacency copy number**: reference adjacency for `extremity` edges, novel
adjacency for `variant` edges. RCK assigns the integer **inferred** adjacency copy number
($\mu_i$ of the adjacency edge). Imputed adjacencies get no `CN`, nor does any edge when θ is
unknown.

### 5.4 `cn_profile.tsv` and region flank copy numbers

`cn_profile.tsv` holds the cell-averaged copy number $\bar d/\gamma$ in 100 kb bins (raw windows
grouped by `START`, finite depths only) along every chromosome of the subgraph
(`rck_inputs.py::cn_profile`). In `scale.json`, `region_flank_cn` is,
for each run of segments (merged across gaps of at most 1 Mb, `::regions_of`), the mean of
$\bar d/\gamma$ over $[s-1\,\mathrm{Mb}, s-10\,\mathrm{kb})$ and
$[e+10\,\mathrm{kb}, e+1\,\mathrm{Mb})$ (a side that ends at or before position 0 is skipped). RCK-ecDNA's
bulk route uses it as the background copy number beside each amplified region. The multi-clone
DIAG replaces it with flank segments (section 5.6).

### 5.5 Long-read paths (`paths.tsv`, `clip_path`)

> **Provenance:** (c) new. The path filter is from yubi_dev@bf79d23; clipping was added in
> yubi_dev@e3fcba5. **Code:** `rck_inputs.py::subgraph_paths`, `::clip_path`,
> `::_reference_join`.

A path from `obs/path.tsv` is a list of extremity tokens in (entry, exit) pairs, one per segment
traversal (`chr:pos±@±`; the part before `@` is the EID). Each inner (exit, entry) pair is a join.
A path with an odd number of tokens, or fewer than 2, is dropped. `clip_path` merges into one traversal any join
that is a plain reference continuation ($\mathrm{chr}{:}p{+}$ next to $\mathrm{chr}{:}(p{+}1){-}$)
whose extremities are not subgraph nodes. Every remaining join must be between subgraph nodes,
and at least one join must remain. The read's outer tokens are kept as they are, since RCK
compares paths junction by junction. `NSTEP` follows the clipped path.

**Why.** The simulator cuts paths at its own segment boundaries. Under inherited haplotype labels
(stage 1, `hap_labels: inherit`), some of those boundaries are reference continuations with no
subgraph node. The old rule dropped a path unless every boundary, read ends included, was a
node. As a result, `paths.tsv` was empty for bench_nested_v2 `ctrl_dup_s702` and `s703`, and most
paths were dropped elsewhere.

**Effect.** On bench_nested_v2 the clipped paths raise the count from 0–10 to 6–23 per case, and
the paths spanning at least 2 junctions (the ones RCK uses) from 0–2 to 0–3. The graphs are
byte-identical. RCK on the rebuilt s703 and s301 was unchanged, because their few multi-junction
paths are already explained by the wrong rank-1 answers.

---

### 5.6 Clone copy-number profiles and the annotated DIAG (`clone_profiles.py`, `rck_diag.py`)

*Category (c) new; added on `yubi_CNP_ionic` (2026-11-13) for RCK's multi-clone model
(RCK `docs/multiclone_plan.md`).*

The original RCK (`OptModelMultiClone`) never sees bulk depth. Its only data term is the
distance between its inferred clone- and haplotype-specific segment copy numbers $(a_{i,j},b_{i,j})$
and per-clone **allele-specific** input copy numbers $\{\hat c_{i,j},\check c_{i,j}\}$ from an
upstream caller such as HATCHet. The distance is $\lVert C-\tilde C\rVert_{\mathcal F}$, weighted by
$L(j)$, with one A/B flip per fragment $f\in\mathcal F$ (Aganezov & Raphael 2020, Methods,
"Uncertainty in copy number measurements"). From it RCK infers per-clone integer karyotypes.
`--clone-profiles {truth,hatchet}` supplies $\tilde C$ and writes the subgraph once more, as the
labelled DIAG `<subgraph>/rck_input/`, in RCK's native formats.

**Inputs:** the trimmed subgraph (`edges.tsv` with allele columns), `phase_blocks.tsv`,
`paths.tsv`, the SNP index of section 3, the clone profiles below and, with
`--diag-labeling-groups block`, the per-end read labels of section 3.3. **Output:** the files in
the table at the end of this section. The steps run in this order (`rck_diag.py::build`, `::write`).

**Step 1: clone profiles (`clone_profiles.py`).** One long table
`chrom start end clone u cn_A cn_B` (1-based inclusive) for clones $i=1..n$ with cell fractions
$u_i$:
- `truth`: `truth/rck/rck.scnt.tsv` and `U` (cell fraction, not `V`) of `truth/proportions.tsv`
  for `--clone-sample` (default: the first tumor sample).
  - `rck.scnt.tsv` holds every clone's copy numbers $(a_{i,j},b_{i,j})$ with its ecDNA copies
    folded in (`src/writers.py::_clone_cn_with_ecdna`), in the **true** haplotype frame.
  - `clones.tsv` is not used: it holds chromosomal copies only.
  - This is the deliberate truth exception above. It is optimistic: the copy numbers are exact
    integers, while HATCHet's are rounded, capped (`cnmax`) and averaged over clones in high-copy
    amplicons.
- `hatchet`: `--hatchet-seg best.seg.ucn` (`cn_<clone>` = `A|B`, `u_<clone>`; 0-based half-open,
  converted to 1-based inclusive), for real data.
- Every clone must have the same segments on a chromosome. The normal clone is dropped from the
  table RCK gets (RCK models tumor clones only), but kept for the expected BAF in step 5.

**Step 2: novel adjacencies** (`novel_adjacencies`). The `variant` and `imputed_variant` edges of
the trimmed subgraph, observed ones first. Each is dropped if:
- an end has no orientation;
- it is the reference join itself (`+` at $p$, `-` at $p+1$; section 2.4);
- its two positions repeat an earlier kept edge.

Every adjacency end defines a **cut point**: a `+` end at $p$ forces a segment to end at $p$, a
`-` end at $p$ forces one to end at $p-1$ (`cut_points`).

**Step 3: segments and flanks** (`subgraph_segments`, `with_flanks`).
1. The trimmed subgraph's segment (`reference`) edges $(\mathrm{chr},\mathrm{POS\_1},\mathrm{POS\_2})$,
   as RCK's 1-based inclusive segments (section 0.4). Overlapping edges are an error.
2. A cut point outside every run of contiguous segments (an end on an isolated node) gets a
   zero-length anchor, so it is flanked like a region end.
3. **Flanks.** Runs of contiguous segments, and anchors, are merged when they touch.
   - The first run on a chromosome gets a flank segment of `--flank-bp` (1 Mb) on its left; the
     last run gets one on its right.
   - Between two runs, a gap of at most 2 × `--flank-bp` is filled by two flank segments split at
     its midpoint. A longer gap gets a `--flank-bp` flank on each side.
   - Flanks stop at position 1 and at the last profile position of that chromosome.
   - A chromosomal copy enters and leaves the subgraph through a flank. This replaces
     `region_flank_cn` (section 5.4) in a form RCK handles natively.

**Step 4: refinement** (`refine`). RCK assumes copy numbers are constant within a segment. Every
segment and flank is cut:
- always, at the cut points inside it and at phase-block boundaries (positions $kL_{\mathrm{pb}}$),
  because each block is one RCK fragment and fragments must be unions of segments;
- at every change point of any tumor clone's copy number (or profile gap), only when both parts
  keep at least `--refine-min-bp` (500 bp).

Shorter slivers come from the 1 bp offsets between the simulator's bins and its breakpoints and
are not cut. Each final piece takes the copy numbers of the profile row that overlaps it most (the
nearest row when none overlaps, logged when under half is covered). Each cut adds an extremity
pair joined only by a reference adjacency.

**Step 5: the observed phase frame** (`observed_frame_blocks`, `to_observed_frame`).
- *Why.* `rck.scnt.tsv` is in the true haplotype frame. HATCHet's allele-specific copy numbers are
  in the frame of the phased SNP counts it reads, here the observed frame of `obs/`, which flips
  independently in every phase block (section 3.1). Handing RCK the true frame would leak the
  phase it has to infer.
- *Decision.* For every final piece $j$ in block $b$, the expected bulk BAF in the true frame, over
  the normal and tumor clones, is

  ```math
  \bar p_j=\operatorname{clip}\Big(\frac{\sum_i u_i\,b_{i,j}}{\sum_i u_i\,(a_{i,j}+b_{i,j})},\ 10^{-3},\ 1-10^{-3}\Big),
  \qquad
  \mathrm{LLR}_b=\sum_{j\in b}\big(N^B_j-N^A_j\big)\,\ln\frac{\bar p_j}{1-\bar p_j}
  ```

  where $N^A_j$, $N^B_j$ are the observed (unoriented) SNP counts over the piece. This is the
  binomial log-likelihood ratio of the counts under $\bar p_j$ against its mirror $1-\bar p_j$.
- $\mathrm{LLR}_b<0$ swaps A and B of every piece in block $b$ (flip −1). Otherwise the frame is
  kept.
- $\mathrm{LLR}_b=0$ (balanced copy numbers, or no SNPs) is status `undetermined`; it does not
  matter for balanced segments. A piece with zero total copy number adds nothing.
- The junction-vote orientation (section 3.4) and `truth/phasing.tsv` are not used.
- The result is RCK's allele-specific input: per clone, $\{\hat c_{i,j},\check c_{i,j}\}$ is the
  pair $(a_{i,j},b_{i,j})$ in the observed frame. RCK's own fragment flip then has to recover the
  phase, as in the paper. `--clone-profiles` needs the SNP counts and refuses `--no-alleles`.

**Step 6: telomere positions** (`telomeres_of`). Every segment start with no segment ending just
before it (`-`), and every segment end with none starting just after it (`+`). These are the outer
ends of the flanks, also around long gaps. They are passed as `--telomere-positions`, adding to
RCK's $T(R)$ the extremities where an inferred karyotype may have copy-number excess.

**Step 7: adjacency files.** The adjacencies kept in step 2 are written as follows:
- Observed novel adjacencies, RCK's $\tilde A_N$, go to `rck.adj.tsv`.
- Imputed ones (section 2.4) go to `rck.adj.imputed.tsv`. This is not an RCK input: plain RCK would
  treat them as observed calls, and its utilisation constraint (at least a fraction $P=1-$`fp`
  present) would force most of them in. Only RCK-ecDNA reads them, with `--imputed-penalty`.
- Reference adjacencies are not listed: RCK derives them from consecutive segments
  (`get_ref_adjacencies_from_segments`).

**Step 8: molecule groups** (`molecule_groups`).
- Every path of `paths.tsv` (section 5.5) whose joins include at least two distinct observed novel
  adjacencies becomes one molecule group $u\in\mathcal U$ (`agt=M`, `gid` = the path ID,
  `support` = its `#NOV`).
- Joins that are reference continuations are skipped. A path that uses an imputed or dropped
  adjacency gives no group.
- The paper requires all of a group's adjacencies to be present in one clone. RCK's code relaxes
  this to a fraction $1-$`fp`; `fp` is left to RCK's default.

**Step 9 (optional): labelling groups from junction reads** (`--diag-labeling-groups block`, off by
default). *Added 2026-11-13.* This passes the per-end junction read labels
(`junction_hap_obs_end1/2`, section 3.3) to RCK as its own labelling groups (`agt=L`). Labelling
groups are a feature of RCK's code; they are not in the paper.

*Why RCK needs them.*
- RCK infers each novel adjacency's haplotype labelling (AA/AB/BA/BB) from the allele-specific
  copy numbers alone. It never reads `junction_hap`.
- A labelling is therefore fixed only where the copy numbers force it. Each phase block (RCK
  fragment) has its own free A/B flip, and an ecDNA junction joins distant blocks that only novel
  adjacencies connect. So several combinations of block flips and labellings fit the copy numbers
  equally well.
- For RCK's own output, a copy-number karyotype graph, these are equally good answers. For
  RCK-ecDNA, which decomposes the karyotype into molecules, they are different answers: nested or
  overlapping species share segments, and a wrong labelling routes their copies differently.
- On demo7, RCK labelled the inner species' junctions AB/BA instead of AA, at the same objective
  (0). The decomposition then merged the inner species into the outer one.
- Labelling groups are RCK's existing input for this kind of evidence. RCK enforces them in its
  unmodified model (`OptModelMultiClone.define_constraints_for_adjacency_groups_labeling`): all
  listed adjacency ends lie on one shared haplotype, in every clone, without saying which. Plain
  RCK's default preprocessing even infers such groups itself (`infer_short_nas_labeling_groups`),
  which the DIAG's `--no-pre` run turns off. So the option adds input, not a change to RCK's
  model.

*What is written* (`rck_diag.py::labeling_groups`):
1. Every end of an observed novel adjacency whose **per-end** read label
   (`junction_hap_obs_end1/2`, section 3.3) is `A` or `B` is used. The option needs
   `obs/adjacency_allele_ends.tsv` and refuses to run without it. `mixed`, `unphased`, `no_data`
   and `imputed` give nothing.
   - *Why per end (changed 2026-11-13; the first version gave a junction's single `junction_hap`
     to both ends):* a junction that crosses haplotypes has one end on A and the other on B. One
     label for both ends would force one of them onto the wrong haplotype as soon as it shares a
     block with another grouped end. On the current simulator such junctions get `junction_hap`
     `mixed` and were simply left out. Per-end labels put their ends in the right groups.
2. Each end is placed in the phase block of the segment it lies on.
3. The ends of one block with one label form one group if there are at least two:
   - `gid` is `lab_<block>_<label>`;
   - `aids` lists the adjacencies;
   - `extra` is `agt=L;agl=<which end of each adjacency, 0 or 1>;phase_block=<block>;read_hap_obs=<label>`.

*No group spans two blocks.*
- Read haplotags are comparable only within a phase block: a real long-read phaser labels reads
  per block. Grouping A ends of different blocks would use the true phase between blocks, which
  is what the observed frame (above) keeps from RCK.
- For the same reason a group never says *which* haplotype.
- An end that is alone with its label in its block gives no group; `diag.log` lists it.

*Merges RCK would make.* RCK's refinement of labelling groups (`refined_labeling_groups`, run by
`rck_run.py` and by RCK-ecDNA's multi-clone route) merges two groups if they share an extremity, or
if their ends sit on the two sides of one reference adjacency.
- Such a merge could join two blocks, or an A and a B group into a contradiction.
- The writer reproduces the merge and drops every group of a component that would hold more than
  one (block, label), reporting it in `diag.log`.

*Limits.*
- RCK's groups can only say "same haplotype". That the A ends and the B ends of a block are on
  opposite haplotypes is not passed on.
- The constraint is hard: a wrong per-end label would force a wrong labelling, and the purity
  threshold is the only guard.
- At such an extremity, RCK's group also covers an imputed adjacency (when RCK-ecDNA reads
  `rck.adj.imputed.tsv`): it must then use the same haplotype or stay unused.

*Effect.*
- With the option, `edges.tsv` gains the per-end columns, and `rck.adj.tsv` gains
  `hap_obs_end1/2`, `rck.adjgroups.tsv` the groups and `diag.log` the messages. Without it,
  every output is byte-identical (checked on demo7).
- demo5 gets one group (block chr17:5, B in its observed frame, 3 ends); its result stays exact.
- demo7 gets 5 groups (blocks chr4:171 A and B, 172 B, 186 B, 187 B). RCK-ecDNA's multi-clone run
  recovers both nested species with exact per-clone copies (26/13, 14/7) and scores 1.0, both
  absolute and within phase blocks (RCK `docs/ecDNA.md` §11.4).
  - The groups in neighbouring blocks, linked by the junctions and the copy numbers, now also fix
    the relative phase of the blocks.
  - With the first, single-label version demo7 had 1 group, ψ 4/4, and 0.693 absolute and 1.0
    within blocks.

**Outputs** (`<subgraph>/rck_input/`):

| file | RCK flag | contents |
|---|---|---|
| `rck.scnt.tsv` | `--scnt` | segments; `extra` = `cn={'clone1': {'A': .., 'B': ..}, ...}` (observed frame, tumor clones), `cnb=` the bounds, `kind=subgraph\|flank` |
| `rck.adj.tsv` | `--adjacencies` | observed novel adjacencies; `extra` = `at=N`, `#NOV`, `#REF` (both ends' extremities), `junction_hap`, `imputed=0`, `edge_type`; with `--diag-labeling-groups block` also `hap_obs_end1`, `hap_obs_end2` |
| `rck.adj.imputed.tsv` | (none) | imputed candidates, same format, `imputed=1`; read only by `rck-ecdna --imputed-penalty` |
| `rck.fragments.tsv` | `--fragments` | one fragment $f$ per (chromosome, phase block), from its first to its last segment; `extra` = `phase_block`, and the junction-vote `vote_orientation`, `votes_same`, `votes_flip` for diagnostics |
| `rck.telomeres.tsv` | `--telomere-positions` | `chr coord strand`: segment ends with no segment next to them (step 6) |
| `rck.adjgroups.tsv` | `--adjacency-groups` | molecule groups (`agt=M;support=…`), one per `paths.tsv` path with ≥ 2 observed novel adjacencies; `fp` left to RCK's default. With `--diag-labeling-groups block` also labelling groups (`agt=L;agl=…;phase_block=…;read_hap_obs=…`), one per phase block and per-end read label (step 9) |
| `rck.scnb.tsv` | `--scnb` | the bounds: RCK's `uniform-min-max` with min 0 and max = `--scnb-max` (default max(10, 2 × the largest per-haplotype input copy number); RCK's default 10 would cap a 20-copy ecDNA) |
| `clone_proportions.tsv` | (none) | `clone, u`, tumor clones; only for bulk ecDNA proportions |
| `diag_segments.tsv`, `diag.log` | (none) | every segment with origin, block and copy numbers; counts and what was dropped |

The bounds are written twice: in the `cnb` entry of `--scnt`, which RCK reads natively
(`extract_scnb_from_segments`), and in `rck.scnb.tsv` for `--scnb`. RCK's `--scnb` reader failed
until RCK `yubi_CNP_ionic` 60ca24d (`rck_run.py` passed a `SegmentCopyNumberBoundaries` object to
`.update()`, which expects a dict); with an older RCK, rely on the `cnb` entry.

**Running the unmodified RCK on it.** Everything is aligned already, as RCK's own preprocessing
would leave it, so run with `--no-pre` (with preprocessing on, RCK merges same-copy-number
segments and replaces `--fragments` with them):

```bash
python rck/rck_run.py --scnt rck_input/rck.scnt.tsv --adjacencies rck_input/rck.adj.tsv \
    --fragments rck_input/rck.fragments.tsv --telomere-positions rck_input/rck.telomeres.tsv \
    --adjacency-groups rck_input/rck.adjgroups.tsv --no-pre --workdir RCK-demo5 --post-check-all
```

On demo5 (2026-11-13; 18 segments of which 8 flank, 3 novel adjacencies, 1 molecule group,
9 fragments) it solves to optimality in 2 s with objective 0, every post-check passes, the
fragment flips recover the true frame (A = 21 on the whole amplicon) and the ecDNA is a 20-copy
circulation of the three junctions on haplotype A. Before RCK `yubi_CNP_ionic` 18dd969,
`rck_run.py` imported PyVCF (`vcf`), which the gurobi env lacks, and needed an empty `vcf` module
on `PYTHONPATH`; it now imports it only where a VCF is read. RCK's multi-clone route
(`rck-ecdna --model multiclone --rck-input rck_input/`, RCK `docs/ecDNA.md` §11) reads this folder
the same way.

## 6. Checks against the truth

These tools read `truth/` and are for simulations only. They score the subgraph and never change
it.

### 6.1 `--truth-segments` coverage

> **Provenance:** (c) new, yubi_dev@aacc399 (replaces the notebook's AmpliconArchitect
> comparison). **Code:** `subgraph_construct.py::truth_coverage`.

For each true segment $t$ (a BED/TSV row), coverage is

```math
\mathrm{cov}_t=100\cdot\frac{|t\cap U|}{|t|},
```

where $U$ is the union of the trimmed subgraph's reference and extremity edge spans. A segment
counts as covered when $\mathrm{cov}_t\ge$ `--coverage-threshold` (80).

### 6.2 `verify_subgraph.py`

> **Provenance:** (c) new, yubi_dev@517e4ab. Scoring against every truth phasing (`PHASINGS`,
> `B_SHARE`, `read_label`) was added in yubi_dev@618697f. Segment calls against summed haplotypes,
> the borderline rule and `--hap-baf-cutoff` were added in yubi_dev@e3fcba5. **Code:**
> `simulations/verify_subgraph.py::score_folder`, `::report` and the helpers named below.

Truth used: `truth/aa/<species>_graph.txt`, `truth/adjacency_clone.tsv`,
`truth/rck/rck.acnt.tsv`, `truth/rck/rck.scnt.tsv`, `truth/proportions.tsv`, `truth/phasing.tsv`
and `obs/adjacency.tsv`. For every output folder:

1. **Segment recall.** True ecDNA segments are the AA sequence edges with copy count
   $>$ `--min-cn` (0). They are converted from AA's 1-based inclusive coordinates to 0-based
   half-open. Coverage is $\mathrm{cov}_t$ of section 6.1 over the folder's reference and
   extremity spans (`::load_truth_segments`).
2. **Junction recall.** The true ecDNA junctions (`IS_ECDNA`) present as variant edges, matched
   by `AID`.
3. **Precision.** Subgraph bp per species, bp in no ecDNA, and background junctions included.
4. **Allele calls.**
   - *Segments.* For a reference edge lying at least 50% inside one or more species' true
     segments, the expected call applies `hap_call`'s rule to the truth B share $\sigma$ of the
     bulk copies:

     ```math
     \sigma=\frac{\sum_t \ell_t\,\mathrm{cn}^B_t}{\sum_t \ell_t\,(\mathrm{cn}^A_t+\mathrm{cn}^B_t)},
     \qquad \mathrm{cn}^h_t=\sum_{i} u_i\,\mathrm{cn}^h_{t,i}
     ```

     where:
     - $t$ runs over the `rck.scnt.tsv` segments overlapping the edge, with overlap length
       $\ell_t$;
     - $u_i$ is clone $i$'s share of the first tumor sample (normal cells included), so every
       species and chromosome covering the segment counts, as the SNP reads do
       (`::truth_segment_haplotypes`, `::truth_seg_hap`).

     A share within 0.05 (`HAP_MARGIN`) of $\kappa$ or $1-\kappa$ is `borderline` and not scored
     (`::expected_seg_hap`). On an unoriented block (`phase_status = observed`), A and B count as
     the same call. Without `rck.scnt.tsv`, the species' haplotype labels are used.
   - *Junctions.* Each truth junction carries every phasing it is traversed with
     (`PHASINGS` from `rck.acnt.tsv`; `PHASING` alone without it). The expected B share of its
     phased reads is

     ```math
     \sigma_B=\frac{\sum_{\phi} c_\phi\,\cdot\,\#_B(\phi)/2}{\sum_\phi c_\phi},
     ```

     where:
     - $\sigma_B$ is the column `B_SHARE`;
     - $\phi\in\lbrace AA,AB,BA,BB\rbrace$ is a haplotype labelling;
     - $c_\phi=\sum_i u_i\,\mathrm{cn}_{\phi,i}$ is its bulk copy number;
     - $\#_B(\phi)$ counts the B's in $\phi$. A crossing copy reports either end's haplotype
       with equal probability, as the simulator draws it (`::b_share`).

     The expected label is `read_label` applied to $\sigma_B$ and `--junction-purity`, the rule of section 3.3.
5. **Phase blocks.** The truth orientation of block $j$ is the sign of the mean phase indicator
   $\xi$ (`XI` in `truth/phasing.tsv`) over its SNPs, with a mean of exactly 0 counted as $-1$.
   Its purity is $(1+|\bar\xi|)/2$ (`::truth_block_orientation`). Every oriented block of
   `phase_blocks.tsv` is compared with it.
6. **DIAG** (`rck_input/`, with `--clone-profiles`; `::check_diag`). The counts of segments,
   flank segments and copy-number splits, and every segment's per-clone copy numbers in
   `rck.scnt.tsv` against `truth/rck/rck.scnt.tsv` (the row overlapping it most) after undoing
   the observed frame with the block's truth orientation (check 5). A block without SNPs has no
   truth orientation and compares the unordered pair. Any mismatch fails the run. Segments
   overlapping more than one truth row (slivers below `--refine-min-bp`, truth gaps) are counted.

**Verdict.**
- Per species: `OK` when some folder covers all of its segments and holds all of its junctions.
- `overall: PASS` when every species is OK and no folder has a wrong segment call, wrong
  junction label or wrong block orientation; otherwise `CHECK ABOVE`. The exit code is 0 or 1.
- Junctions traversed with several phasings are listed.

**Why the multi-phasing and summed-haplotype rules.**
- Under the simulator's old `per_step` labels, one junction could carry AA on one copy and BB on
  another. Two `mixed` labels in the first bench_nested were therefore flagged wrong, though their
  reads were right: `ctrl_dup_s702` `sim00014` (AA + BB, reads 183/188) and `nest_cross_3sp_s402`
  `sim00008` (AA + BA, 135/47 against 133/44 expected).
- Segment calls had been scored against the nested species' label alone. In shared sequence
  (nested species on one haplotype, outer on the other) that gave 34 false "wrong" calls on
  bench_nested_v2, which went to 0 with the summed rule.

### 6.3 `check_segment_blocks.py`

> **Provenance:** (c) new, yubi_dev@8720eaf. **Code:** `simulations/check_segment_blocks.py::check`.

For every non-phantom reference edge, the script checks that:
1. its pieces tile $[\min(\mathrm{POS}_1,\mathrm{POS}_2),\max(\cdot))$ exactly, in order, with
   the edge's keys;
2. the summed piece `n_snps`, `A_count` and `B_count` equal the edge's (oriented by the same
   rule);
3. a single-piece edge has the edge's `CN_TOTAL`, `CN_A` and `CN_B`;
4. each piece's orientation is its block's orientation in `phase_blocks.tsv`, and every block is
   listed there.

It exits 1 on any failure.

---

## 7. Known limitations

- **Depth seeds rarely fire.** Their reference median is the graph's node depth, which is
  amplified (section 4.1). Region growth (`--max-extend`) is what recovers amplified sequence far
  from junction ends.
- **Imputed adjacencies seed by default.** Their weight is a depth. Use `--observed-seeds-only`;
  every tracked demo and bench subgraph does.
- **Phase blocks without a pure junction stay unoriented** (demo7: chr4:185 and chr4:186). Stage 3
  can choose their frame with `--block-flip unoriented`. The block grid is the simulator's fixed
  grid; on real data, set `--phase-block-size` to the phasing tool's blocks (variable blocks are
  not supported).
- **Ploidy class ties** (section 5.1): s403 by 0.114 against 0.122, s502 by 0.002. The bench uses
  `--rck-ploidy 2`.
- **θ is biased low and set by hand** on every tracked subgraph (section 5.2). A possible cause
  (not verified): a background extremity is usually the end of a background SV. The SV allele has
  no reference continuation, so its `#REF` reflects the copy number minus the copies that carry
  the SV, while the denominator uses the full local copy number.
- **SV tables exist for the first tumor sample only**, so junction copy numbers refer to it even
  when `--sample` picks another sample.
- **Two SNP thresholds.** `seg_hap` needs `--min-snps` (3), while `CN_A` and `CN_B` need 5
  (`MIN_SNPS_ALLELE`). A segment with 3–4 SNPs has a haplotype call but no allele-specific copy
  numbers.
- `strat2_*` (the Mahalanobis statistic) is computed but unused.
- **Two depth signals.** Graph weights and amplification use the aggregated (and optionally
  normal-corrected) depth of section 2.1. `CN_*`, `cn_profile.tsv`, the γ fit and θ use the raw
  1 kb windows (section 5). With the default `--depth-mode tumor` the two differ only by
  aggregation.
- **One-base SNP window offset** between the subgraph's segment lookup and the DIAG's
  observed-frame check (section 0.4). It changes at most one SNP per segment.
- **The bulk-route DIAG is not written here.** RCK-ecDNA builds it from the subgraph folder (RCK
  `docs/ecDNA.md` §2), so its normalisation (phantom contraction, parallel-edge merging, terminals)
  is documented there.
- **`--clone-profiles truth` is optimistic** (exact integer copy numbers) and is the one place
  this stage reads `truth/` (section 5.6). The observed frame is decided per phase block from SNP
  counts; a block with imbalanced copy numbers but no SNPs keeps the true frame.
- `verify_subgraph.py` and `check_segment_blocks.py` need simulator truth. The committed
  `verify_report.txt` files of some older subgraphs predate the 2026-10-29 scoring rules.

---

## A. Quick start

```bash
# one-time setup
pip install numpy pandas scipy networkx matplotlib ruptures tqdm

# demo5, with the settings used for every tracked demo and bench subgraph
python simulations/subgraph_construct.py \
    --sim-dir simulations/runs/demo5_cycle1_ecdna \
    --out-dir subgraphs/demo5 \
    --amplicons 0 \
    --observed-seeds-only --strong-sv-support 20 --jump-sv-support 20 \
    --rck-junction-reads-per-copy 6.5

# see every option
python simulations/subgraph_construct.py --help

# then stage 3, from the folder alone (RCK)
python -m rck.ecdna_run --subgraph-dir subgraphs/demo5/amplicon_0 --outdir rck_out
```

This writes `subgraphs/demo5/discovered_amplicons.json` and `subgraphs/demo5/amplicon_0/`, which
holds the subgraph tables, a summary and a plot (Appendix E).

**Requirements:** Python 3.9 or later. `tqdm` is optional and only draws progress bars. On demo3
the script held all 2.7 million 1 kb windows in memory, peaking at about 600 MB of RAM. Building
one amplicon takes about 20 seconds, and the purity/ploidy fit about 10 s.

The bench_nested subgraphs are built by `simulations/bench_nested.py` with `--union
--observed-seeds-only --strong-sv-support 20 --jump-sv-support 20 --rck-junction-reads-per-copy
6.5 --no-plot` and, since 2026-10-31, `--rck-ploidy 2` (`BENCH_NESTED_RCK_PLOIDY=2 python
bench_nested.py rebuild`); see [`simulations/README.md`](README.md).

## B. Input files

Point `--sim-dir` at the simulation output folder or its `obs/` subfolder. The script looks for
`adjacency.tsv` in `<sim-dir>/obs/` first, then in `<sim-dir>/`.

```
<sim-dir>/obs/
├── adjacency.tsv              required: SV junctions (novel adjacencies)
├── extremity.tsv              required: breakpoint ends (extremities)
├── path.tsv                   optional: long-read walks (discovery, paths.tsv)
├── adjacency_allele.tsv       optional: junction reads split by haplotype
├── adjacency_allele_ends.tsv  optional: phased junction reads per end (needed by --diag-labeling-groups block)
└── windows/
    ├── window.tsv.gz          required: 1 kb bin coordinates
    ├── window.depth.npz       required: depth matrix, key "mat", bins x samples
    ├── sample_ids.tsv         recommended: which column is tumor / normal
    ├── snp.tsv.gz             optional: het SNP positions (allele annotation, γ fit)
    ├── snp.Aallele.npz        optional: phased A-haplotype counts, SNPs x samples
    └── snp.Ballele.npz        optional: phased B-haplotype counts, SNPs x samples
```

| File | Columns used | Used for |
|---|---|---|
| `adjacency.tsv` | `AID EID-1 #CHR-1 START-1 END-1 ORIENT-1 EID-2 #CHR-2 START-2 END-2 ORIENT-2 #NOV` | Variant edges; discovery |
| `extremity.tsv` | `EID #CHR START END #REF` (`POS0` if present) | Graph nodes; extremity edge weight (`#REF`); θ |
| `path.tsv` | `PATH #NOV` (`NSTEP`) | Discovery links; `paths.tsv` |
| `window.tsv.gz` | `#CHR START END` | Bin coordinates (0-based, half-open) |
| `window.depth.npz` | `mat` | Read depth per bin; rows must match `window.tsv.gz` |
| `sample_ids.tsv` | `SAMPLE sample_type` | Choosing the depth column (`sample_type` containing "normal" marks the normal) |
| `snp.tsv.gz` | `#CHR POS0` | SNP positions |
| `snp.Aallele.npz`, `snp.Ballele.npz` | `mat` | Phased allele counts; the tumor column(s) chosen by `--sample` are used for annotation, every column for the γ fit |
| `adjacency_allele.tsv` | `AID #NOV_A #NOV_B #NOV_U` | Junction allele labels, joined to `adjacency.tsv` by `AID` |
| `adjacency_allele_ends.tsv` | `AID EID-1 #NOV_A-1 #NOV_B-1 EID-2 #NOV_A-2 #NOV_B-2` | Per-end read labels (section 3.3), matched by `AID` and extremity; only with `--diag-labeling-groups block` |

With `--clone-profiles truth`, `truth/rck/rck.scnt.tsv` (`chr start end extra` with `cn=`) and
`truth/proportions.tsv` (`KIND SAMPLE ID U`) are also read, from `--truth-dir` (default: the run
folder). With `--clone-profiles hatchet`, `--hatchet-seg` (`#CHR START END [SAMPLE] cn_<clone>
u_<clone>`) is read instead (section 5.6).

If the allele files are missing, the script still runs and leaves the allele columns empty.
`window.rdr.npz`, `window.rdcount.npz` and `snp.Tallele.npz` are not used (A + B already equals
the total; `window.rdr.npz` is NaN-heavy at 1 kb, so depth is aggregated instead, `--agg-bins`).
Chromosome names are normalised, so `4` and `chr4` are the same. If `sample_ids.tsv` is missing,
column 0 is taken as the normal and columns 1 onward as the tumor samples, with a warning.

Real GRIDSS2 [Cameron et al. 2021](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#gridss2) + HATCHet [Zaccaria & Raphael 2020](https://github.com/RunpengLuo/RCK/blob/yubi_dev/docs/pipeline/references.md#zaccaria2020) runs in the same formats should also
work, because the simulator writes exactly those formats. This has not been tested here.

## C. Running modes

| Mode | Command | Output folders |
|---|---|---|
| **Per amplicon** (default) | `--sim-dir D --out-dir O` | `O/amplicon_0/`, `O/amplicon_1/`, … one per discovered amplicon |
| **Selected amplicons** | `--amplicons 0 2` | Only those ranks |
| **Union** | `--union` | `O/union/`: one subgraph over every chromosome any amplicon touches |
| **Manual chromosomes** | `--chroms 4 6` | `O/custom/`: discovery is skipped (and no amplicon is excluded from the θ fit) |

Folder numbers are **ranks** (0 = largest). The `amplicon_id` field in `discovered_amplicons.json`
is an internal component index, not the rank.

## D. Argument reference

### Input and output

| Argument | Default | Description |
|---|---|---|
| `--sim-dir PATH` | *required* | Simulation output folder, or its `obs/` folder |
| `--out-dir PATH` | *required* | Where results go; created if missing |
| `--sample S` | `first-tumor` | Depth column: `first-tumor`, `mean-tumor` (average of all tumor columns), a `SAMPLE` name from `sample_ids.tsv` (e.g. `sim_tumor1`), or a 0-based column number |
| `--depth-mode M` | `tumor` | `tumor`: raw tumor depth, as in the notebook. `normal-corrected`: section 2.1; needs a normal sample |
| `--agg-bins N` | `10` | Merge N consecutive bins before segmentation (10 → 10 kb at 1 kb bins; `1` = raw resolution, slower and noisier) |
| `--chroms C …` | — | Skip discovery and build one subgraph on these chromosomes |
| `--amplicons K …` | all | Only build these ranks |
| `--union` | off | One subgraph over the union of all discovered chromosomes |
| `--truth-segments FILE` | — | TSV/BED of true segments; adds `truth_coverage.tsv` and a coverage summary (section 6.1) |
| `--coverage-threshold P` | `80` | Percent overlap that counts a truth segment as covered |
| `--write-full` | off | Also write the untrimmed graph (`nodes_full.tsv`, `edges_full.tsv`) |
| `--no-plot` | off | Skip `subgraph.png` |

### Phase 1: discovery

| Argument | Default | Description |
|---|---|---|
| `--min-sv-support N` | `5` | Minimum `#NOV` for a junction to count |
| `--min-component-nodes N` | `5` | Minimum breakpoint clusters per amplicon. A simple circle with one junction has only 1–2 clusters, so lower this for small ecDNAs |
| `--snap-dist BP` | `1000` | Breakpoints this close on one chromosome become one cluster |
| `--no-paths` | off | Ignore `path.tsv` |
| `--min-path-support N` | = `--min-sv-support` | Minimum `#NOV` for a walk in `path.tsv` to count |

### Phase 2: segmentation and imputation

| Argument | Default | Description |
|---|---|---|
| `--mad-mult X` | `1.5` | Threshold option A: median + X × 1.4826 MAD |
| `--cn-mult X` | `1.5` | Threshold option B: median × X. The lower of A and B is used |
| `--penalty-scale X` | `1.0` | Multiplier on the BinSeg penalty var × ln n; larger gives fewer, longer segments |
| `--min-seg-bins N` | `1` | Shortest allowed segment, in aggregated bins |
| `--tolerance BP` | `1500` | Reuse an existing extremity within this distance instead of imputing one |
| `--max-anchor-dist BP` | `100000` | Furthest observed extremity an `anchor` edge may reach |

### Phase 2: seeds and trimming

| Argument | Default | Description |
|---|---|---|
| `--strong-sv-support N` | `5` | Minimum adjacency weight for a structural seed |
| `--observed-seeds-only` | off | Only observed junctions can be seeds or jumps, not imputed adjacencies (section 4.1) |
| `--seed-pval P` | `0.15` | p-value cutoff for depth seeds |
| `--seed-cn-mult X` | `2.5` | Depth seeds need `node_depth >= X × median node depth` |
| `--local-buffer BP` | `25000` | Padding around each seed |
| `--max-merge-gap BP` | `1000000` | Merge seed intervals closer than this |
| `--max-extend BP` | `5000000` | Grow each structural seed's interval along contiguous amplified reference edges, at most this far on each side (section 4.3); `0` keeps the fixed `--local-buffer` |
| `--jump-sv-support N` | `2` | Minimum weight to keep an adjacency that leaves the regions |
| `--min-island-nodes N` | `5` | Drop graph pieces smaller than this |

### Allele annotation

| Argument | Default | Description |
|---|---|---|
| `--no-alleles` | off | Skip allele annotation |
| `--min-snps N` | `3` | SNPs needed before a segment or junction end gets a haplotype call |
| `--hap-baf-cutoff X` | `0.25` | `A` if BAF ≤ X, `B` if BAF ≥ 1 − X, else `AB` |
| `--min-phased-reads N` | `5` | `#NOV_A + #NOV_B` needed to label a junction |
| `--junction-purity X` | `0.8` | Share of phased reads needed for an `A` or `B` junction label; below it the label is `mixed` |
| `--allele-flank BP` | `50000` | Longest stretch of segment read at each junction end |
| `--phase-block-size BP` | `1000000` | Phase-block grid; `0` = one block per chromosome |
| `--no-phase-orient` | off | Report observed-phase BAF without orienting blocks |
| `--bp-pair-gap BP` | `10` | Breakpoints this close count as the same junction when bounding a flank |

Every default matches the original notebook except `--agg-bins`. The notebook did no aggregation,
because COLO320 used larger HATCHet bins.

### Inputs for RCK ecDNA

| Argument | Default | Description |
|---|---|---|
| `--no-rck-inputs` | off | Skip `scale.json`, `cn_profile.tsv`, `paths.tsv` and the CN columns |
| `--rck-ploidy` | `auto` | Ploidy class `2`, `4` or `6` instead of the joint fit (section 5.1) |
| `--rck-depth-per-copy` | fit | Override γ |
| `--rck-junction-reads-per-copy` | fit | Override θ |

### Clone copy-number profiles and the DIAG (section 5.6)

| Argument | Default | Description |
|---|---|---|
| `--clone-profiles` | `none` | `truth` (HATCHet stand-in from `truth/`) or `hatchet`; writes `<subgraph>/rck_input/` |
| `--truth-dir` | `--sim-dir` | Simulation folder holding `truth/` |
| `--hatchet-seg` | none | HATCHet `best.seg.ucn` for `hatchet` |
| `--clone-sample` | first tumor sample | Sample whose clone fractions `U` are used |
| `--flank-bp` | 1000000 | Flank segment on each side of every region |
| `--refine-min-bp` | 500 | Minimum part length for a split at a clone copy-number change |
| `--scnb-max` | max(10, 2 × max copy number) | Upper copy-number bound in `cnb` / `rck.scnb.tsv` |
| `--diag-labeling-groups` | `none` | `block`: RCK labelling groups from the per-end read labels `junction_hap_obs_end1/2`, one per phase block and label; needs `obs/adjacency_allele_ends.tsv` (section 5.6) |

`rck_inputs.py <SIM_DIR>` on its own prints the γ fit of every sample.

### `verify_subgraph.py`

```bash
python simulations/verify_subgraph.py --run-dir simulations/runs/demo7_nestedcycles_ecdna \
    --out-dir simulations/runs/demo7_nestedcycles_ecdna/subgraph_union
```

| Argument | Default | Description |
|---|---|---|
| `--run-dir` | *required* | Simulation run folder (contains `truth/` and `obs/`) |
| `--out-dir` | *required* | A `subgraph_construct.py --out-dir`; every `*/edges.tsv` under it is scored |
| `--coverage-threshold` | `80` | As in section 6.1 |
| `--junction-purity` | `0.8` | Must match the value given to `subgraph_construct.py` |
| `--phase-block-size` | `1000000` | Must match |
| `--hap-baf-cutoff` | `0.25` | Must match |
| `--min-cn` | `0` | Ignore truth AA segments with copy count ≤ this (0 drops segments deleted from the ecDNA) |

It writes `verify_segments.tsv` (per truth segment × output folder) and `verify_report.txt`.

### `check_segment_blocks.py`

```bash
python simulations/check_segment_blocks.py <subgraph folder> [<subgraph folder> ...]
```

## E. Outputs

```
<out-dir>/
├── discovered_amplicons.json
└── amplicon_0/            (or union/ or custom/)
    ├── nodes.tsv
    ├── edges.tsv          (with CN columns from rck_inputs.py)
    ├── summary.txt
    ├── subgraph.png
    ├── phase_blocks.tsv   every phase block of the subgraph, with its votes
    ├── segment_blocks.tsv allele observations per (segment edge, phase block)
    ├── scale.json         γ, θ, purity / ploidy fit           (rck_inputs.py)
    ├── cn_profile.tsv     100 kb copy-number profile          (rck_inputs.py)
    ├── paths.tsv          clipped long-read paths             (rck_inputs.py)
    ├── nodes_full.tsv     with --write-full
    ├── edges_full.tsv     with --write-full
    ├── truth_coverage.tsv with --truth-segments
    └── rck_input/         with --clone-profiles: the labelled DIAG in RCK's formats (section 5.6)
```

**`discovered_amplicons.json`**: one entry per amplicon, in rank order.

```json
{ "amplicon_id": 2, "node_count": 16, "max_support": 119.0,
  "target_chromosomes": ["chr4", "chr6"],
  "breakpoint_spans": {"chr4": [6019000, 6687999], "chr6": [69527000, 70856999]} }
```

**`nodes.tsv`**

| Column | Meaning |
|---|---|
| `NODE_ID` | `<EID>_<orient>`. For simulated data the EID already contains an orientation, so IDs look like `chr4:6344999+_+`. Imputed nodes look like `imputed_ext_chr4_2_-`, boundaries like `chr4_START_None` |
| `EID`, `#CHR`, `POS`, `ORIENT` | Source extremity, chromosome, position, side (`+`, `-` or `None`) |
| `SOURCE` | `extremity`, `adjacency` or `chromosome_boundary` |
| `node_depth`, `var_support` | $D_v$ and $S_v$ (section 2.6) |
| `strat1_Z`, `strat1_pval`, `strat2_DM`, `strat2_pval` | Section 2.6 |

**`edges.tsv`**

| Column | Meaning |
|---|---|
| `NODE_1`, `NODE_2` | Node IDs |
| `EDGE_TYPE` | `extremity` (reference adjacency), `reference` (segment), `variant` (observed novel adjacency) or `imputed_variant` (imputed adjacency) |
| `WEIGHT` | `#REF` for extremity edges, mean depth for reference edges, `#NOV` for variant edges, depth-derived for imputed adjacencies (section 2.4) |
| `CHROM_1`, `POS_1`, `CHROM_2`, `POS_2` | Endpoint coordinates |
| `CN_TOTAL`, `CN_A`, `CN_B` | Reference edges: observed segment copy numbers (section 5.3) |
| `CN` | Extremity and variant edges: observed adjacency copy number `WEIGHT / θ` (section 5.3) |

Allele columns in `edges.tsv` (section 3):

| Applies to | Columns |
|---|---|
| Reference edges | `n_snps A_count B_count BAF BAF_lo BAF_hi BAF_observed n_blocks depth_A depth_B seg_hap phase_status` |
| Variant edges | `AID ORIENT_1 ORIENT_2 NOV_A NOV_B NOV_U phased_frac frac_B junction_hap BAF_end1 n_snps_end1 hap_end1 BAF_end2 n_snps_end2 hap_end2 expected_hap allele_consistent used_for_phase_orient`; with `--diag-labeling-groups block` also `NOV_A_obs_end1 NOV_A_obs_end2 NOV_B_obs_end1 NOV_B_obs_end2 junction_hap_obs_end1 junction_hap_obs_end2` (observed frame, section 3.3) |

Imputed adjacencies get `junction_hap = imputed`. All A/B values are on the oriented (true)
haplotype scale unless the name says `observed`.

**`phase_blocks.tsv`**: `phase_block` (`chrom:index`), `votes_same`, `votes_flip`, `orientation`
(1 as observed, −1 flipped, 0 undetermined), `n_snps`, `status` (`voted` / `no_votes`).
Section 3.5 gives which blocks are listed.

**`segment_blocks.tsv`**: one row per (segment edge, phase-block piece), phantom edges
(`seg_hap = no_span`) excluded.
- Keys: the parent edge's keys as in `edges.tsv` (`NODE_1 NODE_2 CHROM_1 POS_1 POS_2`) and its
  row `edge_index`.
- Piece: `phase_block`, `piece_start`, `piece_end`, `piece_length` (half-open; the pieces tile
  the edge).
- Observed phase: `n_snps`, `A_count_obs`, `B_count_obs`.
- Oriented: `orientation`, `A_count`, `B_count`, `BAF`.
- Copy numbers: `CN_TOTAL`, `CN_A`, `CN_B` (oriented, as section 5.3; `CN_A` / `CN_B` empty below
  5 SNPs; all empty with `--no-rck-inputs`).

RCK reads it with `--block-flip unoriented`.

**`scale.json`** (format `rck-ecdna-subgraph-scale/1`):
- the scales: `sample`, `depth_per_copy` (γ), `junction_reads_per_copy` (θ),
  `junction_reads_method`, `junction_sample`;
- the fit: `purity`, `tumor_ploidy`, `cell_ploidy`, `background_cn` (= `cell_ploidy`),
  `ploidy_class`, `method`, `alternatives` (best solution per class), `all_samples` (each sample's
  fit);
- also `region_flank_cn` (section 5.4), `files` and `n_paths`.

**`cn_profile.tsv`**: `#CHR START END CN_TOTAL N_BINS`, 100 kb bins.

**`paths.tsv`**: the rows of `obs/path.tsv` that survive `clip_path` (section 5.5), with `PATH`
and `NSTEP` rewritten.

**`summary.txt`** repeats the console summary:
- node and edge counts, chromosomes, edge types and the number of inter-chromosomal SVs;
- total reference-edge length, the candidate regions, and the runs growth extended (`CAP` when
  capped);
- the allele summary (block orientations, call counts, inconsistent junctions);
- the truth coverage when `--truth-segments` is given.

**`subgraph.png`** is a spring-layout plot. Nodes are coloured by chromosome, and edges are styled
by type. Parallel edges between the same two nodes are drawn once.

### Building a truth-segments file without `truth/`

`--truth-segments` takes a TSV whose first three columns are chromosome, start and end; a header
row is optional. If a run has no `truth/` folder, a reference can be built from its high-support
long-read walks:

```python
import pandas as pd
p = pd.read_csv("runs/RUN/obs/path.tsv", sep="\t")
p = p[p["#NOV"] >= 50]                          # high-support walks only
segs = set()
for path in p.PATH:
    st = [s.rsplit("@", 1)[0] for s in path.split(",")]
    for i in range(0, len(st) - 1, 2):          # steps (2i, 2i+1) = one segment
        (c1, a), (c2, b) = [(x.split(":")[0], int(x.split(":")[1][:-1])) for x in st[i:i+2]]
        if c1 == c2:
            segs.add((c1, min(a, b), max(a, b) + 1))
pd.DataFrame(sorted(segs), columns=["chrom", "start", "end"]).to_csv("ref.bed", sep="\t", index=False)
```

## F. Recipes and troubleshooting

```bash
# Compare discovery output before building anything (cheap: --no-plot, one amplicon)
python subgraph_construct.py --sim-dir RUN --out-dir out --amplicons 0 --no-plot

# Small or simple ecDNA (few breakpoints): relax discovery
python subgraph_construct.py --sim-dir RUN --out-dir out --min-component-nodes 2

# Low-depth simulation: lower all read-count thresholds together
python subgraph_construct.py --sim-dir RUN --out-dir out \
    --min-sv-support 3 --strong-sv-support 3 --jump-sv-support 2

# Correct for depth bias using the matched normal
python subgraph_construct.py --sim-dir RUN --out-dir out --depth-mode normal-corrected

# Multiple tumor samples: average them, or pick one
python subgraph_construct.py --sim-dir RUN --out-dir out --sample mean-tumor
python subgraph_construct.py --sim-dir RUN --out-dir out --sample sim_tumor2

# You already know the chromosomes
python subgraph_construct.py --sim-dir RUN --out-dir out --chroms 4 6

# Score against a truth file and keep the untrimmed graph for debugging
python subgraph_construct.py --sim-dir RUN --out-dir out --truth-segments truth.bed --write-full

# Batch over every simulation run
for r in simulations/runs/*/; do
  python subgraph_construct.py --sim-dir "$r" --out-dir "subgraphs/$(basename "$r")" \
      --observed-seeds-only --strong-sv-support 20 --jump-sv-support 20
done
```

| Message or symptom | Cause | Fix |
|---|---|---|
| `No SV components passed the filters` | No cluster is large or well-supported enough | Lower `--min-component-nodes` or `--min-sv-support`, check that `path.tsv` is read (no `--no-paths`), or use `--chroms` |
| `ruptures is required` | Package missing | `pip install ruptures` |
| `window.depth.npz has N rows but window.tsv.gz has M` | Files come from different runs | Regenerate, or check `--sim-dir` |
| `--sample 'X' not found` | Name not in `sample_ids.tsv` | The error lists the valid names |
| `normal-corrected needs a normal sample` | No row with `sample_type` = normal | Use `--depth-mode tumor` |
| Total length is many Mb larger than the ecDNA | Background seeds, or long reference edges between distant regions | `--observed-seeds-only` plus higher `--strong-sv-support` / `--jump-sv-support` |
| Background amplicons ranked near the top | Discovery ranks by size, not support | Check `max #NOV` in the console or JSON; build only the ones you want with `--amplicons` |
| A true segment far from every junction end is missing, though its depth is amplified | `--max-extend 0`, or the run is longer than `--max-extend` (`CAP` in `summary.txt`) or broken by a background-depth edge | Raise `--max-extend`; check the run's depth against the chromosome threshold in the log |
| Plot edge count is lower than `edges.tsv` | The plot merges parallel edges | Use `edges.tsv` for counts |
| Many `seg_hap = unknown` | Short segments with few SNPs | Lower `--min-snps`; segments with no SNPs need junction evidence instead |
| A block shows votes both ways | Switch error inside the block, or a mislabelled junction | Check `phase_blocks.tsv` and the junctions touching that block |
| Allele columns empty | `snp.*` or `adjacency_allele.tsv` missing | The run continues without them; check the `[alleles]` lines in the log |
| `junction_reads_per_copy` is `null` | Fewer than 5 background extremities | Pass `--rck-junction-reads-per-copy` |
| Segment copy numbers about 2× the junction ones | Wrong ploidy class (section 5.1) | Compare `alternatives` in `scale.json`; pass `--rck-ploidy` |
| Slow on a full genome | Many bins per chromosome | Keep `--agg-bins` at 10 or more; restrict with `--amplicons` or `--chroms` |

## G. Changes from the original notebooks

These are the port's changes (yubi_dev@aacc399) to Yubi Mamiya's
`colo320_graphconstruction_run1_chrdiscovery` and `_multichr` notebooks:

- **Colab removed.** There is no Google Drive mount; paths come from arguments.
- **Correct depth column.** The notebook used column 0, which in the simulation is the matched
  normal. The script picks the tumor column from `sample_ids.tsv`.
- **Bin aggregation and normal correction added** (`--agg-bins`, `--depth-mode`).
- **Discovery fixed.** Nearby breakpoints are merged and `path.tsv` links are used. Amplicons
  report their strongest junction and the span on each chromosome.
- **`--observed-seeds-only` added** (off by default).
- **Allele annotation added**: segment BAF and haplotype-specific depth, junction allele labels,
  phase-block orientation and consistency checks.
- **The AmpliconArchitect comparison is replaced** by the generic `--truth-segments` check.
- **Internal changes.** Node statistics no longer use `groupby().apply()`; imputed adjacencies are
  collected once instead of with repeated `pd.concat`; EIDs are always strings. Outputs are
  written to files instead of displayed in a notebook.

Later changes on yubi_dev:
- RCK inputs (bf79d23);
- `segment_blocks.tsv` and the full `phase_blocks.tsv` (8720eaf);
- region growth with `--max-extend`, on by default (27f6232);
- path clipping and the verify rules (618697f, e3fcba5);
- the script moved from the repository root into `simulations/` (517e4ab).

## H. Historical results on `demo3_clone1_ecdna`

> **Historical.** The `runs/demo3_clone1_ecdna` fixture was removed in commit a414945 (it stays in
> git history); its subgraph is still in `subgraphs/demo3/`. These numbers come from the code of
> October 2026, before region growth and RCK inputs, and cannot be regenerated from the current
> tree without restoring the run. Current checks are the bench_nested subgraphs (`bench_nested.py`,
> `subgraph_check.json`).

Discovery ranked the chr4 + chr6 ecDNA first, with 16 nodes and a strongest junction of 119 reads.
It also found two small background components with at most 8–9 reads.

| Settings for amplicon 0 | High-support junctions | Reference segments ≥80% covered | Regions | Total length |
|---|---|---|---|---|
| Defaults | 14 / 14 | 14 / 14 | 8 | 47.5 Mb |
| `--observed-seeds-only --strong-sv-support 20 --jump-sv-support 20` | 14 / 14 | 14 / 14 | 2 | 2.00 Mb |

The true ecDNA covers 2.00 Mb. With the stricter settings the subgraph contained exactly the two
ecDNA regions and no other junctions.

| Region | Oriented BAF | Call |
|---|---|---|
| chr4 6.02–6.69 Mb | 0.02–0.05 | A |
| chr4 6.344–6.345 Mb | no SNPs | unknown |
| chr6 69.53–70.09 Mb | 0.05–0.09 | A |
| chr6 70.09–70.21 Mb | 0.95 | B |
| chr6 70.21–70.86 Mb | 0.05–0.06 | A |

All five phase blocks had unanimous votes, and block chr6:70 was flipped. With orientation, all
10 checkable junctions were consistent, including the one crossing junction that did not vote
(`sim00022`). With `--no-phase-orient`, 6 junctions were flagged as inconsistent.

## I. Tests

From `simulations/` (stdlib `unittest`, no solver):

```bash
python -m unittest tests/test_subgraph_construct.py   # trim_graph and --max-extend on a synthetic chromosome
python -m unittest tests/test_rck_inputs.py           # clip_path / subgraph_paths
python -m unittest tests/test_verify_subgraph.py      # PHASINGS, B_SHARE, mixed labels
python -m unittest tests/test_clone_profiles.py       # clone profiles, observed frame, the DIAG (section 5.6)
```

`test_clone_profiles.py` covers parsing `rck.scnt.tsv` and `best.seg.ucn` (tumor clones, `U`,
sample choice), the observed-frame decision and swap, segment refinement (block ends, adjacency
ends, copy-number changes and slivers), flanks (filled and open gaps, anchors, chromosome end),
dropped adjacencies, molecule groups, labelling groups (one per block and per-end label, a
crossing junction's ends in different groups, single ends and `mixed` left out, groups RCK's
refinement would merge dropped, RCK's group format), per-end read labels (thresholds, reading
`adjacency_allele_ends.tsv`, ends matched by extremity), the written
files read back in RCK's formats, and that `--clone-profiles` and `--diag-labeling-groups` default
to `none`.

`test_subgraph_construct.py` covers three cases:
- a 1.6 Mb amplified stretch between two junction ends is included whole, and the background on
  either side is not;
- `--max-extend 0` gives the old ±25 kb regions;
- a 400 kb cap stops each end after one segment and reports `CAP`.
