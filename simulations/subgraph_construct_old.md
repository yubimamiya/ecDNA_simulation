# `subgraph_construct.py`

Builds a breakpoint subgraph around each candidate ecDNA amplicon from the observation
files of an amplicon-allele-analysis simulation. It is the terminal version of two Colab notebooks:

| Notebook | Becomes | What it does |
|---|---|---|
| `colo320_graphconstruction_run1_chrdiscovery` | **Phase 1, discovery** | Clusters high-support structural-variant junctions genome-wide and reports which chromosomes each cluster touches |
| `colo320_graphconstruction_run1_multichr` | **Phase 2, construction** | For each cluster, segments read depth, imputes missing breakpoints, builds the breakpoint graph and trims it to the amplified regions |

It also annotates every segment and junction in the graph with allele evidence: phased BAF,
haplotype-specific depth and junction allele read counts (section 4).

The script reads the simulation's `obs/` files directly. Real GRIDSS2 + HATCHet runs in the
same format also work, because the simulator writes exactly those formats.

---

## 1. Quick start

```bash
# one-time setup
pip install numpy pandas scipy networkx matplotlib ruptures tqdm

# run with the settings that worked best on the demo3 simulation (section 8), here on demo5
python subgraph_construct.py \
    --sim-dir simulations/runs/demo5_cycle1_ecdna \
    --out-dir subgraphs/demo5 \
    --amplicons 0 \
    --observed-seeds-only --strong-sv-support 20 --jump-sv-support 20

# see every option
python subgraph_construct.py --help
```

This writes `subgraphs/demo5/discovered_amplicons.json` and `subgraphs/demo5/amplicon_0/`,
which holds the subgraph tables, a summary and a plot. Section 7 describes each output file.

**Requirements:** Python 3.9 or later. `tqdm` is optional and only draws progress bars. On
demo3 the script holds all 2.7 million 1 kb windows in memory, peaking at about 600 MB of RAM.
Building one amplicon takes about 20 seconds.

---

## 2. Input files

Point `--sim-dir` at either the simulation output folder or its `obs/` subfolder. The script
looks for `adjacency.tsv` in `<sim-dir>/obs/` first, then in `<sim-dir>/`.

```
<sim-dir>/obs/
├── adjacency.tsv              required: SV junctions
├── extremity.tsv              required: breakpoint ends
├── path.tsv                   optional: long-read walks (used by discovery)
├── adjacency_allele.tsv       optional: junction reads split by haplotype
└── windows/
    ├── window.tsv.gz          required: 1 kb bin coordinates
    ├── window.depth.npz       required: depth matrix, key "mat", bins x samples
    ├── sample_ids.tsv         recommended: which column is tumor / normal
    ├── snp.tsv.gz             optional: het SNP positions (for allele annotation)
    ├── snp.Aallele.npz        optional: phased A-haplotype counts, SNPs x samples
    └── snp.Ballele.npz        optional: phased B-haplotype counts, SNPs x samples
```

| File | Columns used | Used for |
|---|---|---|
| `adjacency.tsv` | `EID-1 #CHR-1 START-1 END-1 ORIENT-1 EID-2 #CHR-2 START-2 END-2 ORIENT-2 #NOV` | Variant edges; discovery |
| `extremity.tsv` | `EID #CHR START END #REF` | Graph nodes; extremity edge weight (`#REF`) |
| `path.tsv` | `PATH #NOV` | Discovery only: links breakpoints that the same read walks through |
| `window.tsv.gz` | `#CHR START END` | Bin coordinates (0-based, half-open) |
| `window.depth.npz` | `mat` | Read depth per bin; rows must match `window.tsv.gz` |
| `sample_ids.tsv` | `SAMPLE sample_type` | Choosing the depth column (`sample_type` containing "normal" marks the normal) |
| `snp.tsv.gz` | `#CHR POS0` | SNP positions for segment BAF |
| `snp.Aallele.npz`, `snp.Ballele.npz` | `mat` | Phased allele counts; the tumor column(s) chosen by `--sample` are used |
| `adjacency_allele.tsv` | `AID #NOV_A #NOV_B #NOV_U` | Junction allele labels, joined to `adjacency.tsv` by `AID` |

If the allele files are missing, the script still runs and leaves the allele columns empty.

Not used: `window.rdr.npz`, `window.rdcount.npz` and `snp.Tallele.npz` (A + B already
equals the total). The spec warns that `window.rdr.npz` is NaN-heavy at 1 kb, so the script uses depth
and aggregates bins instead (see `--agg-bins`).

Chromosome names are normalised, so `4` and `chr4` are treated the same. If
`sample_ids.tsv` is missing, column 0 is assumed to be the normal and column 1 onward the
tumor samples, and a warning is printed.

---

## 3. How it works

### Phase 1: discovery

Goal: find groups of breakpoints that belong together. Each group is one candidate amplicon.

1. Keep junctions in `adjacency.tsv` with `#NOV >= --min-sv-support`.
2. If `path.tsv` exists, also keep walks with `#NOV >= --min-path-support`. Each pair of
   consecutive steps in a walk becomes a link. This joins the two ends of the same segment,
   which the junction table alone never connects.
3. Merge breakpoints on the same chromosome within `--snap-dist` bp into one node. The two
   sides of a junction (e.g. `chr4:6344999+` and `chr4:6345000-`) are 1 bp apart and become
   one node.
4. Take connected components. Components with at least `--min-component-nodes` nodes are
   amplicons.
5. Rank them by node count, then by their strongest junction's support. Rank 0 is the
   biggest.

Without steps 2 and 3, the original notebook split the demo3 ecDNA into separate 2-node
pieces and found nothing.

### Phase 2: construction (run once per amplicon)

For each target chromosome:

1. **Depth signal.** Take tumor depth per bin (see `--sample`, `--depth-mode`), merge every
   `--agg-bins` bins, and replace missing values with the chromosome median.
2. **Amplification threshold.** The lower of `median + MAD_MULT × MAD` and
   `median × CN_MULT`.
3. **Segmentation.** Run `ruptures` binary segmentation (L2 cost) with penalty
   `variance × ln(n) × PENALTY_SCALE`.
4. **Amplified segments.** A segment counts as amplified if its mean depth is above the
   threshold. Each end snaps to an existing extremity within `--tolerance` bp. If there is
   none, a new imputed extremity is created (`imputed_ext_<chr>_<n>`, `#REF = 0`).
5. **Imputed edges** (type `imputed_variant`):
   - `intra`: segment end → segment start, weight = segment depth.
   - `inter`: segment end → next amplified segment's start, weight = mean of their depths.
   - `anchor`: segment start → nearest observed extremity within `--max-anchor-dist`,
     weight = half the segment depth.
6. **Extremity edges.** Every extremity `E` gets two nodes, `E_+` at `START` and `E_-` at
   `END`, joined by an edge with weight `#REF`.
7. **Reference edges.** Consecutive extremities along the chromosome are joined
   (`E_i_-` → `E_{i+1}_+`). The weight is the mean depth of the bins between them. Boundary
   nodes `<chr>_START_None` and `<chr>_END_None` close each end.

Then for all target chromosomes together:

8. **Variant edges.** Every junction in `adjacency.tsv` with both ends on target
   chromosomes becomes an edge `EID-1_ORIENT-1` → `EID-2_ORIENT-2` with weight `#NOV`. The
   imputed edges are added the same way.
9. **Node statistics.** For each node:
   - `node_depth` is the largest weight among its reference and extremity edges.
   - `var_support` is the sum of its variant-edge weights.
   - `strat1_Z` / `strat1_pval` is a robust (median/MAD) z-test on `node_depth`.
   - `strat2_DM` / `strat2_pval` is a Mahalanobis distance on (`node_depth`,
     `var_support`) from the lower-depth half of nodes. It is reported only and not used
     for trimming.
10. **Seeds.**
    - Structural seeds are both ends of every SV edge with weight
      `>= --strong-sv-support`.
    - Depth seeds have `node_depth >= SEED_CN_MULT × median` and `strat1_pval < --seed-pval`.
      The median is over the graph's nodes, which sit at breakpoints and so mostly inside the
      amplicons. It is then near the amplified depth, not the background: in bench_nested
      `ctrl_separate` (median 129–176 against a background of about 27) no node is a depth seed.
11. **Candidate regions.** Each seed gets ±`--local-buffer` bp.
    - A structural seed's interval then grows along contiguous amplified reference sequence:
      the run of consecutive reference edges whose depth is above the chromosome's segment
      threshold (step 2, `--mad-mult` / `--cn-mult`) that touches the interval. It grows to the
      run's ends plus `--local-buffer`, at most `--max-extend` bp on each side, and stops where
      the depth drops back to background. Depth seeds do not grow.
    - Intervals closer than `--max-merge-gap` are merged, and only merged intervals containing
      a structural seed are kept.
    - Without growth (`--max-extend 0`), an amplified stretch more than about `--max-merge-gap`
      from every junction end is dropped, even when its depth is clearly amplified. Two
      junction ends 1.03 Mb apart on one ecDNA lost the segments between them in bench_nested
      `ctrl_separate`.
    - `summary.txt` lists, under `Extended along amplified runs`, every run that growth added
      sequence on, marked `CAP` when no final region covers it whole. The log prints the same
      lines as `[extend]`.
12. **Trimming.**
    - Keep edges with both nodes inside a candidate region.
    - Also keep SV edges with weight `>= --jump-sv-support`, even when they leave the regions.
    - Finally drop connected pieces with fewer than `--min-island-nodes` nodes.

> **Note on imputed seeds.** By default, as in the notebook, imputed edges can be structural
> seeds. Their weight is a depth (often 30 or more), not a read count, so every depth-amplified
> region seeds itself. That includes ordinary copy-number gains unrelated to the ecDNA.
> `--observed-seeds-only` stops this, and also stops imputed edges from being kept as jumps
> in step 12.

---

## 4. Allele annotation

Allele annotation runs after the graph is built and before it is trimmed, so it never
changes which nodes or edges are kept; it only adds columns. `--no-alleles` turns it off.

### Segment edges (reference edges)

For each reference edge, the script sums the tumor A and B counts of all het SNPs inside its
span. It reports:
- `n_snps`, `A_count`, `B_count` and `BAF = B / (A + B)`, with a 95% Jeffreys interval
  (`BAF_lo`, `BAF_hi`).
- Haplotype-specific depth: `depth_A = WEIGHT × (1 − BAF)` and `depth_B = WEIGHT × BAF`.
- A haplotype call `seg_hap`: `A` if BAF ≤ `--hap-baf-cutoff`, `B` if BAF ≥ 1 − cutoff,
  `AB` if in between, `unknown` with fewer than `--min-snps` SNPs, and `no_span` for the
  zero-length edges between the two sides of one junction.

Note that an amplified segment never reaches BAF 0 or 1: the unamplified chromosome copies
still contribute both alleles. On demo3, ecDNA segments of one haplotype sit at about 0.05
or 0.95.

### Junction edges (variant edges)

For each observed junction, the script joins `#NOV_A`, `#NOV_B` and `#NOV_U` by `AID`. It
labels the junction by its phased reads (`junction_hap`):
- `A` or `B` if that haplotype has at least `--junction-purity` of the phased reads.
- `mixed` otherwise.
- `unphased` with fewer than `--min-phased-reads` phased reads.

It then reads the BAF of the segment each end attaches to (`BAF_end1`, `BAF_end2`) and calls
each end's haplotype (`hap_end1`, `hap_end2`). An end with orientation `+` is a segment's
high end, so its segment lies to the left; `-` means the segment lies to the right. Each
flank stops at the nearest other observed breakpoint, or after `--allele-flank` bp.

From the two ends it derives `expected_hap`: the shared haplotype if both ends agree,
`crossing` if one end is A and the other B, `ambiguous` if either end is `AB`, and `unknown`
otherwise. `allele_consistent` compares the read label with this expectation. In the
simulator, a read across a crossing junction reports either end's haplotype with equal
probability, so a crossing junction is consistent when its reads are `mixed`.

### Phase-block orientation

The SNP counts follow the **observed** phasing. Its A/B orientation is random in each phase
block and flips at block boundaries; in the simulator, blocks sit on a fixed grid of
`phase_block_length` (1 Mb in `simulation.yaml`). Junction reads report the **true**
haplotypes. Without correction, segment calls in different blocks can't be compared, and a
segment spanning a boundary gets a meaningless pooled BAF.

The script corrects for this:
1. Every span is split at multiples of `--phase-block-size`.
2. Each junction with an `A` or `B` read label votes for every block its ends touch where
   the segment is clearly one haplotype: "same" if they agree, "flip" if not.
3. Blocks are oriented by majority; counts in flipped blocks have A and B swapped before
   any BAF or call is made. Blocks with no votes keep the observed orientation, and the
   affected rows get `phase_status = observed`.

`BAF_observed` keeps the uncorrected value. `phase_blocks.tsv` lists the votes. A block
whose votes disagree points to a switch error inside the block, or to a mislabelled junction.

Because pure junctions are used both to orient blocks and in the consistency check, those
checks are partly circular. `used_for_phase_orient` marks which junctions voted; the summary
reports how many consistent junctions were not used, which is the independent check.
`--no-phase-orient` turns this step off.

For real data, set `--phase-block-size` to match your phasing tool, or `0` to treat each
chromosome as one block.

---

## 5. Running modes

| Mode | Command | Output folders |
|---|---|---|
| **Per amplicon** (default) | `--sim-dir D --out-dir O` | `O/amplicon_0/`, `O/amplicon_1/`, … one per discovered amplicon |
| **Selected amplicons** | `--amplicons 0 2` | Only those ranks |
| **Union** | `--union` | `O/union/`: one subgraph over every chromosome any amplicon touches |
| **Manual chromosomes** | `--chroms 4 6` | `O/custom/`: discovery is skipped |

Folder numbers are **ranks** (0 = largest). The `amplicon_id` field in
`discovered_amplicons.json` is an internal component index, not the rank.

---

## 6. Argument reference

### Input and output

| Argument | Default | Description |
|---|---|---|
| `--sim-dir PATH` | *required* | Simulation output folder, or its `obs/` folder |
| `--out-dir PATH` | *required* | Where results go; created if missing |
| `--sample S` | `first-tumor` | Which depth column to use: `first-tumor`, `mean-tumor` (average of all tumor columns), a `SAMPLE` name from `sample_ids.tsv` (e.g. `sim_tumor1`), or a 0-based column number |
| `--depth-mode M` | `tumor` | `tumor` uses raw tumor depth, as in the notebook. `normal-corrected` uses (tumor / tumor total) ÷ (normal / normal total), rescaled by the tumor median so thresholds keep the same meaning. It needs a normal sample. |
| `--agg-bins N` | `10` | Merge N consecutive bins before segmentation. With 1 kb bins, 10 gives 10 kb. Use `1` for the raw resolution, which is slower and noisier. |
| `--chroms C …` | — | Skip discovery and build one subgraph on these chromosomes |
| `--amplicons K …` | all | Only build these ranks |
| `--union` | off | One subgraph over the union of all discovered chromosomes |
| `--truth-segments FILE` | — | TSV/BED of true segments; adds `truth_coverage.tsv` and a coverage summary (section 8) |
| `--coverage-threshold P` | `80` | Percent overlap that counts a truth segment as covered |
| `--write-full` | off | Also write the untrimmed graph (`nodes_full.tsv`, `edges_full.tsv`) |
| `--no-plot` | off | Skip `subgraph.png` |

### Phase 1: discovery

| Argument | Default | Description |
|---|---|---|
| `--min-sv-support N` | `5` | Minimum `#NOV` for a junction to count |
| `--min-component-nodes N` | `5` | Minimum breakpoint clusters per amplicon. A simple circle with one junction has only 1–2 clusters, so lower this for small ecDNAs. |
| `--snap-dist BP` | `1000` | Breakpoints this close on one chromosome become one node |
| `--no-paths` | off | Ignore `path.tsv` |
| `--min-path-support N` | = `--min-sv-support` | Minimum `#NOV` for a walk in `path.tsv` to count |

### Phase 2: segmentation and imputation

| Argument | Default | Description |
|---|---|---|
| `--mad-mult X` | `1.5` | Threshold option A: median + X × MAD |
| `--cn-mult X` | `1.5` | Threshold option B: median × X. The lower of A and B is used. |
| `--penalty-scale X` | `1.0` | Larger values give fewer, longer segments |
| `--min-seg-bins N` | `1` | Shortest allowed segment, in aggregated bins |
| `--tolerance BP` | `1500` | Reuse an existing extremity within this distance instead of imputing one |
| `--max-anchor-dist BP` | `100000` | Furthest observed extremity an `anchor` edge may reach |

### Phase 2: seeds and trimming

| Argument | Default | Description |
|---|---|---|
| `--strong-sv-support N` | `5` | Minimum SV edge weight for a structural seed |
| `--observed-seeds-only` | off | Only observed junctions can be seeds or jumps, not imputed edges (see the note in section 3) |
| `--seed-pval P` | `0.15` | p-value cutoff for depth seeds |
| `--seed-cn-mult X` | `2.5` | Depth seeds need `node_depth >= X × median` |
| `--local-buffer BP` | `25000` | Padding around each seed |
| `--max-merge-gap BP` | `1000000` | Merge seed intervals closer than this |
| `--max-extend BP` | `5000000` | Grow each structural seed's interval along contiguous amplified reference edges, at most this far on each side (see step 11); `0` keeps the fixed `--local-buffer` |
| `--jump-sv-support N` | `2` | Minimum weight to keep an SV edge that leaves the regions |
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

Every default matches the original notebook except `--agg-bins`. The notebook did no
aggregation, because COLO320 used larger HATCHet bins.

---

## 7. Outputs

```
<out-dir>/
├── discovered_amplicons.json
└── amplicon_0/            (or union/ or custom/)
    ├── nodes.tsv
    ├── edges.tsv
    ├── summary.txt
    ├── subgraph.png
    ├── nodes_full.tsv     with --write-full
    ├── edges_full.tsv     with --write-full
    ├── truth_coverage.tsv with --truth-segments
    ├── phase_blocks.tsv   allele annotation: every phase block of the subgraph, with its votes
    └── segment_blocks.tsv allele observations per (segment edge, phase block)
```

**`discovered_amplicons.json`** is one entry per amplicon, in rank order:

```json
{ "amplicon_id": 2, "node_count": 16, "max_support": 119.0,
  "target_chromosomes": ["chr4", "chr6"],
  "breakpoint_spans": {"chr4": [6019000, 6687999], "chr6": [69527000, 70856999]} }
```

**`nodes.tsv`**

| Column | Meaning |
|---|---|
| `NODE_ID` | `<EID>_<orient>`. For simulated data the EID already contains an orientation, so IDs look like `chr4:6344999+_+`. Imputed nodes look like `imputed_ext_chr4_2_-`, and boundaries like `chr4_START_None`. |
| `EID`, `#CHR`, `POS`, `ORIENT` | Source extremity, chromosome, position, side (`+`, `-` or `None`) |
| `SOURCE` | `extremity`, `adjacency` or `chromosome_boundary` |
| `node_depth`, `var_support` | Section 3, step 9 |
| `strat1_Z`, `strat1_pval`, `strat2_DM`, `strat2_pval` | Section 3, step 9 |

**`edges.tsv`**

| Column | Meaning |
|---|---|
| `NODE_1`, `NODE_2` | Node IDs |
| `EDGE_TYPE` | `extremity`, `reference`, `variant` (observed junction) or `imputed_variant` |
| `WEIGHT` | `#REF` for extremity edges, mean depth for reference edges, `#NOV` for variant edges, depth-derived for imputed edges |
| `CHROM_1`, `POS_1`, `CHROM_2`, `POS_2` | Endpoint coordinates |

**Allele columns in `edges.tsv`** (section 4 explains each):

| Applies to | Columns |
|---|---|
| Reference edges | `n_snps A_count B_count BAF BAF_lo BAF_hi BAF_observed n_blocks depth_A depth_B seg_hap phase_status` |
| Variant edges | `AID ORIENT_1 ORIENT_2 NOV_A NOV_B NOV_U phased_frac frac_B junction_hap BAF_end1 n_snps_end1 hap_end1 BAF_end2 n_snps_end2 hap_end2 expected_hap allele_consistent used_for_phase_orient` |

Imputed edges get `junction_hap = imputed`. All A/B values are on the oriented (true)
haplotype scale unless the name says `observed`.

**`phase_blocks.tsv`**: `phase_block` (`chrom:index`), `votes_same`, `votes_flip`,
`orientation` (1 as observed, −1 flipped, 0 undetermined), `n_snps` and `status` (`voted` /
`no_votes`). There is a row for every block that a segment edge or junction-end flank of the
trimmed subgraph touches, including blocks without votes (0 / 0, orientation 0), plus every
voted block. Votes come from the untrimmed graph. `n_snps` counts the SNPs of the block inside
the subgraph's segment spans and flanks, each once.

**`segment_blocks.tsv`**: one row per (segment edge, phase block piece) of the subgraph, from
the same block split that orients the edge (phantom edges with `seg_hap = no_span` are left
out). Columns: the parent edge keys as in `edges.tsv` (`NODE_1 NODE_2 CHROM_1 POS_1 POS_2`) and
its row `edge_index`; `phase_block`, `piece_start`, `piece_end`, `piece_length` (half-open; the
pieces tile the edge); `n_snps`, `A_count_obs`, `B_count_obs` (observed phase); `orientation`;
`A_count`, `B_count`, `BAF` (oriented); `CN_TOTAL`, `CN_A`, `CN_B` (oriented, computed as
`rck_inputs.py` does for whole edges; `CN_A` / `CN_B` empty below 5 SNPs). RCK reads it with
`--block-flip unoriented`. `check_segment_blocks.py <folder>` checks that the pieces tile each
edge and that their counts add up to the edge's.

**`summary.txt`** repeats the console summary. It lists node and edge counts, chromosomes,
edge types, the number of inter-chromosomal SVs, total reference-edge length and the candidate
regions. It also includes the allele summary (block orientations, call counts, inconsistent junctions)
and the truth coverage when `--truth-segments` is given.

**`subgraph.png`** is a spring-layout plot. Nodes are coloured by chromosome, and edges are
styled by type.

---

### Inputs for RCK ecDNA (`rck_inputs.py`)

Every subgraph folder also gets what RCK's ecDNA pipeline needs, so RCK runs from the folder
alone (`python -m rck.ecdna_run --subgraph-dir <folder> --outdir <out>`). All of it is computed
from `obs/`; nothing reads `truth/`.

| Output | Content |
|---|---|
| `scale.json` | `depth_per_copy` (tumor depth of one copy per cell), `junction_reads_per_copy`, the purity / tumor ploidy fit they come from, every ploidy class considered, `sample`, `junction_sample` |
| `edges.tsv`: `CN_TOTAL`, `CN_A`, `CN_B` | cell-averaged copy number of each `reference` (segment) edge = mean depth / depth per copy, split by the phase-oriented `BAF` |
| `edges.tsv`: `CN` | `extremity` and `variant` edges: `#REF` or `#NOV` / junction reads per copy |
| `cn_profile.tsv` | cell-averaged copy number in 100 kb bins along every chromosome of the subgraph |
| `paths.tsv` | rows of `obs/path.tsv` whose extremities are all nodes of the subgraph |

**Depth per copy** is fitted, not assumed. Dividing depth by 2 is wrong for any non-diploid
tumor (with a whole-genome doubling every copy number comes out about half). The fit:

1. 1 Mb blocks of the sample's depth; allelic imbalance from phased SNP counts summed in 100 kb
   sub-blocks, with the binomial variance removed (unbiased for balanced regions).
2. Each chromosome is segmented on (relative depth, imbalance) with ruptures, so segment means
   average out the correlated coverage noise.
3. A grid over purity and the copy number at median depth scores how close each segment's tumor
   allele copies are to whole numbers (ASCAT), plus a BAF term that checks the imbalance each
   segment's whole-number state predicts.
4. The best solution per ploidy class (about 2, 4, 6) is kept; the class is chosen jointly over
   all tumor samples (a doubling is truncal), then each sample gets its own value.

Checked on demo3 (13.76, truth about 13.8), demo4 (13.68, truth about 13.7) and a run with a
whole-genome doubling (7.29 at purity 0.80, truth 7.29 at 0.80). It takes about 10 s.

**Junction reads per copy** = sum of `#REF` over background extremities (away from the
amplicons) / sum of their local copy number.

| Option | Default | Meaning |
|---|---|---|
| `--no-rck-inputs` | off | skip all of the above |
| `--rck-ploidy` | `auto` | ploidy class `2`, `4` or `6` instead of the fit |
| `--rck-depth-per-copy` | fit | override depth per copy |
| `--rck-junction-reads-per-copy` | fit | override junction reads per copy |

The inputs describe the `--sample` the subgraph is built from (default the first tumor). The
simulator writes `adjacency.tsv`, `extremity.tsv` and `path.tsv` for the first tumor only, so
junction copy numbers always refer to that sample (`junction_sample` in `scale.json`).

## 8. Validating against a known answer

`--truth-segments` takes a tab-separated file. The first three columns are chromosome, start
and end; a header row is optional.

```
chrom	start	end
chr4	6019000	6055000
chr6	69527000	69533000
```

For each segment the script reports how many bp are covered by the subgraph's reference and
extremity edges. It writes `truth_coverage.tsv` with columns `length_bp`, `overlap_bp` and
`coverage_percent`, and prints how many segments are fully covered, partly covered or missed.

If a simulation run has no `truth/` folder, you can build a reference from its high-support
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

### Results on `demo3_clone1_ecdna` (run folder since removed)

These results are kept for reference. The `runs/demo3_clone1_ecdna` fixture was removed in
commit a414945 (it stays in git history); its subgraph is still in `subgraphs/demo3/`. The
current checks are the bench_nested subgraphs (`bench_nested.py`, `subgraph_check.json`).

Discovery ranks the chr4 + chr6 ecDNA first, with 16 nodes and a strongest junction of 119
reads. It also finds two small background components with at most 8–9 reads.

| Settings for amplicon 0 | High-support junctions | Reference segments ≥80% covered | Regions | Total length |
|---|---|---|---|---|
| Defaults | 14 / 14 | 14 / 14 | 8 | 47.5 Mb |
| `--observed-seeds-only --strong-sv-support 20 --jump-sv-support 20` | 14 / 14 | 14 / 14 | 2 | 2.00 Mb |

The true ecDNA covers 2.00 Mb. With the stricter settings the subgraph contains exactly the
two ecDNA regions and no other junctions.

Allele annotation on the same run:

| Region | Oriented BAF | Call |
|---|---|---|
| chr4 6.02–6.69 Mb | 0.02–0.05 | A |
| chr4 6.344–6.345 Mb | no SNPs | unknown |
| chr6 69.53–70.09 Mb | 0.05–0.09 | A |
| chr6 70.09–70.21 Mb | 0.95 | B |
| chr6 70.21–70.86 Mb | 0.05–0.06 | A |

All five phase blocks had unanimous votes; block chr6:70 is flipped. With orientation, all
10 junctions that can be checked are consistent, including the one crossing junction that
did not vote (`sim00022`). With `--no-phase-orient`, 6 junctions are flagged as inconsistent.

---

## 9. Recipes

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

---

## 10. Troubleshooting

| Message or symptom | Cause | Fix |
|---|---|---|
| `No SV components passed the filters` | No cluster is large or well-supported enough | Lower `--min-component-nodes` or `--min-sv-support`, check that `path.tsv` is being read (no `--no-paths`), or use `--chroms` |
| `ruptures is required` | Package missing | `pip install ruptures` |
| `window.depth.npz has N rows but window.tsv.gz has M` | Files come from different runs | Regenerate, or check `--sim-dir` |
| `--sample 'X' not found` | Name not in `sample_ids.tsv` | The error lists the valid names |
| `normal-corrected needs a normal sample` | No row with `sample_type` = normal | Use `--depth-mode tumor` |
| Total length is many Mb larger than the ecDNA | Background seeds, or long reference edges between distant regions | `--observed-seeds-only` plus higher `--strong-sv-support` / `--jump-sv-support` |
| Background amplicons ranked near the top | Discovery ranks by size, not support | Check `max #NOV` in the console or JSON, and build only the ones you want with `--amplicons` |
| A true segment far from every junction end is missing, though its depth is amplified | `--max-extend 0`, or the amplified run is longer than `--max-extend` (`CAP` in `summary.txt`) or broken by a background-depth edge | Raise `--max-extend`; check the run's depth against the chromosome threshold in the log |
| Plot edge count is lower than `edges.tsv` | The plot merges parallel edges between the same two nodes | Use `edges.tsv` for counts |
| Many `seg_hap = unknown` | Short segments with few SNPs | Lower `--min-snps`; segments with no SNPs need junction evidence instead |
| A block shows votes both ways | Switch error inside the block, or a mislabelled junction | Check `phase_blocks.tsv` and the junctions touching that block |
| Allele columns empty | `snp.*` or `adjacency_allele.tsv` missing | The run continues without them; check the `[alleles]` lines in the log |
| Slow on a full genome | Many bins per chromosome | Keep `--agg-bins` at 10 or more; restrict with `--amplicons` or `--chroms` |

---

## 11. Changes from the original notebooks

- **Colab removed.** There is no Google Drive mount; paths come from arguments.
- **Correct depth column.** The notebook used column 0, which in the simulation is the
  matched normal. The script picks the tumor column from `sample_ids.tsv`.
- **Bin aggregation and normal correction added** (`--agg-bins`, `--depth-mode`).
- **Discovery fixed.** Nearby breakpoints are merged and `path.tsv` links are used.
  Amplicons report their strongest junction and the span on each chromosome.
- **`--observed-seeds-only` added** (off by default).
- **Candidate regions grow along amplified sequence** (`--max-extend`, on by default) instead
  of being only a fixed buffer around each seed.
- **Allele annotation added**: segment BAF and haplotype-specific depth, junction allele
  labels, phase-block orientation and consistency checks.
- **The AmpliconArchitect comparison is replaced** by the generic `--truth-segments` check.
- **Internal changes.** Node statistics no longer use `groupby().apply()`; imputed
  adjacencies are collected once instead of with repeated `pd.concat`; EIDs are always
  strings. Outputs are written to files instead of displayed in a notebook.