# Simulation
Goal: build simulation to validate my generative process & algorithm to across-validate with real dataset

## Complexity & Assumptions
- clone CNAs 1 ... K
- ecDNAs 1 ... S
- ecDNA overlaps with CNAs
- ecDNA overlaps with other ecDNA.
- other non-ecDNA events (RCK's simple/complex rearrangements)
- input noise, missing data

### Limitations from existing simulations
- AA/CORAL assumes there is no background CNAs, and no allele-specific signals. This is unrealistic at all.

### Assumption
Under generalized IS assumption
- we assume an extremity locus (and its next adjacent locus) conatins at most one novel adjacency.

## Setup
- 1kp grid over hg38 reference, with hg38 region_bed masking.
- gene annotations, tell us oncogene locations.
- background whole-genome CN profiles.
    - (a_{j,k}, b_{j,k}) refers to segment j, clone k's CNA.
- ecDNA topology (extremities, adjacencies, number of copies per-segment) from CORAL.

### Hyper-parameters
- gaussian std \sigma.
- beta-binomial over-dispersion \tau.
- number of background clones, K, includes normal.
- background clone proportion vector u_clones, sum to 1, over K clones.
- read-depth to mixture CN scaling factor $\gamma$.
- foreground ecDNA proportions u_ecdna, sum to 1, over S ecDNA topology.
- number of cells N.
- number of ecDNA units I.
- number of Het SNPs per site, default is 1.

### Simulation procedure
Given clone CNPs, ecDNA CNPs, clone proportions, ecDNA proportions, at a fixed grid.
1. compute cell-average expected total CN $c_j$ and B-allele CN $b_j$ per segment $j$ using CNPs and proportions, account for N and I.
2. simulate read depths $[r_j]$ using gaussian with mean=$\gamma^{-1}*c_j$, var=$\gamma^{-1}*c_j/l_j$.
3. simulate B-allele and total-allele counts using beta-binomial.

## CORAL generative process
ecSimulator, `third_party/ecSimulator/src/` (`ecSimulator.py`, `ecSim_sv_gen.py`, `ecSim_IO.py`).

### Setup
- one reference FASTA (hg19/GRCh37/GRCh38/mm10), continuous coordinates, no grid.
- chromosomes from `<ref>_chroms.txt`, concatenated into a single coordinate line of length `ref_gsize`.
- exclusion mask = `<ref>_centromere.bed` + `<ref>_wgMapabilityExcludable.bed`.
- optional `overlap_bed` of regions the amplicon must hit (oncogene GFFs are shipped for this).
- optional viral genome FASTA for a human-viral hybrid.

### Input
- reference FASTA + reference name, YAML config, number of amplicons n.
- no CN profile, no clone structure, no SNPs, no proportions.

### Assumption
- background genome is flat diploid: truth is written as CN$_j$ = 2 $\cdot$ mult$_W$(j), hardcoded.
- one amplicon = one circular walk W at copy count 1; amplicon abundance is not in the model,
  it enters only as the read simulator's coverage argument.
- segments and adjacencies are whatever W induces, so node CN balance holds by construction.
- amplicons are generated independently; no haplotype label, no germline variation (segment
  sequence is taken verbatim from the reference).
- no infinite-sites constraint: a locus already broken can be re-broken by a later SV.

### Hyper-parameters
- `random_seed`; `target_size` (2 Mb).
- `origin` in {episome, chromothripsis, two-foldback, bfb}; `num_intervals` (episome 1-2,
  chromothripsis 10 sorted on one chromosome); `same_chromosome`; `allow_interval_reuse`.
- `mean_segment_size` 150 kb, `min_segment_size` 1 kb.
- hardcoded: `min_interval_size` 10 kb, `max_interval_size` 20 Mb, `flanking_length` 100 kb.
- `num_breakpoints` B, "auto" meaning $B = \max(0, U\{1..\lceil$ target_size/mean_segment_size $\rceil\} -$ num_intervals$)$.
- `sv_probs`: del 0.6, dup 0.5, inv 0.4, trans 0.4, fback 0.05.
- read layer: amplicon coverage $c_{amp}$, background coverage $c_{bg}$, read-length model.

### Simulation procedure
1. **Interval sizes.** Partition `target_size` by repeated uniform cuts into $(L_1..L_m)$,
   $m$ = `num_intervals`, each clamped to [`min_interval_size`, `max_interval_size`].
2. **Interval positions.** For each $L_i$ draw $spos \sim U(0, ref\_gsize - L_i)$; reject if it
   crosses a chromosome boundary, overlaps the mask, overlaps an already used interval, or
   contains `N`. Gives raw intervals $I_1..I_m$.
3. **Breakpoints.** Repeat $B$ times: draw $loc \sim U$ over the concatenated interval length,
   reject unless $\ge$ `min_segment_size` from both ends of the piece it lands in, then split
   that piece. Yields reference segments $s_1..s_k$, $k = m + B$.
4. **Initialise the walk.** $W = (s_1^+,\dots,s_k^+)$, circular. If `origin` = two-foldback,
   $W \leftarrow W \mathbin\Vert \text{revcomp}(W)$.
5. **Rearrange.** Repeat $\lceil B/2 \rceil$ times:
   a. $p \sim U\{0..|W|-1\}$; $n \sim 1 + \text{Poisson}(\lceil \log_2|W| \rceil - 1)$ truncated to $|W|$;
      run $R = W[p:p+n]$ cyclically, complement $C = W \setminus R$.
   b. with prob `del` accept a deletion $W \leftarrow C$, but only if all size guards hold
      (run mass < 0.2 of original length, unique-segment retention > 0.4, $|R|/|W| \le 0.4$).
   c. otherwise with prob `fback` set dup = inv = true; else draw trans $\sim$ Bern(0.4),
      dup $\sim$ Bern(0.5) (gated at 1.3 $\times$ original length), inv $\sim$ Bern(0.4) independently.
      Apply inv (reverse $R$, revcomp each segment, flip orientation), then trans (reinsert $R$
      at a uniform position in $C$) or dup (insert $R$ back at the run's end).
6. **Derive truth from W.** Segment CN$_j$ = 2 $\cdot$ mult$_W(j)$. For each consecutive oriented
   pair around the cycle take (right end of a, left end of b) under their orientations,
   canonicalise the endpoint pair, count multiplicities; label concordant if same chromosome
   and 1 bp apart, else discordant.
7. **Emit.** AA-format `_graph.txt`, `_cycles.txt`, amplicon FASTA, and a background FASTA of
   the raw intervals padded by `flanking_length` and merged.
8. **Reads (optional).** NanoSim or Mason at $c_{amp}$ on the amplicon FASTA and $c_{bg}$ on the
   background, reads $= c \cdot |\text{fasta}| / \bar{\ell}_{read}$, then merge. Circularity is handled by
   `-dna_type circular` (NanoSim) or by concatenating the FASTA to itself (Mason). The
   realised amplicon copy number is $2 c_{amp}/c_{bg}$, which is the only place abundance exists.

## AA generative process
AAsim, `third_party/AmpliconArchitect/src/AAsim/` (`ViraGE_benchmark_2_1.py`,
`ViraGE_sim_funcs.py`, `gen_epi_reads_2.py`). Python 2, superseded by ecSimulator.

### Setup
- hg19 FASTA + chromosome name list, concatenated into one coordinate line.
- HPV16 reference, used as the integration seed for every amplicon.
- no exclusion mask by default (`TARGET_LOW_COMP_REGION = False`).

### Input
- replicate id (selects the SV probability set), coverage, copy number, number of
  breakpoints, episome size; all positional argv.

### Assumption
- every amplicon is seeded by a viral integration; the viral segment is "safe" and at least
  one copy of it survives every deletion.
- the episome's copy number is a scalar **parameter** applied uniformly to the whole
  structure, not derived from the walk. Segment-level CN variation therefore comes only
  from duplications inside the walk.
- background is diploid, copy number 1 per haploid, fixed coverage.
- no haplotypes, no germline variants, no clones, no background CNAs.

### Hyper-parameters
- episome size in {40 kb, 160 kb, 640 kb, 2.4 Mb}; unconstrained default min 200 kb,
  mean 800 kb, max 3 Mb.
- copy number in {4, 16, 32}; coverage in {1, 4, 16, 32}; breakpoints in {0, 4, 8, 16, 32}.
- SV probabilities (del, dup, inv, transloc) = ($p_{del}$, 0.5, 0.6, 0.4) with
  $p_{del}$ in {0, 0.25, 0.5, 0.75}.
- `flankingLength` 2000, `minSpace` 2000, `numControl` 1000, `controlLength` 10000.
- ART_illumina, 100 bp paired-end.

### Simulation procedure
1. **Integration site.** $x \sim U(\text{flank}, \text{genome length} - \text{flank})$. Left and right flank
   lengths from a restricted exponential (mean = size/2, support [size/4, 3$\cdot$size/4]).
   Reject if the window crosses a chromosome boundary or contains ambiguous bases.
2. **Seed.** Insert the HPV16 sequence at $x$, take the flanked window, circularise.
3. **Breakpoints.** Cut the seed at uniform positions into segments $s_1..s_k$.
4. **Rearrange.** `conductSV`, $\lceil k/2 \rceil$ iterations, same run-selection form as ecSimulator
   ($p \sim U$, $n \sim 1 + \text{Poisson}(\lceil \log_2|W| \rceil)$): deletion under size and
   unique-segment guards and only while a viral copy remains, else independent dup / inv /
   transloc draws.
5. **Truth.** Record the final segment order and orientation; attach the scalar `copy_number`
   to the whole episome.
6. **Reads.** Extend the episome FASTA ~50$\times$ to emulate circularity, run ART_illumina at
   $\text{threadCov} = \text{coverage} \cdot \text{copy\_number} / n_{ext}$, add background reads at copy
   number 1 and fixed coverage, merge.
