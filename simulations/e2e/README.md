# e2e: simulated long reads for the end-to-end comparison (bench_IW_intpsi)

*Started 2026-11-15. Plan: RCK `results/bench_IW/NEXT_STEPS.md`, "Addition 1 in detail".*

CoRAL and CycleExtractor (CE) need reads; the simulator stops at the count layer (L4), and its read
layer L5 (`src/simulation.py::run_reads`) is not written. This folder adds reads to the **existing**
bench_IW_intpsi runs without touching them.

## Separation from the existing pipeline

| What | Where | Touches existing files? |
|---|---|---|
| code | `simulations/e2e/` (this folder) | no: `src/` is imported, never edited; `run_reads` still raises |
| reads, BAMs, CNVkit | `/n/fs/yubi-iw/runs/bench_IW_intpsi_e2e/reads/<case>/` | no: the simulator runs in `/n/fs/yubi-iw/runs/bench_IW_intpsi/runs/` are only read |
| reference, index, NanoSim model | `/n/fs/yubi-iw/ref/` | new |
| tool envs | `/n/fs/yubi-iw/conda/envs/e2e-align` (minimap2, samtools, bcftools, bedtools, Sniffles, WhatsHap, pysam), `e2e-cnvkit` (CNVkit 0.9.14; `e2e-align` resolved 0.9.8, which fails on pandas 2), `e2e-nanosim` (NanoSim 3.2.3) | new |
| method runs, scores, tables | RCK `results/bench_IW_e2e/` and `/n/fs/yubi-iw/runs/bench_IW_intpsi_e2e/methods/` | no: RCK `results/bench_IW/` is imported, never edited |

## Files

- `emit_reads.py`: rebuilds L0–L3 in memory from the run's config, checks the rebuild against the run's
  `truth/` (u, ψ, ecDNA burden, clone copy numbers, species), writes the haplotype sequences of the
  footprint and runs NanoSim. Model and parameters are in its docstring.
- `align_cnv.sh`: minimap2 (`-ax map-ont`, whole GRCh38 no-alt) for tumour and normal, then CNVkit
  (`batch -m wgs`, the normal as reference, bins over the footprint). `cnvkit/tumor.cns` is CoRAL's `--cn-seg`.
- `check_reads.py`: reads against the count layer: depth / (γ · total CN), ALT fraction at het SNPs
  against the mixture BAF, junction-spanning reads against `obs/adjacency.tsv` `#NOV`.
- `obs_from_bam.py`: the simulator's `obs/` tables rebuilt from the BAMs (windows, phased het SNPs,
  split-read adjacencies with per-haplotype counts, read paths), so RCK-ecDNA runs on the same reads.
- `build_subgraphs_e2e.py`: union subgraph and multi-clone DIAG from those tables, with bench_IW's
  flags minus `--rck-junction-reads-per-copy 6.5` (the count layer's θ; dropped, Yubi 2026-11-15).

## Model choices (and why)

- **Footprint, not the whole genome.** See [Partial-genome design](#partial-genome-design) below.
- **Same γ, u, ψ as the counts.** Depth per copy γ is `emit_counts._bin_reads`'s; clone i's sequences
  get γ·u_i, species s gets γ·burden_s. The count layer's per-bin coverage bias and NB over-dispersion
  are not modelled.
- **Haplotypes.** Het SNP ALT alleles (positions from the grid, which has no alleles) are the reference
  base's transition, on the haplotype `grid.snp_alt_hap` names.
- **NanoSim.** ecSimulator's PromethION r10.4.1 model (NanoSim 3.1.0, COLO320DM) in NanoSim 3.2.3
  genome mode, lognormal lengths with the count layer's mean and N50. The model has no base-quality
  profile, so reads are FASTA and get a constant Phred 20 in the FASTQ.

## Partial-genome design

*Implemented 2026-11-15 (`emit_reads.py::footprint`, `--flank-bp`, `--sentinel-bp`). Kept for now
(Yubi, 2026-11-15); a whole-genome check on two cases is listed under "Open" below.*

Reads are simulated only for a **footprint** of the genome, not the whole simulated genome. Every
method (CoRAL, CE, RCK-ecDNA) reads the same BAMs, so the comparison stays like for like; what
changes is that absolute numbers describe "regional WGS", and the methods text must say so.

### Why reads cannot cover the whole genome

The simulator's genome is whole-genome: 2,743,634 bins of 1 kb over the autosomes of
`hg38.regions.bed` (43 arm regions), 5.49 Gbp diploid. Its count layer spends a fixed read budget
on it (`l4_counts.library_size` = 5,000,000 reads of mean length `read_length_mean` = 15 kb), so
reads matching the counts are **75 Gbp per sample by construction**, 150 Gbp per tumour–normal
pair and 3.6 Tbp over the 24 cases. Measured on the pilot (hard_S1_s14001, 16 threads), NanoSim
writes about 1.4 Gbp in 3.5 min and minimap2 aligns it in about 2.3 min, so the whole genome would
take on the order of 6 h of simulation and 4 h of alignment per case, and BAMs of tens of GB per
case, against 470 GB free on `/n/fs/yubi-iw` (2026-11-15). This is a **feasibility** reason, not a
methodological one.

### What the footprint is (`footprint(grid, species, flank_bp, sentinel_bp)`)

1. **Amplicon windows.** For every step of every ecDNA species, its bin range padded by
   `--flank-bp` = 5 Mb on each side and clipped to the grid region (chromosome arm) it lies in.
2. **Sentinel windows.** For every one of the 43 grid regions, a window of `--sentinel-bp` = 2 Mb
   centred on the region's middle bin.
3. All windows are sorted and merged (overlapping ranges within one region become one window).
   The result is written to `footprint.bed`.
4. **Which sequence fills it.** A clone contributes its chromosome walks (`Clone.walks`)
   restricted to the footprint: maximal runs of the walk that stay inside it (`clone_pieces`), so the
   clone's own SVs and copy-number changes inside the footprint are kept; a run ends wherever the
   walk leaves the footprint. An ecDNA species contributes its whole circular walk, which lies inside
   the amplicon windows by construction. Coverage is unchanged: the count layer's γ (`gamma_of`),
   times u_i for clone i and times burden_s for species s.

Over the 24 bench_IW_intpsi cases (computed 2026-11-15 from the rebuilt layers):

| | amplicon windows | amplicon Mb | all windows | footprint Mb |
|---|---|---|---|---|
| median | 2 | 24.9 | 41 | 101.9 |
| range | 1–8 | 15.9–81.7 | 40–46 | 93.9–158.5 |

About 3.7% of the 2.75 Gbp haploid genome; roughly 6–7 Gbp of reads per tumour–normal pair.
Reads are still aligned to the **whole** of GRCh38 (no-alt analysis set), so a read can mismap
outside the footprint as in real data.

### Where each choice comes from

| Choice | Source | What is borrowed and what is mine |
|---|---|---|
| Simulate amplicon + flanking background instead of the whole genome | ecSimulator `src/run_nanosim.py`: `--amplicon_fasta` with `--amplicon_coverage`, and `--background_fasta` ("Fasta file of background genome regions") with its own `--background_coverage`. This repo's `simulation.yaml` `l0_grid.flanking_length: 100000` ("padding around raw intervals in the background FASTA"), an unused key of the planned L5 (README §S10). | The approach (regional reads around the amplicon) follows both. The sizes below are mine. |
| Flank of ± 5 Mb, not ± 100 kb | CoRAL 3.1.1 `coral/breakpoint/infer_breakpoint_graph.py` (lines 181–214): CoRAL estimates its normal coverage from the autosomal `--cn-seg` segments sorted by log2 CN, starting at the two segments around rank n/2.4 (`im = int(len(log2_cn_order) / 2.4)`) and adding one segment on each side until they total 10 Mb (`while total_int_len < 10_000_000`), then counting BAM coverage there (`self.normal_cov = nnc / total_int_len`). Those segments must carry reads, so the footprint needs at least 10 Mb of copy-neutral sequence. | The 10 Mb requirement is CoRAL's. ± 5 Mb is my choice: it gives ≥ 10 Mb of flank even for a one-interval species (the smallest case, hard_S1_s14006, has one 20.7 Mb window). CoRAL's minimum alone would be met by about ± 2.5 Mb for two-interval cases. |
| 2 Mb sentinel at the middle of every arm | Pilot evidence (hard_S1_s14001, 2026-11-15). With amplicon windows only (19.2 Mb of chr20), `rck_inputs`' purity / ploidy lattice fit (`subgraph_construct.py` → `rck_inputs.estimate_scales`) chose ploidy class 4, purity 0.28, depth per copy 10.57 (score 0.003, against 0.327 for class 2). On the count layer's whole-genome observations it chose class 2, purity 0.80, depth per copy 14.87, against the simulator's γ = 14.85. Footprint-only data are all copy-neutral chr20 plus the ecDNA, so purity and ploidy are not identifiable; the clones' arm-level changes (in this case chr3 B, chr6 B, chr5 A, chr12 B losses) are what identify them in whole-genome data. | Mine (ad hoc): one window per arm, at the arm's middle, 2 Mb. The intent is that every arm-level copy-number change of every clone has at least 2 Mb of reads, as a coarse stand-in for whole-genome coverage. Not yet confirmed to restore the fit (the pilots are being rerun with sentinels). |
| Align to the whole reference | Standard practice for simulated-read benchmarks. | Only reads are regional, not the reference. |

### What the partial genome changes (limitations to report)

- **Copy-number callers see less of the genome.** CNVkit (CoRAL's `--cn-seg`) and `rck_inputs`'
  purity / ploidy fit get 43 × 2 Mb of arm data instead of whole arms, so their estimates are noisier
  than on whole-genome data; the same for every method.
- **No reads from distant background.** Reads that whole-genome data would map into the footprint
  from elsewhere (repeats, mismapping, unrelated SVs) are absent, so the data are cleaner than real
  data for every method. One visible effect: `obs_from_bam.py` calls almost no adjacencies outside
  the ecDNA.
- **Edge effects.** Reads near a window end are truncated at the window end. This touches CNVkit's
  edge bins and CoRAL's coverage at the window ends, at least 5 Mb from any amplicon (sentinels
  excepted).
- **CoRAL's baseline.** CoRAL's normal coverage is estimated from footprint segments only (see the
  table); this is valid only while the footprint has ≥ 10 Mb of copy-neutral sequence, which the
  ± 5 Mb flank guarantees.

### Open

- **Whole-genome check.** Simulate two pilot cases (hard_S1_s14001, hard_S4_s16003) over the whole
  genome and compare every method's scores with the regional runs (about 3–4 h and tens of GB per
  case). If the scores agree, the regional design is supported; if not, the size of the difference
  is the caveat to report.
- **Sentinel check.** Confirm on the pilots that the sentinels restore `rck_inputs`' class-2 fit.
