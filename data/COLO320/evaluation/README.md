# COLO320 validated events

Expected copy-number and ecDNA events for every public COLO320 WGS run, normalised out of the published AmpliconArchitect and CoRAL reconstructions in [../](../). One directory per biological sample, plus a per-cell-line consensus that unions the samples.

## 1. Layout

```
evaluation/
  consensus/
    COLO320-<DM|HSR>/     cell-line union of all arms, with support tiers
      plots/              published figures for the ecDNA / FAN amplicons
  <SAMPLE>/
    <modality>/
      <SRR>.md            provenance of that run and of the files below it
      <SRR>/              the event tables for that run
        plots/            published figures for that run's reconstructions
        source/           verbatim upstream AA / CoRAL files
```

`<SAMPLE>` is one of `COLO320DM`, `COLO320DM_mono`, `COLO320DM_Hung2021`, `COLO320HSR`, matching the sample names used upstream in `data/COLO320/{coral,aa_hg38,aa_hg19}/`. `<modality>` is `illumina` or `ont`.

The three DM sublines are the same cell line, different material: `COLO320DM` is the polyclonal Wu 2019 stock, `COLO320DM_mono` a monoclonal derivative sequenced for the CoRAL paper, and `COLO320DM_Hung2021` the shallow Hung 2021 material. They union into [consensus/COLO320-DM/](consensus/COLO320-DM/).

> [!NOTE]
> The 32 GSE160148 single-cell runs (8 scRNA + 8 scATAC per cell line) are deliberately
> **not** in this tree. They carry no reconstruction of their own, and the scAmp results
> that would give them per-cell events are unpublished. Their accessions and the pending
> work are recorded in [../../../TODO.md](../../../TODO.md).

## 2. Runs

| Sample | Cell line | Modality | Run | Study | Depth | Primary reconstruction |
|---|---|---|---|---|---|---|
| `COLO320DM` | COLO320-DM | illumina | [SRR8236746](COLO320DM/illumina/SRR8236746.md) | Wu et al., Nature 2019 | 53.1x | `aa_hg38:COLO320DM` |
| `COLO320DM` | COLO320-DM | ont | [SRR28996228](COLO320DM/ont/SRR28996228.md) | Zhu et al., Genome Res 2024 (CoRAL) | 20.9x raw | `coral:COLO320DM` |
| `COLO320DM_mono` | COLO320-DM | illumina | [SRR28996238](COLO320DM_mono/illumina/SRR28996238.md) | Zhu et al., Genome Res 2024 (CoRAL) | 9.4x | none, inherits `consensus/COLO320-DM/` |
| `COLO320DM_mono` | COLO320-DM | ont | [SRR28996237](COLO320DM_mono/ont/SRR28996237.md) | Zhu et al., Genome Res 2024 (CoRAL) | 13.3x | `coral:COLO320DM_mono` |
| `COLO320DM_Hung2021` | COLO320-DM | illumina | [SRR14763257](COLO320DM_Hung2021/illumina/SRR14763257.md) | Hung et al., Nature 2021 | 0.33x | `aa_hg19:COLO320DM_LC` |
| `COLO320DM_Hung2021` | COLO320-DM | ont | [SRR12880625](COLO320DM_Hung2021/ont/SRR12880625.md) | Hung et al., Nature 2021 | 0.59x | `coral:COLO320DM_Hung2021` |
| `COLO320HSR` | COLO320-HSR | illumina | [SRR9157088](COLO320HSR/illumina/SRR9157088.md) | Wu et al., Nature 2019 | 59.2x | `aa_hg38:COLO320HSR` |
| `COLO320HSR` | COLO320-HSR | ont | [SRR28996227](COLO320HSR/ont/SRR28996227.md) | Zhu et al., Genome Res 2024 (CoRAL) | 11.2x | `coral:COLO320HSR` |

> [!IMPORTANT]
> A run gets a primary reconstruction only if that reconstruction actually consumed its
> reads. **Every CoRAL result in this dataset is long-read-only**, including its CNVkit
> copy-number profile, so no CoRAL table appears under an `illumina/` run. Verified two ways:
> each `*_reconstruct.log` reports only `Opened LR bam files`, and the neutral-region depth of
> each CoRAL CNVkit `.cns` tracks the long-read depth, not the short-read depth:
>
> | CoRAL sample | short-read depth | long-read depth | CNVkit neutral depth |
> |---|---|---|---|
> | `COLO320DM` | 53.1x | 11.1x | 8.70x |
> | `COLO320DM_mono` | 9.4x | 13.3x | 11.53x |
> | `COLO320DM_Hung2021` | 0.33x | 0.59x | 0.50x |
> | `COLO320HSR` | 59.2x | 11.2x | 9.43x |
>
> The AA arms are the converse: `aa_hg38` ran on the Wu 2019 short-read BAMs named in each
> `*_run_metadata.json`, and `aa_hg19:COLO320DM_LC` on the Hung 2021 0.33x short reads
> (CNVkit neutral depth 0.27x). Consequently `SRR28996238`, the monoclonal short-read run,
> has no reconstruction at all in this dataset and inherits the consensus.

## 3. File formats

Every table is TSV with a single `#`-prefixed header line. Missing values are `.`.

### `cnv_profile.bed`

Genome-wide background copy number, i.e. what a caller should reproduce outside the amplicons.

| Column | Meaning |
|---|---|
| `chrom`, `start`, `end` | 0-based half-open segment, CNVkit segmentation |
| `cn` | absolute copy number, linear scale (AmpliconSuite `*_CNV_CALLS.bed`) |
| `log2` | CNVkit log2 ratio for the same segment (`.cns`) |
| `depth` | mean read depth over the segment (`.cns`) |
| `probes` | number of CNVkit bins in the segment |
| `method`, `arm`, `sample`, `source_file` | provenance |

> [!NOTE]
> The hg38 AA arm ships no CNVkit tarball, so `log2` / `depth` / `probes` are `.` for runs > whose primary arm is `aa_hg38`. The CoRAL profile for the same sample, which does carry > depth, is written to `extra/cnv_profile.coral.<SAMPLE>.bed`.

### `amplicons.tsv` and `ecdna_events.tsv`

One row per AmpliconClassifier feature. `ecdna_events.tsv` is the subset with `classification` in {`ecDNA`, `FAN`}. `expected_class` is the cytogenetically known form of the line, independent of any reconstruction, so `classification != expected_class` marks a method-vs-cytogenetics disagreement.

### `ecdna_segments.bed`

Sequence edges of the breakpoint graph, i.e. the nodes of the amplicon structure. `cn` is `PredictedCopyCount` (AA) / `PredictedCN` (CoRAL); `avg_coverage` and `n_reads` are the raw support. `in_feature` is true when the segment overlaps the classifier's feature intervals; the graph is a superset of the feature.

### `ecdna_adjacencies.tsv`

Breakpoint edges, one row per adjacency, with both breakends as `chrom/pos/strand`. `edge_type` is `source` / `concordant` / `discordant`; only `discordant` rows are true structural junctions. `sv_type`, `orientation` and `homology_length` come from the AmpliconClassifier SV summary. `read_support` is `NumberOfReadPairs` (AA) or `NumberOfLongReads` (CoRAL) and is not comparable across arms.

### `ecdna_structures.tsv`

Decomposed cycles and paths, read from the raw `*_cycles.txt` and enriched with the AmpliconClassifier annotation where it exists. `structure_type` is `cycle` or `path` (AA writes both as `Cycle=`, CoRAL splits them); `copy_count` is the estimated abundance of that structure; `is_cyclic` distinguishes a closed cycle (ecDNA-compatible) from a linear path; `cycle_class` is the AmpliconClassifier label (`ecDNA-like` / `Rearranged` / `Linear`), `NA` when the annotated file omits that structure. `frac_segments_in_feature` is the fraction of the structure's segments inside the feature.

### `ecdna_genes.tsv`

Genes carried by each feature with `gene_cn`, the per-gene copy number, plus `truncated` and `is_canonical_oncogene`.

### `plots/`

The published figures, copied verbatim, one PNG and one PDF each, named `<arm>.<SAMPLE>_<amplicon>[_cycles].<ext>`. `plots/index.tsv` maps every file to its `arm` / `sample` / `amplicon`, the `features` it contains, and its upstream path.

| `kind` | What it shows | Arms |
|---|---|---|
| `amplicon_view` | AA-style panel: coverage, copy-number segments, breakpoint arcs, genes | `coral`, `aa_hg38`, `aa_hg19` |
| `cycle_view` | CycleViz circular decomposition of the reconstructed cycles | `coral` only |

A run directory carries the figures for every amplicon that yielded a classified feature in its reconstructions; `consensus/plots/` carries only the `ecDNA` / `FAN` amplicons of the whole cell line. A run that no reconstruction consumed symlinks `plots/` to its cell-line `consensus/plots/`.

### `consensus/*.consensus.*`

Union across arms. `n_arms_support` counts distinct reconstruction arms (`coral`, `aa_hg38`) that call the region / junction / gene; `tier` is `core` when every GRCh38 arm calls it and `supporting` otherwise. Junctions are clustered strand-aware within 100 bp per breakend. Scope differs by table: regions and genes come from features classified `ecDNA` only, junctions from features classified `ecDNA` or `FAN` (`feature_classes` records which). hg19 results never enter a consensus table.

## 4. How to use this as a benchmark

- Detection recall: does the method report an ecDNA overlapping the `tier=core` rows of `consensus/COLO320-DM/ecdna_regions.consensus.bed`?
- Junction recall / precision: match called junctions against `consensus/COLO320-DM/ecdna_adjacencies.consensus.tsv` at `tier=core`, same 100 bp slop.
- Cross-sample robustness: the three DM sublines are independent material sequenced by three groups at 0.6x to 21x. A method that only clears `tier=core` on `COLO320DM` but not on `COLO320DM_Hung2021` is depth-limited, not wrong.
- Copy-number accuracy: compare against `cnv_profile.bed` outside the amplicon and against `ecdna_segments.bed` `cn` inside it.
- Structure / abundance: compare cycle sets against `ecdna_structures.tsv`, weighting by `copy_count`.
- Negative control: COLO320-HSR should yield no ecDNA. See [consensus/COLO320-HSR/consensus.md](consensus/COLO320-HSR/consensus.md).

> [!WARNING]
> There is no experimental ground truth for these cell lines. "Validated" here means > (a) the cytogenetic form is established by FISH in the original publications, and > (b) the region / junction / gene is called by more than one independent reconstruction. > Neither arm is allele-aware: every copy number is total CN, with no haplotype assignment > and no BAF. Do not report accuracy against these files without stating that caveat.

## 5. Regenerating

```bash
python scripts/build_validated_events.py -v
```

Reads only from `data/COLO320/{coral,aa_hg38,aa_hg19}` and rewrites this tree in place.
