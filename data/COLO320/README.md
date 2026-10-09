# COLO320-DM / COLO320-HSR published reconstructions

Published CoRAL and AmpliconArchitect (AA) results for the COLO320 isogenic pair, downloaded
for benchmarking. Retrieved 2026-08-12 from AmpliconRepository.org via its public API.

Everything here is third-party output, not generated in this repo. Only this README is tracked
in git; the data files are ignored (see [.gitignore](../../.gitignore)).

## Table of Contents

- [1. Provenance](#1-provenance)
- [2. Samples and sequencing](#2-samples-and-sequencing)
- [3. Classified features per sample](#3-classified-features-per-sample)
- [4. MYC amplicon breakpoint graphs](#4-myc-amplicon-breakpoint-graphs)
- [5. Directory contents](#5-directory-contents)
- [6. Findings that affect benchmarking](#6-findings-that-affect-benchmarking)
- [7. Reproducing the download](#7-reproducing-the-download)

## 1. Provenance

Three AmpliconRepository projects. All were re-uploaded in July 2026 and are the most recent
published results for these samples.

| Project (AR name) | Project ID | Reconstruction | Classifier | Ref build | Uploaded | Tarball | sha256 (tarball) | Local path |
|---|---|---|---|---|---|---|---|---|
| CoRAL cell lines | `6a581fe4b219fa804843a951` | CoRAL 2.2.0 | AC 2.0.0, aggregator 7.0.0 | GRCh38 | 2026-07-16 | 159,469,031 B | `35c18847f37a9116...034c0e9d` | [coral/](coral/) |
| COLO320 DM & HSR hg38 | `6a5ea3812d06835f94b0da93` | AA 1.3.r5, AS-p 0.1477.4 | AC 2.0.0, aggregator 7.3.0 | GRCh38 | 2026-07-20 | 2,941,861 B | `685ac006ea96c987...d1fd99f9` | [aa_hg38/](aa_hg38/) |
| COLO320DM hg19 | `6a5ea3b3a3e5a9da5eb0db36` | AA (version not recorded) | AC 2.0.0, aggregator 7.3.0 | hg19 | 2026-07-20 | 6,415,150 B | `b7419b8fcdf020f8...be77c95b` | [aa_hg19/](aa_hg19/) |

The CoRAL project contains 24 cell lines; only the four COLO320 samples were kept (152 MiB
downloaded, 83 MiB retained). The two AA projects were kept whole. Total on disk: 94 MiB.

Underlying publications: CoRAL, [Zhu et al., Genome Res 34(9):1344, 2024](https://doi.org/10.1101/gr.279131.124).
AA, [Deshpande et al., Nat Commun 10:392, 2019](https://doi.org/10.1038/s41467-018-08200-y).
Sequencing data: Wu et al., Nature 2019 (PMID 31748743) and Hung et al., Nature 2021
(doi:10.1038/s41586-021-04116-8); new CoRAL-paper reads under BioProject `PRJNA1110283`.

> [!NOTE]
> Two further AmpliconRepository projects contain COLO320 AA reruns
> (`6877011e9d695229b2cc3d50`, `68897e411267c1acc9c560d1`, 31.7 + 26.9 MiB, uploaded July 2025
> by an external contributor). They were **not** downloaded: every tool-version field is empty,
> so results cannot be attributed to a specific AA/AC version. CCLE (774.8 MiB) was checked and
> contains no COLO320 line.

## 2. Samples and sequencing

Depths from CoRAL Supplemental Table S3. The CoRAL arm used the long reads; the AA arm used the
matched short reads.

| Sample | Cell line form | Read source | Short-read depth | Read len | Long-read depth | LR N50 | Local path |
|---|---|---|---|---|---|---|---|
| `COLO320DM` | ecDNA (DM) | Wu et al. 2019 | 53.1x | 151 | 11.1x | 11,064 | [coral/COLO320DM/](coral/COLO320DM/) |
| `COLO320DM_mono` | ecDNA (DM), monoclonal | CoRAL paper, this study | 9.4x | 76 | 13.3x | 40,133 | [coral/COLO320DM_mono/](coral/COLO320DM_mono/) |
| `COLO320DM_Hung2021` | ecDNA (DM), shallow | Hung et al. 2021 | 0.3x | 75 | 0.6x | 20,450 | [coral/COLO320DM_Hung2021/](coral/COLO320DM_Hung2021/) |
| `COLO320HSR` | HSR (chromosomal) | Wu et al. 2019 | 59.2x | 151 | 11.2x | 12,326 | [coral/COLO320HSR/](coral/COLO320HSR/) |
| `COLO320DM` (AA) | ecDNA (DM) | Wu et al. 2019, SAMN10442472 | 53.1x | 151 | - | - | [aa_hg38/COLO320DM/](aa_hg38/COLO320DM/) |
| `COLO320HSR` (AA) | HSR | Wu et al. 2019 | 59.2x | 151 | - | - | [aa_hg38/COLO320HSR/](aa_hg38/COLO320HSR/) |
| `COLO320DM_LC` (AA) | ecDNA (DM), low coverage | Hung et al. 2021 | 0.3x | 75 | - | - | [aa_hg19/COLO320DM_LC/](aa_hg19/COLO320DM_LC/) |

`COLO320DM` (Wu 2019 reads) appears in both the CoRAL and the AA arm. Those two rows are the
cleanest same-sample, different-method comparison available.

## 3. Classified features per sample

From each project's `_result_table.tsv`. CN columns are AmpliconClassifier's per-feature median
and maximum. Amplicon graph counts are the number of `*_graph.txt` files actually present, which
can exceed the number of classified features (an amplicon may yield no feature).

| Arm | Sample | Amplicon graphs | Feature rows | Classifications | Local path |
|---|---|---|---|---|---|
| CoRAL | `COLO320DM` | 7 | 7 | Linear x4, BFB, **ecDNA**, FAN | [coral/COLO320DM/](coral/COLO320DM/) |
| CoRAL | `COLO320DM_mono` | 6 | 7 | Linear x4, BFB, **ecDNA**, FAN | [coral/COLO320DM_mono/](coral/COLO320DM_mono/) |
| CoRAL | `COLO320DM_Hung2021` | 4 | 2 | Linear, **ecDNA** | [coral/COLO320DM_Hung2021/](coral/COLO320DM_Hung2021/) |
| CoRAL | `COLO320HSR` | 4 | 4 | Complex-non-cyclic, Linear, BFB, **FAN** | [coral/COLO320HSR/](coral/COLO320HSR/) |
| AA | `COLO320DM` | 7 | 6 | Linear x3, Complex-non-cyclic, BFB, **ecDNA** | [aa_hg38/COLO320DM/](aa_hg38/COLO320DM/) |
| AA | `COLO320HSR` | 6 | 6 | Linear x3, BFB x2, **ecDNA** | [aa_hg38/COLO320HSR/](aa_hg38/COLO320HSR/) |
| AA (hg19) | `COLO320DM_LC` | 4 | 4 | Linear x3, **ecDNA** | [aa_hg19/COLO320DM_LC/](aa_hg19/COLO320DM_LC/) |

### The MYC amplicon in each arm

| Arm | Sample | Feature ID | Class | Location | Median CN | Max CN | Captured bp |
|---|---|---|---|---|---|---|---|
| CoRAL | `COLO320DM` | `COLO320DM_amplicon3_ecDNA_1` | ecDNA | chr8:126425747-127997818, chr8:129265937-129274476, chr2, chr3, chr6, chr13, chr16 | 210.58 | 360.53 | 2,018,156 |
| CoRAL | `COLO320DM_mono` | `COLO320DM_mono_amplicon4_ecDNA_1` | ecDNA | chr8:126425747-127997818, chr8:129265937-129274476, chr6, chr13, chr16 | 233.08 | 403.59 | 1,835,881 |
| CoRAL | `COLO320DM_Hung2021` | `COLO320DM_Hung2021_amplicon3_ecDNA_1` | ecDNA | chr8:126425747-127997818, chr8:129265937-129274476, chr3, chr6, chr13, chr16 | 148.09 | 249.14 | 2,013,388 |
| CoRAL | `COLO320HSR` | `COLO320HSR_amplicon4_FAN_1` | **FAN, not ecDNA** | chr8:126323820-128098803, chr8:129163792-129378790, chr2, chr3, chr6, chr13, chr16 | 7.78 | 223.98 | 4,645,182 |
| AA | `COLO320DM` | `COLO320DM_amplicon4_ecDNA_1` | ecDNA | chr8:126425745-127997819, chr8:129265936-129274477 | 224.40 | 319.20 | 1,580,615 |
| AA | `COLO320HSR` | `COLO320HSR_amplicon4_ecDNA_1` | ecDNA | chr8:126425746-127263291, chr8:127327718-127997818, chr8:129265936-129274477, chr13:27814561-27975809 | 126.90 | 185.39 | 1,677,434 |
| AA (hg19) | `COLO320DM_LC` | `COLO320DM_LC_amplicon1_ecDNA_1` | ecDNA | chr8:127437994-129010064, chr8:130278183-130286722 | 230.60 | 316.48 | 1,580,609 |

## 4. MYC amplicon breakpoint graphs

Edge counts parsed directly from each `*_graph.txt`. `pc` = `path_constraint` lines; max CN is
the largest `PredictedCopyCount` on any sequence edge.

| Arm | Sample | Sequence | Concordant | Discordant | Source | pc | Max CN | Graph file |
|---|---|---|---|---|---|---|---|---|
| CoRAL | `COLO320DM` | 98 | 91 | 51 | 0 | 84 | 370.4 | [coral/COLO320DM/COLO320DM_reconstruction_results/COLO320DM_amplicon3_graph.txt](coral/COLO320DM/COLO320DM_reconstruction_results/COLO320DM_amplicon3_graph.txt) |
| CoRAL | `COLO320DM_mono` | 111 | 100 | 54 | 0 | 79 | 404.5 | [coral/COLO320DM_mono/COLO320DM_mono_reconstruction_results/COLO320DM_mono_amplicon4_graph.txt](coral/COLO320DM_mono/COLO320DM_mono_reconstruction_results/COLO320DM_mono_amplicon4_graph.txt) |
| CoRAL | `COLO320DM_Hung2021` | 72 | 66 | 34 | 0 | 35 | 291.7 | [coral/COLO320DM_Hung2021/COLO320DM_Hung2021_reconstruction_results/COLO320DM_Hung2021_amplicon3_graph.txt](coral/COLO320DM_Hung2021/COLO320DM_Hung2021_reconstruction_results/COLO320DM_Hung2021_amplicon3_graph.txt) |
| CoRAL | `COLO320HSR` | 125 | 118 | 65 | 0 | 111 | 224.0 | [coral/COLO320HSR/COLO320HSR_reconstruction_results/COLO320HSR_amplicon4_graph.txt](coral/COLO320HSR/COLO320HSR_reconstruction_results/COLO320HSR_amplicon4_graph.txt) |
| AA | `COLO320DM` | 60 | 54 | 25 | 18 | 0 | 319.2 | [aa_hg38/COLO320DM/COLO320DM_reconstruction_results/COLO320DM_amplicon4_graph.txt](aa_hg38/COLO320DM/COLO320DM_reconstruction_results/COLO320DM_amplicon4_graph.txt) |
| AA | `COLO320HSR` | 44 | 37 | 18 | 20 | 0 | 185.4 | [aa_hg38/COLO320HSR/COLO320HSR_reconstruction_results/COLO320HSR_amplicon4_graph.txt](aa_hg38/COLO320HSR/COLO320HSR_reconstruction_results/COLO320HSR_amplicon4_graph.txt) |
| AA (hg19) | `COLO320DM_LC` | 84 | 77 | 33 | 26 | 0 | 348.0 | [aa_hg19/COLO320DM_LC/COLO320DM_LC_reconstruction_results/COLO320DM_LC_amplicon1_graph.txt](aa_hg19/COLO320DM_LC/COLO320DM_LC_reconstruction_results/COLO320DM_LC_amplicon1_graph.txt) |

Edge weights live in the `PredictedCopyCount` / `PredictedCN` column of both the `SequenceEdge`
and `BreakpointEdge` sections. Read support is `NumberOfReadPairs` (AA) or `NumberOfLongReads`
(CoRAL).

## 5. Directory contents

```
data/COLO320/
  coral/ | aa_hg38/ | aa_hg19/
    <SAMPLE>/
      <SAMPLE>_reconstruction_results/
        <SAMPLE>_amplicon<N>_graph.txt      breakpoint graph: segments, adjacencies, edge CN
        <SAMPLE>_amplicon<N>_cycles.txt     cycles/paths with copy counts
        <SAMPLE>_amplicon<N>.png / .pdf     AA-style amplicon view
        <SAMPLE>_amplicon<N>_cycles.png/pdf CycleViz-style circular view
        <SAMPLE>_summary.txt                amplicon summary
        <SAMPLE>_reconstruct.log            run log (CoRAL arm)
      <SAMPLE>_CNV_CALLS.bed                genome-wide CN calls, linear scale
      <SAMPLE>_AA_CNV_SEEDS.bed             seed intervals (AA arms only)
      <SAMPLE>_cnvkit_output.tar.gz         raw CNVkit output, .cns in log2 ratio
      <SAMPLE>_run_metadata.json            reference build and tool versions (AA arms)
    _project/
      *_result_table.tsv                    master per-feature table, one row per feature
      *_amplicon_classification_profiles.tsv
      *_feature_basic_properties.tsv, *_feature_complexity.tsv, *_feature_similarity_scores.tsv
      *_ecDNA_counts.tsv, *_ecDNA_context_calls.tsv, *_fan_calls.tsv
      *_gene_list.tsv, *_lncRNA_list.tsv
      SV_summaries/, classification_bed_files/, annotated_cycles_files/
      run.json, aggregated_results.csv
```

For `coral/_project/`, the top-level `*.tsv` tables cover all 24 cell lines in the source
project; the `SV_summaries/`, `classification_bed_files/` and `annotated_cycles_files/`
subdirectories were filtered to `COLO320*` files only.

## 6. Findings that affect benchmarking

**Amplicon indices are not comparable across arms.** The MYC ecDNA is `amplicon3` under CoRAL
for `COLO320DM` but `amplicon4` under AA for the same sample and reads. Join features on genomic
interval overlap, never on amplicon number.

**CoRAL and AA disagree on COLO320-HSR.** With AmpliconClassifier 2.0.0 on both sides, the CoRAL
reconstruction of the HSR MYC amplicon is classified **FAN** with no ecDNA feature anywhere in
the sample, while the AA reconstruction yields `COLO320HSR_amplicon4_ecDNA_1`. Since COLO320-HSR
carries the amplification in a chromosomal HSR rather than as double minutes, this is a
substantive call difference and a natural benchmark endpoint, not a formatting artifact.

**The two methods disagree on what belongs in the ecDNA, not on what is amplified.** For
`COLO320DM` the two amplicon *graphs* cover nearly the same territory: CoRAL amplicon3 spans
chr2, chr3, chr6, chr8, chr13, chr16 and AA amplicon4 spans chr3, chr6, chr8, chr13, chr16.
The difference is in the *feature* AmpliconClassifier carves out of each: CoRAL's ecDNA feature
keeps all six chromosomes (2.02 Mb captured) whereas AA's keeps chr8 only (1.58 Mb). Both agree
closely on the core chr8 interval (126,425,745/7-127,997,818/9).

> [!NOTE]
> Amplicon graph and classified feature are different scopes. The `Location` column in
> `_result_table.tsv` describes the feature; the `*_graph.txt` for that amplicon is a superset.
> Compare like with like.

**Graph contents differ structurally.** CoRAL graphs carry `path_constraint` lines (35-111 per
MYC amplicon) and **zero** `source` edges. AA graphs carry 18-26 `source` edges and no path
constraints. CoRAL's own parser has no `source` branch, so feeding an AA graph into CoRAL
silently drops the amplicon-boundary flow. CoRAL also reports 2-3x more discordant edges than AA
on the same sample, consistent with long reads resolving more junctions.

**Builds differ.** `aa_hg19/` is hg19; the other two arms are GRCh38. The same MYC locus sits at
roughly chr8:127.4 Mb in hg19 versus chr8:126.4 Mb in GRCh38. Lift over before any cross-arm
comparison involving `COLO320DM_LC`.

**Nothing here was produced by a current tool version.** CoRAL 2.2.0 was used, current source is
3.0.1. AA 1.3.r5 was used; AA v1.6.r0 was released 2026-07-22, two days after these projects were
re-uploaded. A head-to-head comparison of downloaded results measures version drift in part. The
July 2026 re-upload re-ran AmpliconClassifier 2.0.0 over pre-existing reconstructions, so the
classifications are current but the graphs and cycles are not.

**Old graphs cannot be re-decomposed with current CoRAL.** `coral cycle` requires `_graph.txt`
files from CoRAL v2.1.0 or later, because it needs the path-constraint and amplicon-interval
sections. A same-version comparison requires re-running `coral reconstruct` from the BAMs.

> [!IMPORTANT]
> There is no ground truth for these cell lines. The CoRAL paper's real-data comparison used
> proxy metrics (heaviest-cycle length-weighted CN ratio, and count of long-read subwalk
> constraints satisfied), not accuracy. Ground truth exists only for simulated structures, see
> [../../simulations/README.md](../../simulations/README.md). Design the benchmark around either
> simulation or those same proxies, not a mix.

> [!WARNING]
> Neither arm is allele-aware. Every copy number here is total CN; no segment carries a haplotype
> assignment, and no BAF is reported. This is the gap the allele-specific work in this repo
> targets.

## 7. Reproducing the download

```bash
UA="Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/126.0 Safari/537.36"
for id in 6a581fe4b219fa804843a951 6a5ea3812d06835f94b0da93 6a5ea3b3a3e5a9da5eb0db36; do
  curl -sS -L -A "$UA" -o "$id.tar.gz" \
    "https://ampliconrepository.org/api/v1/projects/$id/download/"
done
```

The API endpoint 302-redirects to a short-lived presigned S3 URL. The browser route
(`/project/<id>/download`) instead hits a "Verify to download" interstitial, so use the API.
Project and sample metadata are available without auth at
`/api/v1/projects/<id>/` and `/api/v1/projects/<id>/samples/`. There is no per-sample download
endpoint; the whole project tarball must be fetched and the wanted samples extracted from
`results/samples/<SAMPLE>/`.
