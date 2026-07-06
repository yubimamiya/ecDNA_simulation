# prelim_analysis

Preliminary helper scripts for the allele-specific amplicon project: download the
benchmark datasets and call SNPs (for allele-specific signal) at target positions.

These scripts only need common bioinformatics tools (bcftools/samtools/minimap2/…),
**not** CoRAL or AmpliconArchitect themselves — for installing those two tools see
the top-level [`../README.md`](../README.md).

## Install

```bash
mamba env create -f environment.yml     # or: conda env create -f environment.yml
conda activate amplicon-prelim
```

This provides: `bcftools`/`samtools`/`htslib` (genotyping), `curl`/`wget`/`sra-tools`
(downloads), `minimap2`/`bwa` (FASTQ→BAM), and `cnvkit` (copy-number calls for
CoRAL's `--cn-seg` input). See [`environment.yml`](environment.yml) for versions.

> On Apple Silicon, create this env natively: prefix the command with
> `CONDA_SUBDIR=osx-arm64` and run `conda config --env --set subdir osx-arm64`
> after activating (this machine's base conda is osx-64/Rosetta).

## Scripts

### `download_CoRAL_datasets.sh`
Download CoRAL validation data (NCBI **PRJNA1110283**, ONT + Illumina) from the ENA
mirror. ONT only — no PacBio HiFi.
```bash
./download_CoRAL_datasets.sh --list                    # show all 12 runs + sizes
./download_CoRAL_datasets.sh                            # default 1-sample test (GBM39 ecDNA LR, ~42 GB)
./download_CoRAL_datasets.sh COLO320-DM_monoclonal     # best allele-signal sample: matched LR+SR
./download_CoRAL_datasets.sh COLO320-DM --long -y      # long-read runs only, no prompt
```
Options: `--list`, `--all`, `--long`/`--short`, `-o OUTDIR`, `-y`, `-h`.

### `download_AmpliconArchitect_datasets.sh`
Download AmpliconArchitect inputs (default = official test **SRR4009231**, ~0.9 GB).
```bash
./download_AmpliconArchitect_datasets.sh               # test sample only
./download_AmpliconArchitect_datasets.sh -r GRCh38     # + AA reference data_repo (~1.1 GB)
./download_AmpliconArchitect_datasets.sh -p PRJNA506071 -l   # list a cohort
```

### `align.sh`
FASTQ → coordinate-sorted, indexed BAM (bwa mem for short reads, minimap2 for long
reads), with a read group added. Auto-builds the reference `.fai` / bwa index.
```bash
./align.sh -p illumina -f hg38.fa -o COLO320_SR.bam R1.fastq.gz R2.fastq.gz
./align.sh -p ont      -f hg38.fa -o COLO320_LR.bam datasets/CoRAL/COLO320-DM_monoclonal_LR/*_1.fastq.gz
```
- `-p illumina|ont|pacbio` picks the aligner/preset; illumina takes 2 FASTQs (R1 R2), long-read takes ≥1.

### `genotype_snps.sh`
Call bi-allelic SNPs at target positions from one BAM (`bcftools mpileup | call`),
per chromosome. Run **separately** on the short-read and long-read BAMs.
```bash
./genotype_snps.sh -b SR.bam -f hg38.fa -p illumina -t hg38_target_positions -o snps_SR
./genotype_snps.sh -b LR.bam -f hg38.fa -p ont      -t snps_SR_hetsites      -o snps_LR
```
- `-p illumina|ont|pacbio-ccs` tunes mpileup per platform (ONT uses `-X ont`).
- Output: `OUTDIR/<chrom>.vcf.gz` (+ `.tbi`) with `AD` (per-allele depth) + `snp_counts.tsv`.
- **Recommended allele-specific workflow:** call germline hets from the reliable
  **short reads** (truth set), then measure allelic depth in the **long reads** at
  those same het sites (convert `snps_SR/*.vcf.gz` → a target dir, see top-level README).
- Target positions = per-chrom `target.<chrom>.pos.gz` (2-col `CHROM POS`, tabix-indexed).
  These samples are **human (hg38)** — build an hg38 panel from a common-SNP VCF
  (one-liner in the top-level README).

### `scripts/baf.py` — genome-wide BAF (Python, for notebooks)
Importable helpers to load the SNP VCFs and plot genome-wide B-allele frequency —
the diagnostic for allelic imbalance across an amplicon. Call from a notebook:
```python
import sys; sys.path.append("scripts")
from baf import load_vcf_to_df, plot_baf, baf_summary

sr = load_vcf_to_df("snps_SR")            # dir of per-chrom vcf.gz (or a file/glob)
lr = load_vcf_to_df("snps_LR")
fig, axes = plot_baf({"short reads": sr, "long reads": lr},
                     genome="hg38", min_dp=10, title="COLO320-DM")   # stacked SR vs LR

# quantify allele signal: mean |BAF-0.5| (neutral ~0.02-0.05; amplicon imbalance >~0.10)
baf_summary(sr, region="chr8:127000000-129000000")   # -> {'n':..., 'mean_abs_dev':..., 'median_dp':...}
```
- `load_vcf_to_df(path, region=None, min_dp=0)` → DataFrame `[chrom, pos, ref_ad, alt_ad, dp, baf]` (reads `FORMAT/AD` via `bcftools`).
- `plot_baf(tracks, genome, min_dp, mirror, region, title, out)` → `(fig, axes)`; `tracks` values may be DataFrames or VCF paths. `mirror=True` folds BAF to the minor-allele fraction.
- `baf_summary(df, region, min_dp)` → allele-imbalance summary for a region.
- **SR gives the accurate BAF** (lower error/bias); **LR confirms the signal in the reconstruction modality** and enables phasing across breakpoints.

## Notes
- `datasets/`, `snps*/`, and large binaries (`*.bam`, `*.vcf.gz`, `*.fastq.gz`) are
  git-ignored — only the scripts + env are tracked.
- Download / genotyping are shell CLIs at the repo root; reusable Python lives in
  `scripts/` for notebook import.
- Download scripts are toolkit-free (ENA `wget`, resumable); `sra-tools` is only a
  fallback if an ENA fastq link is ever missing.
