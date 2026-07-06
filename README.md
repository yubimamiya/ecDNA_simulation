# amplicon-allele-analysis

Helper scripts for the allele-specific amplicon project: **download** benchmark data,
**align** it, **genotype** SNPs, and **plot genome-wide BAF** to check a sample for
allele-specific signal. Only needs common bioinformatics tools — **not** CoRAL or
AmpliconArchitect (for those see the top-level [`../README.md`](../README.md)).

## Install

```bash
mamba env create -f environment.yml
conda activate amplicon-prelim
```
> Apple Silicon: prefix with `CONDA_SUBDIR=osx-arm64` and run
> `conda config --env --set subdir osx-arm64` after activating.

## Quickstart — does a sample have allele signal?

Needs a chr-prefixed **hg38** FASTA (`$REF`) and an **hg38 het-SNP panel** as per-chrom
`target.<chrom>.pos.gz` (`target_positions/`). Build the panel from any common-SNP VCF:
```bash
for c in $(seq 1 22) X; do
  bcftools view -v snps -m2 -M2 common.hg38.vcf.gz chr$c | bcftools query -f '%CHROM\t%POS\n' \
    | bgzip > target_positions/target.chr$c.pos.gz && tabix -s1 -b2 -e2 target_positions/target.chr$c.pos.gz
done
```
Then, using COLO320-DM (MYC ecDNA, best allele signal):
```bash
# 1. download matched long + short reads
./download_CoRAL_datasets.sh COLO320-DM_monoclonal -y

# 2. align -> sorted, indexed BAM
./align.sh -p illumina -f $REF -o COLO320_SR.bam datasets/CoRAL/COLO320-DM_monoclonal_SR/*_1.fastq.gz \
                                                 datasets/CoRAL/COLO320-DM_monoclonal_SR/*_2.fastq.gz
./align.sh -p ont      -f $REF -o COLO320_LR.bam datasets/CoRAL/COLO320-DM_monoclonal_LR/*_1.fastq.gz

# 3. short reads call the het sites (truth set)
./genotype_snps.sh -b COLO320_SR.bam -f $REF -p illumina -t target_positions -o snps_SR

# 4. count alleles in long reads at those same het sites
mkdir -p hetsites
for v in snps_SR/*.vcf.gz; do c=$(basename $v .vcf.gz)
  bcftools query -f '%CHROM\t%POS\n' $v | bgzip > hetsites/target.$c.pos.gz && tabix -s1 -b2 -e2 hetsites/target.$c.pos.gz
done
./genotype_snps.sh -b COLO320_LR.bam -f $REF -p ont -t hetsites -o snps_LR
```
```python
# 5. plot + quantify (notebook)
import sys; sys.path.append("scripts")
from baf import load_vcf_to_df, plot_baf, baf_summary
sr, lr = load_vcf_to_df("snps_SR"), load_vcf_to_df("snps_LR")
plot_baf({"short reads": sr, "long reads": lr}, genome="hg38", title="COLO320-DM (MYC ecDNA)")
baf_summary(sr, region="chr8:127000000-129000000")   # amplicon vs a neutral region
```
Allele signal = BAF skew off 0.5 in the amplicon. `baf_summary` `mean_abs_dev`: neutral
≈0.02–0.05, clear imbalance ≳0.10.

## Script reference

| Script | Does | Key options |
|---|---|---|
| `download_CoRAL_datasets.sh` | CoRAL data (PRJNA1110283, ONT+Illumina) from ENA | `--list`, `--all`, `--long`/`--short`, sample-name args |
| `download_AmpliconArchitect_datasets.sh` | AA data (default test SRR4009231) | `-r GRCh38` (ref data_repo), `-p PROJECT -l` |
| `align.sh` | FASTQ → sorted, indexed BAM (bwa / minimap2) + read group | `-p illumina\|ont\|pacbio -f REF -o OUT.bam` |
| `genotype_snps.sh` | bi-allelic SNPs at target positions (`bcftools mpileup\|call`) | `-p illumina\|ont\|pacbio-ccs` (ONT uses `-X ont`) |
| `scripts/baf.py` | load VCFs + genome-wide BAF plot (notebook) | `load_vcf_to_df`, `plot_baf`, `baf_summary` |

Run any script with `-h` for full help. `genotype_snps.sh` outputs per-chrom
`<chrom>.vcf.gz` with `AD` (per-allele depth) + `snp_counts.tsv`.

**`scripts/baf.py` functions:**
- `load_vcf_to_df(path, region=None, min_dp=0)` → `[chrom, pos, gt, ref_ad, alt_ad, dp, baf]` (path = file, glob, or dir of per-chrom VCFs). Pure pandas — **no bcftools needed**.
- `plot_baf(tracks, genome, min_dp, mirror, region, title, out)` → `(fig, axes)`; `tracks` values may be DataFrames or VCF paths; `mirror=True` folds to minor-allele fraction.
- `baf_summary(df, region, min_dp)` → `{n, mean_abs_dev, median_dp}`.

Why both reads: **SR gives the accurate BAF** (lower error/bias); **LR confirms it in the
reconstruction modality** and can phase across breakpoints.

## Notes
- `datasets/`, `snps*/`, and large binaries (`*.bam`, `*.vcf.gz`, `*.fastq.gz`) are git-ignored.
- Downloads are toolkit-free (ENA `wget`, resumable); `sra-tools` is only a fallback.
