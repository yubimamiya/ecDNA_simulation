# TODO

Open work items for the allele-specific amplicon project. One section per item, newest first.

## scAmp results for the COLO320 single-cell runs

**Status:** blocked on upstream publication. Recorded 2026-08-17.

The 32 GSE160148 single-cell runs are **not** in
[data/COLO320/evaluation/](data/COLO320/evaluation/). They were removed from that
tree on 2026-08-17: no AA or CoRAL reconstruction consumes them, so they carried nothing but
symlinks to the cell-line consensus, and the scAmp results that would give them real per-cell
events are unpublished. `evaluation/` now holds only the four WGS samples. The
accessions are parked below so the resolution work is not lost.

### Accessions, parked

10x Genomics single-cell multiome, Illumina NovaSeq 6000, 8 replicates per cell line.
[GSE160148](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160148), a subseries of
[GSE159986](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159986); BioProject
[PRJNA672109](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA672109). Hung et al., Nature
600:731-736, 2021, doi:[10.1038/s41586-021-04116-8](https://doi.org/10.1038/s41586-021-04116-8).

| Cell line | Replicate | scRNA (gex) run | scATAC run |
|---|---|---|---|
| COLO320-DM | rep1 | SRR12900652 | SRR12900653 |
| COLO320-DM | rep2 | SRR12900654 | SRR12900655 |
| COLO320-DM | rep3 | SRR12900656 | SRR12900657 |
| COLO320-DM | rep4 | SRR12900658 | SRR12900659 |
| COLO320-DM | rep5 | SRR12900660 | SRR12900661 |
| COLO320-DM | rep6 | SRR12900662 | SRR12900663 |
| COLO320-DM | rep7 | SRR12900664 | SRR12900665 |
| COLO320-DM | rep8 | SRR12900666 | SRR12900667 |
| COLO320-HSR | rep1 | SRR12900668 | SRR12900669 |
| COLO320-HSR | rep2 | SRR12900670 | SRR12900671 |
| COLO320-HSR | rep3 | SRR12900672 | SRR12900673 |
| COLO320-HSR | rep4 | SRR12900674 | SRR12900675 |
| COLO320-HSR | rep5 | SRR12900676 | SRR12900677 |
| COLO320-HSR | rep6 | SRR12900678 | SRR12900679 |
| COLO320-HSR | rep7 | SRR12900680 | SRR12900681 |
| COLO320-HSR | rep8 | SRR12900682 | SRR12900683 |

GEO sample accessions run GSM4861350 to GSM4861381 in the same order (gex, atac, gex, atac,
...); SRA experiments run SRX9365689 to SRX9365720. Resolved from the GSE160148 series matrix
and the ENA `read_run` report for PRJNA672109.

### What was checked

- No published scAmp result files exist.
  - The preprint's data-availability statement says new sequencing and imaging data "will be
    deposited and made available upon publication". Only the code is public.
  - Jones MG, Weiser NE, Hung KL, et al. *scAmp analyzes focal gene amplifications at
    single-cell resolution.* bioRxiv 2026.02.14.705928.
    doi:[10.64898/2026.02.14.705928](https://doi.org/10.64898/2026.02.14.705928),
    PMID [41726899](https://pubmed.ncbi.nlm.nih.gov/41726899/),
    PMCID [PMC12919090](https://pmc.ncbi.nlm.nih.gov/articles/PMC12919090/).
  - Code: [github.com/mattjones315/scamp](https://github.com/mattjones315/scamp), vendored at
    [../third_party/scAmp/](../third_party/scAmp/) at commit `96dba41`.
- The paper's cell-line scATAC input is
  [GSE159986](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159986), whose subseries
  [GSE160148](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160148) is already wired
  into `evaluation/`: 8 COLO320-DM and 8 COLO320-HSR scATAC runs, SRR12900653 through
  SRR12900683 (odd accessions).
- The only scAmp COLO320 artifact on disk is a demo subset,
  [../third_party/scAmp/data/colo320dm_cna_subset.tsv](../third_party/scAmp/data/colo320dm_cna_subset.tsv).
  - 30,736 cells x **48 genes**, spanning chr2 and the chr8 MYC / PVT1 window. Not genome-wide.
    The notebook comment calling it "top 1000 genes" is wrong.
  - Cells are labelled `COLO320DM_5K_rep1` .. `rep8`, 2,811 to 4,536 cells each.
  - COLO320-DM only. Nothing for COLO320-HSR.
- `scamp predict` returns a **per-gene** ecDNA call (copy-number mean, variance, probability
  across cells), not a per-cell classification. Per-cell ecDNA annotation comes from
  `scamp visualize`, which additionally needs the expression matrix.
- scAmp is not runnable in `base` as of this date: `torch` and `scanpy` are both missing, and
  the ATAC-CNV module also needs R with `SummarizedExperiment` and `dplyr`.

### What to do when results are published

1. Fetch the deposited scAmp outputs and record their accession, checksum and retrieval date
   the same way [data/COLO320/README.md](data/COLO320/README.md) does.
2. Decide where they belong. They are a tool's output, not a validated event, so they should
   not go under `evaluation/` unless the deposit is itself the paper's reference result.
   Default: a sibling tree such as `data/COLO320/scamp/`.
3. If per-run tables are wanted, resolve the `COLO320DM_5K_repN` to SRR mapping properly, by
   cell barcode overlap against the GSE160148 per-sample barcode lists. Do not assume the
   replicate index carries over.
4. Genome-wide per-cell CN, if it is not in the deposit, requires `scamp atac-cnv` on 10x
   CellRanger-ATAC fragments, which means downloading the 16 scATAC runs (order 180 GB of
   FASTQ) and a CellRanger-ATAC run per replicate.

5. Only then re-add single-cell directories to `evaluation/`, and only if they carry real
   per-run content. Symlink-only directories were what made them worth removing.

> [!NOTE]
> scATAC is the one single-cell assay whose bin-level fragment counts track DNA copy number, so
> it is the only place a single-cell caller can be scored against
> `consensus/COLO320-<DM|HSR>/ecdna_regions.consensus.bed`. scRNA can only be scored against
> `consensus/COLO320-<DM|HSR>/ecdna_genes.consensus.tsv`. See
> [data/COLO320/evaluation/README.md](data/COLO320/evaluation/README.md).
