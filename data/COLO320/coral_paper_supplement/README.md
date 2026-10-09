# CoRAL paper supplement

Supplementary material of the CoRAL paper, kept because it is the only published
record of what the paper did with the short-read runs whose reconstructions are
absent from [../coral/](../coral/).

Placed beside `coral/` rather than inside it so the AmpliconRepository mirrors
that `scripts/build_validated_events.py` reads stay untouched.

## Provenance

- Paper: Zhu et al., "CoRAL accurately resolves extrachromosomal DNA genome
  structures with long-read sequencing", Genome Res 34(9):1344-1354, 2024.
  doi:[10.1101/gr.279131.124](https://doi.org/10.1101/gr.279131.124)
- Open access: [PMC11529860](https://pmc.ncbi.nlm.nih.gov/articles/PMC11529860/), licence **CC BY 4.0**
  (per the PMC OA service record for this article)
- Retrieved 2026-08-17 from the Europe PMC supplementary-files endpoint,
  `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11529860/supplementaryFiles`
- `Supplemental_Table_S3.xlsx` sha256
  `eb34c359a84952ef5176c6ff918421491046c638d2023a47ab0b295bcb0999eb`

Article figure images from the same archive were not kept.

## Contents

| File | What it holds |
|---|---|
| `Supplemental_Table_S1.xlsx` | 75 simulated cyclic (ecDNA) structures. Simulation only. |
| `Supplemental_Table_S2.xlsx` | 50 simulated test datasets benchmarking CoRAL vs AmpliconArchitect vs Decoil. Simulation only. |
| `Supplemental_Table_S3.xlsx` | **Cell line WGS summary**: the 10 real cell lines, with paired-end short-read depth, read length, long-read depth and N50. |
| `Supplemental_Table_S4.xlsx` | The heaviest cycle CoRAL returned in each of the 10 cell lines, as segment lists with an estimated CN. CoRAL output only. |
| `Supplemental_Methods.pdf` | Methods, including S6 (other sequencing data used). |
| `Supplemental_Figures.pdf` | Supplemental figures, including S8 (CoRAL vs AA on the cell lines). |
| `Supplemental_Code.zip` | The CoRAL version used in the paper's analyses. |

## Why this matters for SRR28996238

Table S3 is the sample table of the real-data evaluation, and it reports a
**short-read depth for every one of the 10 cell lines**, including
`COLO320-DM (mono)` at 9.4x / 76 bp -- that is SRR28996238. So those reads are
part of the Figure 3 CoRAL-vs-AmpliconArchitect comparison, not an unused
deposit.

> [!IMPORTANT]
> No AmpliconArchitect reconstruction of those reads is published anywhere in
> this supplement. S1 and S2 are simulations, S4 is CoRAL output only, and the AA
> comparison survives only as summary statistics in Figure 3 and Supplemental
> Figure S8. There is no Zenodo, figshare or Dryad deposit for this paper: its
> Data Access section names only BioProject `PRJNA1110283`, its code is this
> `Supplemental_Code.zip` plus <https://github.com/AmpliconSuite/CoRAL>, and a
> Zenodo API search returns no record for CoRAL.

## Note on the heaviest cycle

S4 gives the paper's heaviest cycle for `COLO320-DM (mono)` as 13 segments, all
at CN 57.92, over chr8 (11 segments), chr13 and chr16. The CoRAL 2.2.0 rerun in
[../coral/COLO320DM_mono/](../coral/COLO320DM_mono/) instead reports its top
ecDNA cycle at CN 48.24 with 225 segments. Same sample, different runs: the
AmpliconRepository results were not produced by the paper's own analysis.
