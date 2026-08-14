# ecDNA simulation

High-level recipe for generating ground-truth segment-level copy numbers and adjacencies
(i.e. an AA-format breakpoint graph), as done by AmpliconArchitect and CoRAL.

## Key idea

Neither tool simulates segments and adjacencies directly. Both simulate a **structure** -
an ordered, oriented walk over reference segments, closed into a cycle - and then *derive*
the segment table and the adjacency list from that walk:

- segment copy number = multiplicity of that segment in the walk
- adjacency = each consecutive pair in the walk; concordant if the two endpoints are
  reference-adjacent, discordant otherwise; its copy number = how many times it occurs

## Steps (ecSimulator, the simulator used by the CoRAL paper)

1. **Sample intervals.** Partition `target_size` into `num_intervals` sizes, then draw
   non-overlapping reference intervals uniformly at random, rejecting centromeric,
   low-mappability, and N-containing regions. Origin mode sets the interval count:
   `episome` = 1, `chromothripsis` = 10 sorted intervals on one chromosome,
   `two-foldback` = 1 interval later mirrored as its own reverse complement.
2. **Place breakpoints.** Split those intervals at uniformly random positions
   (`num_breakpoints` cuts, each >= `min_segment_size` from a segment end). The resulting
   ordered pieces are the reference segments, `seg_id` 1..k.
3. **Circularize and rearrange iteratively.** Repeat ~`num_breakpoints/2` times: pick a
   random contiguous run of segments (uniform start, Poisson length with mean
   ~log2(n_segments)), then apply deletion / duplication / inversion / translocation /
   foldback with the configured probabilities. Size guards keep the structure within
   roughly +/-20-30% of `target_size`. Output is the final oriented walk plus every
   intermediate walk.
4. **Derive segment copy numbers.** Count occurrences of each `seg_id` in the final walk.
   ecSimulator writes `PredictedCopyCount = 2 * occurrences` (diploid background) and
   stores the raw occurrence count in the `AverageCoverage` column.
5. **Derive adjacencies.** Zip consecutive segments around the cycle. Take the right end
   of `a` and the left end of `b` under their orientations, canonicalize the endpoint pair
   order, and count multiplicities. Label `concordant` when the two positions are on the
   same chromosome one base apart, `discordant` otherwise.
6. **Write ground truth.** AA-format `_graph.txt` (SequenceEdge + BreakpointEdge blocks),
   `_cycles.txt` (segment order and orientation), and the amplicon FASTA. Intermediate
   structures are written to `intermediate_structures/`.
7. **Optional - simulate reads.** NanoSim (`run_nanosim.py`) or Mason2 (`run_mason.py`)
   from the amplicon FASTA at a chosen coverage, then concatenate with reads from a
   simulated diploid background genome.

## AA format produced at step 6

```
SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped
sequence    chr1:1000-    chr1:5000+    8.0    4    4001    0
BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, ...
discordant  chr1:5000+->chr1:1000-    2.0    2    None    None
```

Segment starts carry `-`, segment ends carry `+`. CoRAL scores a reconstruction against
this file with a 100 bp endpoint tolerance.

## What the two papers did

**AmpliconArchitect** (Deshpande et al., Nat Commun 2019, Methods 4 "Simulation
algorithm"): AAsim integrated HPV16 at a random genomic location (serving as a de facto
seed interval), circularized a surrounding interval, applied iterative rearrangements with
preset probabilities, recorded the final segment order as truth, assigned one copy count to
the whole ecDNA from a parameter, and generated 100 bp paired-end reads with ART.
960 amplicons over interval size {40 kb, 160 kb, 640 kb, 2.4 Mb} x CN {4, 16, 32} x
rearrangements {0, 4, 8, 16, 32} x dup probability {0, 0.25, 0.5, 0.75} x coverage
{1, 4, 16, 32}.

**CoRAL** (Zhu et al., Genome Res 2024, "Simulation benchmarks" + Supplemental Methods S5):
75 distinct cyclic structures with 1-20 breakpoints across three origins (episomal,
chromothripsis, two-foldback), plus internal insertions/deletions/duplications/inversions.
Each of 50 test datasets drew 1-5 of those structures, simulated reads with NanoSim
(long) or Mason (short) at 50x / 100x / 250x (approx. CN 7 / 15 / 37), and merged them with
one of five simulated diploid genomes at ~13x. Simulations were run with ecSimulator.

> [!NOTE]
> Steps 1-6 need no read simulator. If you only want ground-truth segments and
> adjacencies, stop at step 6; step 7 is what makes the runs expensive.

> [!IMPORTANT]
> Neither simulator is allele-aware. ecSimulator emits total copy number only
> (`2 * occurrences`, hardcoding a diploid non-amplified background) and never assigns
> segments to haplotypes, so there is no ground-truth BAF or allele-specific CN to score
> against. Adding a haplotype label per segment is the gap to fill for allele-specific work.

## Code

- ecSimulator: `third_party/ecSimulator/src/` - `ecSimulator.py` (driver),
  `ecSim_sv_gen.py` (`select_interval_regions`, `assign_bps`, `conduct_EC_SV`),
  `ecSim_IO.py` (`write_bpg_file`, `write_cycles_file`)
- AAsim (legacy, Python 2): `third_party/AmpliconArchitect/src/AAsim/`
- CoRAL scoring against the truth graph: `third_party/CoRAL/coral/scoring/score_simulation.py`

## References

- Deshpande V, et al. Exploring the landscape of focal amplifications in cancer using
  AmpliconArchitect. Nat Commun 10:392 (2019). doi:10.1038/s41467-018-08200-y
- Zhu K, et al. CoRAL accurately resolves extrachromosomal DNA genome structures with
  long-read sequencing. Genome Res 34(9):1344 (2024). doi:10.1101/gr.279131.124
- ecSimulator: https://github.com/AmpliconSuite/ecSimulator
- NanoSim: Yang C, et al. Bioinformatics 33:1114 (2017). doi:10.1093/bioinformatics/btw753
- Mason: Holtgrewe M. TR-B-10-06, FU Berlin (2010).
