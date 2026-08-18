# Build Adjacency Graph

## Input
- HATCHet3 bbc.ucn BED format.
    - CNP + props
    - segments
    - phase switch posteriors
- Novel adjacencies
- Adjacency paths

## Output
- r-GFA file
- per-segment attributes
- per-edge attributes
- paths

## GRIDSS2 File Format

Fields `read_gridss.py` consumes from `gridss.vcf.gz`. `INFO/*` is per record,
`FORMAT/*` is per record per sample. GRIDSS emits one record per extremity: an
adjacency is two records linked by `MATEID`, and an unmated record is an
extremity whose partner could not be placed.

| Field | Type | Description |
| --- | --- | --- |
| `#CHROM` | str | Reference contig of this extremity. |
| `POS` | int | 1-based position of this extremity. |
| `ID` | str | Record id; suffix `o` on the low-coordinate extremity, `h` on the high one, `b` when unmated. |
| `REF` | str | Reference base at `POS`. |
| `ALT` | str | VCF 4.2 bracket string; encodes both orientations and any untemplated insertion. |
| `QUAL` | float | Quality of the side-1 record after evidence reallocation; see `QUAL-1`/`QUAL-2` for both. |
| `FILTER` | str | `PASS`, or a `;`-joined list of GRIDSS filter tags. |
| `INFO/EVENT` | str | Id shared by the two records of one adjacency. |
| `INFO/MATEID` | str | `ID` of the partner record; absent when unmated. |
| `INFO/CIPOS` | int,int | Signed offsets giving the positional confidence interval around `POS`. |
| `INFO/HOMLEN` | int | Length of exact microhomology at the adjacency. |
| `INFO/HOMSEQ` | str | The microhomologous sequence. |
| `INFO/IHOMPOS` | int,int | Interval of inexact homology around the adjacency. |
| `INFO/IMPRECISE` | flag | The adjacency could not be resolved to base pairs. |
| `INFO/SELF` | flag | The adjacency is self-intersecting. |
| `INFO/CQ` | float | Adjacency quality before evidence reallocation. |
| `INFO/AS` | int | Assemblies supporting the adjacency from this extremity. |
| `INFO/RAS` | int | Assemblies supporting it from the partner extremity. |
| `INFO/MQ` | float | Mean MAPQ of reads supporting the adjacency. |
| `INFO/MQN` | float | Minimum MAPQ of those reads. |
| `INFO/SB` | float | Strand bias of supporting reads, 0 to 1. |
| `FORMAT/VF` | int | Distinct fragments supporting the adjacency, deduplicated across all evidence classes. |
| `FORMAT/BVF` | int | Distinct fragments supporting this extremity alone, disjoint from `VF`. |
| `FORMAT/REF` | int | Reads whose alignment spans this extremity along the reference. |
| `FORMAT/REFPAIR` | int | Concordant non-overlapping read pairs spanning it through their unsequenced insert. |
| `FORMAT/SR` | int | Reads with a supplementary alignment across the adjacency. |
| `FORMAT/IC` | int | Reads with an `I`/`D` CIGAR operator across the adjacency, inside one alignment. |
| `FORMAT/RP` | int | Discordant read pairs straddling the adjacency. |
| `FORMAT/ASSR` | int | Reads recruited into an assembly supporting the adjacency. |
| `FORMAT/ASRP` | int | Read pairs recruited into an assembly supporting the adjacency. |
| `FORMAT/AF` | float | Allele fraction `VF / (VF + REF + REFPAIR)`, dropping `REFPAIR` for events shorter than `2*maxFragmentSize - minFragmentSize`. |
| `FORMAT/BQ` | float | Quality of evidence supporting this extremity alone. |

> [!IMPORTANT]
> `SR` and `IC` are the same observation split by how the aligner represented it:
> an adjacency short enough to fit inside one read becomes a `D` operator, a
> longer one a supplementary alignment. In the COLO320 PASS set, adjacencies
> spanning < 50 bp have `IC > 0` in 99.8% of cases and `SR > 0` in 0.8%, while
> every adjacency spanning >= 50 bp has `IC = 0`. Reading only `SR` discards 92%
> of the direct evidence.

> [!WARNING]
> `VF`/`BVF` count fragments, `REF`/`SR`/`IC`/`ASSR` count reads, and
> `REFPAIR`/`RP`/`ASRP` count pairs, so these fields cannot be summed or compared
> directly. The classes also overlap heavily: `ASSR > VF` in 99.5% of rows and the
> sum of all classes is a median 3.4x `VF`. Use `VF` as the weight.

## AmpliconArchitect File Format

Fields [read_amplicon_architect.py](read_amplicon_architect.py) consumes from
`{sample}_amplicon{N}_graph.txt`. AA is a reconstruction, not a caller: it emits
one breakpoint graph per amplicon, and the reader unions every amplicon of a
sample into one edge list. The file carries its own column spec in two header
lines.

| Field | Type | Description |
| --- | --- | --- |
| edge type | str | `sequence`, `concordant`, `discordant` or `source`. |
| `StartPosition`, `EndPosition` | str | Vertices `chrom:pos<strand>`, `pos` 1-based, joined by `->`. |
| `PredictedCopyCount` | float | Copy number AA assigned to the edge. |
| `NumberOfReadPairs` | float | Read pairs supporting the edge. Fractional on low-copy source edges. |
| `HomologySizeIfAvailable` | int | Microhomology at the junction; negative is an insertion. `None` when not emitted. |
| `Homology/InsertionSequence` | str | That sequence. |

A `sequence` edge is a segment, written `start-` to `end+`, so `-` is the tail of
a segment and `+` its head -- the same convention as `ORIENT` here. AA's
concordant edge `chr6:256499+->chr6:256500-` is exactly the reference adjacency
`{(chr, x, +), (chr, x+1, -)}`, so strands are carried through unchanged and
`POS0 = pos - 1`.

Only `discordant` edges become adjacencies. The other two are consumed or
skipped:

> [!IMPORTANT]
> A `concordant` edge is the reference join at a segment boundary, so its
> `NumberOfReadPairs` is fragments spanning that locus intact -- it is `#REF` for
> both vertices it touches, and the only place AA states evidence *against* a
> junction. On `aa_hg38:COLO320DM` this resolves `#REF` for 120 of 121 breakends.
> A `source` edge carries copy-number flux into the amplicon from a partner that
> was never reconstructed; `include_source=True` emits those as rows whose `*-2`
> fields are NA, the AA analogue of an unmated record.

> [!WARNING]
> `#NOV` is AA's `NumberOfReadPairs` and counts read **pairs**; GRIDSS `#NOV` is
> `FORMAT/VF` and counts deduplicated **fragments**. Both are per-fragment in
> spirit, but they are not the same statistic and the resulting `VAF` values are
> not directly comparable across the two readers.

### CoRAL

CoRAL emits the same breakpoint graph with a shorter `BreakpointEdge` spec, so
the same reader serves it under `caller="coral"`:

```
AA     BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence
CoRAL  BreakpointEdge: StartPosition->EndPosition, PredictedCN, NumberOfLongReads
```

The two homology columns are absent, so `HOMLEN` is NA and every extremity is one
base wide, `END = POS0 + 1`. `#NOV` counts **long reads**, not read pairs, so its
`VAF` is not comparable to an AA or GRIDSS `VAF`. In this dataset CoRAL writes no
`source` edges, so `include_source` changes nothing.

CoRAL: Zhu et al., Genome Res 34(9):1344, 2024. doi:10.1101/gr.279131.124

Extremities keep AA's own vertex name as `EID`, so a breakend used by several
junctions is one node and its `#NOV` pools across them. A discordant edge whose
two vertices are identical is a **foldback**, the signature of a
breakage-fusion-bridge cycle; it is a genuine self-loop and survives refinement.

## Severus File Format

## Sniffles2 File Format

## Adjacency, Extremities and Paths

An edge list, a node list and a walk list, defined in [schema.py](schema.py). The
first two are built the same way for every caller by
[io_adjacency.py](io_adjacency.py); the third is schema only for now:

```python
adj, ext = read_adjacency(vcf, caller="gridss2", pass_only=True)  # caller-specific
adj, ext = refine_extremities(adj, ext, min_span=50)              # universal
write_adjacency(adj, ext, out_dir)
```

A `read_{sv_caller}` reader reports every adjacency that passes the caller's own
quality fields and nothing else; it never looks at geometry. Everything that
reshapes the graph happens afterwards, once, in `io_adjacency.py`, so two callers
cannot refine differently.

| `caller` | Reader | Takes |
| --- | --- | --- |
| `gridss2` | [read_gridss.py](read_gridss.py) | a GRIDSS2 VCF |
| `aa` | [read_amplicon_architect.py](read_amplicon_architect.py) | an AA sample directory of `*_graph.txt` |
| `coral` | [read_amplicon_architect.py](read_amplicon_architect.py) | a CoRAL sample directory of `*_graph.txt` |

The adjacency table says how extremities are used; the extremity table says where
they are and what was observed there. An extremity may take part in more than one
adjacency, so it carries no adjacency id: join `EID-1` / `EID-2` to `EID`.

`#REF` and `#NOV` are both counts of distinct sequencing **fragments** and are
disjoint, so `(#NOV, #NOV + #REF)` is the binomial an edge's copy number is
estimated from.

### Adjacency table

`{caller}.adjacency.{sample}.tsv`, one row per adjacency.

| Column | Type | Description |
| --- | --- | --- |
| `AID` | str | Adjacency id, unique within one reader's output. |
| `EID-1` | str | Extremity the adjacency leaves from. |
| `#CHR-1` | str | Reference contig of `EID-1`, repeated from the node. |
| `START-1` | int | 0-based inclusive start of the `EID-1` confidence interval. |
| `END-1` | int | 0-based exclusive end of that interval. |
| `ORIENT-1` | str | `-` if it attaches to the tail of the segment at `EID-1`, `+` if to the head. |
| `EID-2` | str | Extremity the adjacency arrives at. |
| `#CHR-2` | str | Reference contig of `EID-2`, repeated from the node. |
| `START-2` | int | 0-based inclusive start of the `EID-2` confidence interval. |
| `END-2` | int | 0-based exclusive end of that interval. |
| `ORIENT-2` | str | `-` if it attaches to the tail of the segment at `EID-2`, `+` if to the head. |
| `#NOV` | int | Distinct fragments supporting the adjacency. **The edge weight.** |

`(ORIENT-1, ORIENT-2)` is the edge type: `-` is a segment tail, `+` a head, so
`(-,+)` reads "tail of extremity 1 joins head of extremity 2" and a reference
adjacency is `{(chr, x, +), (chr, x+1, -)}`. Side 1 is the extremity that sorts
first by (contig order, position). `#NOV` is the edge weight; for GRIDSS it is
`min(VF-1, VF-2)`, and both sides stay on the wide frame as `#NOV-1` / `#NOV-2`.

> [!WARNING]
> `VF` is a per-record count, not a per-breakpoint one, and so is `QUAL`. Both are
> computed from the evidence the allocator assigned to that one breakend:
> `SequentialEvidenceAllocator` hands each read, read pair and assembly to the
> calls it overlaps, and `StructuralVariationCallBuilder` sets `VF`
> (`BREAKPOINT_VARIANT_FRAGMENTS`) to the number of distinct originating fragment
> ids among *that* record's supporting evidence. Nothing constrains the two
> records of one breakpoint to receive the same evidence set. On the 46,567 PASS
> breakpoints of `SRR9157088`, 17 disagree on `VF` and 20 on `QUAL`. All 17 are
> intra-chromosomal with `|SVLEN|` 30-55 bp, and in 16 of 17 the `VF` difference
> equals the `SR` (split read) difference exactly: at short range a read can be
> clipped consistently with one breakend while spanning the other intact, so it
> counts toward `VF` at one end and toward `REF` at the other.
>
> GRIDSS's own scripts never collapse the pair to one number. `gridss_somatic_filter`
> writes the tumour allele fraction of *both* sides into one field --
> `bpgr$af_str = paste(bpgr$af, partner(bpgr)$af, sep=",")`, then
> `info(full_vcf)$TAF = bpgr$af_str` -- and `libgridss.R:.gridss_af` computes
> `VF / (VF + REF + REFPAIR)` from the record's own counts. Where GRIDSS does
> reduce a group of `VF` values it uses `min` and `max` explicitly, never a mean
> (`min_supporting_fragment_count >= gridss.min_rescue_portion * max_supporting_fragment_count`,
> and that is across linked events, not across the two records of one breakpoint).
> So `min` is a choice this schema makes, not one GRIDSS prescribes: it is the
> conservative reading, and it matches how the quality filters already reduce the
> pair, since a breakpoint survives them only if both records do. Switch it in
> `_assemble` if you want `max` instead.
>
> Source: [`StructuralVariationCallBuilder.java`](https://github.com/PapenfussLab/gridss/blob/master/src/main/java/au/edu/wehi/idsv/StructuralVariationCallBuilder.java),
> [`SequentialEvidenceAllocator.java`](https://github.com/PapenfussLab/gridss/blob/master/src/main/java/au/edu/wehi/idsv/SequentialEvidenceAllocator.java),
> [`libgridss.R`](https://github.com/PapenfussLab/gridss/blob/master/scripts/libgridss.R),
> [`gridss_somatic_filter`](https://github.com/PapenfussLab/gridss/blob/master/scripts/gridss_somatic_filter);
> GRIDSS2: Cameron et al., Genome Biol 22:202 (2021), [doi:10.1186/s13059-021-02423-x](https://doi.org/10.1186/s13059-021-02423-x).

### Extremity table

`{caller}.extremity.{sample}.tsv`, one row per extremity.

| Column | Type | Description |
| --- | --- | --- |
| `EID` | str | Extremity id, unique within one reader's output; `\|`-joined member ids once merged. |
| `#CHR` | str | Reference contig. |
| `START` | int | 0-based inclusive start of the positional confidence interval. |
| `END` | int | 0-based exclusive end of that interval. |
| `POS0` | int | The caller's chosen position inside `[START, END)`, 0-based. |
| `#REF` | int | Distinct fragments spanning the locus intact, contradicting any adjacency here. |
| `#NOV` | int | Distinct fragments supporting the adjacencies at this locus. |
| `VAF` | float | `#NOV / (#NOV + #REF)`, NA when both are zero. |

`POS0` is `VCF POS - 1`, converting the caller's 1-based point estimate to the
0-based half-open convention used everywhere else here. `START`/`END` widen it by
`INFO/CIPOS`, so `START = POS0 + CIPOS[0]` and `END = POS0 + 1 + CIPOS[1]`, and
`START <= POS0 < END` always holds. An extremity resolved to base pairs has
`START = POS0` and `END = POS0 + 1`.

The interval is breakpoint homology, not measurement error: with `k` homologous
bases the adjacency can be placed at any of `k + 1` positions and every read
aligns identically, which the GRIDSS wiki states as "when a breakpoint has
homology, the true position of the break cannot be determined".
`END - START == HOMLEN + 1` in 99.9% of COLO320 PASS extremities, and 65% have a
window wider than one base. `POS0` is the caller's pick within that window, not a
better estimate than any other position in it, so it should not be treated as
exact when the window is wide.

The adjacency table repeats `#CHR`/`START`/`END` for both sides so the edge list
can be read without a join; `EID-1`/`EID-2` remain the authoritative link.

`VAF` is per extremity, not per adjacency, because `#REF` is local: the two
extremities of one adjacency almost always share `#NOV` but generally differ in
`#REF` (median
`|VAF-1 - VAF-2|` is 0.103 on COLO320, max 0.640). Where a single number per
adjacency is wanted, the GRIDSS wiki advises taking the side with the lower
`REF`/`REFPAIR`, since homology makes aligners split reads between the two
placements and inflate `#REF` on one side.

> [!NOTE]
> Quality filtering is adjacency-level and happens at read time, via `pass_only`
> and `min_as` / `min_ras`; extremities then follow, since the node list is derived from the
> surviving edges. `read_gridss` returns a wider frame carrying `QUAL`, `QUAL-1`,
> `QUAL-2`, `FILTER`, `IS_PASS`, `IS_INTRA`, `SVLEN`, `HOMLEN`, `INSSEQ`, the
> per-class evidence counts and mapping qualities, while `write_adjacency` writes
> only the two tables above, so keep the frame if you want to re-filter or inspect
> the evidence breakdown.

**GRIDSS has already done the quality filtering, so `pass_only` is the only
quality switch a reader needs.** `FILTER` is populated at call time from the
packaged
[`gridss.properties`](https://github.com/PapenfussLab/gridss/blob/master/src/main/resources/gridss.properties)
thresholds -- `variantcalling.minScore = 50.0` sets `INSUFFICIENT_SUPPORT`,
`variantcalling.minReads = 2` sets `SINGLE_SUPPORT`, and
`variantcalling.breakpointLowQuality = 500.0` /
`variantcalling.breakendLowQuality = 1500.0` set `LOW_QUAL`
(`VariantCallingConfiguration.java:185-194`, applied inside
`StructuralVariationCallBuilder.make()`). By default
(`variantcalling.writeFiltered = false`) the failing records are then not written
at all (`AllocateEvidence.java:123-125`). `prepare_adjacency_02/run_gridss2.sh`
overrides that with `variantcalling.writeFiltered = true`, which is the only
reason the rejects are in the file, and why `SRR9157088` is 2.6 GB for 95,611
calls.

So `pass_only=True` is not a second filter: it recovers GRIDSS's own default call
set, the equivalent of the `bcftools view -f PASS` that `run_gridss2.sh` names in
its own header. It is also the memory lever. `PASS` already implies a stricter
QUAL cut than any threshold one would think to add: minimum QUAL among PASS
breakpoints is 500.04 (`SRR28996238`) and 512.59 (`SRR14763257`), among PASS
single breakends 1506.59 and 1714.89 -- exactly the 500 / 1500 gates above.

There is deliberately **no `min_qual`**. A numeric quality threshold is neither
interpretable nor portable:

- GRIDSS's own manual says the scale is uncalibrated -- *"As GRIDSS does not yet
  perform multiple test correction or score recalibration, QUAL scores are vastly
  overestimated for all variants."* Values here run to 345,345.
- No two callers in this framework mean the same thing by it. AA / CoRAL
  `*_graph.txt` has no quality column at all
  (`SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped`).
  Severus writes the median MAPQ of the two breakpoints
  (`vcf_qual = np.median(qual_list)`, emitted as `MAPQ=`). Sniffles2 clamps to
  `[0, 60]` (`call.qual = max(0, min(60, call.qual))`). A shared `min_qual` on
  `read_adjacency` would mean four different things.
- The only numeric thresholds GRIDSS publishes, `gridss.min_qual = 350` and
  `gridss.single_breakend_multiplier = 1000/350` in
  [`scripts/gridss.config.R`](https://github.com/PapenfussLab/gridss/blob/master/scripts/gridss.config.R),
  configure `gridss_somatic_filter`, a tumour/normal step that `run_gridss2.sh`
  (tumour-only) does not run -- and they are *looser* than the 500 / 1500 already
  applied, so on a PASS set they are a no-op.

`FILTER` is the one quality concept every caller can express, and it is the
caller's own verdict rather than a number this repo picked. `QUAL`, `QUAL-1` and
`QUAL-2` stay on the wide frame, so a stricter cut is one line downstream.

#### `min_as` / `min_ras`

The one numeric requirement the reader does apply is the assembly one from the
[GRIDSS quality-score section](https://github.com/PapenfussLab/gridss#quality-score):
*"variants that have QUAL >= 1000 and have assemblies from both sides of the
breakpoint (AS > 0 & RAS > 0) are considered of high quality"*. `min_as=1`,
`min_ras=1` require `INFO/AS >= 1` and `INFO/RAS >= 1` on **both** records, since
GRIDSS's own per-record verdict plus its orphan-drop is what makes a rule
adjacency-level.

Two things about it are worth stating, because both are measured, not assumed.

**It is already implied by `PASS`.** `VariantCallingConfiguration.applyConfidenceFilter`
sets the filter from exactly these two counts:

```java
if (v.getBreakpointEvidenceCountLocalAssembly() == 0 && v.getBreakpointEvidenceCountRemoteAssembly() == 0) {
    filters.add(VcfFilter.NO_ASSEMBLY.filter());
} else if (v.getBreakpointEvidenceCountLocalAssembly() == 0 || v.getBreakpointEvidenceCountRemoteAssembly() == 0) {
    filters.add(VcfFilter.SINGLE_ASSEMBLY.filter());
}
```

so `AS == 0 || RAS == 0` always carries `NO_ASSEMBLY` or `SINGLE_ASSEMBLY` and is
never `PASS`. Checked over both COLO320 VCFs: 0 records violate it, and every PASS
breakpoint has `AS >= 1 & RAS >= 1` (4,658/4,658 and 93,195/93,195). With
`pass_only=True` the parameters are a no-op; they bite only when reading the
filtered records too, where they recover the assembly requirement without the rest
of `PASS`.

**Single breakends are exempt.** `AS`/`RAS` count *breakpoint* assemblies, so they
are 0 on every single breakend -- all 2,416 PASS ones in `SRR9157088` -- which a
naive test would delete. Their assembly evidence is `BA` / `BASRP` / `BASSR`
instead, and GRIDSS gates them with its own `NO_ASSEMBLY` rule on
`getBreakendEvidenceCountAssembly()`.

> [!IMPORTANT]
> `pass_only` is also the memory lever. A GRIDSS VCF of a deep WGS run is tens of
> millions of records -- 32.7M for `SRR9157088`, of which 95,611 (0.29%) are
> `PASS` and the rest are calls GRIDSS itself rejected -- so `read_gridss` applies
> it to the raw record line before the parser sees it, and parses what survives in
> batches of `chunksize` records (default 250,000). This is exact because an
> adjacency needs both its records: dropping one leaves its mate with an
> unresolved `MATEID`, which drops the adjacency too, exactly as
> `gridss_somatic_filter` does with
> `vcf[is.na(info(vcf)$MATEID) | info(vcf)$MATEID %in% names(vcf)]` after each of
> its filtering steps. Peak memory is then set by the surviving adjacencies, not
> by the file -- `pass_only=True` on that 2.6 GB VCF reads 46,567 adjacencies in
> 50 s at 0.7 GB. Reading it unfiltered still needs tens of gigabytes, because
> every record becomes a row.

### Path table

`{caller}.path.{sample}.tsv`, one row per read-supported walk. Defined in
[schema.py](schema.py); **no reader emits it yet**.

| Column | Type | Description |
| --- | --- | --- |
| `PID` | str | Path id, unique within one reader's output. |
| `PATH` | str | The walk, `EID@ORIENT` per step, steps joined by `,`. |
| `NSTEP` | int | Number of steps in `PATH`. |
| `#NOV` | int | Distinct fragments traversing the **whole** path. |

A step is `(EID, ORIENT)`: a node of the extremity table and which side of it the
walk uses, the same alphabet `ORIENT-1` / `ORIENT-2` use. Steps alternate, so a
walk over `k` segments has `2k` steps: steps `(2i, 2i+1)` are the two extremities
of one traversed segment and steps `(2i+1, 2i+2)` are one row of the adjacency
table. `ORIENT` belongs to the step and not to the node, so the same `EID` may
appear twice in one path with different `ORIENT` -- that is a foldback traversal,
not an error. `schema.format_path` / `schema.parse_path` are the encoding.

> [!IMPORTANT]
> This is what a long read adds over an edge list. An adjacency says two loci are
> joined; a path says several joins were seen on **one molecule**, which is the
> only direct evidence that they lie on the same allele. `#NOV` on a path is
> therefore at most the smallest `#NOV` of the adjacencies it uses.

> [!WARNING]
> A path is a read observation, not a reconstruction. CoRAL's `path_constraint`
> lines are the same statistic written over *edge* ids (`e3+:1,c2-:1,...`) rather
> than vertex ids; its `*_cycles.txt` decomposition is a downstream inference and
> is not this table.

### Refinement

`refine_extremities(adj, ext, min_span=50)` is the one step that changes the
graph, and it is caller-independent.

A caller reports one extremity per record, so a breakend seen through two events
looks like two loci a few bases apart. Extremities are swept in genome order per
chromosome and merged while the next `POS0` lies within `min_span` of the running
mean of the cluster so far. The merged node takes the union of its members'
confidence intervals, `START = min(START)` and `END = max(END)`, the mean of their
`POS0`, and an `EID` that is the member ids joined by `|`, so the caller's records
stay recoverable. Sweeping per chromosome rather than per arm is the same
partition: a centromere is megabases wide, so no `min_span` window spans one.

Evidence is then re-pooled per node from the surviving edges: `#REF` is the
**largest** reference support seen at the locus, never the sum, because the same
reference fragments span every extremity in a 50 bp window, while `#NOV` is
**summed over distinct `AID`**, because separate adjacencies are supported by
separate fragments but the two sides of one adjacency report the same ones.

An adjacency whose two extremities land in the same node has become a self-loop.
It adds no connectivity and is dropped, which `drop_self_loops=False` disables.
`min_span=0` returns both tables untouched.

> [!IMPORTANT]
> Self-loops are how indel-scale calls leave the graph. A short-read caller run at
> `variantcalling.minSize=10` reports indels alongside rearrangements; below the
> read length an event fits inside one alignment and appears only as a CIGAR
> `I`/`D` operator, which GRIDSS also counts toward `REF` because it does not walk
> the CIGAR -- so both sides of the binomial are contaminated. On COLO320
> (76 bp reads) split-read support is present for 1.1% of calls spanning under
> 50 bp but 100% of calls spanning 200 bp or more. At `min_span=50` the PASS set
> goes from 2329 adjacencies on 4658 extremities to 73 adjacencies on 146
> extremities: 4658 extremities collapse into 2401 nodes (largest cluster 4) and
> 2256 adjacencies become self-loops. Inter-chromosomal adjacencies can never
> collapse this way.

> [!WARNING]
> Merging is by position only, because `ORIENT` is a property of the edge, not the
> node: a merged node can carry `+` and `-` edges at once. Two breakends 10 bp
> apart with opposite orientations therefore become one node, which is the
> intended reading -- they are one locus, used two ways.

> [!WARNING]
> `VAF` matches GRIDSS `FORMAT/AF` exactly only for adjacencies spanning at least
> `2*maxFragmentSize - minFragmentSize` (746 bp here) and for inter-chromosomal
> ones. Below that GRIDSS omits `REFPAIR` from its own denominator, because read
> pairs from a small event still fall inside the normal fragment-size
> distribution; the schema keeps one uniform denominator instead. On COLO320 this
> changes 3 of 132 extremities, by at most 0.048.
