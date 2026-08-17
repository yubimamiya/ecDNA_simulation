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
| `QUAL` | float | Adjacency quality after evidence reallocation. |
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

## Severus File Format

## Sniffles2 File Format

## Adjacency and Extremities

Two tables, an edge list and a node list, produced identically by every
`read_{sv_caller}` and defined in [schema.py](schema.py).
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
first by (contig order, position). `#NOV` is a property of the adjacency, so a
caller reporting it per extremity must give the same value on both; the reader
raises if they disagree.

### Extremity table

`{caller}.extremity.{sample}.tsv`, one row per extremity.

| Column | Type | Description |
| --- | --- | --- |
| `EID` | str | Extremity id, unique within one reader's output. |
| `#CHR` | str | Reference contig. |
| `START` | int | 0-based inclusive start of the positional confidence interval. |
| `END` | int | 0-based exclusive end of that interval. |
| `POS0` | int | The caller's chosen position inside `[START, END)`, 0-based. |
| `#REF` | int | Distinct fragments spanning the locus intact, contradicting any adjacency here. |
| `#NOV` | int | Distinct fragments supporting the adjacency at this locus. |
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
extremities of one adjacency share `#NOV` but generally differ in `#REF` (median
`|VAF-1 - VAF-2|` is 0.103 on COLO320, max 0.640). Where a single number per
adjacency is wanted, the GRIDSS wiki advises taking the side with the lower
`REF`/`REFPAIR`, since homology makes aligners split reads between the two
placements and inflate `#REF` on one side.

> [!NOTE]
> Filtering is adjacency-level and happens at read time, via `pass_only`,
> `min_qual` and `min_span`; extremities then follow, since the node list is
> derived from the surviving edges. `read_gridss` returns a wider frame carrying
> `QUAL`, `FILTER`, `IS_PASS`, `IS_INTRA`, `SVLEN`, `HOMLEN`, `INSSEQ`, the
> per-class evidence counts, mapping qualities and per-side allele fractions,
> while `write_gridss` writes only the two tables above, so keep the frame if you
> want to re-filter or inspect the evidence breakdown.

> [!IMPORTANT]
> `min_span` defaults to 200 and drops intra-chromosomal adjacencies whose
> extremities lie closer than that, because a short-read caller run at
> `variantcalling.minSize=10` reports indels alongside rearrangements. Below the
> read length an event fits inside one alignment and appears only as a CIGAR
> `I`/`D` operator, which GRIDSS also counts toward `REF` because it does not walk
> the CIGAR -- so both sides of the binomial are contaminated. On COLO320
> (76 bp reads) split-read support is present for 1.1% of calls spanning under
> 50 bp but 100% of calls spanning 200 bp or more. The PASS set falls from 2329 to
> 66. Set it to 0 to keep everything; inter-chromosomal adjacencies are never
> dropped by it.

> [!WARNING]
> `VAF` matches GRIDSS `FORMAT/AF` exactly only for adjacencies spanning at least
> `2*maxFragmentSize - minFragmentSize` (746 bp here) and for inter-chromosomal
> ones. Below that GRIDSS omits `REFPAIR` from its own denominator, because read
> pairs from a small event still fall inside the normal fragment-size
> distribution; the schema keeps one uniform denominator instead. On COLO320 this
> changes 3 of 132 extremities, by at most 0.048.
