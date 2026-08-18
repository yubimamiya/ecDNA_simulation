#!/usr/bin/env python3
"""Build the COLO320 validated-event set from published AA / CoRAL reconstructions.

Reads the third-party AmpliconRepository results under ``data/COLO320/{coral,aa_hg38,aa_hg19}``
and emits, for every sequencing run of COLO320-DM and COLO320-HSR, a normalised set of
expected events: a genome-wide background copy-number profile, the reconstructed amplicons,
and for each ecDNA feature its segments, adjacencies, cyclic structures and gene content.
A run that no published reconstruction consumed inherits the cell-line consensus by symlink.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    python >= 3.10, pandas

Usage:
    python scripts/build_validated_events.py [-o OUTDIR] [-v]
            -o/--outdir   # output root, default data/COLO320/validated_events
            -v/--verbose  # per-file progress

Inputs
    data/COLO320/<arm>/<SAMPLE>/<SAMPLE>_CNV_CALLS.bed        genome-wide CNVkit calls, linear CN
    data/COLO320/<arm>/<SAMPLE>/<SAMPLE>_cnvkit_output.tar.gz raw .cns (log2 + read depth)
    data/COLO320/<arm>/<SAMPLE>/<SAMPLE>_reconstruction_results/*_graph.txt   segments + adjacencies
    data/COLO320/<arm>/<SAMPLE>/<SAMPLE>_reconstruction_results/*_cycles.txt  cycles + copy counts
    data/COLO320/<arm>/_project/*_result_table.tsv            per-feature classification
    data/COLO320/<arm>/_project/*_feature_basic_properties.tsv captured bp, median/max CN
    data/COLO320/<arm>/_project/*_gene_list.tsv               per-feature gene copy numbers
    data/COLO320/<arm>/_project/*classification_bed_files/    per-feature interval BEDs
    data/COLO320/<arm>/_project/*SV_summaries/                per-amplicon SV tables
    data/COLO320/<arm>/_project/*annotated_cycles_files/      cycle class + cyclic flag
Parameters
    JUNCTION_TOLERANCE_BP: breakend slop when matching adjacencies across arms, 100 bp
Outputs
    <OUTDIR>/consensus/COLO320-<FORM>/*                       cell-line union / support tables
    <OUTDIR>/<SAMPLE>/<modality>/<SRR>.md                     per-run provenance
    <OUTDIR>/<SAMPLE>/<modality>/<SRR>/*                      per-run event tables
Notes/References:
    CoRAL: Zhu et al., Genome Res 34(9):1344, 2024. doi:10.1101/gr.279131.124
    AA: Deshpande et al., Nat Commun 10:392, 2019. doi:10.1038/s41467-018-08200-y
    Reads: Wu et al., Nature 575:699, 2019 (doi:10.1038/s41586-019-1763-5);
           Hung et al., Nature 600:731, 2021 (doi:10.1038/s41586-021-04116-8);
           CoRAL BioProject PRJNA1110283.
    NB: no experimental ground truth exists for these cell lines; "validated" here means
    concordance across independent reconstructions plus the published cytogenetic form.
"""

from __future__ import annotations

import argparse
import gzip
import re
import shutil
import tarfile
from collections import defaultdict
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data" / "COLO320"
JUNCTION_TOLERANCE_BP = 100

# arm -> (directory, reference build, reconstruction tool)
ARMS = {
    "coral": (DATA / "coral", "GRCh38", "CoRAL 2.2.0"),
    "aa_hg38": (DATA / "aa_hg38", "GRCh38", "AA 1.3.r5"),
    "aa_hg19": (DATA / "aa_hg19", "hg19", "AA (version not recorded)"),
}

# (arm, sample) -> cell-line form
SAMPLE_FORM = {
    ("coral", "COLO320DM"): "DM",
    ("coral", "COLO320DM_mono"): "DM",
    ("coral", "COLO320DM_Hung2021"): "DM",
    ("coral", "COLO320HSR"): "HSR",
    ("aa_hg38", "COLO320DM"): "DM",
    ("aa_hg38", "COLO320HSR"): "HSR",
    ("aa_hg19", "COLO320DM_LC"): "DM",
}

# Biological sample -> cell-line form. One output directory per entry.
SAMPLES = {
    "COLO320DM": "DM",
    "COLO320DM_mono": "DM",
    "COLO320DM_Hung2021": "DM",
    "COLO320HSR": "HSR",
}

# Every COLO320 WGS run in the three source BioProjects, with the reconstruction it fed.
# primary  = arm/sample whose reconstruction consumed these reads, or None if no published
#            reconstruction did
# secondary= arm/sample that consumed these reads in a supporting role
RUNS = [
    # --- COLO320-DM -----------------------------------------------------------------
    dict(
        run="SRR8236746",
        sample="COLO320DM",
        form="DM",
        modality="illumina",
        strategy="WGS",
        platform="Illumina HiSeq",
        experiment="SRX5055021",
        biosample="SAMN10442472",
        bioproject="PRJNA506071",
        study="Wu et al., Nature 2019",
        depth="53.1x",
        read_len="2x151",
        primary=("aa_hg38", "COLO320DM"),
        secondary=[],
        related="SRR28996228",
        note="Short-read WGS of the polyclonal COLO320-DM line. AA ran directly on this BAM "
        "(`COLO320DM_Wu2019_GRCh38.cs.rmdup.bam`, per the run metadata). The CoRAL "
        "reconstruction of the same line does **not** use these reads, so it is not carried "
        "here; it belongs to the matched nanopore run SRR28996228.",
    ),
    dict(
        run="SRR28996238",
        sample="COLO320DM_mono",
        form="DM",
        modality="illumina",
        strategy="WGS",
        platform="Illumina NextSeq 550",
        experiment=None,
        biosample="SAMN41342322",
        bioproject="PRJNA1110283",
        study="Zhu et al., Genome Res 2024 (CoRAL)",
        depth="9.4x",
        read_len="2x76",
        primary=None,
        secondary=[],
        related="SRR28996237",
        note="Short-read arm of the monoclonal COLO320-DM subline. **No published reconstruction "
        "consumes these reads.** CoRAL ran long-read-only on SRR28996237, including its CNVkit "
        "copy-number profile, and no AmpliconArchitect run for this sample is present in the "
        "downloaded AmpliconRepository projects.",
    ),
    dict(
        run="SRR14763257",
        sample="COLO320DM_Hung2021",
        form="DM",
        modality="illumina",
        strategy="WGS",
        platform="Illumina",
        experiment=None,
        biosample="SAMN16519720",
        bioproject="PRJNA670737",
        study="Hung et al., Nature 2021",
        depth="0.33x",
        read_len="2x75",
        primary=("aa_hg19", "COLO320DM_LC"),
        secondary=[],
        related="SRR12880625",
        note="Ultra-low-coverage WGS. The hg19 AA reconstruction `COLO320DM_LC` was built from these "
        "reads; its CNVkit profile has a neutral-region depth of 0.27x, matching this run. "
        "Everything here is **hg19**. The hg38 CoRAL reconstruction of the same sample is "
        "long-read-only and belongs to SRR12880625.",
    ),
    dict(
        run="SRR28996228",
        sample="COLO320DM",
        form="DM",
        modality="ont",
        strategy="WGS",
        platform="ONT PromethION",
        experiment=None,
        biosample="SAMN41342326",
        bioproject="PRJNA1110283",
        study="Zhu et al., Genome Res 2024 (CoRAL)",
        depth="20.9x raw",
        read_len="N50 11,064 (reported)",
        primary=("coral", "COLO320DM"),
        secondary=[],
        related="SRR8236746",
        note="Long-read arm of the polyclonal COLO320-DM line, and the sole input to the CoRAL "
        "reconstruction including its CNVkit copy-number profile (neutral-region depth 8.70x). "
        "NB: the deposited run carries 64.8 Gbp (20.9x) whereas CoRAL Supplemental Table S3 "
        "reports 11.1x for this sample; the other three CoRAL COLO320 rows match their "
        "deposited runs to within 2%.",
    ),
    dict(
        run="SRR28996237",
        sample="COLO320DM_mono",
        form="DM",
        modality="ont",
        strategy="WGS",
        platform="ONT PromethION",
        experiment=None,
        biosample="SAMN41342322",
        bioproject="PRJNA1110283",
        study="Zhu et al., Genome Res 2024 (CoRAL)",
        depth="13.3x",
        read_len="N50 40,133",
        primary=("coral", "COLO320DM_mono"),
        secondary=[],
        related="SRR28996238",
        note="Long-read arm of the monoclonal COLO320-DM subline, and the sole input to the CoRAL "
        "reconstruction including its CNVkit copy-number profile (neutral-region depth 11.53x, "
        "against 9.4x for the matched short reads).",
    ),
    dict(
        run="SRR12880625",
        sample="COLO320DM_Hung2021",
        form="DM",
        modality="ont",
        strategy="WGS",
        platform="ONT",
        experiment=None,
        biosample="SAMN16519720",
        bioproject="PRJNA670737",
        study="Hung et al., Nature 2021",
        depth="0.59x",
        read_len="N50 20,450",
        primary=("coral", "COLO320DM_Hung2021"),
        secondary=[],
        related="SRR14763257",
        note="Shallow nanopore WGS, and the sole input to the CoRAL `COLO320DM_Hung2021` "
        "reconstruction including its CNVkit copy-number profile (neutral-region depth 0.50x).",
    ),
    # --- COLO320-HSR ----------------------------------------------------------------
    dict(
        run="SRR9157088",
        sample="COLO320HSR",
        form="HSR",
        modality="illumina",
        strategy="WGS",
        platform="Illumina",
        experiment=None,
        biosample="SAMN11877743",
        bioproject="PRJNA506071",
        study="Wu et al., Nature 2019",
        depth="59.2x",
        read_len="2x151",
        primary=("aa_hg38", "COLO320HSR"),
        secondary=[],
        related="SRR28996227",
        note="Short-read WGS of the HSR-form isogenic line; AA ran directly on this BAM "
        "(`COLO320HSR_Wu2019_GRCh38.cs.rmdup.bam`). AA reconstructs an ecDNA feature here, "
        "CoRAL on the matched long reads does not (see the consensus notes). "
        "NB: the upstream `COLO320HSR_sample_metadata.json` quotes the COLO320-DM accessions "
        "(SRX5055021 / SAMN10442472); the AA command line is the reliable field, and the HSR "
        "reads are SRR9157088 / SAMN11877743.",
    ),
    dict(
        run="SRR28996227",
        sample="COLO320HSR",
        form="HSR",
        modality="ont",
        strategy="WGS",
        platform="ONT PromethION",
        experiment=None,
        biosample="SAMN41342327",
        bioproject="PRJNA1110283",
        study="Zhu et al., Genome Res 2024 (CoRAL)",
        depth="11.2x",
        read_len="N50 12,326",
        primary=("coral", "COLO320HSR"),
        secondary=[],
        related="SRR9157088",
        note="Long-read arm of the HSR line, and the sole input to the CoRAL reconstruction "
        "including its CNVkit copy-number profile (neutral-region depth 9.43x, against 59.2x "
        "for the matched short reads). CoRAL classifies the MYC amplicon as FAN, not ecDNA.",
    ),
]

RUN_MODALITY = {r["run"]: r["modality"] for r in RUNS}

# Cell-line level facts that do not come from any reconstruction.
FORM_FACTS = {
    "DM": dict(
        cell_line="COLO 320DM (ATCC CCL-220)",
        cytogenetic_form="double minutes (extrachromosomal)",
        expected_class="ecDNA",
        citation="Wu et al., Nature 575:699-703, 2019 (doi:10.1038/s41586-019-1763-5); "
        "Turner et al., Nature 543:122-125, 2017 (doi:10.1038/nature21356)",
    ),
    "HSR": dict(
        cell_line="COLO 320HSR (ATCC CCL-220.1)",
        cytogenetic_form="homogeneously staining region (chromosomal)",
        expected_class="HSR / chromosomal amplification, not ecDNA",
        citation="Wu et al., Nature 575:699-703, 2019 (doi:10.1038/s41586-019-1763-5); "
        "Quinn et al., Cancer Res 39:4914, 1979 (PMID 498117)",
    ),
}

MODALITY_NOTE = {
    "illumina": "Short-read WGS. Both the background CN profile and the ecDNA junctions are directly "
    "recoverable; junction resolution is limited by 150 bp reads over the repetitive PVT1 region.",
    "ont": "Long-read WGS. Junctions and cycle structure are directly recoverable and are the basis of the "
    "CoRAL reconstruction; per-base CN is noisier than short reads.",
}


# --------------------------------------------------------------------------------------
# parsers
# --------------------------------------------------------------------------------------
def project_dir(arm: str) -> Path:
    return ARMS[arm][0] / "_project"


def project_file(arm: str, suffix: str) -> Path:
    hits = sorted(project_dir(arm).glob(f"*{suffix}"))
    if not hits:
        raise FileNotFoundError(f"{arm}: no _project file matching *{suffix}")
    return hits[0]


def sample_dir(arm: str, sample: str) -> Path:
    return ARMS[arm][0] / sample


def recon_dir(arm: str, sample: str) -> Path:
    return sample_dir(arm, sample) / f"{sample}_reconstruction_results"


def parse_graph(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split an AA/CoRAL ``*_graph.txt`` into sequence edges and breakpoint edges.

    Args:
        path: Path to the ``*_graph.txt`` file.

    Returns:
        ``(segments, adjacencies)``. ``segments`` has one row per sequence edge with
        ``chrom/start/end/cn/avg_coverage/size/n_reads/node_id``. ``adjacencies`` has one row
        per breakpoint edge with both breakends split into chrom/pos/strand plus ``edge_type``
        (source / concordant / discordant) and ``cn`` / ``read_support``.
    """
    seq, adj = [], []
    pos_re = re.compile(r"^(?P<chrom>[^:]+):(?P<pos>-?\d+)(?P<strand>[+-])?$")
    with path.open() as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            kind = f[0]
            if kind == "sequence":
                a, b = pos_re.match(f[1]), pos_re.match(f[2])
                seq.append(
                    dict(
                        chrom=a["chrom"],
                        start=int(a["pos"]) - 1,
                        end=int(b["pos"]),
                        cn=float(f[3]),
                        avg_coverage=float(f[4]),
                        size=int(f[5]),
                        n_reads=int(f[6]),
                        node_id=len(seq) + 1,
                    )
                )
            elif kind in ("source", "concordant", "discordant"):
                left, right = f[1].split("->")
                a, b = pos_re.match(left), pos_re.match(right)
                adj.append(
                    dict(
                        edge_type=kind,
                        chrom1=a["chrom"],
                        pos1=int(a["pos"]),
                        strand1=a["strand"] or ".",
                        chrom2=b["chrom"],
                        pos2=int(b["pos"]),
                        strand2=b["strand"] or ".",
                        cn=float(f[2]),
                        read_support=int(float(f[3]))
                        if len(f) > 3 and f[3] not in ("", "None")
                        else -1,
                    )
                )
    return pd.DataFrame(seq), pd.DataFrame(adj)


def parse_cycles(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parse a ``*_cycles.txt`` or ``*_annotated_cycles.txt`` file.

    Handles both entry prefixes: AA writes every structure as ``Cycle=``, CoRAL splits them
    into ``Cycle=`` (closed) and ``Path=`` (linear). AmpliconClassifier's annotated variant
    adds ``Length`` / ``IsCyclicPath`` / ``CycleClass`` but drops linear paths, and omits
    every structure for some features, so it is only ever used to enrich the raw file.

    Args:
        path: Path to the cycles file.

    Returns:
        ``(segments, structures)``. ``segments`` maps the integer segment id used inside the
        ``Segments=`` field to its interval. ``structures`` carries ``copy_count``, the
        estimated abundance of that structure.
    """
    segs, cycles = [], []
    with path.open() as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "Segment":
                segs.append(
                    dict(
                        segment_id=int(f[1]),
                        chrom=f[2],
                        start=int(f[3]) - 1,
                        end=int(f[4]),
                    )
                )
            elif line.startswith(("Cycle=", "Path=")):
                kind = "cycle" if line.startswith("Cycle=") else "path"
                kv = dict(
                    p.split("=", 1) for p in line.rstrip("\n").split(";") if "=" in p
                )
                seg_str = kv.get("Segments", "")
                cycles.append(
                    dict(
                        structure_type=kind,
                        cycle_id=int(kv["Cycle"] if kind == "cycle" else kv["Path"]),
                        copy_count=float(kv["Copy_count"]),
                        length_bp=int(kv["Length"]) if "Length" in kv else -1,
                        is_cyclic=kv.get(
                            "IsCyclicPath", "True" if kind == "cycle" else "False"
                        ),
                        cycle_class=kv.get("CycleClass", "NA"),
                        n_segments=len([s for s in seg_str.split(",") if s]),
                        n_path_constraints=len(
                            [
                                s
                                for s in kv.get("Path_constraints_satisfied", "").split(
                                    ","
                                )
                                if s
                            ]
                        ),
                        segments=seg_str,
                    )
                )
    return pd.DataFrame(segs), pd.DataFrame(cycles)


def load_cnv_profile(arm: str, sample: str) -> pd.DataFrame:
    """Genome-wide background copy-number profile, linear CN plus CNVkit log2 and read depth.

    Args:
        arm: One of ``coral`` / ``aa_hg38`` / ``aa_hg19``.
        sample: Sample name as used in the source directory.

    Returns:
        BED-ordered frame ``[chrom, start, end, cn, log2, depth, probes, method, arm, sample,
        source_file]``. ``log2`` / ``depth`` / ``probes`` are ``NaN`` when the arm ships no
        CNVkit tarball (the hg38 AA arm does not).
    """
    bed = sample_dir(arm, sample) / f"{sample}_CNV_CALLS.bed"
    df = pd.read_csv(
        bed, sep="\t", header=None, names=["chrom", "start", "end", "tag", "cn"]
    )
    df["method"] = "CNVkit"
    tar = sample_dir(arm, sample) / f"{sample}_cnvkit_output.tar.gz"
    cns = None
    if tar.exists():
        with tarfile.open(tar) as tf:
            member = next(
                (
                    m
                    for m in tf.getmembers()
                    if m.name.endswith(".cns.gz") and "bintest" not in m.name
                ),
                None,
            )
            if member is not None:
                with gzip.open(tf.extractfile(member), "rt") as fh:
                    cns = pd.read_csv(fh, sep="\t")
    if cns is not None:
        cns = cns.rename(columns={"chromosome": "chrom"})[
            ["chrom", "start", "end", "log2", "depth", "probes"]
        ]
        df = df.merge(cns, on=["chrom", "start", "end"], how="left")
    else:
        df[["log2", "depth", "probes"]] = pd.NA
    df["arm"], df["sample"] = arm, sample
    df["source_file"] = str(bed.relative_to(DATA))
    return df[
        [
            "chrom",
            "start",
            "end",
            "cn",
            "log2",
            "depth",
            "probes",
            "method",
            "arm",
            "sample",
            "source_file",
        ]
    ]


def load_features(arm: str) -> pd.DataFrame:
    """Per-feature classification table for one arm, restricted to COLO320 samples.

    Args:
        arm: One of ``coral`` / ``aa_hg38`` / ``aa_hg19``.

    Returns:
        One row per classified feature with the AmpliconClassifier columns joined to
        ``feature_basic_properties`` (captured bp, median/max CN).
    """
    rt = pd.read_csv(project_file(arm, "_result_table.tsv"), sep="\t")
    rt = rt[rt["Sample name"].str.startswith("COLO320")].copy()
    props = pd.read_csv(project_file(arm, "_feature_basic_properties.tsv"), sep="\t")
    rt = rt.merge(props, left_on="Feature ID", right_on="feature_ID", how="left")
    parts = rt["Feature ID"].str.extract(r"_amplicon(?P<n>\d+)_(?P<feature_short>.+)$")
    rt["amplicon"] = "amplicon" + parts["n"]
    rt["feature_short"] = parts["feature_short"]
    rt["arm"] = arm
    rt["ref_build"] = ARMS[arm][1]
    rt["tool"] = ARMS[arm][2]
    return rt


def feature_intervals(arm: str, feature_id: str) -> pd.DataFrame:
    """Interval BED that AmpliconClassifier carved out for one feature."""
    d = next(project_dir(arm).glob("*classification_bed_files"))
    path = d / f"{feature_id}_intervals.bed"
    if not path.exists():
        return pd.DataFrame(columns=["chrom", "start", "end"])
    return pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end"])


def sv_summary(arm: str, sample: str, amplicon: str) -> pd.DataFrame:
    """Per-amplicon SV table (sv_type, orientation, read support, owning features)."""
    d = next(project_dir(arm).glob("*SV_summaries"))
    path = d / f"{sample}_{amplicon}_SV_summary.tsv"
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t")


def annotated_cycles(arm: str, sample: str, amplicon: str) -> Path | None:
    d = next(project_dir(arm).glob("*annotated_cycles_files"), None)
    if d is None:
        return None
    path = d / f"{sample}_{amplicon}_annotated_cycles.txt"
    return path if path.exists() else None


def load_genes(arm: str) -> pd.DataFrame:
    g = pd.read_csv(project_file(arm, "_gene_list.tsv"), sep="\t")
    g = g[g["sample_name"].str.startswith("COLO320")].copy()
    g["gene_cn"] = pd.to_numeric(g["gene_cn"], errors="coerce")
    return g


# --------------------------------------------------------------------------------------
# per-feature assembly
# --------------------------------------------------------------------------------------
def _breakend_key(chrom1: str, pos1: int, chrom2: str, pos2: int) -> tuple:
    """Order-independent key for one adjacency, so graph edges match SV-summary rows."""
    return tuple(sorted([(chrom1, int(pos1)), (chrom2, int(pos2))]))


def overlaps(chrom: str, start: int, end: int, iv: pd.DataFrame) -> bool:
    if iv.empty:
        return False
    hit = iv[(iv["chrom"] == chrom) & (iv["start"] < end) & (iv["end"] > start)]
    return not hit.empty


def build_feature_tables(
    arm: str, sample: str, feat: pd.Series, genes: pd.DataFrame
) -> dict:
    """Assemble segments, adjacencies, structures and gene content for one classified feature.

    Args:
        arm: Source arm.
        sample: Sample name.
        feat: One row of :func:`load_features`.
        genes: Output of :func:`load_genes` for this arm.

    Returns:
        Dict of DataFrames keyed ``segments`` / ``adjacencies`` / ``structures`` / ``genes``.
    """
    amplicon = feat["amplicon"]
    feature_id = feat["Feature ID"]
    graph = recon_dir(arm, sample) / f"{sample}_{amplicon}_graph.txt"
    cyc = recon_dir(arm, sample) / f"{sample}_{amplicon}_cycles.txt"
    iv = feature_intervals(arm, feature_id)
    tag = dict(
        arm=arm,
        sample=sample,
        amplicon=amplicon,
        feature_id=feature_id,
        classification=feat["Classification"],
        ref_build=ARMS[arm][1],
    )

    seg, adj = parse_graph(graph)
    seg["in_feature"] = [
        overlaps(r.chrom, r.start, r.end, iv) for r in seg.itertuples()
    ]
    for k, v in tag.items():
        seg[k] = v

    svs = sv_summary(arm, sample, amplicon)
    if not svs.empty:
        svs = svs.rename(columns={"read_support": "sv_read_support"})
        svs["_bkey"] = [
            _breakend_key(r.chrom1, r.pos1, r.chrom2, r.pos2) for r in svs.itertuples()
        ]
        svs["_first"] = list(zip(svs["chrom1"], svs["pos1"]))
        cols = [
            "_bkey",
            "_first",
            "sv_type",
            "orientation",
            "homology_length",
            "features",
            "sv_read_support",
        ]
        adj["_bkey"] = [
            _breakend_key(r.chrom1, r.pos1, r.chrom2, r.pos2) for r in adj.itertuples()
        ]
        adj = adj.merge(svs[cols].drop_duplicates("_bkey"), on="_bkey", how="left")
        # NB: SV summaries do not store breakends in graph order; flip orientation when they differ
        flip = [
            isinstance(f, tuple) and f != (c, p)
            for f, c, p in zip(adj["_first"], adj["chrom1"], adj["pos1"])
        ]
        adj.loc[flip, "orientation"] = adj.loc[flip, "orientation"].str[::-1]
        adj = adj.drop(columns=["_bkey", "_first"])
    else:
        adj[
            ["sv_type", "orientation", "homology_length", "features", "sv_read_support"]
        ] = pd.NA
    adj["in_feature"] = [
        overlaps(r.chrom1, r.pos1 - 1, r.pos1, iv)
        or overlaps(r.chrom2, r.pos2 - 1, r.pos2, iv)
        for r in adj.itertuples()
    ]
    for k, v in tag.items():
        adj[k] = v

    cyc_segs, cycles = parse_cycles(cyc)
    ann = annotated_cycles(arm, sample, amplicon)
    if ann is not None and not cycles.empty:
        _, a = parse_cycles(ann)
        if not a.empty:
            a = a[
                ["structure_type", "cycle_id", "length_bp", "is_cyclic", "cycle_class"]
            ]
            cycles = cycles.drop(
                columns=["length_bp", "is_cyclic", "cycle_class"]
            ).merge(a, on=["structure_type", "cycle_id"], how="left")
            cycles["length_bp"] = cycles["length_bp"].fillna(-1).astype(int)
            cycles["is_cyclic"] = cycles["is_cyclic"].fillna(
                cycles["structure_type"].map({"cycle": "True", "path": "False"})
            )
            cycles["cycle_class"] = cycles["cycle_class"].fillna("NA")
    if not cycles.empty:
        seg_iv = cyc_segs.set_index("segment_id")
        frac, spans = [], []
        for s in cycles["segments"]:
            ids = [int(x[:-1]) for x in s.split(",") if x and x[:-1].isdigit()]
            ids = [i for i in ids if i in seg_iv.index]
            hit = sum(
                overlaps(
                    seg_iv.at[i, "chrom"],
                    seg_iv.at[i, "start"],
                    seg_iv.at[i, "end"],
                    iv,
                )
                for i in ids
            )
            frac.append(round(hit / len(ids), 4) if ids else 0.0)
            spans.append(
                sum(int(seg_iv.at[i, "end"] - seg_iv.at[i, "start"]) for i in ids)
            )
        cycles["frac_segments_in_feature"] = frac
        # NB: AC omits Length for some features; recompute it the same way, as the segment span sum
        cycles["length_bp"] = [
            span if n < 0 else n for n, span in zip(cycles["length_bp"], spans)
        ]
        cycles["source_file"] = str(cyc.relative_to(DATA))
        for k, v in tag.items():
            cycles[k] = v

    gl = genes[
        (genes["sample_name"] == sample)
        & (genes["amplicon_number"] == amplicon)
        & (genes["feature"] == feat["feature_short"])
    ].copy()
    if not gl.empty:
        for k, v in tag.items():
            gl[k] = v

    return dict(
        segments=seg,
        adjacencies=adj,
        structures=cycles,
        genes=gl,
        intervals=iv.assign(**tag),
    )


# --------------------------------------------------------------------------------------
# writers
# --------------------------------------------------------------------------------------
SEG_COLS = [
    "chrom",
    "start",
    "end",
    "node_id",
    "cn",
    "avg_coverage",
    "size",
    "n_reads",
    "in_feature",
    "arm",
    "sample",
    "amplicon",
    "feature_id",
    "classification",
    "ref_build",
]
ADJ_COLS = [
    "chrom1",
    "pos1",
    "strand1",
    "chrom2",
    "pos2",
    "strand2",
    "edge_type",
    "sv_type",
    "orientation",
    "cn",
    "read_support",
    "sv_read_support",
    "homology_length",
    "in_feature",
    "features",
    "arm",
    "sample",
    "amplicon",
    "feature_id",
    "ref_build",
]
STR_COLS = [
    "arm",
    "sample",
    "amplicon",
    "feature_id",
    "structure_type",
    "cycle_id",
    "copy_count",
    "length_bp",
    "is_cyclic",
    "cycle_class",
    "n_segments",
    "n_path_constraints",
    "frac_segments_in_feature",
    "segments",
    "source_file",
    "ref_build",
]
GENE_COLS = [
    "arm",
    "sample",
    "amplicon",
    "feature_id",
    "gene",
    "gene_cn",
    "truncated",
    "is_canonical_oncogene",
    "ncbi_id",
    "ref_build",
]
EVENT_COLS = [
    "event_id",
    "arm",
    "sample",
    "amplicon",
    "feature_id",
    "classification",
    "expected_class",
    "ref_build",
    "tool",
    "n_intervals",
    "captured_bp",
    "median_cn",
    "max_cn",
    "complexity_score",
    "ecdna_context",
    "n_graph_segments",
    "n_discordant_adjacencies",
    "n_cycles",
    "n_paths",
    "max_cycle_copy_count",
    "n_genes",
    "chroms",
    "oncogenes",
    "location",
    "graph_file",
    "cycles_file",
    "feature_bed",
]


PLOT_COLS = [
    "file",
    "kind",
    "arm",
    "sample",
    "amplicon",
    "features",
    "classifications",
    "ref_build",
    "tool",
    "source_file",
]
PLOT_KIND = {"": "amplicon_view", "_cycles": "cycle_view"}


def copy_plots(
    dest: Path, arm: str, sample: str, feature_rows: pd.DataFrame
) -> list[dict]:
    """Copy the published amplicon and CycleViz figures for one sample into ``dest``.

    Args:
        dest: Directory to copy into; created if absent.
        arm: Source arm.
        sample: Sample name.
        feature_rows: Rows of the events table for this sample; only their amplicons are copied.

    Returns:
        Index rows describing each copied figure, for ``plots/index.tsv``.

    Notes:
        Only the CoRAL arm ships CycleViz figures; the AA arms ship the amplicon view alone.
    """
    dest.mkdir(parents=True, exist_ok=True)
    rows = []
    if feature_rows.empty:
        return rows
    for amplicon, sub in feature_rows.groupby("amplicon"):
        for stem, kind in PLOT_KIND.items():
            for ext in ("png", "pdf"):
                src = recon_dir(arm, sample) / f"{sample}_{amplicon}{stem}.{ext}"
                if not src.exists():
                    continue
                name = f"{arm}.{src.name}"
                shutil.copy2(src, dest / name)
                rows.append(
                    dict(
                        file=name,
                        kind=kind,
                        arm=arm,
                        sample=sample,
                        amplicon=amplicon,
                        features=",".join(sorted(sub["feature_id"])),
                        classifications=",".join(sorted(set(sub["classification"]))),
                        ref_build=ARMS[arm][1],
                        tool=ARMS[arm][2],
                        source_file=str(src.relative_to(DATA)),
                    )
                )
    return rows


def write_tsv(df: pd.DataFrame, path: Path, cols: list[str], bed: bool = False) -> None:
    """Write a table with a ``#``-prefixed header, creating an empty stub if there are no rows."""
    path.parent.mkdir(parents=True, exist_ok=True)
    out = df.reindex(columns=cols) if not df.empty else pd.DataFrame(columns=cols)
    if bed and not out.empty:
        out = out.sort_values([cols[0], cols[1]], kind="stable")
    with path.open("w") as fh:
        fh.write("#" + "\t".join(cols) + "\n")
        out.to_csv(fh, sep="\t", header=False, index=False, na_rep=".")


def collect_sample(
    arm: str, sample: str, genes: pd.DataFrame, features: pd.DataFrame
) -> dict:
    """Build every table for one (arm, sample) pair."""
    rows = features[(features["arm"] == arm) & (features["Sample name"] == sample)]
    parts = defaultdict(list)
    events = []
    for _, feat in rows.iterrows():
        t = build_feature_tables(arm, sample, feat, genes)
        cls = str(feat["Classification"])
        for key in ("segments", "adjacencies", "structures", "genes"):
            if not t[key].empty:
                parts[key].append(t[key])
        seg, adj, cyc = t["segments"], t["adjacencies"], t["structures"]
        iv = t["intervals"]
        amplicon = feat["amplicon"]
        events.append(
            dict(
                event_id=f"{arm}:{feat['Feature ID']}",
                arm=arm,
                sample=sample,
                amplicon=amplicon,
                feature_id=feat["Feature ID"],
                classification=cls,
                expected_class=FORM_FACTS[SAMPLE_FORM[(arm, sample)]]["expected_class"],
                ref_build=ARMS[arm][1],
                tool=ARMS[arm][2],
                n_intervals=len(iv),
                captured_bp=feat.get("captured_region_size_bp"),
                median_cn=feat.get("median_feature_CN"),
                max_cn=feat.get("max_feature_CN"),
                complexity_score=feat.get("Complexity score"),
                ecdna_context=feat.get("ecDNA context"),
                n_graph_segments=int(seg["in_feature"].sum()) if not seg.empty else 0,
                n_discordant_adjacencies=int(
                    ((adj["edge_type"] == "discordant") & adj["in_feature"]).sum()
                )
                if not adj.empty
                else 0,
                n_cycles=int((cyc["structure_type"] == "cycle").sum())
                if not cyc.empty
                else 0,
                n_paths=int((cyc["structure_type"] == "path").sum())
                if not cyc.empty
                else 0,
                max_cycle_copy_count=float(
                    cyc.loc[cyc["structure_type"] == "cycle", "copy_count"].max()
                )
                if not cyc.empty and (cyc["structure_type"] == "cycle").any()
                else float("nan"),
                n_genes=len(t["genes"]),
                chroms=",".join(sorted(iv["chrom"].unique(), key=_chrom_key))
                if not iv.empty
                else "",
                oncogenes=feat.get("Oncogenes"),
                location=feat.get("Location"),
                graph_file=str(
                    (
                        recon_dir(arm, sample) / f"{sample}_{amplicon}_graph.txt"
                    ).relative_to(DATA)
                ),
                cycles_file=str(
                    (
                        recon_dir(arm, sample) / f"{sample}_{amplicon}_cycles.txt"
                    ).relative_to(DATA)
                ),
                feature_bed=f"{arm}/_project/*classification_bed_files/{feat['Feature ID']}_intervals.bed",
            )
        )
    out = {
        k: pd.concat(v, ignore_index=True) if v else pd.DataFrame()
        for k, v in parts.items()
    }
    out["events"] = pd.DataFrame(events)
    out["cnv"] = load_cnv_profile(arm, sample)
    return out


def _chrom_key(c: str) -> tuple:
    s = c.replace("chr", "")
    return (0, int(s)) if s.isdigit() else (1, s)


def merge_sample_tables(bundles: list[dict]) -> dict:
    keys = ("events", "segments", "adjacencies", "structures", "genes")
    return {
        k: pd.concat([b[k] for b in bundles if not b[k].empty], ignore_index=True)
        if any(not b[k].empty for b in bundles)
        else pd.DataFrame()
        for k in keys
    }


def write_run_dir(
    root: Path, run: dict, bundles: dict[tuple, dict], verbose: bool
) -> None:
    """Write the event tables and copied source files for one reconstruction-backed run."""
    d = root / run["run"]
    d.mkdir(parents=True, exist_ok=True)
    prim = bundles[run["primary"]]
    all_b = [bundles[run["primary"]]] + [bundles[s] for s in run["secondary"]]
    merged = merge_sample_tables(all_b)

    write_tsv(
        prim["cnv"],
        d / "cnv_profile.bed",
        [
            "chrom",
            "start",
            "end",
            "cn",
            "log2",
            "depth",
            "probes",
            "method",
            "arm",
            "sample",
            "source_file",
        ],
        bed=True,
    )
    for sec in run["secondary"]:
        write_tsv(
            bundles[sec]["cnv"],
            d / "extra" / f"cnv_profile.{sec[0]}.{sec[1]}.bed",
            [
                "chrom",
                "start",
                "end",
                "cn",
                "log2",
                "depth",
                "probes",
                "method",
                "arm",
                "sample",
                "source_file",
            ],
            bed=True,
        )

    write_tsv(merged["events"], d / "amplicons.tsv", EVENT_COLS)
    ec = merged["events"]
    ec = ec[ec["classification"].isin(["ecDNA", "FAN"])] if not ec.empty else ec
    write_tsv(ec, d / "ecdna_events.tsv", EVENT_COLS)

    keep = set(ec["feature_id"]) if not ec.empty else set()
    for key, path, cols, is_bed in (
        ("segments", "ecdna_segments.bed", SEG_COLS, True),
        ("adjacencies", "ecdna_adjacencies.tsv", ADJ_COLS, False),
        ("structures", "ecdna_structures.tsv", STR_COLS, False),
        ("genes", "ecdna_genes.tsv", GENE_COLS, False),
    ):
        df = merged[key]
        if not df.empty:
            df = df[df["feature_id"].isin(keep)]
        write_tsv(df, d / path, cols, bed=is_bed)

    src = d / "source"
    src.mkdir(exist_ok=True)
    for arm, sample in [run["primary"]] + run["secondary"]:
        amps = (
            sorted(set(bundles[(arm, sample)]["events"]["amplicon"]))
            if not bundles[(arm, sample)]["events"].empty
            else []
        )
        for amp in amps:
            for suffix in ("_graph.txt", "_cycles.txt"):
                p = recon_dir(arm, sample) / f"{sample}_{amp}{suffix}"
                if p.exists():
                    shutil.copy2(p, src / f"{arm}.{sample}_{amp}{suffix}")
            ac = annotated_cycles(arm, sample, amp)
            if ac:
                shutil.copy2(ac, src / f"{arm}.{ac.name}")
        for p in (
            sample_dir(arm, sample) / f"{sample}_CNV_CALLS.bed",
            sample_dir(arm, sample) / f"{sample}_AA_CNV_SEEDS.bed",
            sample_dir(arm, sample) / f"{sample}_run_metadata.json",
            sample_dir(arm, sample) / f"{sample}_sample_metadata.json",
            recon_dir(arm, sample) / f"{sample}_summary.txt",
        ):
            if p.exists():
                shutil.copy2(p, src / f"{arm}.{p.name}")

    plots = []
    for arm, sample in [run["primary"]] + run["secondary"]:
        plots += copy_plots(d / "plots", arm, sample, bundles[(arm, sample)]["events"])
    write_tsv(pd.DataFrame(plots), d / "plots" / "index.tsv", PLOT_COLS)
    if verbose:
        print(
            f"  [run] {run['run']}: {len(ec)} ecDNA/FAN events, "
            f"{len(merged['adjacencies'])} adjacencies, {len(plots)} figures"
        )


def write_inherited_run_dir(root: Path, srr: str, consensus: Path) -> None:
    """Symlink the cell-line consensus into a run that no published reconstruction consumed."""
    d = root / srr
    d.mkdir(parents=True, exist_ok=True)
    rel = Path("../../..") / "consensus" / consensus.name
    for name in (
        "cnv_profile.bed",
        "amplicons.tsv",
        "ecdna_events.tsv",
        "ecdna_segments.bed",
        "ecdna_adjacencies.tsv",
        "ecdna_structures.tsv",
        "ecdna_genes.tsv",
        "plots",
    ):
        target = consensus / name
        if not target.exists():
            continue
        link = d / name
        if link.is_symlink():
            link.unlink()
        elif link.is_dir():
            shutil.rmtree(link)
        elif link.exists():
            link.unlink()
        link.symlink_to(rel / name)


# --------------------------------------------------------------------------------------
# consensus
# --------------------------------------------------------------------------------------
def merge_intervals(rows: list[tuple[str, int, int]]) -> list[tuple[str, int, int]]:
    out = []
    for chrom, start, end in sorted(rows, key=lambda r: (_chrom_key(r[0]), r[1])):
        if out and out[-1][0] == chrom and start <= out[-1][2]:
            out[-1] = (chrom, out[-1][1], max(out[-1][2], end))
        else:
            out.append((chrom, start, end))
    return out


def build_consensus(
    form: str, bundles: dict[tuple, dict], out: Path, verbose: bool
) -> None:
    """Union the ecDNA calls of every arm for one cell-line form and score them by support.

    Args:
        form: ``DM`` or ``HSR``.
        bundles: ``(arm, sample) -> collect_sample`` output.
        out: Consensus directory to write.
        verbose: Print a one-line summary.
    """
    out.mkdir(parents=True, exist_ok=True)
    members = [k for k in bundles if SAMPLE_FORM[k] == form]
    hg38 = [k for k in members if ARMS[k[0]][1] == "GRCh38"]
    merged = merge_sample_tables([bundles[k] for k in members])
    n_arms = len({k[0] for k in hg38})

    write_tsv(merged["events"], out / "amplicons.tsv", EVENT_COLS)
    ec = merged["events"]
    ec = ec[ec["classification"].isin(["ecDNA", "FAN"])] if not ec.empty else ec
    write_tsv(ec, out / "ecdna_events.tsv", EVENT_COLS)
    keep = set(ec["feature_id"]) if not ec.empty else set()

    for key, path, cols, is_bed in (
        ("segments", "ecdna_segments.bed", SEG_COLS, True),
        ("adjacencies", "ecdna_adjacencies.tsv", ADJ_COLS, False),
        ("structures", "ecdna_structures.tsv", STR_COLS, False),
        ("genes", "ecdna_genes.tsv", GENE_COLS, False),
    ):
        df = merged[key]
        if not df.empty:
            df = df[df["feature_id"].isin(keep)]
        write_tsv(df, out / path, cols, bed=is_bed)

    # published figures for the ecDNA / FAN amplicons of every sample of this form
    plots = []
    for k in members:
        ev = bundles[k]["events"]
        if ev.empty:
            continue
        plots += copy_plots(
            out / "plots", k[0], k[1], ev[ev["classification"].isin(["ecDNA", "FAN"])]
        )
    write_tsv(pd.DataFrame(plots), out / "plots" / "index.tsv", PLOT_COLS)

    # background CN profile: the deepest GRCh38 short-read arm for this form
    ref_key = ("aa_hg38", f"COLO320{form}")
    write_tsv(
        bundles[ref_key]["cnv"],
        out / "cnv_profile.bed",
        [
            "chrom",
            "start",
            "end",
            "cn",
            "log2",
            "depth",
            "probes",
            "method",
            "arm",
            "sample",
            "source_file",
        ],
        bed=True,
    )

    # --- ecDNA regions, scored by how many hg38 samples call them ----------------------
    region_rows = []
    for k in hg38:
        b = bundles[k]
        if b["events"].empty:
            continue
        feats = b["events"][b["events"]["classification"] == "ecDNA"]["feature_id"]
        for fid in feats:
            for r in feature_intervals(k[0], fid).itertuples():
                region_rows.append((r.chrom, r.start, r.end, k, fid))
    support = defaultdict(set)
    for chrom, start, end, k, _ in region_rows:
        support[(chrom, start, end)].add(k)
    union = merge_intervals([(c, s, e) for c, s, e in support])
    rec = []
    for chrom, start, end in union:
        callers = {
            k
            for (c, s, e), ks in support.items()
            if c == chrom and s < end and e > start
            for k in ks
        }
        rec.append(
            dict(
                chrom=chrom,
                start=start,
                end=end,
                size=end - start,
                n_samples_support=len(callers),
                n_arms_support=len({k[0] for k in callers}),
                arms=",".join(sorted({k[0] for k in callers})),
                samples=",".join(sorted(f"{a}:{s}" for a, s in callers)),
                tier="core"
                if len({k[0] for k in callers}) == n_arms and n_arms > 1
                else "supporting",
            )
        )
    write_tsv(
        pd.DataFrame(rec),
        out / "ecdna_regions.consensus.bed",
        [
            "chrom",
            "start",
            "end",
            "size",
            "n_samples_support",
            "n_arms_support",
            "arms",
            "samples",
            "tier",
        ],
        bed=True,
    )

    # --- junctions, matched across arms within JUNCTION_TOLERANCE_BP -------------------
    adj = merged["adjacencies"]
    jrec = []
    if not adj.empty:
        d = adj[
            (adj["edge_type"] == "discordant")
            & adj["in_feature"]
            & adj["ref_build"].eq("GRCh38")
        ].copy()
        clusters: list[dict] = []
        for r in d.itertuples():
            be = tuple(
                sorted([(r.chrom1, r.pos1, r.strand1), (r.chrom2, r.pos2, r.strand2)])
            )
            for c in clusters:
                a, b = c["be"]
                if (
                    a[0] == be[0][0]
                    and b[0] == be[1][0]
                    and abs(a[1] - be[0][1]) <= JUNCTION_TOLERANCE_BP
                    and abs(b[1] - be[1][1]) <= JUNCTION_TOLERANCE_BP
                    and a[2] == be[0][2]
                    and b[2] == be[1][2]
                ):
                    c["members"].append(r)
                    break
            else:
                clusters.append(dict(be=be, members=[r]))
        for c in clusters:
            ms = c["members"]
            armset = sorted({m.arm for m in ms})
            samples = sorted({f"{m.arm}:{m.sample}" for m in ms})
            (c1, p1, s1), (c2, p2, s2) = c["be"]
            jrec.append(
                dict(
                    chrom1=c1,
                    pos1=p1,
                    strand1=s1,
                    chrom2=c2,
                    pos2=p2,
                    strand2=s2,
                    sv_type=next(
                        (m.sv_type for m in ms if isinstance(m.sv_type, str)), "."
                    ),
                    feature_classes=",".join(sorted({m.classification for m in ms})),
                    n_arms_support=len(armset),
                    n_samples_support=len(samples),
                    arms=",".join(armset),
                    samples=",".join(samples),
                    median_cn=round(float(pd.Series([m.cn for m in ms]).median()), 4),
                    max_read_support=int(max(m.read_support for m in ms)),
                    tier="core"
                    if len(armset) == n_arms and n_arms > 1
                    else "supporting",
                )
            )
    write_tsv(
        pd.DataFrame(jrec),
        out / "ecdna_adjacencies.consensus.tsv",
        [
            "chrom1",
            "pos1",
            "strand1",
            "chrom2",
            "pos2",
            "strand2",
            "sv_type",
            "feature_classes",
            "n_arms_support",
            "n_samples_support",
            "arms",
            "samples",
            "median_cn",
            "max_read_support",
            "tier",
        ],
    )

    # --- genes, scored by how many hg38 samples put them on an ecDNA ------------------
    g = merged["genes"]
    grec = []
    if not g.empty:
        ge = g[
            g["feature_id"].isin(set(ec[ec["classification"] == "ecDNA"]["feature_id"]))
            & g["ref_build"].eq("GRCh38")
        ]
        for gene, sub in ge.groupby("gene"):
            callers = sorted({f"{a}:{s}" for a, s in zip(sub["arm"], sub["sample"])})
            grec.append(
                dict(
                    gene=gene,
                    n_samples_support=len(callers),
                    n_arms_support=sub["arm"].nunique(),
                    arms=",".join(sorted(sub["arm"].unique())),
                    samples=",".join(callers),
                    min_gene_cn=round(float(sub["gene_cn"].min()), 3),
                    median_gene_cn=round(float(sub["gene_cn"].median()), 3),
                    max_gene_cn=round(float(sub["gene_cn"].max()), 3),
                    any_truncated=bool((sub["truncated"].astype(str) != "None").any()),
                    is_canonical_oncogene=bool(
                        sub["is_canonical_oncogene"].astype(str).eq("True").any()
                    ),
                    tier="core"
                    if sub["arm"].nunique() == n_arms and n_arms > 1
                    else "supporting",
                )
            )
    write_tsv(
        pd.DataFrame(grec).sort_values(
            ["n_arms_support", "median_gene_cn"], ascending=False
        )
        if grec
        else pd.DataFrame(),
        out / "ecdna_genes.consensus.tsv",
        [
            "gene",
            "n_samples_support",
            "n_arms_support",
            "arms",
            "samples",
            "min_gene_cn",
            "median_gene_cn",
            "max_gene_cn",
            "any_truncated",
            "is_canonical_oncogene",
            "tier",
        ],
    )

    if verbose:
        print(
            f"[consensus] COLO320-{form}: {len(rec)} regions, {len(jrec)} junctions, {len(grec)} genes"
        )


# --------------------------------------------------------------------------------------
# markdown provenance
# --------------------------------------------------------------------------------------
def _dot(label: str, value: str) -> str:
    return f"- {label}\n  - {value}"


def read_table(path: Path) -> pd.DataFrame:
    """Read a table written by :func:`write_tsv`, dropping the ``#`` from the first column name."""
    return pd.read_csv(path, sep="\t").rename(columns=lambda c: c.lstrip("#"))


def run_markdown(run: dict, bundles: dict[tuple, dict]) -> str:
    """Provenance page for one WGS run, whether or not a reconstruction consumed its reads."""
    form = run["form"]
    facts = FORM_FACTS[form]
    inherited = run["primary"] is None
    if inherited:
        ecd = pd.DataFrame()
    else:
        ec = bundles[run["primary"]]["events"]
        ecd = ec[ec["classification"].isin(["ecDNA", "FAN"])] if not ec.empty else ec

    lines = [
        f"# {run['run']} - COLO320-{form} {run['modality']}",
        "",
        f"{facts['cell_line']}, {facts['cytogenetic_form']}. "
        f"{run['strategy']} on {run['platform']}, {run['depth']}, read length {run['read_len']}.",
        "",
        "## 1. Read data",
        "",
        f"- Run: [{run['run']}](https://www.ncbi.nlm.nih.gov/sra/?term={run['run']})",
    ]
    if run.get("experiment"):
        lines.append(
            f"- Experiment: [{run['experiment']}](https://www.ncbi.nlm.nih.gov/sra/?term={run['experiment']})"
        )
    lines += [
        f"- BioSample: [{run['biosample']}](https://www.ncbi.nlm.nih.gov/biosample/{run['biosample']})",
        f"- BioProject: [{run['bioproject']}](https://www.ncbi.nlm.nih.gov/bioproject/{run['bioproject']})",
        f"- Publication: {run['study']}",
        f"- FASTQ mirror: [ENA]({'https://www.ebi.ac.uk/ena/browser/view/' + run['run']})",
    ]
    if run.get("related"):
        lines.append(
            f"- Matched run, other modality: [{run['related']}](../{RUN_MODALITY[run['related']]}"
            f"/{run['related']}.md)"
        )
    lines += [
        "",
        run["note"],
        "",
        "## 2. What this modality can show",
        "",
        MODALITY_NOTE[run["modality"]],
        "",
        "## 3. Reconstructions feeding these files",
        "",
    ]
    if inherited:
        lines += [
            "None. No published AA or CoRAL reconstruction consumed these reads, so the tables in "
            f"`{run['run']}/` are **inherited** from the COLO320-{form} cell-line consensus and are "
            "symlinks into [../../consensus/COLO320-"
            + form
            + "/](../../consensus/COLO320-"
            + form
            + "/). "
            "They describe the genomic truth of the "
            "line, not anything called from this run.",
            "",
            "> [!IMPORTANT]",
            "> Every CoRAL result in this dataset is long-read-only, including its CNVkit",
            "> copy-number profile. Do not treat a CoRAL table as short-read evidence just because",
            "> a matched short-read run exists for the same sample.",
        ]
    else:
        lines += [
            "| Role | Arm | Sample | Tool | Reference | Source directory |",
            "|---|---|---|---|---|---|",
        ]
        for role, (arm, sample) in [("primary", run["primary"])] + [
            ("secondary", s) for s in run["secondary"]
        ]:
            rel = Path("../../..") / arm / sample
            lines.append(
                f"| {role} | `{arm}` | `{sample}` | {ARMS[arm][2]} | {ARMS[arm][1]} | "
                f"[{arm}/{sample}/]({rel}/) |"
            )

    lines += [
        "",
        "## 4. Expected events",
        "",
        f"- Cytogenetic form (orthogonal to any reconstruction): **{facts['expected_class']}**",
        f"  - {facts['citation']}",
        "",
    ]
    if not ecd.empty:
        lines += [
            "| Feature | Class | Chroms | Captured bp | Median CN | Max CN | Discordant SVs | Cycles | Paths | Max cycle copy count |",
            "|---|---|---|---|---|---|---|---|---|---|",
        ]
        for r in ecd.itertuples():
            lines.append(
                f"| `{r.feature_id}` | {r.classification} | {r.chroms} | {int(r.captured_bp):,} | "
                f"{r.median_cn:.2f} | {r.max_cn:.2f} | {r.n_discordant_adjacencies} | {r.n_cycles} | "
                f"{r.n_paths} | {r.max_cycle_copy_count:.2f} |"
            )
    elif inherited:
        lines.append(
            f"See [../../consensus/COLO320-{form}/consensus.md]"
            f"(../../consensus/COLO320-{form}/consensus.md) for the COLO320-{form} "
            f"event set that this run inherits."
        )
    else:
        lines.append(
            "No ecDNA or FAN feature was classified for the primary reconstruction of this run."
        )

    lines += [
        "",
        "## 5. Published figures",
        "",
    ]
    if inherited:
        lines += [
            f"`{run['run']}/plots/` is a symlink to the cell-line figure set. Nothing in it was "
            f"produced from this run. Index: [{run['run']}/plots/index.tsv]({run['run']}/plots/index.tsv), "
            f"rendered in [../../consensus/COLO320-{form}/consensus.md]"
            f"(../../consensus/COLO320-{form}/consensus.md).",
            "",
        ]
    else:
        lines += [
            "Copied verbatim from the source reconstructions into `plots/`, indexed by "
            f"[plots/index.tsv]({run['run']}/plots/index.tsv). Every figure is present as both PNG "
            "and PDF. The `amplicon_view` is the AA-style coverage / segment / breakpoint-arc panel; "
            "the `cycle_view` is the CycleViz circular decomposition, which only the CoRAL arm ships.",
            "",
        ]
        shown = []
        for arm, sample in [run["primary"]] + run["secondary"]:
            ev = bundles[(arm, sample)]["events"]
            if ev.empty:
                continue
            for amplicon in sorted(
                set(ev[ev["classification"].isin(["ecDNA", "FAN"])]["amplicon"])
            ):
                for stem, kind in PLOT_KIND.items():
                    png = recon_dir(arm, sample) / f"{sample}_{amplicon}{stem}.png"
                    if png.exists():
                        shown.append(
                            (
                                f"{arm}:{sample} {amplicon} {kind}",
                                f"{run['run']}/plots/{arm}.{png.name}",
                            )
                        )
        for caption, rel in shown:
            lines += [f"**{caption}**", "", f"![{caption}]({rel})", ""]

    lines += [
        "## 6. Files in this directory",
        "",
        "```",
        f"{run['run']}/",
    ]
    if inherited:
        lines += [
            f"  cnv_profile.bed -> ../../../consensus/COLO320-{form}/cnv_profile.bed",
            f"  amplicons.tsv -> ../../../consensus/COLO320-{form}/amplicons.tsv",
            f"  ecdna_events.tsv -> ../../../consensus/COLO320-{form}/ecdna_events.tsv",
            f"  ecdna_segments.bed -> ../../../consensus/COLO320-{form}/ecdna_segments.bed",
            f"  ecdna_adjacencies.tsv -> ../../../consensus/COLO320-{form}/ecdna_adjacencies.tsv",
            f"  ecdna_structures.tsv -> ../../../consensus/COLO320-{form}/ecdna_structures.tsv",
            f"  ecdna_genes.tsv -> ../../../consensus/COLO320-{form}/ecdna_genes.tsv",
            f"  plots/ -> ../../../consensus/COLO320-{form}/plots/",
        ]
    else:
        lines += [
            "  cnv_profile.bed          genome-wide background CN, CNVkit linear CN + log2 + read depth",
            "  amplicons.tsv            every classified amplicon feature for this run",
            "  ecdna_events.tsv         the ecDNA / FAN subset of amplicons.tsv",
            "  ecdna_segments.bed       breakpoint-graph sequence edges (structure nodes) with CN",
            "  ecdna_adjacencies.tsv    breakpoint-graph edges joined to the AC SV summary",
            "  ecdna_structures.tsv     cycles and paths with Copy_count (structure abundance)",
            "  ecdna_genes.tsv          genes on each feature with per-gene CN",
            "  plots/                   published PNG / PDF figures + index.tsv",
            "  source/                  verbatim copies of the upstream AA / CoRAL files",
        ]
    lines += [
        "```",
        "",
        "Column definitions and the `tier` semantics are in [../../README.md](../../README.md).",
        "",
        "> [!WARNING]",
        "> These are published reconstructions, not experimentally validated structures. Treat a row as",
        "> expected-with-evidence only if it also appears in the cell-line consensus with `tier=core`",
        f"> ([../../consensus/COLO320-{form}/](../../consensus/COLO320-{form}/)).",
        "",
        "## 7. Provenance of the source files",
        "",
        _dot(
            "Downloaded from", "AmpliconRepository.org public API, retrieved 2026-08-12"
        ),
        _dot("Regenerated by", "`scripts/build_validated_events.py`"),
        _dot("Upstream README", "[../../../README.md](../../../README.md)"),
        "",
    ]
    return "\n".join(lines)


def consensus_markdown(form: str, bundles: dict[tuple, dict], out: Path) -> str:
    facts = FORM_FACTS[form]
    members = sorted(k for k in bundles if SAMPLE_FORM[k] == form)
    regions = read_table(out / "ecdna_regions.consensus.bed")
    junctions = read_table(out / "ecdna_adjacencies.consensus.tsv")
    genes = read_table(out / "ecdna_genes.consensus.tsv")
    core_r = regions[regions["tier"] == "core"] if len(regions) else regions

    lines = [
        f"# COLO320-{form} consensus event set",
        "",
        f"{facts['cell_line']}. Union of every published AA and CoRAL reconstruction of this line, "
        "scored by how many independent arms call each region, junction and gene.",
        "",
        "## 1. Contributing reconstructions",
        "",
        "| Arm | Sample | Tool | Reference | ecDNA features |",
        "|---|---|---|---|---|",
    ]
    for arm, sample in members:
        ev = bundles[(arm, sample)]["events"]
        n = int((ev["classification"] == "ecDNA").sum()) if not ev.empty else 0
        lines.append(
            f"| `{arm}` | `{sample}` | {ARMS[arm][2]} | {ARMS[arm][1]} | {n} |"
        )

    lines += [
        "",
        "## 2. Support tiers",
        "",
        "- `core`",
        "  - called by every GRCh38 arm that reconstructs this line (AA and CoRAL). Use this subset "
        "as the expected-event set when scoring a new method.",
        "- `supporting`",
        "  - called by a strict subset of arms. Real candidates, but the two published methods disagree, "
        "so a miss here is not automatically a false negative.",
        "",
        "hg19 results (`aa_hg19`) are carried in the per-run tables but excluded from every consensus "
        "score, because no liftover is applied in this directory.",
        "",
        "## 3. Summary",
        "",
        f"- ecDNA regions (features classified `ecDNA` only): {len(regions)} total, {len(core_r)} `core`, "
        f"{int(core_r['size'].sum()) if len(core_r) else 0:,} bp at `core`",
        f"- Amplicon junctions (discordant edges of `ecDNA` or `FAN` features, GRCh38): "
        f"{len(junctions)} total, {int((junctions['tier'] == 'core').sum()) if len(junctions) else 0} `core`",
        f"- Genes on ecDNA (features classified `ecDNA` only): {len(genes)} total, "
        f"{int((genes['tier'] == 'core').sum()) if len(genes) else 0} `core`",
        "",
        "## 4. Orthogonal expectation",
        "",
        f"- Cytogenetic form: **{facts['expected_class']}**",
        f"  - {facts['citation']}",
        "",
    ]
    if form == "HSR":
        lines += [
            "> [!CAUTION]",
            "> COLO320-HSR carries its MYC amplification in a chromosomal HSR, yet AmpliconClassifier",
            "> labels the AA reconstruction `COLO320HSR_amplicon4_ecDNA_1`. CoRAL on the matched long",
            "> reads calls the same amplicon `FAN` and reports no ecDNA anywhere in the sample. The AA",
            "> ecDNA call is therefore kept here as `supporting`, never `core`, and this line is the",
            "> natural negative control for ecDNA detection.",
            "",
        ]
    else:
        lines += [
            "> [!NOTE]",
            "> The two methods agree on what is amplified and disagree on what belongs to the ecDNA.",
            "> CoRAL keeps chr2/chr3/chr6/chr13/chr16 fragments in the ecDNA feature; AA restricts the",
            "> feature to chr8. The chr8 core (chr8:126,425,745-127,997,819 and chr8:129,265,936-129,274,477)",
            "> is called by both.",
            "",
        ]

    plots = read_table(out / "plots" / "index.tsv")
    lines += [
        "## 5. Published figures",
        "",
        f"Verbatim AA and CoRAL figures for the `ecDNA` / `FAN` amplicons of every "
        f"COLO320-{form} sample, {len(plots)} files in `plots/` "
        "(both PNG and PDF), indexed by [plots/index.tsv](plots/index.tsv).",
        "",
    ]
    for r in plots[plots["file"].str.endswith(".png")].itertuples():
        cap = f"{r.arm}:{r.sample} {r.amplicon} ({r.classifications}) - {r.kind}"
        lines += [f"**{cap}**", "", f"![{cap}](plots/{r.file})", ""]

    lines += [
        "## 6. Files",
        "",
        "```",
        "consensus/",
        "  cnv_profile.bed                  background CN, deepest GRCh38 short-read arm",
        "  amplicons.tsv                    every classified feature across all samples of this form",
        "  ecdna_events.tsv                 the ecDNA / FAN subset",
        "  ecdna_regions.consensus.bed      merged ecDNA intervals with per-arm support and tier",
        "  ecdna_adjacencies.consensus.tsv  discordant junctions of the ecDNA/FAN features,",
        "                                   clustered across arms (+/-100 bp), see feature_classes",
        "  ecdna_genes.consensus.tsv        genes on ecDNA with min/median/max CN and tier",
        "  ecdna_segments.bed               per-sample graph segments (not merged)",
        "  ecdna_adjacencies.tsv            per-sample graph edges (not merged)",
        "  ecdna_structures.tsv             per-sample cycles with Copy_count",
        "  ecdna_genes.tsv                  per-sample gene CN",
        "  plots/                           published PNG / PDF figures + index.tsv",
        "```",
        "",
        "## 7. Provenance",
        "",
        _dot(
            "Source results",
            "[../../../README.md](../../../README.md) (AmpliconRepository, retrieved 2026-08-12)",
        ),
        _dot("Column definitions", "[../../README.md](../../README.md)"),
        _dot("Regenerated by", "`scripts/build_validated_events.py`"),
        _dot(
            "Junction match tolerance",
            f"{JUNCTION_TOLERANCE_BP} bp per breakend, strand-aware",
        ),
        "",
    ]
    return "\n".join(lines)


def root_readme(runs_by_form: dict) -> str:
    lines = [
        "# COLO320 validated events",
        "",
        "Expected copy-number and ecDNA events for every public COLO320 WGS run, normalised out "
        "of the published AmpliconArchitect and CoRAL reconstructions in [../](../). One directory "
        "per biological sample, plus a per-cell-line consensus that unions the samples.",
        "",
        "## 1. Layout",
        "",
        "```",
        "validated_events/",
        "  consensus/",
        "    COLO320-<DM|HSR>/     cell-line union of all arms, with support tiers",
        "      plots/              published figures for the ecDNA / FAN amplicons",
        "  <SAMPLE>/",
        "    <modality>/",
        "      <SRR>.md            provenance of that run and of the files below it",
        "      <SRR>/              the event tables for that run",
        "        plots/            published figures for that run's reconstructions",
        "        source/           verbatim upstream AA / CoRAL files",
        "```",
        "",
        "`<SAMPLE>` is one of `COLO320DM`, `COLO320DM_mono`, `COLO320DM_Hung2021`, `COLO320HSR`, "
        "matching the sample names used upstream in `data/COLO320/{coral,aa_hg38,aa_hg19}/`. "
        "`<modality>` is `illumina` or `ont`.",
        "",
        "The three DM sublines are the same cell line, different material: `COLO320DM` is the "
        "polyclonal Wu 2019 stock, `COLO320DM_mono` a monoclonal derivative sequenced for the CoRAL "
        "paper, and `COLO320DM_Hung2021` the shallow Hung 2021 material. They union into "
        "[consensus/COLO320-DM/](consensus/COLO320-DM/).",
        "",
        "> [!NOTE]",
        "> The 32 GSE160148 single-cell runs (8 scRNA + 8 scATAC per cell line) are deliberately",
        "> **not** in this tree. They carry no reconstruction of their own, and the scAmp results",
        "> that would give them per-cell events are unpublished. Their accessions and the pending",
        "> work are recorded in [../../../TODO.md](../../../TODO.md).",
        "",
        "## 2. Runs",
        "",
        "| Sample | Cell line | Modality | Run | Study | Depth | Primary reconstruction |",
        "|---|---|---|---|---|---|---|",
    ]
    for sample, form in SAMPLES.items():
        for r in [x for x in RUNS if x["sample"] == sample]:
            prim = (
                f"`{r['primary'][0]}:{r['primary'][1]}`"
                if r["primary"]
                else f"none, inherits `consensus/COLO320-{form}/`"
            )
            lines.append(
                f"| `{sample}` | COLO320-{form} | {r['modality']} "
                f"| [{r['run']}]({sample}/{r['modality']}/{r['run']}.md) "
                f"| {r['study']} | {r['depth']} | {prim} |"
            )

    lines += [
        "",
        "> [!IMPORTANT]",
        "> A run gets a primary reconstruction only if that reconstruction actually consumed its",
        "> reads. **Every CoRAL result in this dataset is long-read-only**, including its CNVkit",
        "> copy-number profile, so no CoRAL table appears under an `illumina/` run. Verified two ways:",
        "> each `*_reconstruct.log` reports only `Opened LR bam files`, and the neutral-region depth of",
        "> each CoRAL CNVkit `.cns` tracks the long-read depth, not the short-read depth:",
        ">",
        "> | CoRAL sample | short-read depth | long-read depth | CNVkit neutral depth |",
        "> |---|---|---|---|",
        "> | `COLO320DM` | 53.1x | 11.1x | 8.70x |",
        "> | `COLO320DM_mono` | 9.4x | 13.3x | 11.53x |",
        "> | `COLO320DM_Hung2021` | 0.33x | 0.59x | 0.50x |",
        "> | `COLO320HSR` | 59.2x | 11.2x | 9.43x |",
        ">",
        "> The AA arms are the converse: `aa_hg38` ran on the Wu 2019 short-read BAMs named in each",
        "> `*_run_metadata.json`, and `aa_hg19:COLO320DM_LC` on the Hung 2021 0.33x short reads",
        "> (CNVkit neutral depth 0.27x). Consequently `SRR28996238`, the monoclonal short-read run,",
        "> has no reconstruction at all in this dataset and inherits the consensus.",
        "",
        "## 3. File formats",
        "",
        "Every table is TSV with a single `#`-prefixed header line. Missing values are `.`.",
        "",
        "### `cnv_profile.bed`",
        "",
        "Genome-wide background copy number, i.e. what a caller should reproduce outside the amplicons.",
        "",
        "| Column | Meaning |",
        "|---|---|",
        "| `chrom`, `start`, `end` | 0-based half-open segment, CNVkit segmentation |",
        "| `cn` | absolute copy number, linear scale (AmpliconSuite `*_CNV_CALLS.bed`) |",
        "| `log2` | CNVkit log2 ratio for the same segment (`.cns`) |",
        "| `depth` | mean read depth over the segment (`.cns`) |",
        "| `probes` | number of CNVkit bins in the segment |",
        "| `method`, `arm`, `sample`, `source_file` | provenance |",
        "",
        "> [!NOTE]",
        "> The hg38 AA arm ships no CNVkit tarball, so `log2` / `depth` / `probes` are `.` for runs "
        "> whose primary arm is `aa_hg38`. The CoRAL profile for the same sample, which does carry "
        "> depth, is written to `extra/cnv_profile.coral.<SAMPLE>.bed`.",
        "",
        "### `amplicons.tsv` and `ecdna_events.tsv`",
        "",
        "One row per AmpliconClassifier feature. `ecdna_events.tsv` is the subset with "
        "`classification` in {`ecDNA`, `FAN`}. `expected_class` is the cytogenetically known form "
        "of the line, independent of any reconstruction, so `classification != expected_class` "
        "marks a method-vs-cytogenetics disagreement.",
        "",
        "### `ecdna_segments.bed`",
        "",
        "Sequence edges of the breakpoint graph, i.e. the nodes of the amplicon structure. `cn` is "
        "`PredictedCopyCount` (AA) / `PredictedCN` (CoRAL); `avg_coverage` and `n_reads` are the raw "
        "support. `in_feature` is true when the segment overlaps the classifier's feature intervals; "
        "the graph is a superset of the feature.",
        "",
        "### `ecdna_adjacencies.tsv`",
        "",
        "Breakpoint edges, one row per adjacency, with both breakends as `chrom/pos/strand`. "
        "`edge_type` is `source` / `concordant` / `discordant`; only `discordant` rows are true "
        "structural junctions. `sv_type`, `orientation` and `homology_length` come from the "
        "AmpliconClassifier SV summary. `read_support` is `NumberOfReadPairs` (AA) or "
        "`NumberOfLongReads` (CoRAL) and is not comparable across arms.",
        "",
        "### `ecdna_structures.tsv`",
        "",
        "Decomposed cycles and paths, read from the raw `*_cycles.txt` and enriched with the "
        "AmpliconClassifier annotation where it exists. `structure_type` is `cycle` or `path` "
        "(AA writes both as `Cycle=`, CoRAL splits them); `copy_count` is the estimated abundance "
        "of that structure; `is_cyclic` distinguishes a closed cycle (ecDNA-compatible) from a "
        "linear path; `cycle_class` is the AmpliconClassifier label (`ecDNA-like` / `Rearranged` / "
        "`Linear`), `NA` when the annotated file omits that structure. "
        "`frac_segments_in_feature` is the fraction of the structure's segments inside the feature.",
        "",
        "### `ecdna_genes.tsv`",
        "",
        "Genes carried by each feature with `gene_cn`, the per-gene copy number, plus `truncated` "
        "and `is_canonical_oncogene`.",
        "",
        "### `plots/`",
        "",
        "The published figures, copied verbatim, one PNG and one PDF each, named "
        "`<arm>.<SAMPLE>_<amplicon>[_cycles].<ext>`. `plots/index.tsv` maps every file to its "
        "`arm` / `sample` / `amplicon`, the `features` it contains, and its upstream path.",
        "",
        "| `kind` | What it shows | Arms |",
        "|---|---|---|",
        "| `amplicon_view` | AA-style panel: coverage, copy-number segments, breakpoint arcs, genes |"
        " `coral`, `aa_hg38`, `aa_hg19` |",
        "| `cycle_view` | CycleViz circular decomposition of the reconstructed cycles | `coral` only |",
        "",
        "A run directory carries the figures for every amplicon that yielded a classified feature "
        "in its reconstructions; `consensus/plots/` carries only the `ecDNA` / `FAN` amplicons of "
        "the whole cell line. A run that no reconstruction consumed symlinks `plots/` to its "
        "cell-line `consensus/plots/`.",
        "",
        "### `consensus/*.consensus.*`",
        "",
        "Union across arms. `n_arms_support` counts distinct reconstruction arms (`coral`, `aa_hg38`) "
        "that call the region / junction / gene; `tier` is `core` when every GRCh38 arm calls it and "
        "`supporting` otherwise. Junctions are clustered strand-aware within "
        f"{JUNCTION_TOLERANCE_BP} bp per breakend. Scope differs by table: regions and genes come "
        "from features classified `ecDNA` only, junctions from features classified `ecDNA` or `FAN` "
        "(`feature_classes` records which). hg19 results never enter a consensus table.",
        "",
        "## 4. How to use this as a benchmark",
        "",
        "- Detection recall: does the method report an ecDNA overlapping the `tier=core` rows of "
        "`consensus/COLO320-DM/ecdna_regions.consensus.bed`?",
        "- Junction recall / precision: match called junctions against "
        "`consensus/COLO320-DM/ecdna_adjacencies.consensus.tsv` at `tier=core`, same 100 bp slop.",
        "- Cross-sample robustness: the three DM sublines are independent material sequenced by "
        "three groups at 0.6x to 21x. A method that only clears `tier=core` on `COLO320DM` but not "
        "on `COLO320DM_Hung2021` is depth-limited, not wrong.",
        "- Copy-number accuracy: compare against `cnv_profile.bed` outside the amplicon and against "
        "`ecdna_segments.bed` `cn` inside it.",
        "- Structure / abundance: compare cycle sets against `ecdna_structures.tsv`, weighting by "
        "`copy_count`.",
        "- Negative control: COLO320-HSR should yield no ecDNA. See "
        "[consensus/COLO320-HSR/consensus.md](consensus/COLO320-HSR/consensus.md).",
        "",
        "> [!WARNING]",
        '> There is no experimental ground truth for these cell lines. "Validated" here means '
        "> (a) the cytogenetic form is established by FISH in the original publications, and "
        "> (b) the region / junction / gene is called by more than one independent reconstruction. "
        "> Neither arm is allele-aware: every copy number is total CN, with no haplotype assignment "
        "> and no BAF. Do not report accuracy against these files without stating that caveat.",
        "",
        "## 5. Regenerating",
        "",
        "```bash",
        "python scripts/build_validated_events.py -v",
        "```",
        "",
        "Reads only from `data/COLO320/{coral,aa_hg38,aa_hg19}` and rewrites this tree in place.",
        "",
    ]
    return "\n".join(lines)


# --------------------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("-o", "--outdir", type=Path, default=DATA / "validated_events")
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args()

    features = pd.concat([load_features(a) for a in ARMS], ignore_index=True)
    genes = {a: load_genes(a) for a in ARMS}
    if args.verbose:
        print(f"[load] {len(features)} COLO320 features across {len(ARMS)} arms")

    bundles = {}
    for arm, sample in SAMPLE_FORM:
        bundles[(arm, sample)] = collect_sample(arm, sample, genes[arm], features)
        if args.verbose:
            b = bundles[(arm, sample)]
            print(
                f"[sample] {arm}:{sample}  features={len(b['events'])} "
                f"segments={len(b['segments'])} adjacencies={len(b['adjacencies'])} "
                f"cycles={len(b['structures'])} genes={len(b['genes'])}"
            )

    runs_by_form = defaultdict(list)
    for r in RUNS:
        runs_by_form[r["form"]].append(r)

    for form in ("DM", "HSR"):
        consensus = args.outdir / "consensus" / f"COLO320-{form}"
        build_consensus(form, bundles, consensus, args.verbose)
        (consensus / "consensus.md").write_text(
            consensus_markdown(form, bundles, consensus)
        )

    for run in RUNS:
        mod_dir = args.outdir / run["sample"] / run["modality"]
        consensus = args.outdir / "consensus" / f"COLO320-{run['form']}"
        if run["primary"] is None:
            mod_dir.mkdir(parents=True, exist_ok=True)
            write_inherited_run_dir(mod_dir, run["run"], consensus)
            if args.verbose:
                print(
                    f"  [run] {run['run']}: no reconstruction, inherited from consensus"
                )
        else:
            write_run_dir(mod_dir, run, bundles, args.verbose)
        (mod_dir / f"{run['run']}.md").write_text(run_markdown(run, bundles))

    (args.outdir / "README.md").write_text(root_readme(runs_by_form))
    print(f"[done] wrote {args.outdir}")


if __name__ == "__main__":
    main()
