"""
Read a GRIDSS2 VCF into the universal adjacency and extremity tables.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    numpy, pandas (no VCF library required; the VCF is parsed as text)

Usage:
    from read_gridss import read_gridss, write_gridss
    adj = read_gridss("data/COLO320/my_run/gridss2_08162026/gridss.vcf.gz")
    write_gridss(adj, "data/COLO320/my_run/gridss2_08162026_parsed")

Notes/References:
    Field meanings and both output schemas are documented in README.md.
    GRIDSS2: Cameron et al., Genome Biol 22:202 (2021). doi:10.1186/s13059-021-02423-x
    VCF 4.2 breakend notation: section 5.4 of
      https://samtools.github.io/hts-specs/VCFv4.2.pdf
"""

from __future__ import annotations

import gzip
import logging
import os
import re

import numpy as np
import pandas as pd

from schema import (
    ADJACENCY_COUNTS,
    EXTREMITY_COUNTS,
    select_adjacency_columns,
    select_extremity_columns,
)

log = logging.getLogger(__name__)

# ---- GRIDSS VCF fields ---- #

_VCF_FIXED_COLS = [
    "#CHROM",
    "POS",
    "ID",
    "REF",
    "ALT",
    "QUAL",
    "FILTER",
    "INFO",
    "FORMAT",
]

# INFO keys read per extremity. "flag" is presence-only; "pair" splits a
# two-element value such as CIPOS=-1,2 into <key>_LO and <key>_HI.
INFO_DTYPE = {
    "EVENT": "str",
    "MATEID": "str",
    "HOMSEQ": "str",
    "HOMLEN": "Int64",
    "AS": "Int64",
    "RAS": "Int64",
    "CQ": "float64",
    "MQ": "float64",
    "MQN": "float64",
    "SB": "float64",
    "IMPRECISE": "flag",
    "SELF": "flag",
    "CIPOS": "pair",
    "IHOMPOS": "pair",
}

# FORMAT keys read per extremity, for the selected sample.
FORMAT_DTYPE = {
    "VF": "Int64",
    "BVF": "Int64",
    "REF": "Int64",
    "REFPAIR": "Int64",
    "SR": "Int64",
    "RP": "Int64",
    "IC": "Int64",
    "ASRP": "Int64",
    "ASSR": "Int64",
    "AF": "float64",
    "BQ": "float64",
}

# GRIDSS reference support splits into reads spanning the locus and concordant
# pairs spanning it through their unsequenced insert; the two are disjoint at a
# locus, so #REF is their sum. #NOV is VF, GRIDSS's own fragment deduplication.
_REF_NATIVE = ["REF", "REFPAIR"]

# NB: VCF 4.2 bracket notation, e.g. "G[chr1:1366445[" or "]chr1:1366428]T".
_ALT_BND_RE = re.compile(
    r"^(?P<pre>[ACGTNacgtn]*)"
    r"(?P<bracket>[\[\]])"
    r"(?P<chrom>[^\[\]:]+):(?P<pos>\d+)"
    r"[\[\]]"
    r"(?P<post>[ACGTNacgtn]*)$"
)

# NB: GRIDSS unmated record, e.g. ".CACTGG" (left clip) or "TTTTGT." (right clip).
_ALT_SINGLE_RE = re.compile(
    r"^(?:\.(?P<right>[ACGTNacgtn]+)|(?P<left>[ACGTNacgtn]+)\.)$"
)

# Caller-native fields carried per side with a "-1"/"-2" suffix.
_SIDE_FIELDS = [
    "EID",
    "FILTER",
    "VF",
    "BVF",
    "REF",
    "REFPAIR",
    "TOTAL",
    "VAF",
    "SR",
    "RP",
    "IC",
    "ASRP",
    "ASSR",
    "AS",
    "RAS",
    "BQ",
    "MQ",
    "MQN",
    "SB",
]


def read_gridss(
    vcf_path,
    sample=None,
    pass_only=False,
    min_qual=0.0,
    min_span=200,
    include_unmated=False,
):
    """Read a GRIDSS2 VCF into a one-row-per-adjacency dataframe.

    Mate records linked by ``INFO/MATEID`` are collapsed into one row, with side 1
    the extremity that sorts first by (contig order, position), so the output does
    not depend on VCF record order.

    Args:
        vcf_path: Path to the GRIDSS VCF, plain or bgzipped.
        sample: Sample column to read FORMAT fields from. Defaults to the first
            sample in the VCF.
        pass_only: Keep only adjacencies where both extremities are ``FILTER=PASS``.
        min_qual: Drop adjacencies whose QUAL is below this value.
        min_span: Drop intra-chromosomal adjacencies whose extremities lie closer
            than this many bases apart, keeping rearrangements and discarding
            indel-scale calls. Inter-chromosomal adjacencies are always kept.
            A span of 1 is reference geometry, ``{(chr, x, +), (chr, x+1, -)}``,
            which adds no connectivity to the graph. Set 0 to keep everything.
        include_unmated: Also emit records whose partner extremity could not be
            placed. They are not adjacencies: every ``*-2`` field is NA.

    Returns:
        pandas.DataFrame carrying the universal ``ADJACENCY_COLUMNS`` plus the
        caller-native fields listed in README.md. ``write_gridss`` reduces it to
        the universal schema; keep this frame to filter or inspect afterwards.

    Raises:
        ValueError: ``sample`` is not a sample column of the VCF.
    """
    log.info("reading %s", vcf_path)

    contig_order, samples, n_meta = _read_vcf_header(vcf_path)
    if sample is None:
        sample = samples[0]
    elif sample not in samples:
        raise ValueError(f"sample {sample!r} not in VCF samples {samples}")

    vcf = pd.read_csv(
        vcf_path,
        sep="\t",
        skiprows=n_meta,
        dtype=str,
        na_filter=False,
        usecols=_VCF_FIXED_COLS + [sample],
    )
    log.info("%d VCF records, sample=%s", len(vcf), sample)

    ext = _build_extremities(vcf, sample, contig_order)
    adj = _pair_extremities(ext)
    if include_unmated:
        adj = pd.concat([adj, _unmated_adjacencies(ext)], ignore_index=True)
    adj["SAMPLE"] = sample

    geometry = [
        f"{c}-{i}" for i in (1, 2) for c in ("#CHR", "START", "END", "POS0", "ORIENT")
    ]
    per_side = [f"{c}-{i}" for c in _SIDE_FIELDS if c not in ("VAF",) for i in (1, 2)]
    adj = adj.reindex(
        columns=["AID"]
        + geometry
        + ADJACENCY_COUNTS
        + ["IS_INTRA", "SVLEN", "IS_PASS", "FILTER", "QUAL", "CQ", "VAF"]
        + per_side
        + ["HOMLEN", "HOMSEQ", "IHOMLEN", "INSLEN", "INSSEQ", "IMPRECISE", "SELF"]
        + ["SAMPLE"]
    )

    n_all = len(adj)
    if pass_only:
        adj = adj[adj["IS_PASS"]]
    if min_qual > 0:
        adj = adj[adj["QUAL"] >= min_qual]
    if min_span > 0:
        adj = adj[~adj["IS_INTRA"] | (adj["SVLEN"].abs() >= min_span)]
    if len(adj) != n_all:
        log.info("%d/%d adjacencies kept after filtering", len(adj), n_all)

    adj = adj.sort_values(
        ["#CHR-1", "POS0-1", "#CHR-2", "POS0-2"],
        key=lambda s: s.map(contig_order) if s.name.startswith("#CHR") else s,
        kind="stable",
    ).reset_index(drop=True)

    log.info("%d adjacencies, %d PASS", len(adj), adj["IS_PASS"].sum())
    return adj


def write_gridss(adj_df, out_dir, sample_id=None, prefix="gridss2"):
    """Write the adjacency edge list and its extremity node list as TSVs.

    Both are reduced to the universal schema; caller-native columns are not
    written. See README.md for the two tables.

    Args:
        adj_df: Adjacency table from ``read_gridss``.
        out_dir: Directory to write into; created if absent.
        sample_id: Short sample name used in the file names. Defaults to the part
            of ``adj_df["SAMPLE"]`` before the first dot, e.g. "SRR28996238" from
            "SRR28996238.cs.rmdup.bam".
        prefix: Leading file-name token.

    Returns:
        (adjacency_path, extremity_path).
    """

    def to_extremities():
        """Unpivot to two rows per adjacency, dropping the absent side of an
        unmated record. No adjacency id is carried: one extremity may take part
        in several, so the edge -> node link lives only on the adjacency table."""
        bases, seen = [], set()
        for c in adj_df.columns:
            base = c.rsplit("-", 1)[0]
            if c.endswith(("-1", "-2")) and base not in seen:
                seen.add(base)
                bases.append(base)
        # NB: adjacency-level counts would collide with the per-side ones below.
        shared = [
            c
            for c in adj_df.columns
            if not c.endswith(("-1", "-2")) and c not in ADJACENCY_COUNTS
        ]

        frames = []
        for side in (1, 2):
            part = adj_df[shared].rename(
                columns={c: f"ADJ_{c}" for c in shared if c in seen}
            )
            for base in bases:
                part[base] = adj_df[f"{base}-{side}"].values
            frames.append(part)

        out = pd.concat(frames, ignore_index=True)
        out = out[out["EID"].notna()].reset_index(drop=True)
        out["#REF"] = out[_REF_NATIVE].sum(axis=1)
        out["#NOV"] = out["VF"]
        for col in EXTREMITY_COUNTS:
            out[col] = pd.to_numeric(out[col], errors="coerce").astype("Int64")
        # NB: GRIDSS omits REFPAIR from its own AF for events below
        # 2*maxFragmentSize - minFragmentSize; this keeps one uniform denominator.
        total = out["#NOV"] + out["#REF"]
        out["VAF"] = (out["#NOV"] / total.where(total > 0)).astype("float64")
        return select_extremity_columns(out)

    if sample_id is None:
        sample_id = str(adj_df["SAMPLE"].iloc[0]).split(".")[0]
    os.makedirs(out_dir, exist_ok=True)

    adj_path = os.path.join(out_dir, f"{prefix}.adjacency.{sample_id}.tsv")
    ext_path = os.path.join(out_dir, f"{prefix}.extremity.{sample_id}.tsv")
    select_adjacency_columns(adj_df).to_csv(
        adj_path, sep="\t", index=False, na_rep="NA"
    )
    to_extremities().to_csv(ext_path, sep="\t", index=False, na_rep="NA")

    log.info("wrote %s", adj_path)
    log.info("wrote %s", ext_path)
    return adj_path, ext_path


# ---- VCF reading ---- #


def _read_vcf_header(vcf_path):
    """Return (contig -> index map, sample names, number of ``##`` meta lines)."""
    opener = gzip.open if vcf_path.endswith(".gz") else open
    contigs, samples, n_meta = [], [], 0
    with opener(vcf_path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                n_meta += 1
                if line.startswith("##contig=<ID="):
                    contigs.append(
                        line.split("ID=", 1)[1].split(",", 1)[0].rstrip(">\n")
                    )
            elif line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                break
            else:
                break
    return {c: i for i, c in enumerate(contigs)}, samples, n_meta


def _to_num(series, dtype):
    """Coerce a string series to a numeric dtype, mapping blanks and "." to NA."""
    return pd.to_numeric(series.replace({"": None, ".": None}), errors="coerce").astype(
        dtype
    )


def _build_extremities(vcf, sample, contig_order):
    """Flatten VCF records into one row per extremity, indexed by VCF ID.

    Carries the local geometry, the partner locus decoded from the ALT bracket
    notation, and every field in ``INFO_DTYPE`` / ``FORMAT_DTYPE``.
    """

    def parse_info(s):
        out = {}
        for item in s.split(";"):
            key, _, value = item.partition("=")
            out[key] = value
        return out

    ext = pd.DataFrame(index=vcf["ID"].values)
    ext["#CHR"] = vcf["#CHROM"].values
    ext["POS0"] = vcf["POS"].astype(np.int64).values - 1
    ext["QUAL"] = _to_num(vcf["QUAL"], "float64").values
    ext["FILTER"] = vcf["FILTER"].values

    alt = _parse_alt(vcf["REF"].values, vcf["ALT"].values)
    for col in alt.columns:
        ext[col] = alt[col].values

    blank = pd.Series("", index=ext.index)
    info = pd.DataFrame.from_records(
        vcf["INFO"].map(parse_info).tolist(), index=ext.index
    )
    for key, dtype in INFO_DTYPE.items():
        col = info.get(key, blank)
        if dtype == "str":
            ext[key] = col.fillna("")
        elif dtype == "flag":
            # NB: a flag carries no value; parse_info stores "", absence stays NaN.
            ext[key] = info[key].notna().values if key in info.columns else False
        elif dtype == "pair":
            parts = col.fillna("").str.split(",", expand=True).reindex(columns=range(2))
            ext[f"{key}_LO"] = _to_num(parts[0], "Int64")
            ext[f"{key}_HI"] = _to_num(parts[1], "Int64")
        else:
            ext[key] = _to_num(col, dtype)

    fmt = vcf[sample].str.split(":", expand=True)
    fmt.columns = vcf["FORMAT"].iloc[0].split(":")[: fmt.shape[1]]
    fmt.index = ext.index
    for key, dtype in FORMAT_DTYPE.items():
        # NB: FORMAT/AF is Number=A; GRIDSS emits a single ALT so take the first value.
        ext[key] = _to_num(fmt.get(key, blank).str.split(",").str[0], dtype)

    # NB: CIPOS is a signed offset pair around POS; widen the 0-based interval by it.
    ext["START"] = (ext["POS0"] + ext["CIPOS_LO"].fillna(0)).astype(np.int64)
    ext["END"] = (ext["POS0"] + 1 + ext["CIPOS_HI"].fillna(0)).astype(np.int64)
    ext["IHOMLEN"] = (ext["IHOMPOS_HI"] - ext["IHOMPOS_LO"]).astype("Int64")
    ext["TOTAL"] = ext["VF"].fillna(0) + ext["REF"].fillna(0) + ext["REFPAIR"].fillna(0)
    ext["VAF"] = ext["AF"]
    ext["CHR_ORDER"] = ext["#CHR"].map(contig_order).astype("Int64")

    n_mated = ext["MATEID"].ne("").sum()
    log.info("%d mated, %d unmated extremities", n_mated, len(ext) - n_mated)
    return ext


def _parse_alt(ref_values, alt_values):
    """Decode VCF ALT bracket strings into orientations, partner locus and insertion.

    Returns a frame with ``ORIENT`` (local, RCK convention), ``INSSEQ``, ``INSLEN``
    and ``IS_UNMATED``.
    """
    orient, insseq, unmated = [], [], []
    for ref, alt in zip(ref_values, alt_values, strict=True):
        m = _ALT_BND_RE.match(alt)
        if m is not None:
            # NB: VCF 4.2 5.4 -- an ALT leading with the REF base means the local
            # segment ends here, which is RCK "+".
            if m.group("pre"):
                orient.append("+")
                insseq.append(m.group("pre")[len(ref) :])
            else:
                orient.append("-")
                post = m.group("post")
                insseq.append(post[: len(post) - len(ref)])
            unmated.append(False)
            continue

        s = _ALT_SINGLE_RE.match(alt)
        if s is None:
            orient.append("")
            insseq.append("")
        elif s.group("right") is not None:
            # NB: ".SEQ" clips leftward, so the segment starts here.
            orient.append("-")
            insseq.append(s.group("right"))
        else:
            orient.append("+")
            left = s.group("left")
            insseq.append(left[: len(left) - len(ref)])
        unmated.append(True)

    out = pd.DataFrame({"ORIENT": orient, "INSSEQ": insseq, "IS_UNMATED": unmated})
    out["INSLEN"] = out["INSSEQ"].str.len().astype("Int64")
    return out


# ---- adjacency assembly ---- #


def _pair_extremities(ext):
    """Collapse mated extremity rows into one adjacency row per mate pair.

    Side 1 is the extremity that sorts first by (contig order, position, id), so
    each adjacency's orientation is independent of VCF record order.
    """
    mated = ext[ext["MATEID"].ne("") & ~ext["IS_UNMATED"]]
    known = mated["MATEID"].isin(mated.index)
    if not known.all():
        log.warning("dropping %d extremities with unresolved MATEID", (~known).sum())
    mated = mated[known]

    key = list(
        zip(mated["CHR_ORDER"].fillna(-1), mated["POS0"], mated.index, strict=True)
    )
    mate_key = pd.Series(key, index=mated.index).reindex(mated["MATEID"].values).values
    is_side1 = np.array([k <= mk for k, mk in zip(key, mate_key, strict=True)])

    left = mated[is_side1]
    right = mated.loc[left["MATEID"].values]
    log.info("%d adjacencies from %d mated extremities", len(left), len(mated))
    return _assemble(left, right)


def _unmated_adjacencies(ext):
    """Return unmated extremities as rows whose side-2 fields are all NA."""
    sgl = ext[ext["IS_UNMATED"]]
    log.info("adding %d unmated extremities", len(sgl))
    # NB: an all-NA partner frame on a null index, so no *-2 field aliases side 1.
    return _assemble(sgl, sgl.iloc[:0].reindex(pd.Index([pd.NA] * len(sgl))))


def _assemble(left, right):
    """Build the adjacency frame from aligned side-1 / side-2 extremity frames."""
    out = pd.DataFrame(index=range(len(left)))
    out["AID"] = np.where(left["EVENT"].values != "", left["EVENT"].values, left.index)

    for i, side in ((1, left), (2, right)):
        for col in ("#CHR", "START", "END", "POS0", "ORIENT"):
            out[f"{col}-{i}"] = side[col].values
        for col in _SIDE_FIELDS:
            out[f"{col}-{i}"] = side.index.values if col == "EID" else side[col].values

    out["IS_INTRA"] = out["#CHR-1"].eq(out["#CHR-2"])
    out["SVLEN"] = np.where(out["IS_INTRA"], out["POS0-2"] - out["POS0-1"], np.nan)
    out["QUAL"] = left["QUAL"].values
    out["CQ"] = left["CQ"].values
    out["FILTER"] = [
        ";".join(sorted((set(a.split(";")) | set(b.split(";"))) - {""}))
        for a, b in zip(
            out["FILTER-1"].fillna(""), out["FILTER-2"].fillna(""), strict=True
        )
    ]
    out["IS_PASS"] = out["FILTER"].eq("PASS")
    out["VAF"] = out[["VAF-1", "VAF-2"]].mean(axis=1)
    for col in ("HOMLEN", "HOMSEQ", "IHOMLEN", "INSLEN", "INSSEQ", "IMPRECISE", "SELF"):
        out[col] = left[col].values

    # NB: VF is a property of the adjacency, so GRIDSS writes the same count on
    # both of its records; take side 1 and check side 2 where it exists.
    a, b = out["VF-1"], out["VF-2"]
    paired = a.notna() & b.notna()
    if not a[paired].equals(b[paired]):
        raise ValueError("VF-1 and VF-2 disagree; input is malformed")
    out["#NOV"] = a
    for col in ADJACENCY_COUNTS:
        out[col] = pd.to_numeric(out[col], errors="coerce").astype("Int64")
    return out


if __name__ == "__main__":
    import sys

    logging.basicConfig(
        level=logging.INFO, format="%(levelname)s %(name)s: %(message)s"
    )
    adj = read_gridss(sys.argv[1], pass_only=len(sys.argv) > 2)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    print(adj.head(20))
