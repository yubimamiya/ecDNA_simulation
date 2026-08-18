"""
Read a GRIDSS2 VCF into the universal adjacency table.

Author: Runpeng Luo (2026-08-17)

Dependencies:
    numpy, pandas (no VCF library required; the VCF is parsed as text)

Usage:
    from read_gridss import read_gridss
    adj = read_gridss("data/COLO320/my_run/gridss2_SRR28996238_raw/gridss.vcf.gz")

Notes/References:
    This reader reports every adjacency that passes the caller's own quality
    fields and nothing else. Merging co-located extremities, dropping self-loops
    and writing the two tables are caller-independent steps in io_adjacency.py.
    Field meanings and both output schemas are documented in README.md.
    GRIDSS2: Cameron et al., Genome Biol 22:202 (2021). doi:10.1186/s13059-021-02423-x
    VCF 4.2 breakend notation: section 5.4 of
      https://samtools.github.io/hts-specs/VCFv4.2.pdf
"""

from __future__ import annotations

import gzip
import io
import logging
import re

import numpy as np
import pandas as pd

from schema import ADJACENCY_COUNTS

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

# NB: VCF 4.2 bracket notation, e.g. "G[chr1:1366445[" or "]chr1:1366428]T".
_ALT_BND_RE = re.compile(
    r"^(?P<pre>[ACGTNacgtn]*)"
    r"(?P<bracket>[\[\]])"
    r"(?P<chrom>[^\[\]:]+):(?P<pos>\d+)"
    r"[\[\]]"
    r"(?P<post>[ACGTNacgtn]*)$"
)

# NB: GRIDSS single breakend, e.g. ".CACTGG" (left clip) or "TTTTGT." (right clip).
_ALT_SINGLE_RE = re.compile(
    r"^(?:\.(?P<right>[ACGTNacgtn]+)|(?P<left>[ACGTNacgtn]+)\.)$"
)

# Fields carried per side with a "-1"/"-2" suffix. The first block is the
# universal per-side evidence io_adjacency.py builds the node list from; the rest
# is caller-native and travels along for inspection.
_SIDE_FIELDS = [
    "EID",
    "#REF",
    "#NOV",
    "VAF",
    "FILTER",
    "QUAL",
    "VF",
    "BVF",
    "REF",
    "REFPAIR",
    "AF",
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
    pass_only=True,
    min_as=1,
    min_ras=1,
    include_single_breakend=False,
    chunksize=250_000,
):
    """Read a GRIDSS2 VCF into a one-row-per-adjacency dataframe.

    Mate records linked by ``INFO/MATEID`` are collapsed into one row, with side 1
    the extremity that sorts first by (contig order, position), so the output does
    not depend on VCF record order.

    Filtering here is on the caller's own quality fields only. Geometry-based
    refinement -- merging extremities too close to be distinct, and the
    indel-scale adjacencies that collapse to a self-loop when they are -- is
    ``io_adjacency.refine_extremities``, so it happens the same way for every
    caller.

    Args:
        vcf_path: Path to the GRIDSS VCF, plain or bgzipped.
        sample: Sample column to read FORMAT fields from. Defaults to the first
            sample in the VCF.
        pass_only: Keep only adjacencies where both extremities are
            ``FILTER=PASS``. The only quality switch, deliberately: GRIDSS filters
            at call time and records the verdict in FILTER, so PASS is its own
            default call set. Off by default so the reader stays lossless. Filter
            on ``QUAL-1`` / ``QUAL-2`` afterwards if you want a stricter cut.
        min_as: Require at least this many assemblies supporting the breakpoint
            from the local breakend (``INFO/AS``), on both records.
        min_ras: The same for assemblies from the remote breakend (``INFO/RAS``).
            With ``min_as``, ``1``/``1`` is the GRIDSS manual's "assemblies from
            both sides of the breakpoint", its high-quality tier. Single breakends
            are exempt: ``AS``/``RAS`` count breakpoint assemblies and are 0 on
            every one of them.
        include_single_breakend: Also emit GRIDSS single breakends, the calls whose
            partner locus could not be placed. They are not adjacencies: every
            ``*-2`` field is NA.
        chunksize: VCF records parsed per batch. Bounds peak memory; it does not
            change the result, since extremities are paired after all batches.

    Returns:
        pandas.DataFrame carrying the universal ``ADJACENCY_COLUMNS``, the
        per-side ``POS0``/``#REF``/``#NOV``/``VAF`` the node list is built from,
        and the caller-native fields listed in README.md. ``write_adjacency``
        reduces it to the universal schema; keep this frame to filter or inspect
        afterwards.

    Raises:
        ValueError: ``sample`` is not a sample column of the VCF.
    """
    log.info("reading %s", vcf_path)

    contig_order, samples, _ = _read_vcf_header(vcf_path)
    if sample is None:
        sample = samples[0]
    elif sample not in samples:
        raise ValueError(f"sample {sample!r} not in VCF samples {samples}")

    usecols = _VCF_FIXED_COLS + [sample]
    parts, n_records = [], 0
    with _record_stream(
        vcf_path, _record_predicate(pass_only, min_as, min_ras)
    ) as stream:
        for chunk in pd.read_csv(
            stream,
            sep="\t",
            dtype=str,
            na_filter=False,
            usecols=usecols,
            chunksize=chunksize,
        ):
            n_records += len(chunk)
            parts.append(_build_extremities(chunk, sample, contig_order))
    log.info("%d VCF records read, sample=%s", n_records, sample)

    if not parts:
        empty = pd.DataFrame({c: pd.Series(dtype=str) for c in usecols})
        parts.append(_build_extremities(empty, sample, contig_order))
    ext = pd.concat(parts) if len(parts) > 1 else parts[0]
    del parts

    n_mated = ext["MATEID"].ne("").sum()
    log.info("%d mated extremities, %d single breakends", n_mated, len(ext) - n_mated)
    adj = _pair_extremities(ext)
    if include_single_breakend:
        adj = pd.concat([adj, _single_breakend_adjacencies(ext)], ignore_index=True)
    adj["SAMPLE"] = sample

    geometry = [
        f"{c}-{i}" for i in (1, 2) for c in ("#CHR", "START", "END", "POS0", "ORIENT")
    ]
    per_side = [f"{c}-{i}" for c in _SIDE_FIELDS for i in (1, 2)]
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
    if min_as > 0 or min_ras > 0:
        # NB: min over the sides skips NA, so a single breakend is not tested.
        breakpoint_only = adj["EID-2"].notna()
        adj = adj[
            ~breakpoint_only
            | (
                (adj[["AS-1", "AS-2"]].min(axis=1) >= min_as)
                & (adj[["RAS-1", "RAS-2"]].min(axis=1) >= min_ras)
            )
        ]
    if len(adj) != n_all:
        log.info("%d/%d adjacencies kept after filtering", len(adj), n_all)

    adj = adj.sort_values(
        ["#CHR-1", "POS0-1", "#CHR-2", "POS0-2"],
        key=lambda s: s.map(contig_order) if s.name.startswith("#CHR") else s,
        kind="stable",
    ).reset_index(drop=True)

    log.info("%d adjacencies, %d PASS", len(adj), adj["IS_PASS"].sum())
    return adj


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


class _RecordStream(io.RawIOBase):
    """Byte stream of the ``#CHROM`` line plus the records a predicate keeps.

    Handed to ``pandas.read_csv`` in place of the path so that records rejected
    on their raw text are never tokenised, boxed or held. The ``##`` meta block
    is consumed here, so the reader needs no ``skiprows``.
    """

    def __init__(self, handle, keep):
        self._handle = handle
        self._lines = self._select(handle, keep)
        self._buf = b""

    @staticmethod
    def _select(handle, keep):
        for line in handle:
            if line.startswith(b"#CHROM"):
                yield line
                break
            if not line.startswith(b"##"):
                return
        if keep is None:
            yield from handle
        else:
            yield from filter(keep, handle)

    def readable(self):
        return True

    def readinto(self, buf):
        want = len(buf)
        while len(self._buf) < want:
            line = next(self._lines, None)
            if line is None:
                break
            self._buf += line
        out, self._buf = self._buf[:want], self._buf[want:]
        buf[: len(out)] = out
        return len(out)

    def close(self):
        self._handle.close()
        super().close()


def _record_stream(vcf_path, keep, buffer_size=1 << 20):
    """Open ``vcf_path``, plain or bgzipped, as a filtered record byte stream."""
    opener = gzip.open if str(vcf_path).endswith(".gz") else open
    return io.BufferedReader(
        _RecordStream(opener(vcf_path, "rb"), keep), buffer_size=buffer_size
    )


def _info_int(info, key, default=0):
    """Read an integer INFO key out of the raw INFO field.

    Args:
        info: The record's INFO field, as bytes.
        key: Key name, as bytes, without the "=".
        default: Returned when the key is absent or unparseable.

    Returns:
        The integer value, or ``default``.
    """
    start = info.find(b";" + key + b"=")
    if start >= 0:
        start += len(key) + 2
    elif info.startswith(key + b"="):
        start = len(key) + 1
    else:
        return default
    end = info.find(b";", start)
    try:
        return int(info[start:end] if end >= 0 else info[start:])
    except ValueError:
        return default


def _record_predicate(pass_only, min_as=0, min_ras=0):
    """Build the per-line record filter, or None when nothing can be dropped.

    Evaluated one record at a time, as ``libgridss.R:passes_final_filters`` does.
    Its per-record verdict extends to the whole adjacency the way GRIDSS's does --
    ``gridss_somatic_filter`` follows every filtering step with
    ``vcf[is.na(MATEID) | MATEID %in% names(vcf)]``, and here dropping one record
    leaves its mate with an unresolved MATEID, which ``_pair_extremities`` drops.
    So a breakpoint survives iff both its records do.

    NB: the AS/RAS test skips a record with no MATEID. AS and RAS count breakpoint
    assemblies, so they are 0 on every single breakend; testing them there would
    delete the lot.
    """
    if not pass_only and min_as <= 0 and min_ras <= 0:
        return None

    def keep(line):
        # NB: the substring test rejects almost every line without splitting it.
        if pass_only and b"\tPASS\t" not in line:
            return False
        fields = line.split(b"\t", 8)
        if pass_only and fields[6] != b"PASS":
            return False
        info = fields[7]
        if b"MATEID=" in info:
            if _info_int(info, b"AS") < min_as or _info_int(info, b"RAS") < min_ras:
                return False
        return True

    return keep


def _to_num(series, dtype):
    """Coerce a string series to a numeric dtype, mapping blanks and "." to NA."""
    return pd.to_numeric(series.replace({"": None, ".": None}), errors="coerce").astype(
        dtype
    )


def _parse_info(s, wanted=frozenset(INFO_DTYPE)):
    """Parse one INFO string into a dict of the keys ``INFO_DTYPE`` names.

    GRIDSS writes some fifty INFO keys per record, most of them per-assembly
    diagnostics; keeping only the read keys is what makes one row cost a handful
    of entries instead of a full dict.
    """
    out = {}
    for item in s.split(";"):
        key, _, value = item.partition("=")
        if key in wanted:
            out[key] = value
    return out


def _parse_sample(column, format_spec, index):
    """Parse the sample column into a frame of the ``FORMAT_DTYPE`` keys.

    Args:
        column: The per-record sample values, colon-separated.
        format_spec: The record's FORMAT string, naming the fields positionally.
        index: Index for the returned frame.

    Returns:
        DataFrame of the read keys as raw strings; keys the VCF does not carry
        are absent.
    """
    wanted = [(k, i) for i, k in enumerate(format_spec.split(":")) if k in FORMAT_DTYPE]

    def parse(s):
        parts = s.split(":")
        return {k: parts[i] for k, i in wanted if i < len(parts)}

    return pd.DataFrame.from_records(
        map(parse, column), index=index, columns=[k for k, _ in wanted]
    )


def _build_extremities(vcf, sample, contig_order):
    """Flatten VCF records into one row per extremity, indexed by VCF ID.

    Carries the local geometry, the partner locus decoded from the ALT bracket
    notation, and every field in ``INFO_DTYPE`` / ``FORMAT_DTYPE``. Called once
    per read chunk; nothing here looks across records.
    """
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
        map(_parse_info, vcf["INFO"]), index=ext.index, columns=list(INFO_DTYPE)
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

    format_spec = vcf["FORMAT"].iat[0] if len(vcf) else ""
    fmt = _parse_sample(vcf[sample], format_spec, ext.index)
    for key, dtype in FORMAT_DTYPE.items():
        # NB: FORMAT/AF is Number=A; GRIDSS emits a single ALT so take the first value.
        ext[key] = _to_num(fmt.get(key, blank).str.split(",", n=1).str[0], dtype)
    del fmt, info

    # NB: CIPOS is a signed offset pair around POS; widen the 0-based interval by it.
    ext["START"] = (ext["POS0"] + ext["CIPOS_LO"].fillna(0)).astype(np.int64)
    ext["END"] = (ext["POS0"] + 1 + ext["CIPOS_HI"].fillna(0)).astype(np.int64)
    ext["IHOMLEN"] = (ext["IHOMPOS_HI"] - ext["IHOMPOS_LO"]).astype("Int64")
    ext = ext.drop(columns=["CIPOS_LO", "CIPOS_HI", "IHOMPOS_LO", "IHOMPOS_HI"])
    ext["CHR_ORDER"] = ext["#CHR"].map(contig_order).astype("Int64")

    # NB: reads spanning the locus and concordant pairs spanning it through their
    # unsequenced insert are disjoint at a locus, so #REF is their sum.
    ext["#REF"] = (ext["REF"].fillna(0) + ext["REFPAIR"].fillna(0)).astype("Int64")
    ext["#NOV"] = ext["VF"]
    # NB: GRIDSS omits REFPAIR from its own AF for events below
    # 2*maxFragmentSize - minFragmentSize; this keeps one uniform denominator.
    total = ext["#NOV"] + ext["#REF"]
    ext["VAF"] = (ext["#NOV"] / total.where(total > 0)).astype("float64")
    return ext


def _parse_alt(ref_values, alt_values):
    """Decode VCF ALT bracket strings into orientations, partner locus and insertion.

    Returns a frame with ``ORIENT`` (local, RCK convention), ``INSSEQ``, ``INSLEN``
    and ``IS_SINGLE_BREAKEND``, the last flagging GRIDSS's ".SEQ" / "SEQ." form.
    """
    orient, insseq, single = [], [], []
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
            single.append(False)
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
        single.append(True)

    # NB: dtypes are explicit so an empty chunk still carries string columns.
    out = pd.DataFrame(
        {
            "ORIENT": pd.Series(orient, dtype=str),
            "INSSEQ": pd.Series(insseq, dtype=str),
            "IS_SINGLE_BREAKEND": pd.Series(single, dtype=bool),
        }
    )
    out["INSLEN"] = out["INSSEQ"].str.len().astype("Int64")
    return out


# ---- adjacency assembly ---- #


def _pair_extremities(ext):
    """Collapse mated extremity rows into one adjacency row per mate pair.

    Side 1 is the extremity that sorts first by (contig order, position, id), so
    each adjacency's orientation is independent of VCF record order.
    """
    mated = ext[ext["MATEID"].ne("") & ~ext["IS_SINGLE_BREAKEND"]]
    known = mated["MATEID"].isin(mated.index)
    if not known.all():
        log.warning("dropping %d extremities with unresolved MATEID", (~known).sum())
        mated = mated[known]

    # NB: rank each record against its mate on (contig, position, id) columnwise;
    # a list of key tuples costs more than the frame it ranks.
    row = pd.Series(np.arange(len(mated)), index=mated.index)
    mate = row.reindex(mated["MATEID"].values).to_numpy()
    order = mated["CHR_ORDER"].fillna(-1).to_numpy(dtype=np.int64)
    pos = mated["POS0"].to_numpy(dtype=np.int64)
    eid = mated.index.to_numpy(dtype=object)
    tied = order == order[mate]
    is_side1 = (order < order[mate]) | (
        tied
        & ((pos < pos[mate]) | ((pos == pos[mate]) & (eid <= eid[mate]).astype(bool)))
    )

    left = mated[is_side1]
    right = mated.loc[left["MATEID"].values]
    log.info("%d adjacencies from %d mated extremities", len(left), len(mated))
    return _assemble(left, right)


def _single_breakend_adjacencies(ext):
    """Return single breakends as rows whose side-2 fields are all NA."""
    sgl = ext[ext["IS_SINGLE_BREAKEND"]]
    log.info("adding %d single breakends", len(sgl))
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
    # NB: a few dozen FILTER combinations recur over the whole file; memoise them.
    merged = {}

    def merge_filter(a, b):
        union = merged.get((a, b))
        if union is None:
            union = ";".join(sorted((set(a.split(";")) | set(b.split(";"))) - {""}))
            merged[a, b] = union
        return union

    out["FILTER"] = [
        merge_filter(a, b)
        for a, b in zip(
            out["FILTER-1"].fillna(""), out["FILTER-2"].fillna(""), strict=True
        )
    ]
    out["IS_PASS"] = out["FILTER"].eq("PASS")
    out["VAF"] = out[["VAF-1", "VAF-2"]].mean(axis=1)
    for col in ("HOMLEN", "HOMSEQ", "IHOMLEN", "INSLEN", "INSSEQ", "IMPRECISE", "SELF"):
        out[col] = left[col].values

    # NB: VF is per record, not per adjacency; take the side supported by fewer
    # fragments. Both sides stay on the frame as #NOV-1 / #NOV-2.
    a, b = out["VF-1"], out["VF-2"]
    disagree = (a.notna() & b.notna() & a.ne(b)).sum()
    if disagree:
        log.info("%d adjacencies whose two records disagree on VF", disagree)
    out["#NOV"] = out[["VF-1", "VF-2"]].min(axis=1)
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
