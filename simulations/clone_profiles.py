"""clone_profiles.py: per-clone allele-specific copy-number profiles, the HATCHet stand-in.

RCK (Aganezov & Raphael 2020) does not unmix bulk data. It takes per-clone allele-specific
segment copy numbers from an upstream caller such as HATCHet and infers the karyotypes that
explain them. This module supplies that input for ``subgraph_construct.py --clone-profiles``.

Two sources, one table
----------------------
``load_truth_profiles(run_dir, sample)``
    The simulator's ``truth/rck/rck.scnt.tsv`` (per-clone copy numbers with every clone's
    ecDNA copies folded in, ``simulations/src/writers.py::_clone_cn_with_ecdna``) and the
    ``U`` column (cell fraction) of ``truth/proportions.tsv``. **This is a deliberate
    stand-in for HATCHet and the only place the pipeline reads ``truth/``.** It treats the
    simulated clones' profiles as if HATCHet had inferred them exactly, so results on it are
    optimistic (no rounding, no ``cnmax`` cap, no clone averaging in high-copy amplicons).
``load_hatchet_profiles(best_seg_ucn, sample)``
    HATCHet's ``best.seg.ucn`` (``cn_<clone>`` = ``A|B``, ``u_<clone>``), for real data.

Both return a long table ``chrom, start, end, clone, u, cn_A, cn_B`` with 1-based inclusive
coordinates (RCK's segment convention), tumor clones only (the normal clone is dropped:
RCK models tumor clones only).

The phase frame
---------------
``rck.scnt.tsv`` is in the *true* haplotype frame. HATCHet's allele-specific copy numbers are
in the frame of the phased SNP counts it reads, which here is the *observed* frame of ``obs/``:
its A/B orientation flips independently in every phase block. Handing RCK the true frame would
leak the phase it has to infer, so the table is re-expressed in the observed frame first:

``observed_frame_blocks(table, snp_idx, block_size, spans)``
    For every phase block, which of the two frames the observed SNP counts support: the
    log-likelihood ratio of the counts under the expected bulk BAF (normal plus tumor clones,
    weighted by ``u``) and under its mirror image. It uses ``obs/`` SNP counts and the
    profile only, the way HATCHet's BAF does; it does not read ``truth/phasing.tsv`` and
    does not use the junction-vote orientation of ``phase_blocks.tsv``.
``to_observed_frame(table, blocks)``
    Swaps A and B in the blocks whose observed frame is flipped.

RCK's fragment flip (``FRAGMENT_ALLELE``, one per phase block, shared by all clones) then has
to recover the phase, as in the paper. ``verify_subgraph.py`` checks the inferred frame against
``truth/phasing.tsv`` afterwards; that check never feeds back.
"""

import ast
import math
import os

import numpy as np
import pandas as pd

COLUMNS = ['chrom', 'start', 'end', 'clone', 'u', 'cn_A', 'cn_B']
NORMAL = 'normal'


def parse_cn_extra(extra):
    """{clone: (A, B)} from an RCK segment ``extra`` field (``cn={'clone1': {'A': 1, 'B': 2}};...``)."""
    for entry in str(extra).split(';'):
        key, _, value = entry.partition('=')
        if key.strip() == 'cn':
            data = ast.literal_eval(value)
            return {str(c): (int(v['A']), int(v['B'])) for c, v in data.items()}
    raise ValueError(f"no cn= entry in extra field: {extra!r}")


def tumor_samples(proportions):
    """Tumor sample names of truth/proportions.tsv (KIND = clone), in file order."""
    p = proportions[proportions['KIND'] == 'clone']
    return [s for s in pd.unique(p['SAMPLE'].astype(str)) if s != NORMAL]


def clone_fractions(proportions, sample=None, include_normal=False):
    """{clone: U} of one sample (default: the first tumor sample), from truth/proportions.tsv."""
    samples = tumor_samples(proportions)
    if not samples:
        raise ValueError("proportions.tsv has no tumor sample")
    sample = samples[0] if sample is None else sample
    if sample not in samples:
        raise ValueError(f"sample {sample!r} not among the tumor samples {samples}")
    p = proportions[(proportions['KIND'] == 'clone') & (proportions['SAMPLE'].astype(str) == sample)]
    return {str(c): float(u) for c, u in zip(p['ID'], p['U']) if include_normal or str(c) != NORMAL}, sample


def load_truth_profiles(run_dir, sample=None, include_normal=False):
    """Per-clone copy numbers from truth/rck/rck.scnt.tsv and U from truth/proportions.tsv.

    The HATCHet stand-in; the only use of truth/ in the pipeline (module docstring). Returns
    the long table (COLUMNS) in the true haplotype frame, tumor clones only unless
    ``include_normal`` (used for the expected BAF of the frame check). ``table.attrs['sample']``
    is the sample the fractions come from."""
    truth = os.path.join(run_dir, 'truth')
    scnt = pd.read_csv(os.path.join(truth, 'rck', 'rck.scnt.tsv'), sep='\t')
    prop = pd.read_csv(os.path.join(truth, 'proportions.tsv'), sep='\t')
    u, sample = clone_fractions(prop, sample, include_normal)
    rows = []
    for chrom, start, end, extra in zip(scnt['chr'], scnt['start'], scnt['end'], scnt['extra']):
        cn = parse_cn_extra(extra)
        missing = set(u) - set(cn)
        if missing:
            raise ValueError(f"rck.scnt.tsv row {chrom}:{start}-{end} has no copy numbers for {sorted(missing)}")
        for clone in u:
            a, b = cn[clone]
            rows.append((str(chrom), int(start), int(end), clone, u[clone], a, b))
    table = pd.DataFrame(rows, columns=COLUMNS)
    table.attrs['sample'] = sample
    return table


def load_hatchet_profiles(best_seg_ucn, sample=None, include_normal=False):
    """The same table from HATCHet's best.seg.ucn (cn_<clone> = 'A|B', u_<clone>).

    HATCHet coordinates are 0-based half-open; they become 1-based inclusive (start + 1, end)."""
    seg = pd.read_csv(best_seg_ucn, sep='\t')
    if 'SAMPLE' in seg:
        names = seg['SAMPLE'].astype(str)
        sample = names.iloc[0] if sample is None else sample
        if not (names == sample).any():
            raise ValueError(f"sample {sample!r} not in {best_seg_ucn}")
        seg = seg[names == sample]
    clones = [c[3:] for c in seg.columns if c.startswith('cn_')]
    rows = []
    for rec in seg.to_dict('records'):
        for clone in clones:
            if clone == NORMAL and not include_normal:
                continue
            a, b = (int(x) for x in str(rec['cn_' + clone]).split('|'))
            rows.append((str(rec['#CHR']), int(rec['START']) + 1, int(rec['END']), clone,
                         float(rec['u_' + clone]), a, b))
    table = pd.DataFrame(rows, columns=COLUMNS)
    table['chrom'] = table['chrom'].where(table['chrom'].str.startswith('chr'), 'chr' + table['chrom'])
    table.attrs['sample'] = sample
    return table


# ---------------------------------------------------------------------------
# lookups on a profile table
# ---------------------------------------------------------------------------

def clones_of(table):
    """Clone ids in table order."""
    return list(pd.unique(table['clone']))


def rows_by_chrom(table):
    """{chrom: (starts, ends, {clone: (A array, B array)})}, rows sorted by start, for interval lookups."""
    out = {}
    clones = clones_of(table)
    for chrom, t in table.groupby('chrom', sort=False):
        first = t[t['clone'] == clones[0]].sort_values('start')
        starts, ends = first['start'].to_numpy(), first['end'].to_numpy()
        cn = {}
        for clone in clones:
            c = t[t['clone'] == clone].sort_values('start')
            if not (np.array_equal(c['start'].to_numpy(), starts) and np.array_equal(c['end'].to_numpy(), ends)):
                raise ValueError(f"clone {clone} has different segments than {clones[0]} on {chrom}")
            cn[clone] = (c['cn_A'].to_numpy(), c['cn_B'].to_numpy())
        out[chrom] = (starts, ends, cn)
    return out


def change_points(index, chrom):
    """Positions b where some clone's (A, B) differs between b and b + 1 (or a row has no neighbour).

    Row ends next to a gap count as change points too, since the copy number is unknown beyond."""
    if chrom not in index:
        return np.array([], dtype=np.int64)
    starts, ends, cn = index[chrom]
    out = []
    for i in range(len(starts) - 1):
        gap = starts[i + 1] != ends[i] + 1
        diff = any(cn[c][0][i] != cn[c][0][i + 1] or cn[c][1][i] != cn[c][1][i + 1] for c in cn)
        if gap or diff:
            out.append(int(ends[i]))
            if gap:
                out.append(int(starts[i + 1]) - 1)
    return np.unique(np.array(out, dtype=np.int64))


def interval_cn(index, chrom, start, end):
    """{clone: (A, B)} for [start, end] (1-based inclusive): the row overlapping it most.

    Returns (cn, overlap_fraction); without any overlapping row the nearest row on the
    chromosome is used and overlap_fraction is 0. None when the chromosome has no rows."""
    if chrom not in index:
        return None, 0.0
    starts, ends, cn = index[chrom]
    ov = np.minimum(ends, end) - np.maximum(starts, start) + 1
    if (ov > 0).any():
        i = int(np.argmax(ov))
        frac = float(ov[i]) / (end - start + 1)
    else:
        dist = np.where(ends < start, start - ends, starts - end)
        i, frac = int(np.argmin(dist)), 0.0
    return {c: (int(cn[c][0][i]), int(cn[c][1][i])) for c in cn}, frac


# ---------------------------------------------------------------------------
# the observed phase frame
# ---------------------------------------------------------------------------

def block_index(pos, block_size):
    """Phase block of a 1-based position, as the simulator assigns them ((pos - 1) // size).
    0 means one block per chromosome."""
    return 0 if block_size <= 0 else (int(pos) - 1) // block_size


def block_name(chrom, pos, block_size):
    return f"{chrom}:{block_index(pos, block_size)}" if block_size > 0 else chrom


def observed_frame_blocks(index_with_normal, u_with_normal, snp_idx, block_size, spans, counts=None):
    """Observed frame of every phase block touched by ``spans`` (chrom, start, end), 1-based.

    For each span piece the expected bulk BAF in the true frame is
    p = sum_k u_k B_k / sum_k u_k (A_k + B_k) over the normal and tumor clones. Observed
    counts (a, b) support the true frame by (b - a) * logit(p) (the binomial log-likelihood
    ratio against the mirrored BAF 1 - p). Summed over the block's pieces: > 0 keeps the
    frame (flip 1), < 0 means the observed frame is the mirror (flip -1), 0 (balanced copy
    numbers or no SNPs) is undecidable and keeps the frame (flip 1, status 'undetermined').

    ``counts(chrom, lo0, hi0)`` returns (n, A, B) for SNPs with lo0 <= POS0 < hi0; by default
    subgraph_construct.allele_counts on ``snp_idx``. Returns a DataFrame
    phase_block, flip, llr, n_snps, status."""
    if counts is None:
        from subgraph_construct import allele_counts

        def counts(chrom, lo, hi):
            return allele_counts(snp_idx, chrom, lo, hi)
    llr, nsnp = {}, {}
    for chrom, start, end in spans:
        cn, _ = interval_cn(index_with_normal, chrom, start, end)
        if cn is None:
            continue
        tot = sum(u_with_normal[c] * (a + b) for c, (a, b) in cn.items() if c in u_with_normal)
        bb = sum(u_with_normal[c] * b for c, (a, b) in cn.items() if c in u_with_normal)
        blk = block_name(chrom, start, block_size)
        n, a, b = counts(chrom, start - 1, end)
        nsnp[blk] = nsnp.get(blk, 0) + n
        llr.setdefault(blk, 0.0)
        if tot <= 0:
            continue
        p = min(max(bb / tot, 1e-3), 1 - 1e-3)
        llr[blk] += (b - a) * math.log(p / (1 - p))
    rows = []
    for blk in sorted(llr, key=lambda x: (x.partition(':')[0], int(x.partition(':')[2] or 0))):
        v = llr[blk]
        rows.append({'phase_block': blk, 'flip': -1 if v < 0 else 1, 'llr': round(v, 3), 'n_snps': nsnp[blk],
                     'status': 'undetermined' if v == 0 else 'decided'})
    return pd.DataFrame(rows, columns=['phase_block', 'flip', 'llr', 'n_snps', 'status'])


def to_observed_frame(table, blocks, block_size):
    """Swap cn_A and cn_B of rows in blocks whose ``flip`` is -1.

    Every row must lie inside one phase block (split it first); a row crossing a block
    boundary raises. ``blocks`` is observed_frame_blocks' table."""
    flip = dict(zip(blocks['phase_block'], blocks['flip'])) if len(blocks) else {}
    out = table.copy()
    if block_size > 0:
        crossing = (out['start'] - 1) // block_size != (out['end'] - 1) // block_size
        if crossing.any():
            r = out[crossing].iloc[0]
            raise ValueError(f"row {r['chrom']}:{r['start']}-{r['end']} crosses a phase-block boundary")
    names = [block_name(c, s, block_size) for c, s in zip(out['chrom'], out['start'])]
    swap = np.array([flip.get(n, 1) == -1 for n in names], dtype=bool)
    a, b = out['cn_A'].to_numpy().copy(), out['cn_B'].to_numpy().copy()
    out.loc[swap, 'cn_A'], out.loc[swap, 'cn_B'] = b[swap], a[swap]
    return out
