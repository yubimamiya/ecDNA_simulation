"""rck_diag.py: the annotated DIAG of one subgraph, in RCK's native input formats.

Called by ``subgraph_construct.py --clone-profiles {truth,hatchet}`` after the subgraph is
built and trimmed. It writes ``<subgraph>/rck_input/``, a folder the unmodified ``rck``
(``rck/rck_run.py``) can read with ``--no-pre`` (everything is already aligned, the way RCK's
own preprocessing leaves its ``input/`` folder):

``rck.scnt.tsv`` (``--scnt``)
    segments with per-clone allele-specific copy numbers in the observed phase frame
    (``extra``: ``cn={'clone1': {'A': .., 'B': ..}, ...}``, ``cnb=`` the bounds of
    ``rck.scnb.tsv``, ``kind=subgraph|flank``), tumor clones only. RCK reads the bounds from
    the ``cnb`` entry (``extract_scnb_from_segments``). ``rck.scnb.tsv`` holds the same bounds
    for ``--scnb``, which RCK can read since RCK ``yubi_CNP_ionic`` 60ca24d (before, its reader
    failed: ``SegmentCopyNumberBoundaries.update`` was given an object, not a dict).
``rck.adj.tsv`` (``--adjacencies``)
    the observed novel adjacencies (``at=N``; ``#NOV``, ``#REF`` of both ends,
    ``junction_hap``, ``imputed=0``). Reference adjacencies are not listed: RCK derives them
    from consecutive segments (``get_ref_adjacencies_from_segments``) and a listed one would
    be a duplicate.
``rck.adj.imputed.tsv``
    the imputed candidate adjacencies (``imputed=1``) in the same format. Not an RCK input:
    plain RCK would treat them as observed SV calls and its novel-adjacency usage constraint
    (1 - fp) would force them in. RCK-ecDNA reads them only with ``--imputed-penalty``.
``rck.fragments.tsv`` (``--fragments``)
    one fragment per phase block (RCK's allele flip ``FRAGMENT_ALLELE`` is per fragment); the
    junction-vote orientation of ``phase_blocks.tsv`` is kept in ``extra`` for diagnostics.
``rck.telomeres.tsv`` (``--telomere-positions``)
    the subgraph terminals: segment ends with no segment next to them on the reference, which
    after flanking are the outer ends of the flank segments.
``rck.adjgroups.tsv`` (``--adjacency-groups``)
    one molecule group (``agt=M``) per long-read path of ``paths.tsv`` with at least two
    observed novel adjacencies; ``fp`` is left to RCK's default.
``rck.scnb.tsv`` (``--scnb``)
    copy-number bounds per clone, segment and haplotype: RCK's ``uniform-min-max`` strategy
    with ``uniform_min`` 0 and ``uniform_max`` = max(10, 2 x the largest input copy number).
    RCK's default ``uniform_max`` of 10 would cap a 20-copy ecDNA.
``clone_proportions.tsv``
    ``clone, u``: tumor clones only, used only for bulk ecDNA proportions.
``diag_segments.tsv``, ``diag.log``
    diagnostics: every segment with its origin, block and copy numbers; what was split,
    added and dropped.

Segments
--------
1. The subgraph's segment (``reference``) edges, 1-based inclusive ``[POS_1, POS_2]``.
2. Novel-adjacency ends that are not on a segment get a zero-length anchor, so the end is
   flanked like a region end.
3. **Flanks**: each run of contiguous segments gets one background segment of ``flank_bp``
   on each side. Gaps of at most 2 x ``flank_bp`` between runs are filled (split at the
   midpoint), so the runs are joined along the reference. Flanks carry their clones' copy
   numbers and are where a chromosomal copy enters and leaves the subgraph.
4. **Refinement**: every segment is cut at novel-adjacency ends inside it and at phase-block
   boundaries (fragments must align with segments), and at copy-number changes of any clone
   when both pieces are at least ``refine_min_bp`` long (shorter slivers come from the
   1 bp offsets between bins and breakpoints and take the copy number of the larger part).
"""

import math
import os
from collections import defaultdict

import numpy as np
import pandas as pd

import clone_profiles as cp

DIR = 'rck_input'
SCNT, ADJ, IMPUTED, FRAG, TEL, GROUPS, SCNB, PROPS = (
    'rck.scnt.tsv', 'rck.adj.tsv', 'rck.adj.imputed.tsv', 'rck.fragments.tsv', 'rck.telomeres.tsv',
    'rck.adjgroups.tsv', 'rck.scnb.tsv', 'clone_proportions.tsv')
SEGMENTS, LOG = 'diag_segments.tsv', 'diag.log'
ADJ_COLUMNS = ['aid', 'chr1', 'coord1', 'strand1', 'chr2', 'coord2', 'strand2', 'extra']


# ---------------------------------------------------------------------------
# subgraph -> segments and adjacencies
# ---------------------------------------------------------------------------

def subgraph_segments(te):
    """Sorted unique (chrom, start, end) of the trimmed subgraph's segment edges (1-based, inclusive)."""
    ref = te[te['EDGE_TYPE'] == 'reference']
    segs = set()
    for c, p1, p2 in zip(ref['CHROM_1'], ref['POS_1'], ref['POS_2']):
        lo, hi = sorted([int(p1), int(p2)])
        segs.add((str(c), max(lo, 1), max(hi, 1)))
    segs = sorted(segs)
    for (c1, _, e1), (c2, s2, _) in zip(segs[:-1], segs[1:]):
        if c1 == c2 and s2 <= e1:
            raise ValueError(f"subgraph segments overlap on {c1} at {s2}")
    return segs


def _value(x, fmt=str):
    if x is None or (isinstance(x, float) and math.isnan(x)) or (isinstance(x, str) and x == ''):
        return 'NA'
    return fmt(x)


def novel_adjacencies(te):
    """Observed and imputed novel adjacencies of the subgraph, cleaned for RCK.

    Returns (adjacencies, node_aid, messages). Each adjacency is a dict with the RCK columns
    and the extra fields. Dropped: an imputed edge that is the reference join itself ('+' at
    p and '-' at p + 1), and any edge whose two RCK positions repeat an earlier one (observed
    edges are kept first). ``node_aid`` maps frozenset({NODE_1, NODE_2}) to the kept aid, for
    the molecule groups."""
    ext = te[te['EDGE_TYPE'] == 'extremity']
    ref_reads = {}
    for n1, n2, w in zip(ext['NODE_1'], ext['NODE_2'], ext['WEIGHT']):
        ref_reads[n1] = ref_reads[n2] = w
    var = te[te['EDGE_TYPE'].isin(['variant', 'imputed_variant'])].copy()
    var['_imp'] = (var['EDGE_TYPE'] == 'imputed_variant').astype(int)
    var = var.sort_values('_imp', kind='stable')  # observed first
    out, node_aid, seen, messages = [], {}, {}, []
    for r in var.to_dict('records'):
        p1 = (str(r['CHROM_1']), int(r['POS_1']), r['ORIENT_1'])
        p2 = (str(r['CHROM_2']), int(r['POS_2']), r['ORIENT_2'])
        if p1[2] not in '+-' or p2[2] not in '+-':
            messages.append(f"dropped {r['AID']}: end without orientation")
            continue
        lo, hi = sorted([p1, p2], key=lambda p: (p[0], p[1], p[2]))
        if lo[0] == hi[0] and ((lo[2] == '+' and hi[2] == '-' and hi[1] == lo[1] + 1)):
            messages.append(f"dropped {r['AID']}: same positions as the reference adjacency {lo[0]}:{lo[1]}|{hi[1]}")
            continue
        key = (lo, hi)
        aid = str(r['AID'])
        if key in seen:
            messages.append(f"dropped {aid}: same positions as {seen[key]}")
            node_aid[frozenset((r['NODE_1'], r['NODE_2']))] = seen[key]
            continue
        seen[key] = aid
        node_aid[frozenset((r['NODE_1'], r['NODE_2']))] = aid
        extra = {'at': 'N', '#NOV': _value(r['WEIGHT'], lambda w: f"{float(w):g}"),
                 '#REF': ','.join(_value(ref_reads.get(n), lambda w: f"{float(w):g}") for n in (r['NODE_1'], r['NODE_2'])),
                 'junction_hap': _value(r.get('junction_hap')), 'imputed': int(r['_imp']), 'edge_type': r['EDGE_TYPE']}
        end_haps = None
        if 'junction_hap_obs_end1' in r:  # per-end read labels (observed frame), with --diag-labeling-groups
            end_haps = (_value(r.get('junction_hap_obs_end1')), _value(r.get('junction_hap_obs_end2')))
        out.append({'aid': aid, 'chr1': p1[0], 'coord1': p1[1], 'strand1': p1[2],
                    'chr2': p2[0], 'coord2': p2[1], 'strand2': p2[2], 'extra': extra, 'end_haps': end_haps})
    return out, node_aid, messages


def cut_points(adjacencies):
    """{chrom: set of c} where a segment must end at c and the next start at c + 1:
    an adjacency end '+' at p is a segment end (c = p), '-' at p a segment start (c = p - 1)."""
    cuts = defaultdict(set)
    for a in adjacencies:
        for k in ('1', '2'):
            p = int(a['coord' + k])
            cuts[a['chr' + k]].add(p if a['strand' + k] == '+' else p - 1)
    return cuts


# ---------------------------------------------------------------------------
# flanks and refinement
# ---------------------------------------------------------------------------

def runs_of(segments):
    """{chrom: [[start, end], ...]} maximal runs of contiguous segments."""
    runs = defaultdict(list)
    for c, s, e in sorted(segments):
        if runs[c] and s == runs[c][-1][1] + 1:
            runs[c][-1][1] = e
        else:
            runs[c].append([s, e])
    return runs


def with_flanks(segments, cuts, flank_bp, chrom_end=None):
    """Segments plus flank segments, as sorted (chrom, start, end, kind).

    Runs of contiguous segments, plus a zero-length anchor (start = c + 1, end = c) for every
    cut point outside them, each get ``flank_bp`` of flank on both sides; a gap of at most
    2 x flank_bp between two runs is filled, split at its midpoint. Flanks stop at position 1
    and at ``chrom_end[chrom]`` when given."""
    chrom_end = chrom_end or {}
    runs = runs_of(segments)
    for c, pts in cuts.items():
        for p in sorted(pts):
            if not any(s - 1 <= p <= e for s, e in runs.get(c, [])):
                runs[c].append([p + 1, p])
    out = [(c, s, e, 'subgraph') for c, s, e in segments]
    for c, rs in runs.items():
        rs.sort()
        merged = []  # anchors at the same point or inside a flank-free join collapse
        for s, e in rs:
            if merged and s <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        end_cap = chrom_end.get(c)
        for i, (s, e) in enumerate(merged):
            if i == 0:
                lo = max(1, s - flank_bp)
                if lo <= s - 1:
                    out.append((c, lo, s - 1, 'flank'))
            if i + 1 < len(merged):
                ns = merged[i + 1][0]
                gap = ns - e - 1
                if gap <= 0:
                    continue
                if gap <= 2 * flank_bp:
                    mid = e + (gap + 1) // 2
                    out.append((c, e + 1, mid, 'flank'))
                    if mid + 1 <= ns - 1:
                        out.append((c, mid + 1, ns - 1, 'flank'))
                else:
                    out.append((c, e + 1, e + flank_bp, 'flank'))
                    out.append((c, ns - flank_bp, ns - 1, 'flank'))
            else:
                hi = e + flank_bp if end_cap is None else min(e + flank_bp, int(end_cap))
                if hi >= e + 1:
                    out.append((c, e + 1, hi, 'flank'))
    return sorted(out)


def refine(pieces, cuts, cn_breaks, block_size, min_bp):
    """Cut every (chrom, start, end, kind) piece at adjacency cut points and phase-block ends
    (always), then at copy-number change points when both parts keep >= min_bp.

    Returns (pieces, n_cn_splits)."""
    out, n_cn = [], 0
    for c, s, e, kind in pieces:
        must = {p for p in cuts.get(c, ()) if s <= p < e}
        if block_size > 0:
            k = (s - 1) // block_size + 1
            while k * block_size < e:
                must.add(k * block_size)
                k += 1
        bounds = [s - 1] + sorted(must) + [e]
        for lo, hi in zip(bounds[:-1], bounds[1:]):
            ps, pe = lo + 1, hi
            brk = cn_breaks.get(c, np.array([], dtype=np.int64))
            brk = brk[(brk >= ps) & (brk < pe)]
            cur = ps
            for b in brk:
                b = int(b)
                if b - cur + 1 >= min_bp and pe - b >= min_bp:
                    out.append((c, cur, b, kind))
                    cur = b + 1
                    n_cn += 1
            out.append((c, cur, pe, kind))
    return sorted(out), n_cn


def telomeres_of(pieces):
    """Segment starts with no segment ending just before them ('-'), and ends with none starting
    just after them ('+')."""
    starts = {(c, s) for c, s, _, _ in pieces}
    ends = {(c, e) for c, _, e, _ in pieces}
    tel = [(c, s, '-') for c, s, _, _ in pieces if (c, s - 1) not in ends]
    tel += [(c, e, '+') for c, _, e, _ in pieces if (c, e + 1) not in starts]
    return sorted(tel)


# ---------------------------------------------------------------------------
# molecule groups
# ---------------------------------------------------------------------------

def molecule_groups(paths, node_aid, observed_aids):
    """One RCK molecule group per path with >= 2 distinct observed novel adjacencies.

    Path tokens are 'EID@orient' (node '<EID>_<orient>'); steps (2i+1, 2i+2) are joins. Joins
    that are not novel adjacencies (reference continuations) are skipped; a path with a join
    to an imputed or dropped adjacency, or one not in the DIAG, gives no group."""
    groups, messages = [], []
    if paths is None or len(paths) == 0:
        return groups, messages
    for rec in paths.to_dict('records'):
        tokens = [t.strip() for t in str(rec['PATH']).split(',') if t.strip()]
        nodes = ['_'.join(t.rsplit('@', 1)) for t in tokens]
        aids, ok = [], True
        for i in range(1, len(nodes) - 1, 2):
            aid = node_aid.get(frozenset((nodes[i], nodes[i + 1])))
            if aid is None:
                continue
            if aid not in observed_aids:
                ok = False
                break
            if aid not in aids:
                aids.append(aid)
        pid = str(rec.get('PID', f"path{len(groups)}"))
        if not ok:
            messages.append(f"path {pid}: uses an imputed adjacency, no group")
        elif len(aids) >= 2:
            groups.append({'gid': pid, 'aids': ','.join(aids),
                           'extra': f"agt=M;support={_value(rec.get('#NOV'), lambda w: f'{float(w):g}')}"})
    return groups, messages


# ---------------------------------------------------------------------------
# labelling groups from junction_hap (--diag-labeling-groups block)
# ---------------------------------------------------------------------------

LABELING_MODES = ('none', 'block')


def labeling_groups(observed, segments, mode='none'):
    """RCK labelling groups (``agt=L``) from the per-end junction read labels, within phase blocks.

    Every end of an observed novel adjacency has its own read label (``end_haps``, from
    ``junction_hap_obs_end1/2``: the phased junction reads attributed to that end, in the observed
    phase frame of its block). An end labelled ``A`` or ``B`` is placed in the phase block (RCK
    fragment) of the segment it lies on. The ends of one phase block with one label form a group if
    there are at least two. A junction that crosses haplotypes has differently labelled ends, so its
    ends land in different groups (one label per junction for both ends would force one of them onto
    the wrong haplotype). RCK forces
    the ends of a labelling group onto one shared haplotype, in every clone, without fixing which
    (``OptModelMultiClone.define_constraints_for_adjacency_groups_labeling``).

    Read haplotags are comparable only within a phase block, so no group spans two blocks, and the
    groups never say which haplotype (the observed A/B of a block is arbitrary in RCK's input).

    RCK's group refinement (``refined_labeling_groups``, run by ``rck_run.py`` and by RCK-ecDNA's
    multi-clone route) merges groups that share an extremity or whose ends lie on the two sides of
    one reference adjacency. Such a merge would join two blocks, or an A and a B group of one block
    (a contradiction), so every group in a merged component that holds more than one
    (block, label) is dropped and reported.

    Returns (groups, messages); groups are dicts with ``gid``, ``aids`` and ``extra``."""
    if mode == 'none':
        return [], []
    if mode not in LABELING_MODES:
        raise ValueError(f"unknown labelling-group mode {mode!r}")
    starts = {(r['chrom'], r['start']): r for r in segments}
    ends = {(r['chrom'], r['end']): r for r in segments}

    def block_of(chrom, coord, strand):
        seg = starts.get((chrom, coord)) if strand == '-' else ends.get((chrom, coord))
        return None if seg is None else seg['phase_block']

    def ref_partner(pos):
        chrom, coord, strand = pos
        if strand == '+' and (chrom, coord + 1) in starts:
            return (chrom, coord + 1, '-')
        if strand == '-' and (chrom, coord - 1) in ends:
            return (chrom, coord - 1, '+')
        return None

    members, messages = {}, []
    for a in observed:
        haps = a.get('end_haps')
        if haps is None:
            messages.append(f"labelling: {a['aid']} has no per-end read labels, left out")
            continue
        for index, pos in ((0, (a['chr1'], a['coord1'], a['strand1'])), (1, (a['chr2'], a['coord2'], a['strand2']))):
            hap = haps[index]
            if hap not in ('A', 'B'):
                continue
            blk = block_of(*pos)
            if blk is None:
                messages.append(f"labelling: {a['aid']} end {index} on no segment, left out")
                continue
            members.setdefault((blk, hap), []).append((a['aid'], index, pos))
    keys = sorted(k for k, v in members.items() if len(v) >= 2)
    # emulate RCK's refinement: union keys sharing a position or the two sides of a reference adjacency
    parent = {k: k for k in keys}

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    owner = {}
    for k in keys:
        for _, _, pos in members[k]:
            for p in (pos, ref_partner(pos)):
                if p is None:
                    continue
                if p in owner and find(owner[p]) != find(k):
                    parent[find(owner[p])] = find(k)
                owner.setdefault(p, k)
    components = {}
    for k in keys:
        components.setdefault(find(k), []).append(k)
    groups = []
    for comp in components.values():
        if len(comp) > 1:
            messages.append("labelling: dropped groups " + ", ".join(f"{b}/{h}" for b, h in sorted(comp))
                            + " (RCK's refinement would merge them across blocks or labels)")
            continue
        blk, hap = comp[0]
        ends_ = members[comp[0]]
        groups.append({'gid': f"lab_{str(blk).replace(':', '_')}_{hap}", 'aids': ','.join(a for a, _, _ in ends_),
                       'extra': f"agt=L;agl={','.join(str(i) for _, i, _ in ends_)};phase_block={blk};read_hap_obs={hap}"})
    for k, v in members.items():
        if len(v) < 2:
            messages.append(f"labelling: {k[0]}/{k[1]} has one end only, no group")
    return sorted(groups, key=lambda g: g['gid']), messages


# ---------------------------------------------------------------------------
# formats
# ---------------------------------------------------------------------------

def cn_string(cn, clones):
    return "{" + ", ".join(f"'{k}': {{'A': {cn[k][0]}, 'B': {cn[k][1]}}}" for k in clones) + "}"


def cnb_string(lo, hi, clones):
    one = f"{{'A': {{'l': {lo}, 'u': {hi}}}, 'B': {{'l': {lo}, 'u': {hi}}}}}"
    return "{" + ", ".join(f"'{k}': {one}" for k in clones) + "}"


def extra_string(d):
    return ';'.join(f"{k}={v}" for k, v in d.items())


def write_adjacencies(path, adjacencies):
    rows = [{**{k: a[k] for k in ADJ_COLUMNS[:-1]}, 'extra': extra_string(a['extra'])} for a in adjacencies]
    pd.DataFrame(rows, columns=ADJ_COLUMNS).to_csv(path, sep='\t', index=False)


# ---------------------------------------------------------------------------
# build and write
# ---------------------------------------------------------------------------

def build(te, profiles, profiles_with_normal, snp_idx, block_size=1_000_000, flank_bp=1_000_000,
          refine_min_bp=500, counts=None):
    """Everything the writer needs, as a dict (see write())."""
    adjs, node_aid, messages = novel_adjacencies(te)
    cuts = cut_points(adjs)
    segments = subgraph_segments(te)
    index = cp.rows_by_chrom(profiles)
    index_n = cp.rows_by_chrom(profiles_with_normal)
    clones = cp.clones_of(profiles)
    u = profiles.drop_duplicates('clone').set_index('clone')['u'].to_dict()
    u_n = profiles_with_normal.drop_duplicates('clone').set_index('clone')['u'].to_dict()
    chrom_end = {c: int(ends.max()) for c, (_, ends, _) in index.items()}
    pieces = with_flanks(segments, cuts, flank_bp, chrom_end)
    n_before = len(pieces)
    n_flank_raw = sum(1 for p in pieces if p[3] == 'flank')
    cn_breaks = {c: cp.change_points(index, c) for c in {p[0] for p in pieces}}
    pieces, n_cn = refine(pieces, cuts, cn_breaks, block_size, refine_min_bp)

    frame = cp.observed_frame_blocks(index_n, u_n, snp_idx, block_size, [(c, s, e) for c, s, e, _ in pieces],
                                     counts=counts)
    rows = []
    for c, s, e, kind in pieces:
        cn, frac = cp.interval_cn(index, c, s, e)
        if cn is None:
            raise ValueError(f"no clone copy numbers on {c}")
        for k in clones:
            rows.append((c, s, e, k, u[k], cn[k][0], cn[k][1]))
        messages += [] if frac >= 0.5 else [f"{c}:{s}-{e} ({kind}): only {frac:.0%} covered by the clone profiles"]
    table = pd.DataFrame(rows, columns=cp.COLUMNS)
    observed = cp.to_observed_frame(table, frame, block_size)
    seg = observed.pivot_table(index=['chrom', 'start', 'end'], columns='clone', values=['cn_A', 'cn_B'],
                               aggfunc='first', sort=False)
    kinds = {(c, s, e): kind for c, s, e, kind in pieces}
    seg_rows = []
    for (c, s, e) in sorted(kinds):
        cn = {k: (int(seg.loc[(c, s, e), ('cn_A', k)]), int(seg.loc[(c, s, e), ('cn_B', k)])) for k in clones}
        seg_rows.append({'chrom': c, 'start': s, 'end': e, 'kind': kinds[(c, s, e)],
                         'phase_block': cp.block_name(c, s, block_size), 'cn': cn})
    n_frame = int((frame['status'] == 'decided').sum()) if len(frame) else 0
    stats = {'segments_subgraph': len(segments), 'segments_after_flanks': n_before, 'flank_segments_added': n_flank_raw,
             'segments': len(seg_rows), 'flank_segments': sum(1 for r in seg_rows if r['kind'] == 'flank'),
             'cn_splits': n_cn, 'phase_blocks': len(frame), 'phase_blocks_decided': n_frame,
             'novel_observed': sum(1 for a in adjs if a['extra']['imputed'] == 0),
             'novel_imputed': sum(1 for a in adjs if a['extra']['imputed'] == 1), 'clones': clones}
    return {'segments': seg_rows, 'adjacencies': adjs, 'node_aid': node_aid, 'clones': clones, 'u': u,
            'telomeres': telomeres_of(pieces), 'messages': messages, 'stats': stats, 'block_size': block_size}


def write(out_dir, diag, paths=None, phase_blocks=None, scnb_max=None, labeling='none'):
    """Write the DIAG folder ``out_dir`` (module docstring). Returns the stats dict."""
    os.makedirs(out_dir, exist_ok=True)
    clones, segs = diag['clones'], diag['segments']
    top = max([max(a, b) for r in segs for a, b in r['cn'].values()] + [0])
    hi = int(scnb_max) if scnb_max is not None else max(10, 2 * top)
    pd.DataFrame([{'chr': r['chrom'], 'start': r['start'], 'end': r['end'],
                   'extra': f"cn={cn_string(r['cn'], clones)};cnb={cnb_string(0, hi, clones)};kind={r['kind']}"}
                  for r in segs],
                 columns=['chr', 'start', 'end', 'extra']).to_csv(os.path.join(out_dir, SCNT), sep='\t', index=False)
    pd.DataFrame([{'chr': r['chrom'], 'start': r['start'], 'end': r['end'],
                   'extra': f"cnb={cnb_string(0, hi, clones)}"} for r in segs],
                 columns=['chr', 'start', 'end', 'extra']).to_csv(os.path.join(out_dir, SCNB), sep='\t', index=False)
    observed = [a for a in diag['adjacencies'] if a['extra']['imputed'] == 0]
    imputed = [a for a in diag['adjacencies'] if a['extra']['imputed'] == 1]
    if labeling != 'none':  # the per-end labels in rck.adj.tsv too (RCK ignores unknown keys)
        for a in observed:
            if a.get('end_haps'):
                a['extra'] = dict(a['extra'], hap_obs_end1=a['end_haps'][0], hap_obs_end2=a['end_haps'][1])
    write_adjacencies(os.path.join(out_dir, ADJ), observed)
    write_adjacencies(os.path.join(out_dir, IMPUTED), imputed)

    votes = {}
    if phase_blocks is not None and len(phase_blocks):
        votes = {r['phase_block']: r for r in phase_blocks.to_dict('records')}
    frags = {}
    for r in segs:
        key = (r['chrom'], r['phase_block'])
        lo, hi_ = frags.get(key, (r['start'], r['end']))
        frags[key] = (min(lo, r['start']), max(hi_, r['end']))
    frag_rows = []
    for (c, blk), (s, e) in sorted(frags.items(), key=lambda x: (x[0][0], x[1][0])):
        v = votes.get(blk)
        extra = {'phase_block': blk}
        if v is not None:
            extra.update({'vote_orientation': int(v['orientation']), 'votes_same': int(v['votes_same']),
                          'votes_flip': int(v['votes_flip'])})
        frag_rows.append({'chr': c, 'start': s, 'end': e, 'extra': extra_string(extra)})
    pd.DataFrame(frag_rows, columns=['chr', 'start', 'end', 'extra']).to_csv(os.path.join(out_dir, FRAG), sep='\t', index=False)

    pd.DataFrame(diag['telomeres'], columns=['chr', 'coord', 'strand']).to_csv(os.path.join(out_dir, TEL), sep='\t', index=False)
    groups, gmsg = molecule_groups(paths, diag['node_aid'], {a['aid'] for a in observed})
    lgroups, lmsg = labeling_groups(observed, segs, labeling)
    gmsg = gmsg + lmsg
    pd.DataFrame(groups + lgroups, columns=['gid', 'aids', 'extra']).to_csv(os.path.join(out_dir, GROUPS), sep='\t', index=False)
    pd.DataFrame([{'clone': k, 'u': diag['u'][k]} for k in clones]).to_csv(os.path.join(out_dir, PROPS), sep='\t', index=False)

    seg_df = pd.DataFrame([{'chrom': r['chrom'], 'start': r['start'], 'end': r['end'], 'length': r['end'] - r['start'] + 1,
                            'kind': r['kind'], 'phase_block': r['phase_block'],
                            **{f"cn_{k}_{h}": r['cn'][k][i] for k in clones for i, h in enumerate('AB')}} for r in segs])
    seg_df.to_csv(os.path.join(out_dir, SEGMENTS), sep='\t', index=False)
    stats = dict(diag['stats'], molecule_groups=len(groups), telomeres=len(diag['telomeres']), scnb_upper=hi)
    if labeling != 'none':  # kept out of diag.log otherwise, so the default output is unchanged
        stats['labeling_groups'] = len(lgroups)
    with open(os.path.join(out_dir, LOG), 'w') as fh:
        for k, v in stats.items():
            fh.write(f"{k}\t{v}\n")
        for m in diag['messages'] + gmsg:
            fh.write(f"# {m}\n")
    return stats
