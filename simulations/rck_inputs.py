"""rck_inputs.py

Everything RCK's ecDNA pipeline (``python -m rck.ecdna_run``) needs, computed from the
simulation *observations* only (``<SIM_DIR>/obs``), never from ``truth/``. Called by
``subgraph_construct.py`` for every subgraph it writes, so that RCK can run from the subgraph
folder alone (``--subgraph-dir``), without ``--windows-dir``, ``--extremities`` or ``--paths``.

Written next to ``nodes.tsv`` / ``edges.tsv``:

``scale.json``
    ``depth_per_copy`` (gamma: tumor depth contributed by one copy per cell, averaged over
    cells), ``junction_reads_per_copy`` (theta: reads spanning one copy of a junction), the
    purity / ploidy solution they come from, the alternatives that were considered, and the
    sample they apply to.
``edges.tsv`` (extra columns)
    ``CN_TOTAL``, ``CN_A``, ``CN_B`` on ``reference`` (segment) edges: cell-averaged copy
    number = mean depth / gamma, split by the segment's phase-oriented ``BAF``.
    ``CN`` on ``extremity`` and ``variant`` edges: ``#REF`` or ``#NOV`` / theta.
``cn_profile.tsv``
    cell-averaged copy number in 100 kb bins along every chromosome of the subgraph; RCK
    reads the background copy number next to each amplified region from it.
``paths.tsv``
    the long-read paths of ``obs/path.tsv`` whose joins are all between subgraph nodes, with
    reference continuations that are not subgraph nodes merged away (``clip_path``).

How gamma is found (no truth, no fixed ploidy)
----------------------------------------------
Bulk depth only gives copy number up to a scale, and ``mean depth / 2`` is wrong as soon as
the tumor is not diploid (a whole-genome doubling halves every copy number). The scale is
fitted the way allele-specific copy-number callers (ASCAT, HATCHet) do it:

1. 1 Mb blocks of tumor depth; their B-allele imbalance from *phased* SNP counts summed in
   100 kb sub-blocks (phase flips are rare at that size, so the estimate is unbiased; the
   binomial variance is subtracted).
2. Each chromosome is segmented on (relative depth, allelic imbalance) with ruptures, so
   segment means average out the correlated coverage noise.
3. A grid over purity p and the cell-averaged copy number at median depth: every segment's
   tumor allele copies ``(x - (1 - p)) / p`` should be whole numbers. The score is the
   length-weighted distance to whole numbers (ASCAT) plus a BAF term that checks the
   predicted allelic imbalance of each segment's whole-number state, which is what tells a
   pure diploid tumor from an impure tetraploid one (copy-neutral LOH reads BAF 0 in the
   first, ``(1 - p) / 2`` in the second).
4. The best solution per ploidy class (about 2, 4, 6 tumor copies) is kept. A whole-genome
   doubling is truncal, so the class is chosen jointly across the tumor samples (summed
   score); each sample then gets its own gamma and purity within that class.

The fit is an estimate: ``scale.json`` lists every class's solution so a wrong call is easy
to spot, and ``--rck-ploidy`` / ``--rck-depth-per-copy`` override it.

Theta comes from background extremities: ``sum #REF / sum local copy number``. The simulator
emits SV tables (adjacency / extremity / path) for the first tumor sample only, so theta and
every junction copy number refer to that sample; ``scale.json`` records it as
``junction_sample``.
"""

import json
import os
import sys

import numpy as np
import pandas as pd

try:
    import ruptures as rpt
except ImportError:  # pragma: no cover
    rpt = None

BLOCK_BP = 1_000_000
SUB_BP = 100_000
OVERDISPERSION = 1.15  # SNP allele counts are beta-binomial; inflate the binomial variance
PROFILE_BP = 100_000
MIN_SNPS_ALLELE = 5  # SNPs needed for CN_A / CN_B (edges.tsv and segment_blocks.tsv)
SCALE_FORMAT = "rck-ecdna-subgraph-scale/1"


def _std_chr(series):
    s = series.astype(str)
    return s.where(s.str.startswith('chr'), 'chr' + s)


class Observations:
    """Window depth and phased SNP counts for every sample of a simulation run."""

    def __init__(self, obs_dir):
        wdir = os.path.join(obs_dir, 'windows')
        win = pd.read_csv(os.path.join(wdir, 'window.tsv.gz'), sep='\t', usecols=['#CHR', 'START', 'END'])
        win['#CHR'] = _std_chr(win['#CHR'])
        z = np.load(os.path.join(wdir, 'window.depth.npz'))
        depth = z['mat'] if 'mat' in z.files else z[z.files[0]]
        self.depth = (depth[:, None] if depth.ndim == 1 else depth).astype(float)
        ids = pd.read_csv(os.path.join(wdir, 'sample_ids.tsv'), sep='\t')
        ids.columns = [c.lstrip('#') for c in ids.columns]
        name_col = 'SAMPLE' if 'SAMPLE' in ids.columns else ids.columns[0]
        self.names = ids[name_col].astype(str).tolist()
        stype = ids['sample_type'].astype(str).str.lower() if 'sample_type' in ids.columns else pd.Series(['tumor'] * len(ids))
        self.is_normal = stype.str.contains('normal').tolist()
        self.tumors = [i for i, n in enumerate(self.is_normal) if not n]
        self.win = win
        self.bin_bp = int(np.median(win['END'] - win['START'])) or 1000
        self.by_chrom = {}
        for c, g in win.groupby('#CHR', sort=False):
            self.by_chrom[c] = (g['START'].values.astype(np.int64), g['END'].values.astype(np.int64), g.index.values)
        self.snp = None
        sfile = os.path.join(wdir, 'snp.tsv.gz')
        if os.path.exists(sfile):
            snp = pd.read_csv(sfile, sep='\t', usecols=['#CHR', 'POS0'])
            snp['#CHR'] = _std_chr(snp['#CHR'])

            def mat(name):
                m = np.load(os.path.join(wdir, 'snp.{n}allele.npz'.format(n=name)))
                m = m['mat'] if 'mat' in m.files else m[m.files[0]]
                return m[:, None] if m.ndim == 1 else m
            self.snp = (snp, mat('A'), mat('B'))

    def mean_depth(self, chrom, start, end, cols):
        """Mean depth of the given sample column(s) over windows overlapping [start, end)."""
        if chrom not in self.by_chrom:
            return float('nan')
        s, e, idx = self.by_chrom[chrom]
        i, j = np.searchsorted(e, start, side='right'), np.searchsorted(s, end, side='left')
        if j <= i:
            return float('nan')
        vals = self.depth[idx[i:j]][:, cols].mean(axis=1)
        vals = vals[np.isfinite(vals)]
        return float(vals.mean()) if len(vals) else float('nan')


# ---------------------------------------------------------------------------------------- #
# depth scale (gamma), purity and ploidy
# ---------------------------------------------------------------------------------------- #

def _blocks(obs, col):
    """1 Mb blocks with mean depth and the variance-corrected squared B-allele imbalance."""
    w = pd.DataFrame({'chrom': obs.win['#CHR'].values, 'blk': obs.win['START'].values // BLOCK_BP,
                      'd': obs.depth[:, col]})
    w = w[np.isfinite(w['d'])]
    bd = w.groupby(['chrom', 'blk'])['d'].agg(['mean', 'count']).reset_index()
    if obs.snp is None:
        bd['d2'] = np.nan
        return bd[bd['count'] >= 0.5 * BLOCK_BP / obs.bin_bp]
    snp, A, B = obs.snp
    s = pd.DataFrame({'chrom': snp['#CHR'].values, 'sub': snp['POS0'].values // SUB_BP,
                      'A': A[:, col].astype(float), 'B': B[:, col].astype(float)})
    sub = s.groupby(['chrom', 'sub'])[['A', 'B']].sum().reset_index()
    sub['N'] = sub['A'] + sub['B']
    sub = sub[sub['N'] >= 200]
    x = sub['B'] / sub['N']
    sub['dev'] = (x - 0.5) ** 2 - OVERDISPERSION * x * (1 - x) / sub['N']
    sub['blk'] = sub['sub'] * SUB_BP // BLOCK_BP
    sb = sub.groupby(['chrom', 'blk']).agg(d2=('dev', 'mean'), nsub=('dev', 'size')).reset_index()
    blocks = bd.merge(sb, on=['chrom', 'blk'])
    return blocks[(blocks['count'] >= 0.5 * BLOCK_BP / obs.bin_bp) & (blocks['nsub'] >= 5)]


def _segments(blocks, penalty=20.0):
    """Segment each chromosome's blocks on (relative depth, allelic imbalance)."""
    med = float(blocks['mean'].median())
    blocks = blocks.assign(rdr=blocks['mean'] / med)
    blocks = blocks[blocks['rdr'] < 2.5]  # amplified blocks would only add noise
    segs = []
    for chrom, g in blocks.groupby('chrom', sort=False):
        g = g.sort_values('blk')
        imb = np.sqrt(np.clip(g['d2'].fillna(0).values, 0, None))
        X = np.column_stack([g['rdr'].values / 0.05, imb / 0.02])
        if rpt is None or len(g) < 6:
            bk = [len(g)]
        else:
            bk = rpt.Pelt(model='l2', min_size=3).fit(X).predict(pen=penalty)
        lo = 0
        for hi in bk:
            part = g.iloc[lo:hi]
            segs.append({'chrom': chrom, 'n': len(part), 'rdr': float(part['rdr'].mean()),
                         'mbaf': 0.5 - float(np.sqrt(max(part['d2'].fillna(0).mean(), 0.0)))})
            lo = hi
    return pd.DataFrame(segs), med


def _fit(segs, med, kappa=0.03):
    """Best (score, gamma, purity, tumor ploidy, cell ploidy) per ploidy class 2, 4, 6."""
    R, M = segs['rdr'].values, segs['mbaf'].values
    W = segs['n'].values / segs['n'].sum()
    cn1 = np.linspace(1.0, 8.0, 1401)[:, None]  # cell-averaged copy number at median depth
    best = {}
    for p in np.arange(0.20, 1.0001, 0.01):
        tot = R[None, :] * cn1
        maj = (tot * (1 - M) - (1 - p)) / p
        mnr = (tot * M - (1 - p)) / p
        a, b = np.clip(np.round(maj), 0, None), np.clip(np.round(mnr), 0, None)
        e = np.minimum(np.abs(maj - a) + np.abs(mnr - b), 0.5) + 0.5 * (mnr < -0.3)
        t_pred = p * (a + b) + 2 * (1 - p)
        m_pred = (p * np.minimum(a, b) + (1 - p)) / np.maximum(t_pred, 1e-9)
        eb = np.minimum(np.abs(M[None, :] - m_pred) / 0.01, 6.0)
        score = (e * W).sum(axis=1) + kappa * (eb * W).sum(axis=1)
        ploidy = ((a + b) * W).sum(axis=1)
        cell = (tot * W).sum(axis=1)
        for k in np.where((ploidy >= 1.5) & (ploidy <= 6.5))[0]:
            cls = int(2 * round(ploidy[k] / 2.0))
            if cls not in best or score[k] < best[cls][0]:
                best[cls] = (float(score[k]), med / float(cn1[k, 0]), float(p), float(ploidy[k]), float(cell[k]))
    return best


def estimate_scales(obs, ploidy='auto', log=print):
    """Per sample: gamma, purity, tumor ploidy; the ploidy class is chosen jointly over tumors."""
    fits = {}
    for i, name in enumerate(obs.names):
        blocks = _blocks(obs, i)
        if obs.is_normal[i] or blocks['d2'].isna().all():
            med = float(blocks['mean'].median())
            fits[name] = {2: (0.0, med / 2.0, 1.0, 2.0, 2.0)}
            continue
        segs, med = _segments(blocks)
        fits[name] = _fit(segs, med)
        log("[rck-inputs] {s}: {n} segments; ".format(s=name, n=len(segs)) + "; ".join(
            "ploidy~{c}: score {f[0]:.3f} gamma {f[1]:.3f} purity {f[2]:.2f}".format(c=c, f=f) for c, f in sorted(fits[name].items())))
    tumors = [obs.names[i] for i in obs.tumors]
    classes = sorted(set.intersection(*[set(fits[t]) for t in tumors])) if tumors else [2]
    if ploidy != 'auto':
        chosen = int(ploidy)
        method = 'ploidy class {c} (set with --rck-ploidy)'.format(c=chosen)
    else:
        totals = {c: sum(fits[t][c][0] for t in tumors) for c in classes}
        chosen = min(totals, key=totals.get) if totals else 2
        method = 'segment lattice fit, ploidy class chosen jointly over {n} tumor sample(s)'.format(n=len(tumors))
    result = {}
    for name, f in fits.items():
        c = chosen if chosen in f else min(f, key=lambda k: f[k][0])
        score, gamma, purity, tploidy, cell = f[c]
        result[name] = {'depth_per_copy': gamma, 'purity': purity, 'tumor_ploidy': tploidy, 'cell_ploidy': cell,
                        'score': score, 'ploidy_class': c, 'method': 'normal sample: median depth / 2' if obs.is_normal[obs.names.index(name)] else method,
                        'alternatives': {str(k): {'score': v[0], 'depth_per_copy': v[1], 'purity': v[2], 'tumor_ploidy': v[3]}
                                         for k, v in sorted(f.items())}}
    return result


# ---------------------------------------------------------------------------------------- #
# junction scale (theta), copy-number profile, edges, paths
# ---------------------------------------------------------------------------------------- #

def junction_scale(obs, ext, col, gamma, exclude, window_bp=25_000):
    """Reads per junction copy from background extremities: sum #REF / sum local copy number."""
    ref, cn = 0.0, 0.0
    n = 0
    pos_col = 'POS0' if 'POS0' in ext else 'START'
    for chrom, pos, nref in zip(_std_chr(ext['#CHR']), ext[pos_col].astype(int), ext['#REF'].astype(float)):
        if any(c == chrom and s - 1_000_000 <= pos <= e + 1_000_000 for c, s, e in exclude):
            continue
        d = obs.mean_depth(chrom, pos - window_bp, pos + window_bp, [col])
        if not np.isfinite(d):
            continue
        c = d / gamma
        if not 0.5 <= c <= 8.0:
            continue
        ref += nref
        cn += c
        n += 1
    if n < 5 or cn <= 0:
        return None, n
    return ref / cn, n


def cn_profile(obs, cols, gamma, chroms):
    rows = []
    for chrom in chroms:
        if chrom not in obs.by_chrom:
            continue
        s, e, idx = obs.by_chrom[chrom]
        bins = s // PROFILE_BP
        d = obs.depth[idx][:, cols].mean(axis=1)
        frame = pd.DataFrame({'b': bins, 'd': d})
        frame = frame[np.isfinite(frame['d'])]
        for b, g in frame.groupby('b'):
            rows.append({'#CHR': chrom, 'START': int(b * PROFILE_BP), 'END': int((b + 1) * PROFILE_BP),
                         'CN_TOTAL': round(float(g['d'].mean()) / gamma, 4), 'N_BINS': int(len(g))})
    return pd.DataFrame(rows, columns=['#CHR', 'START', 'END', 'CN_TOTAL', 'N_BINS'])


def span_cn(obs, cols, gamma, chrom, lo, hi, weight, baf, n_snps, min_snps=MIN_SNPS_ALLELE):
    """(CN_TOTAL, CN_A, CN_B) of [lo, hi): mean depth / gamma (``weight`` when no window has
    depth), split by the phase-oriented ``baf``; CN_A / CN_B are NaN below ``min_snps`` SNPs."""
    d = obs.mean_depth(str(chrom), lo, hi, cols)
    if not np.isfinite(d):
        d = float(weight)
    total = d / gamma
    if np.isfinite(baf) and np.isfinite(n_snps) and n_snps >= min_snps:
        return round(total, 4), round(total * (1 - baf), 4), round(total * baf, 4)
    return round(total, 4), np.nan, np.nan


def annotate_edges(edges, obs, cols, gamma, theta, min_snps=MIN_SNPS_ALLELE):
    """Add CN_TOTAL / CN_A / CN_B (segments) and CN (junctions) to an edges table."""
    edges = edges.copy()
    for c in ('CN_TOTAL', 'CN_A', 'CN_B', 'CN'):
        edges[c] = np.nan
    for i, e in edges.iterrows():
        kind = str(e['EDGE_TYPE'])
        if kind == 'reference':
            lo, hi = sorted((int(e['POS_1']), int(e['POS_2'])))
            total, cn_a, cn_b = span_cn(obs, cols, gamma, e['CHROM_1'], lo, hi + 1, e['WEIGHT'],
                                        pd.to_numeric(e.get('BAF'), errors='coerce'),
                                        pd.to_numeric(e.get('n_snps'), errors='coerce'), min_snps)
            edges.at[i, 'CN_TOTAL'] = total
            if np.isfinite(cn_a):
                edges.at[i, 'CN_A'] = cn_a
                edges.at[i, 'CN_B'] = cn_b
        elif kind in ('extremity', 'variant') and theta:
            edges.at[i, 'CN'] = round(float(e['WEIGHT']) / theta, 4)
    return edges


def _reference_join(x, y):
    """True if extremity tokens ``x`` then ``y`` (``chr:pos±@±``) are a plain reference
    continuation: ``chr:p+`` and ``chr:(p+1)-`` in either order."""
    def parse(t):
        eid = t.rpartition('@')[0]
        chrom, _, rest = eid.rpartition(':')
        try:
            return chrom, int(rest[:-1]), rest[-1:]
        except ValueError:
            return None
    a, b = parse(x), parse(y)
    if a is None or b is None or a[0] != b[0]:
        return False
    plus, minus = (a, b) if a[2] == '+' else (b, a)
    return plus[2] == '+' and minus[2] == '-' and minus[1] == plus[1] + 1


def clip_path(tokens, eids):
    """A path's tokens at the subgraph's resolution, or None if it leaves the subgraph.

    Tokens come in (entry, exit) pairs, one per segment traversal; each inner pair (exit,
    entry) is a join. The simulator cuts paths at its own segment boundaries, which include
    plain reference continuations that are no breakpoint of the subgraph (e.g. a haplotype
    switch under per-step labels that is a reference adjacency under inherited labels). Such
    joins are merged into one traversal. Every remaining join must be between subgraph
    nodes, and at least one must remain; the outer tokens are read ends and are kept as they
    are (RCK compares paths at junction resolution and ignores them).
    """
    if len(tokens) < 2 or len(tokens) % 2:
        return None
    out = [tokens[0]]
    for i in range(1, len(tokens) - 1, 2):
        x, y = tokens[i], tokens[i + 1]
        if x.rpartition('@')[0] in eids and y.rpartition('@')[0] in eids:
            out += [x, y]
        elif not _reference_join(x, y):
            return None
    out.append(tokens[-1])
    return out if len(out) >= 4 else None


def subgraph_paths(obs_dir, nodes):
    """obs/path.tsv rows whose joins are all between nodes of the subgraph, after merging
    reference continuations that are not subgraph nodes (``clip_path``)."""
    path = os.path.join(obs_dir, 'path.tsv')
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return None
    paths = pd.read_csv(path, sep='\t')
    if paths.empty or 'PATH' not in paths:
        return paths
    eids = set(nodes['EID'].astype(str)) if 'EID' in nodes else set()
    clipped = paths['PATH'].map(lambda p: clip_path([t.strip() for t in str(p).split(',') if t.strip()], eids))
    keep = clipped.notna()
    paths = paths[keep].copy()
    paths['PATH'] = clipped[keep].map(','.join)
    if 'NSTEP' in paths:
        paths['NSTEP'] = clipped[keep].map(len)
    return paths


def regions_of(edges, max_gap=1_000_000):
    """(chrom, start, end) runs of segment edges, merged across gaps below max_gap."""
    ref = edges[edges['EDGE_TYPE'] == 'reference']
    out = []
    for chrom, g in ref.groupby('CHROM_1'):
        spans = sorted((min(a, b), max(a, b)) for a, b in zip(g['POS_1'].astype(int), g['POS_2'].astype(int)))
        cur = list(spans[0])
        for s, e in spans[1:]:
            if s - cur[1] <= max_gap:
                cur[1] = max(cur[1], e)
            else:
                out.append((str(chrom), cur[0], cur[1]))
                cur = [s, e]
        out.append((str(chrom), cur[0], cur[1]))
    return out


class RCKInputs:
    """Genome-wide scales computed once per run; writes the RCK files for each subgraph."""

    def __init__(self, obs_dir, sample_cols, ext, ploidy='auto', depth_per_copy=None, junction_reads_per_copy=None,
                 exclude=(), log=print):
        self.obs_dir = obs_dir
        self.obs = Observations(obs_dir)
        self.cols = list(sample_cols)
        self.log = log
        self.sample = '+'.join(self.obs.names[c] for c in self.cols)
        scales = estimate_scales(self.obs, ploidy=ploidy, log=log)
        chosen = [scales[self.obs.names[c]] for c in self.cols]
        # mean depth over several tumor columns scales linearly, so gamma averages
        self.gamma = float(depth_per_copy) if depth_per_copy else float(np.mean([s['depth_per_copy'] for s in chosen]))
        self.fit = chosen[0]  # with several columns (mean-tumor) the first one's purity / ploidy is reported
        self.all_fits = scales
        primary = self.obs.tumors[0] if self.obs.tumors else 0
        self.junction_sample = self.obs.names[primary]
        if junction_reads_per_copy:
            self.theta, n = float(junction_reads_per_copy), 0
            self.theta_method = 'set with --rck-junction-reads-per-copy'
        else:
            gamma_primary = self.gamma if self.cols == [primary] else scales[self.junction_sample]['depth_per_copy']
            self.theta, n = junction_scale(self.obs, ext, primary, gamma_primary, exclude)
            self.theta_method = 'background extremities: sum #REF / sum local copy number ({n} used)'.format(n=n)
        if self.junction_sample not in self.sample.split('+'):
            log("[rck-inputs] note: junction read counts come from {j} (the simulator writes SV tables for the first "
                "tumor only); junction copy numbers refer to that sample, not {s}".format(j=self.junction_sample, s=self.sample))
        log("[rck-inputs] {s}: depth per copy {g:.3f}, junction reads per copy {t}".format(
            s=self.sample, g=self.gamma, t='NA' if self.theta is None else '{:.3f}'.format(self.theta)))

    def span_cn(self, chrom, lo, hi, weight, baf, n_snps):
        """(CN_TOTAL, CN_A, CN_B) of [lo, hi), as for a segment edge (see span_cn)."""
        return span_cn(self.obs, self.cols, self.gamma, chrom, lo, hi, weight, baf, n_snps)

    def write(self, out_dir, nodes, edges):
        """Add CN columns to edges.tsv and write scale.json, cn_profile.tsv and paths.tsv."""
        edges = annotate_edges(edges, self.obs, self.cols, self.gamma, self.theta)
        edges.to_csv(os.path.join(out_dir, 'edges.tsv'), sep='\t', index=False)
        chroms = sorted(set(edges['CHROM_1'].astype(str)) | set(edges['CHROM_2'].astype(str)))
        cn_profile(self.obs, self.cols, self.gamma, chroms).to_csv(os.path.join(out_dir, 'cn_profile.tsv'), sep='\t', index=False)
        paths = subgraph_paths(self.obs_dir, nodes)
        n_paths = 0
        if paths is not None:
            paths.to_csv(os.path.join(out_dir, 'paths.tsv'), sep='\t', index=False)
            n_paths = len(paths)
        background = []
        for c, s, e in regions_of(edges):
            vals = [self.obs.mean_depth(c, lo, hi, self.cols) for lo, hi in ((s - 1_000_000, s - 10_000), (e + 10_000, e + 1_000_000)) if hi > max(lo, 0)]
            vals = [v / self.gamma for v in vals if np.isfinite(v)]
            background.append({'region': '{c}:{s}-{e}'.format(c=c, s=s, e=e), 'flank_cn': round(float(np.mean(vals)), 4) if vals else None})
        fit = self.fit
        scale = {
            'format': SCALE_FORMAT,
            'created_by': 'amplicon-allele-analysis simulations/subgraph_construct.py (rck_inputs.py); no truth used',
            'sample': self.sample,
            'depth_per_copy': self.gamma,
            'junction_reads_per_copy': self.theta,
            'junction_reads_method': self.theta_method,
            'junction_sample': self.junction_sample,
            'purity': fit.get('purity'),
            'tumor_ploidy': fit.get('tumor_ploidy'),
            'cell_ploidy': fit.get('cell_ploidy'),
            'background_cn': fit.get('cell_ploidy'),
            'ploidy_class': fit.get('ploidy_class'),
            'method': fit.get('method'),
            'alternatives': fit.get('alternatives'),
            'all_samples': {k: {kk: v[kk] for kk in ('depth_per_copy', 'purity', 'tumor_ploidy', 'ploidy_class', 'score')}
                            for k, v in self.all_fits.items()},
            'region_flank_cn': background,
            'files': {'cn_profile': 'cn_profile.tsv', 'paths': 'paths.tsv' if paths is not None else None},
            'n_paths': n_paths,
        }
        with open(os.path.join(out_dir, 'scale.json'), 'w') as handle:
            json.dump(scale, handle, indent=2, default=float)
        return scale


if __name__ == '__main__':  # quick look at the scale fit for a run: python rck_inputs.py <SIM_DIR>
    obs_dir = sys.argv[1] if os.path.isdir(os.path.join(sys.argv[1], 'windows')) else os.path.join(sys.argv[1], 'obs')
    for name, fit in estimate_scales(Observations(obs_dir)).items():
        print(name, json.dumps({k: fit[k] for k in ('depth_per_copy', 'purity', 'tumor_ploidy', 'ploidy_class')}))
