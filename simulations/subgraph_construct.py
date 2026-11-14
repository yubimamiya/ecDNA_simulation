#!/usr/bin/env python3
"""
subgraph_construct.py

Terminal version of the COLO320 notebooks
  (1) colo320_graphconstruction_run1_chrdiscovery  -> Phase 1: genome-wide SV clustering
  (2) colo320_graphconstruction_run1_multichr      -> Phase 2: multi-chromosome subgraph construction
adapted to the amplicon-allele-analysis simulation outputs:

    <SIM_DIR>/obs/adjacency.tsv              AID EID-1 #CHR-1 START-1 END-1 ORIENT-1 EID-2 #CHR-2 START-2 END-2 ORIENT-2 #NOV
    <SIM_DIR>/obs/extremity.tsv              EID #CHR START END POS0 #REF #NOV VAF
    <SIM_DIR>/obs/windows/sample_ids.tsv     SAMPLE sample_id dataset_id sample_type assay_type rdr_base_dataset_id
    <SIM_DIR>/obs/windows/window.tsv.gz      #CHR START END region_id seg_id is_loh
    <SIM_DIR>/obs/windows/window.depth.npz   mat: float32 (bins x samples, sample_ids.tsv order)

Phase 1 finds connected components of high-support SV adjacencies (candidate ecDNA
amplicons) and the chromosomes each one touches. Phase 2 builds, for each component
(or for a chromosome list you give with --chroms), the breakpoint graph: depth
segmentation with ruptures, imputed extremities/adjacencies on amplified segments,
reference backbone, seed detection and region trimming.

Example
-------
    python subgraph_construct.py --sim-dir sims/run01 --out-dir subgraphs/run01
    python subgraph_construct.py --sim-dir sims/run01 --chroms chr8 chr13 --sample tumor1
    python subgraph_construct.py --sim-dir sims/run01 --depth-mode normal-corrected --agg-bins 20

Outputs (per amplicon, in <out-dir>/amplicon_<k>/):
    nodes.tsv, edges.tsv              trimmed subgraph
    nodes_full.tsv, edges_full.tsv    untrimmed graph with node statistics (with --write-full)
    summary.txt                       the console summary
    subgraph.png                      spring-layout plot (unless --no-plot)
    truth_coverage.tsv                if --truth-segments is given
    phase_blocks.tsv                  every phase block of the subgraph: votes, orientation, SNPs
    segment_blocks.tsv                allele counts and copy numbers per (segment edge, phase block)
    scale.json, cn_profile.tsv,       inputs for RCK's ecDNA pipeline (rck_inputs.py; no truth used):
    paths.tsv, CN_* columns in        depth / junction reads per copy from a purity / ploidy fit,
    edges.tsv                         segment and junction copy numbers, flank copy numbers and the
                                      subgraph's long-read paths. RCK then runs from the folder alone:
                                          python -m rck.ecdna_run --subgraph-dir <out-dir>/amplicon_0 --outdir ...
                                      (--no-rck-inputs skips them)
plus <out-dir>/discovered_amplicons.json
"""

import argparse
import json
import os
import re
import sys
import warnings
from collections import defaultdict

import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import median_abs_deviation, norm, chi2
from scipy.stats import beta as beta_dist
from scipy.spatial.distance import mahalanobis

try:
    import ruptures as rpt
except ImportError:
    sys.exit("ruptures is required:  pip install ruptures")

try:
    from tqdm.auto import tqdm
except ImportError:  # tqdm is optional
    def tqdm(it, **_):
        return it


SV_TYPES = ['variant', 'imputed_variant', 'adjacency']


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

def std_chr(series):
    s = series.astype(str)
    return s.where(s.str.startswith('chr'), 'chr' + s)


def resolve_obs_dir(sim_dir):
    """Accept either <OUTDIR> or <OUTDIR>/obs."""
    for cand in (os.path.join(sim_dir, 'obs'), sim_dir):
        if os.path.exists(os.path.join(cand, 'adjacency.tsv')):
            return cand
    sys.exit(f"Could not find adjacency.tsv under {sim_dir} or {sim_dir}/obs")


def load_svs(obs_dir):
    adj = pd.read_csv(os.path.join(obs_dir, 'adjacency.tsv'), sep='\t')
    ext = pd.read_csv(os.path.join(obs_dir, 'extremity.tsv'), sep='\t')
    adj['#CHR-1'] = std_chr(adj['#CHR-1'])
    adj['#CHR-2'] = std_chr(adj['#CHR-2'])
    ext['#CHR'] = std_chr(ext['#CHR'])
    # EIDs may be ints in one file and strings in another; unify as strings
    for c in ['EID-1', 'EID-2']:
        adj[c] = adj[c].astype(str)
    ext['EID'] = ext['EID'].astype(str)
    return adj, ext


def load_sample_ids(win_dir):
    path = os.path.join(win_dir, 'sample_ids.tsv')
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path, sep='\t')
    df.columns = [c.lstrip('#') for c in df.columns]
    return df


def pick_columns(sample_df, n_cols, sample_arg):
    """Return (tumor_cols, normal_col, label)."""
    if sample_df is None or 'sample_type' not in sample_df.columns:
        print("[warn] sample_ids.tsv missing or has no sample_type; assuming column 0 = normal, "
              "columns 1.. = tumor", file=sys.stderr)
        normal_col = 0 if n_cols > 1 else None
        tumors = list(range(1, n_cols)) or [0]
        names = [str(i) for i in range(n_cols)]
    else:
        stype = sample_df['sample_type'].astype(str).str.lower()
        is_normal = stype.str.contains('normal')
        normals = list(np.where(is_normal)[0])
        tumors = list(np.where(~is_normal)[0])
        normal_col = normals[0] if normals else None
        name_col = 'SAMPLE' if 'SAMPLE' in sample_df.columns else sample_df.columns[0]
        names = sample_df[name_col].astype(str).tolist()

    if sample_arg in (None, 'first-tumor'):
        sel = tumors[:1]
    elif sample_arg == 'mean-tumor':
        sel = tumors
    elif sample_arg.isdigit():
        sel = [int(sample_arg)]
    elif sample_arg in names:
        sel = [names.index(sample_arg)]
    else:
        sys.exit(f"--sample '{sample_arg}' not found. Available: {names}")
    label = '+'.join(names[i] for i in sel)
    return sel, normal_col, label


def aggregate_windows(win, agg):
    """Merge every `agg` consecutive bins within a chromosome (length-weighted mean depth)."""
    if agg <= 1:
        return win
    win = win.copy()
    win['_len'] = (win['END'] - win['START']).clip(lower=1)
    win['_grp'] = win.groupby('#CHR', sort=False).cumcount() // agg
    for c in ['DEPTH', 'NDEPTH']:
        if c in win.columns:
            win[f'_{c}w'] = win[c].fillna(0) * win['_len']
    g = win.groupby(['#CHR', '_grp'], sort=False)
    out = g.agg(START=('START', 'min'), END=('END', 'max'), _len=('_len', 'sum'))
    for c in ['DEPTH', 'NDEPTH']:
        if c in win.columns:
            out[c] = g[f'_{c}w'].sum() / out['_len']
    return out.reset_index()[['#CHR', 'START', 'END'] + [c for c in ['DEPTH', 'NDEPTH'] if c in win.columns]]


def load_windows(obs_dir, sample_arg, depth_mode, agg_bins):
    win_dir = os.path.join(obs_dir, 'windows')
    win = pd.read_csv(os.path.join(win_dir, 'window.tsv.gz'), sep='\t')
    win['#CHR'] = std_chr(win['#CHR'])

    npz = np.load(os.path.join(win_dir, 'window.depth.npz'))
    mat = npz['mat'] if 'mat' in npz.files else npz[npz.files[0]]
    if mat.ndim == 1:
        mat = mat[:, None]
    if mat.shape[0] != len(win):
        sys.exit(f"window.depth.npz has {mat.shape[0]} rows but window.tsv.gz has {len(win)}")

    sample_df = load_sample_ids(win_dir)
    tumor_cols, normal_col, label = pick_columns(sample_df, mat.shape[1], sample_arg)
    win['DEPTH'] = mat[:, tumor_cols].astype(float).mean(axis=1)
    if normal_col is not None:
        win['NDEPTH'] = mat[:, normal_col].astype(float)

    win = win[['#CHR', 'START', 'END'] + [c for c in ['DEPTH', 'NDEPTH'] if c in win.columns]]
    win = aggregate_windows(win, agg_bins)

    if depth_mode == 'normal-corrected':
        if 'NDEPTH' not in win.columns:
            sys.exit("--depth-mode normal-corrected needs a normal sample in sample_ids.tsv")
        t_tot, n_tot = np.nansum(win['DEPTH']), np.nansum(win['NDEPTH'])
        with np.errstate(divide='ignore', invalid='ignore'):
            rdr = (win['DEPTH'] / t_tot) / (win['NDEPTH'] / n_tot)
        rdr = rdr.replace([np.inf, -np.inf], np.nan)
        # express in tumor-depth units so thresholds mean the same thing as in 'tumor' mode
        win['DEPTH'] = rdr * np.nanmedian(win['DEPTH'])

    print(f"[windows] {len(win)} bins after aggregation x{agg_bins}; depth sample = {label}; "
          f"mode = {depth_mode}")
    return win, tumor_cols


# ---------------------------------------------------------------------------
# Phase 1: SV clustering
# ---------------------------------------------------------------------------

def load_paths(obs_dir, ext, adj, min_support):
    """Long-read walks from path.tsv -> list of (EID_a, EID_b, #NOV) for consecutive steps.

    Steps (2i, 2i+1) are the two ends of one traversed segment, (2i+1, 2i+2) one adjacency,
    so consecutive steps tie together breakpoints that the adjacency table alone leaves
    disconnected (the two ends of the same segment)."""
    path_file = os.path.join(obs_dir, 'path.tsv')
    if not os.path.exists(path_file):
        return [], {}
    pt = pd.read_csv(path_file, sep='\t')
    pt = pt[pt['#NOV'] >= min_support]
    links, eid_pos = [], {}
    for p, n in zip(pt['PATH'], pt['#NOV']):
        steps = [s.rsplit('@', 1)[0] for s in str(p).split(',') if s]
        links += [(a, b, n) for a, b in zip(steps[:-1], steps[1:]) if a != b]
    # positions for EIDs, including path-only ones such as 'chr4:6054999+'
    for e, c, s in zip(ext['EID'], ext['#CHR'], ext['START']):
        eid_pos[e] = (c, int(s))
    for side in ('1', '2'):
        for e, c, s in zip(adj[f'EID-{side}'], adj[f'#CHR-{side}'], adj[f'START-{side}']):
            eid_pos.setdefault(e, (c, int(s)))
    for a, b, _ in links:
        for e in (a, b):
            if e not in eid_pos:
                m = re.match(r'^(?:chr)?([^:]+):(\d+)', e)
                if m:
                    eid_pos[e] = (f"chr{m.group(1)}", int(m.group(2)))
    return links, eid_pos


def discover_amplicons(adj, min_sv_support, min_component_nodes, snap_dist=1000, path_links=None,
                       eid_pos=None):
    """Connected components of high-support junctions.

    Breakpoints on the same chromosome within `snap_dist` bp are merged into one node (the
    two sides of a junction, e.g. 'chr4:6344999+' and 'chr4:6345000-', are 1 bp apart).
    Optional long-read path links connect the two ends of the same segment."""
    hc = adj[adj['#NOV'] >= min_sv_support]
    raw_edges = [((c1, int(s1)), (c2, int(s2)), w) for c1, s1, c2, s2, w in
                 zip(hc['#CHR-1'], hc['START-1'], hc['#CHR-2'], hc['START-2'], hc['#NOV'])]
    n_path = 0
    for a, b, w in (path_links or []):
        if a in eid_pos and b in eid_pos:
            raw_edges.append((eid_pos[a], eid_pos[b], w))
            n_path += 1

    # snap nearby breakpoints into clusters
    by_chr = defaultdict(set)
    for p1, p2, _ in raw_edges:
        by_chr[p1[0]].add(p1[1])
        by_chr[p2[0]].add(p2[1])
    key = {}
    for c, ps in by_chr.items():
        anchor = None
        for p in sorted(ps):
            if anchor is None or p - anchor > snap_dist:
                anchor = p
            key[(c, p)] = f"{c}:{anchor}"

    G = nx.Graph()
    for p1, p2, w in raw_edges:
        n1, n2 = key[p1], key[p2]
        G.add_node(n1, chrom=p1[0])
        G.add_node(n2, chrom=p2[0])
        if G.has_edge(n1, n2):
            G[n1][n2]['weight'] = max(G[n1][n2]['weight'], w)
        else:
            G.add_edge(n1, n2, weight=w)

    amps = []
    for idx, comp in enumerate(nx.connected_components(G)):
        if len(comp) >= min_component_nodes:
            sub = G.subgraph(comp)
            chrs = sorted({G.nodes[n]['chrom'] for n in comp})
            spans = {}
            for n in comp:
                c, p = n.split(':')[0], int(n.split(':')[1])
                lo, hi = spans.get(c, (p, p))
                spans[c] = (min(lo, p), max(hi, p))
            amps.append({'amplicon_id': idx, 'node_count': len(comp),
                         'max_support': float(max(d['weight'] for *_, d in sub.edges(data=True))),
                         'target_chromosomes': chrs,
                         'breakpoint_spans': {c: [int(a), int(b)] for c, (a, b) in spans.items()}})
    amps.sort(key=lambda a: (a['node_count'], a['max_support']), reverse=True)

    print(f"[phase1] {len(hc)} adjacencies with #NOV >= {min_sv_support}, {n_path} path links; "
          f"{G.number_of_nodes()} breakpoint clusters (snap {snap_dist} bp); "
          f"{len(amps)} components with >= {min_component_nodes} nodes")
    for k, a in enumerate(amps):
        print(f"  rank {k} | nodes {a['node_count']} | max #NOV {a['max_support']:.0f} | "
              + ", ".join(f"{c}:{s}-{e}" for c, (s, e) in a['breakpoint_spans'].items()))
    return amps


# ---------------------------------------------------------------------------
# Phase 2: subgraph construction
# ---------------------------------------------------------------------------

def avg_depth_local(pos1, pos2, w_starts, w_ends, w_depths):
    if pos1 > pos2:
        pos1, pos2 = pos2, pos1
    overlaps = w_depths[(w_ends > pos1) & (w_starts < pos2)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        if len(overlaps) > 0:
            avg = np.nanmean(overlaps)
            return float(avg) if not np.isnan(avg) else 0.0
        fb = w_depths[(w_starts <= pos1) & (w_ends > pos1)]
        if len(fb) > 0 and not np.isnan(fb[0]):
            return float(fb[0])
        return 0.0


def build_full_graph(target_chrs, adjacencies, extremities, win_df, p):
    nodes = {}
    counters = {'ext': 0, 'adj': 0}

    def node(eid, chrom, pos, orient, source):
        nid = f"{eid}_{orient}"
        if nid not in nodes:
            nodes[nid] = {'NODE_ID': nid, 'EID': eid, '#CHR': chrom, 'POS': pos,
                          'ORIENT': orient, 'SOURCE': source}
        return nid

    def get_or_create_ext(target_pos, chrom, existing, new_list):
        if not existing.empty:
            d = np.abs(existing['START'].values - target_pos)
            if d.min() <= p.tolerance:
                return existing['EID'].iloc[d.argmin()]
        for e in new_list:
            if abs(e['START'] - target_pos) <= p.tolerance:
                return e['EID']
        counters['ext'] += 1
        eid = f"imputed_ext_{chrom}_{counters['ext']}"
        new_list.append({'EID': eid, '#CHR': chrom, 'START': target_pos, 'END': target_pos + 1,
                         'imputed': 1, '#REF': 0})
        return eid

    ext = extremities[extremities['#CHR'].isin(target_chrs)].copy()
    adj = adjacencies[adjacencies['#CHR-1'].isin(target_chrs) &
                      adjacencies['#CHR-2'].isin(target_chrs)].copy()
    win_t = win_df[win_df['#CHR'].isin(target_chrs)]

    imputed_adj, edges = [], []
    amp_threshold = {}

    def imp_adj(kind, chrom, e1, s1, o1, e2, s2, o2, w):
        counters['adj'] += 1
        imputed_adj.append({
            'AID': f"imputed_adj_{kind}_{chrom}_{counters['adj']}",
            'EID-1': e1, '#CHR-1': chrom, 'START-1': s1, 'END-1': s1 + 1, 'ORIENT-1': o1,
            'EID-2': e2, '#CHR-2': chrom, 'START-2': s2, 'END-2': s2 + 1, 'ORIENT-2': o2,
            '#NOV': w, 'imputed': 1, 'EDGE_TYPE': 'imputed_variant'})

    for chrom in tqdm(target_chrs, desc="Chromosomes"):
        win_c = win_t[win_t['#CHR'] == chrom].sort_values('START').reset_index(drop=True)
        ext_c = ext[ext['#CHR'] == chrom].copy()
        if win_c.empty:
            print(f"  [skip] no windows for {chrom}")
            continue

        w_starts = win_c['START'].values
        w_ends = win_c['END'].values
        w_depths = win_c['DEPTH'].values.astype(float)

        med = np.nanmedian(w_depths)
        w_depths = np.nan_to_num(w_depths, nan=med, posinf=med, neginf=med)
        signal = w_depths.reshape(-1, 1)

        mad = median_abs_deviation(w_depths, scale='normal')
        threshold = min(med + p.mad_mult * mad, med * p.cn_mult)
        amp_threshold[chrom] = threshold

        # ruptures binary segmentation
        if len(signal) >= 2 and np.var(signal) > 0:
            algo = rpt.Binseg(model="l2", min_size=p.min_seg_bins, jump=1).fit(signal)
            pen = np.var(signal) * np.log(len(signal)) * p.penalty_scale
            bkps = algo.predict(pen=pen)
        else:
            bkps = [len(signal)]

        new_ext = []
        amp_segs = []
        start = 0
        for bp in bkps:
            seg_mean = float(np.mean(signal[start:bp]))
            if seg_mean > threshold:
                s_pos = int(w_starts[start])
                e_pos = int(w_ends[min(bp - 1, len(w_ends) - 1)])
                amp_segs.append({'start_pos': s_pos, 'end_pos': e_pos,
                                 'eid_start': get_or_create_ext(s_pos, chrom, ext_c, new_ext),
                                 'eid_end': get_or_create_ext(e_pos, chrom, ext_c, new_ext),
                                 'avg_depth': seg_mean})
            start = bp
        print(f"  {chrom}: {len(bkps)} segments, {len(amp_segs)} amplified "
              f"(threshold {threshold:.2f}, median {med:.2f})")

        for i, seg in enumerate(amp_segs):
            imp_adj('intra', chrom, seg['eid_end'], seg['end_pos'], '+',
                    seg['eid_start'], seg['start_pos'], '-', seg['avg_depth'])
            if i < len(amp_segs) - 1:
                nxt = amp_segs[i + 1]
                imp_adj('inter', chrom, seg['eid_end'], seg['end_pos'], '+',
                        nxt['eid_start'], nxt['start_pos'], '-',
                        (seg['avg_depth'] + nxt['avg_depth']) / 2.0)
            if not ext_c.empty:
                d = np.abs(ext_c['START'].values - seg['start_pos'])
                j = d.argmin()
                if d[j] <= p.max_anchor_dist:
                    imp_adj('anchor', chrom, seg['eid_start'], seg['start_pos'], '-',
                            ext_c['EID'].iloc[j], int(ext_c['START'].iloc[j]), '+',
                            seg['avg_depth'] * 0.5)

        if new_ext:
            ext_c = pd.concat([ext_c, pd.DataFrame(new_ext)], ignore_index=True)

        # extremity edges
        for _, row in ext_c.iterrows():
            eid = row['EID']
            n_plus = node(eid, chrom, row['START'], '+', 'extremity')
            n_minus = node(eid, chrom, row['END'], '-', 'extremity')
            edges.append({'NODE_1': n_plus, 'NODE_2': n_minus, 'EDGE_TYPE': 'extremity',
                          'WEIGHT': row['#REF'], 'CHROM_1': chrom, 'POS_1': row['START'],
                          'CHROM_2': chrom, 'POS_2': row['END']})

        # reference backbone
        se = ext_c.sort_values('START').reset_index(drop=True)
        for i in range(len(se) - 1):
            a, b = se.iloc[i], se.iloc[i + 1]
            edges.append({'NODE_1': f"{a['EID']}_-", 'NODE_2': f"{b['EID']}_+",
                          'EDGE_TYPE': 'reference',
                          'WEIGHT': avg_depth_local(a['END'], b['START'], w_starts, w_ends, w_depths),
                          'CHROM_1': chrom, 'POS_1': a['END'], 'CHROM_2': chrom, 'POS_2': b['START']})

        # chromosome boundary nodes
        if len(se) > 0:
            first, last = se.iloc[0], se.iloc[-1]
            cmax = int(win_c['END'].max())
            sn = node(f"{chrom}_START", chrom, 0, "None", "chromosome_boundary")
            en = node(f"{chrom}_END", chrom, cmax, "None", "chromosome_boundary")
            edges.append({'NODE_1': sn, 'NODE_2': f"{first['EID']}_+", 'EDGE_TYPE': 'reference',
                          'WEIGHT': avg_depth_local(0, first['START'], w_starts, w_ends, w_depths),
                          'CHROM_1': chrom, 'POS_1': 0, 'CHROM_2': chrom, 'POS_2': first['START']})
            edges.append({'NODE_1': f"{last['EID']}_-", 'NODE_2': en, 'EDGE_TYPE': 'reference',
                          'WEIGHT': avg_depth_local(last['END'], cmax, w_starts, w_ends, w_depths),
                          'CHROM_1': chrom, 'POS_1': last['END'], 'CHROM_2': chrom, 'POS_2': cmax})

    # observed + imputed adjacencies -> variant edges
    if imputed_adj:
        adj = pd.concat([adj, pd.DataFrame(imputed_adj)], ignore_index=True)
    if 'EDGE_TYPE' not in adj.columns:
        adj['EDGE_TYPE'] = np.nan
    for _, row in adj.iterrows():
        pos1 = row['START-1'] if row['ORIENT-1'] == '+' else row['END-1']
        pos2 = row['START-2'] if row['ORIENT-2'] == '+' else row['END-2']
        n1 = node(row['EID-1'], row['#CHR-1'], pos1, row['ORIENT-1'], 'adjacency')
        n2 = node(row['EID-2'], row['#CHR-2'], pos2, row['ORIENT-2'], 'adjacency')
        etype = row['EDGE_TYPE'] if isinstance(row['EDGE_TYPE'], str) else 'variant'
        edges.append({'NODE_1': n1, 'NODE_2': n2, 'EDGE_TYPE': etype, 'WEIGHT': row['#NOV'],
                      'AID': str(row['AID']), 'ORIENT_1': row['ORIENT-1'], 'ORIENT_2': row['ORIENT-2'],
                      'CHROM_1': row['#CHR-1'], 'POS_1': pos1, 'CHROM_2': row['#CHR-2'], 'POS_2': pos2})

    edges_df = pd.DataFrame(edges)
    nodes_df = pd.DataFrame(list(nodes.values()))
    if not edges_df.empty:
        edges_df['WEIGHT'] = pd.to_numeric(edges_df['WEIGHT'], errors='coerce').fillna(0.0)
        for c in ['POS_1', 'POS_2']:
            edges_df[c] = pd.to_numeric(edges_df[c], errors='coerce')
    if not nodes_df.empty:
        nodes_df['POS'] = pd.to_numeric(nodes_df['POS'], errors='coerce')
    return nodes_df, edges_df, amp_threshold


# ---------------------------------------------------------------------------
# Allele annotation (method 1: segment edges, method 2: junction edges)
# ---------------------------------------------------------------------------

def load_snps(obs_dir, tumor_cols, chroms=None):
    """Per-chromosome prefix sums of phased A/B counts in the chosen tumor column(s).

    snp.Aallele / snp.Ballele are haplotype-phased counts (A + B = T), so B / (A + B) is the
    BAF of haplotype B directly; no flipping by PHASE is needed. Returns
    {chrom: (sorted POS0, cumA, cumB)} with cum* starting at 0, so the counts in [lo, hi)
    are cum[j] - cum[i] for i, j = searchsorted(pos, [lo, hi])."""
    win_dir = os.path.join(obs_dir, 'windows')
    snp_file = os.path.join(win_dir, 'snp.tsv.gz')
    if not os.path.exists(snp_file):
        print("[alleles] snp.tsv.gz not found; skipping segment allele annotation", file=sys.stderr)
        return {}
    snp = pd.read_csv(snp_file, sep='\t', usecols=['#CHR', 'POS0'])
    snp['#CHR'] = std_chr(snp['#CHR'])

    def mat(name):
        z = np.load(os.path.join(win_dir, f'snp.{name}allele.npz'))
        m = z['mat'] if 'mat' in z.files else z[z.files[0]]
        return m[:, None] if m.ndim == 1 else m
    A = mat('A')[:, tumor_cols].sum(axis=1).astype(np.int64)
    B = mat('B')[:, tumor_cols].sum(axis=1).astype(np.int64)
    if len(A) != len(snp):
        sys.exit(f"snp allele matrices have {len(A)} rows but snp.tsv.gz has {len(snp)}")

    idx = {}
    chrom_arr = snp['#CHR'].values
    pos_arr = snp['POS0'].values.astype(np.int64)
    for c in (chroms if chroms is not None else pd.unique(chrom_arr)):
        m = chrom_arr == c
        if not m.any():
            continue
        order = np.argsort(pos_arr[m], kind='stable')
        idx[c] = (pos_arr[m][order],
                  np.concatenate([[0], np.cumsum(A[m][order])]),
                  np.concatenate([[0], np.cumsum(B[m][order])]))
    print(f"[alleles] {sum(len(v[0]) for v in idx.values())} het SNPs indexed on {len(idx)} chromosomes")
    return idx


def allele_counts(snp_idx, chrom, lo, hi):
    """(n_snps, A, B) for SNPs with lo <= POS0 < hi."""
    if chrom not in snp_idx or not (hi > lo):
        return 0, 0, 0
    pos, ca, cb = snp_idx[chrom]
    i, j = np.searchsorted(pos, [lo, hi], side='left')
    return int(j - i), int(ca[j] - ca[i]), int(cb[j] - cb[i])


def baf_stats(A, B):
    """Point BAF and 95% Jeffreys interval; NaN when there are no allele reads."""
    n = A + B
    if n == 0:
        return np.nan, np.nan, np.nan
    return B / n, beta_dist.ppf(0.025, B + 0.5, A + 0.5), beta_dist.ppf(0.975, B + 0.5, A + 0.5)


def hap_call(baf, n_snps, p):
    """Haplotype make-up of a segment from its BAF: 'A', 'B', 'AB' (both) or 'unknown'."""
    if n_snps < p.min_snps or np.isnan(baf):
        return 'unknown'
    if baf <= p.hap_baf_cutoff:
        return 'A'
    if baf >= 1 - p.hap_baf_cutoff:
        return 'B'
    return 'AB'


def load_adjacency_alleles(obs_dir):
    f = os.path.join(obs_dir, 'adjacency_allele.tsv')
    if not os.path.exists(f):
        print("[alleles] adjacency_allele.tsv not found; junctions left unlabelled", file=sys.stderr)
        return None
    aa = pd.read_csv(f, sep='\t')
    aa['AID'] = aa['AID'].astype(str)
    if '#NOV_U' not in aa.columns:
        aa['#NOV_U'] = 0
    return aa.set_index('AID')[['#NOV_A', '#NOV_B', '#NOV_U']]


def load_adjacency_allele_ends(obs_dir):
    """obs/adjacency_allele_ends.tsv: phased junction reads per junction end, in the observed phase
    frame of the end's block -> {(AID, EID): (A, B)}, or None when the file is missing."""
    f = os.path.join(obs_dir, 'adjacency_allele_ends.tsv')
    if not os.path.exists(f):
        return None
    t = pd.read_csv(f, sep='\t')
    out = {}
    for r in t.to_dict('records'):
        for side in ('1', '2'):
            out[(str(r['AID']), str(r[f'EID-{side}']))] = (float(r[f'#NOV_A-{side}']), float(r[f'#NOV_B-{side}']))
    return out


def end_read_label(a, b, p):
    """Label of one junction end from its phased reads (observed frame): as the junction label of
    section 3.3, with the same --min-phased-reads and --junction-purity."""
    if a + b < p.min_phased_reads:
        return 'unphased'
    fb = b / (a + b)
    return 'B' if fb >= p.junction_purity else 'A' if fb <= 1 - p.junction_purity else 'mixed'


def annotate_end_labels(edges_df, ends, p):
    """Per-end read labels of the variant edges, in each end's observed phase-block frame:
    NOV_A_obs_end1/2, NOV_B_obs_end1/2 and junction_hap_obs_end1/2. An end is matched by its
    junction (AID) and extremity (the EID in NODE_1 / NODE_2, '<EID>_<orient>'); imputed edges get
    'imputed', ends without data 'no_data'."""
    e = edges_df.copy()
    n = len(e)
    cols = {f'{c}_obs_end{s}': np.full(n, np.nan) for c in ('NOV_A', 'NOV_B') for s in '12'}
    labs = {f'junction_hap_obs_end{s}': np.full(n, '', dtype=object) for s in '12'}
    types = e['EDGE_TYPE'].values
    for k in range(n):
        if types[k] not in ('variant', 'imputed_variant'):
            continue
        for side in '12':
            if types[k] == 'imputed_variant':
                labs[f'junction_hap_obs_end{side}'][k] = 'imputed'
                continue
            eid = str(e[f'NODE_{side}'].iat[k]).rsplit('_', 1)[0]
            ab = ends.get((str(e['AID'].iat[k]), eid))
            if ab is None:
                labs[f'junction_hap_obs_end{side}'][k] = 'no_data'
                continue
            cols[f'NOV_A_obs_end{side}'][k], cols[f'NOV_B_obs_end{side}'][k] = ab
            labs[f'junction_hap_obs_end{side}'][k] = end_read_label(ab[0], ab[1], p)
    for d in (cols, labs):
        for c, arr in d.items():
            e[c] = arr
    return e


def block_bounds(chrom, lo, hi, block_size):
    """[(block_id, start, end), ...] of [lo, hi) split at phase-block boundaries, as in block_pieces."""
    if not (hi > lo):
        return []
    if block_size <= 0:
        return [(f"{chrom}", lo, hi)]
    out = []
    b = lo // block_size
    while b * block_size < hi:
        out.append((f"{chrom}:{b}", max(lo, b * block_size), min(hi, (b + 1) * block_size)))
        b += 1
    return out


def block_pieces(snp_idx, chrom, lo, hi, block_size):
    """Split [lo, hi) at phase-block boundaries -> [(block_id, n_snps, A, B), ...] (observed phase)."""
    return [(blk, *allele_counts(snp_idx, chrom, s, t)) for blk, s, t in block_bounds(chrom, lo, hi, block_size)]


def orient_sum(pieces, orient):
    """Sum pieces after flipping A/B in blocks whose orientation is -1. Returns n, A, B, all_oriented."""
    n = a = b = 0
    all_or = True
    for blk, ns, pa, pb in pieces:
        o = orient.get(blk, 0)
        if o == 0:
            all_or = all_or and ns == 0
        if o == -1:
            pa, pb = pb, pa
        n, a, b = n + ns, a + pa, b + pb
    return n, a, b, all_or


def _block_key(blk):
    """Sort phase blocks by chromosome, then numerically by index ('chr4:9' before 'chr4:10')."""
    chrom, _, idx = blk.partition(':')
    return chrom, int(idx) if idx.isdigit() else -1


def phase_block_table(spans, voted, snp_idx, block_size):
    """phase_blocks.tsv: the voted blocks (``voted``, annotate_alleles' table) plus every block
    touched by ``spans``, the subgraph's segment edges and junction-end flanks.

    Blocks without votes get votes 0/0, orientation 0 and status 'no_votes'. n_snps counts each
    SNP once, over the union of ``spans`` inside the block (segments and flanks overlap)."""
    ivs = defaultdict(list)  # block -> [lo, hi) parts of spans
    for chrom, lo, hi in spans:
        for blk, s, t in block_bounds(chrom, lo, hi, block_size):
            ivs[blk].append((s, t))
    votes = {r.phase_block: r for r in voted.itertuples(index=False)} if len(voted) else {}
    rows = []
    for blk in sorted(set(ivs) | set(votes), key=_block_key):
        chrom = blk.partition(':')[0]
        n_snps, cur = 0, None
        for s, t in sorted(ivs[blk]) + [(None, None)]:
            if cur is not None and (s is None or s > cur[1]):
                n_snps += allele_counts(snp_idx, chrom, *cur)[0]
                cur = None
            if s is not None:
                cur = [s, t] if cur is None else [cur[0], max(cur[1], t)]
        v = votes.get(blk)
        rows.append({'phase_block': blk, 'votes_same': v.votes_same if v else 0, 'votes_flip': v.votes_flip if v else 0,
                     'orientation': v.orientation if v else 0, 'n_snps': n_snps, 'status': 'voted' if v else 'no_votes'})
    return pd.DataFrame(rows, columns=['phase_block', 'votes_same', 'votes_flip', 'orientation', 'n_snps', 'status'])


def segment_block_table(te, snp_idx, blocks_df, p, rck=None):
    """segment_blocks.tsv: one row per (reference edge, phase-block piece) of the trimmed subgraph.

    Pieces are block_pieces() of the edge span [lo, hi): half-open, they tile it exactly.
    A_count_obs / B_count_obs are in the observed phase; A_count / B_count / BAF and the CN_*
    columns are after the block's orientation (unchanged when it is 0). CN_TOTAL is the mean
    depth over the piece / depth per copy, computed as rck_inputs.py does for whole edges (the
    last piece includes the edge's end base, as the edge does); CN_A / CN_B are empty below
    rck_inputs.MIN_SNPS_ALLELE SNPs, and all CN_* columns are empty without RCK inputs."""
    orient = dict(zip(blocks_df['phase_block'], blocks_df['orientation'])) if len(blocks_df) else {}
    cols = ['NODE_1', 'NODE_2', 'CHROM_1', 'POS_1', 'POS_2', 'edge_index', 'phase_block', 'piece_start', 'piece_end',
            'piece_length', 'n_snps', 'A_count_obs', 'B_count_obs', 'orientation', 'A_count', 'B_count', 'BAF',
            'CN_TOTAL', 'CN_A', 'CN_B']
    rows = []
    for idx, (_, r) in enumerate(te.iterrows()):
        if r['EDGE_TYPE'] != 'reference' or r.get('seg_hap') == 'no_span':
            continue
        chrom = r['CHROM_1']
        lo, hi = sorted([int(r['POS_1']), int(r['POS_2'])])
        for blk, s, t in block_bounds(chrom, lo, hi, p.phase_block_size):
            ns, a, b = allele_counts(snp_idx, chrom, s, t)
            o = int(orient.get(blk, 0))
            oa, ob = (b, a) if o == -1 else (a, b)
            baf = ob / (oa + ob) if oa + ob > 0 else np.nan
            total = cn_a = cn_b = np.nan
            if rck is not None:
                total, cn_a, cn_b = rck.span_cn(chrom, s, t + 1 if t == hi else t, float(r['WEIGHT']), baf, ns)
            rows.append({'NODE_1': r['NODE_1'], 'NODE_2': r['NODE_2'], 'CHROM_1': chrom, 'POS_1': r['POS_1'],
                         'POS_2': r['POS_2'], 'edge_index': idx, 'phase_block': blk, 'piece_start': s, 'piece_end': t,
                         'piece_length': t - s, 'n_snps': ns, 'A_count_obs': a, 'B_count_obs': b, 'orientation': o,
                         'A_count': oa, 'B_count': ob, 'BAF': baf, 'CN_TOTAL': total, 'CN_A': cn_a, 'CN_B': cn_b})
    return pd.DataFrame(rows, columns=cols)


def annotate_alleles(nodes_df, edges_df, snp_idx, adj_allele, p):
    """Return edges_df with allele columns, the voted phase blocks' orientation table, and each
    edge's spans {index: [(chrom, lo, hi), ...]} (segment span or junction-end flanks).

    Method 1, segment edges (reference): phased SNP counts over the edge span -> BAF, Jeffreys
        95% interval, haplotype-specific depth (depth_A, depth_B) and a haplotype call.
    Method 2, junction edges (variant): #NOV_A/#NOV_B/#NOV_U from adjacency_allele.tsv -> a read
        label, the BAF of the segment each end attaches to, the label those BAFs predict, and a
        consistency flag.

    Phase blocks. snp.Ballele counts follow the *observed* phasing, whose A/B orientation can
    flip at every phase-block boundary (the simulator uses a fixed --phase-block-size grid);
    junction reads report *true* haplotypes. So: (i) every span is split at block boundaries,
    (ii) each junction with a clear A or B read label votes, for every block its ends touch
    where the segment BAF is clearly one haplotype, on whether that block is flipped, and
    (iii) counts in flipped blocks are swapped before BAFs and calls are made. Blocks with no
    votes keep their observed orientation and the affected rows get phase_status 'observed'.

    Ends: ORIENT '+' is a segment's high end (segment lies LEFT of the breakpoint), '-' its low
    end (segment lies RIGHT). Each end's flank stops at the nearest other *observed* breakpoint
    on that side (imputed depth breakpoints are ignored) or after --allele-flank bp."""
    e = edges_df.copy()
    n = len(e)
    bs = p.phase_block_size

    # ---- spans: segment edges and junction-end flanks, as block pieces --------------------
    obs_bp = defaultdict(list)
    real = nodes_df[(nodes_df['SOURCE'] != 'chromosome_boundary') &
                    ~nodes_df['EID'].astype(str).str.startswith('imputed_')]
    for c, pos in zip(real['#CHR'], real['POS']):
        if pd.notna(pos):
            obs_bp[c].append(int(pos))
    obs_bp = {c: np.unique(v) for c, v in obs_bp.items()}

    def flank(c, pos, orient):
        pos = int(pos)
        arr = obs_bp.get(c, np.array([], dtype=int))
        if orient == '+':
            prev = arr[arr < pos - p.bp_pair_gap]
            return max(pos - p.allele_flank, prev.max() if len(prev) else 0), pos + 1
        nxt = arr[arr > pos + p.bp_pair_gap]
        return pos, min(pos + p.allele_flank, nxt.min() if len(nxt) else pos + p.allele_flank)

    is_seg = (e['EDGE_TYPE'] == 'reference').values
    is_var = e['EDGE_TYPE'].isin(['variant', 'imputed_variant']).values
    seg_pieces, end_pieces = {}, {}
    spans = defaultdict(list)  # edge index -> (chrom, lo, hi) of its span or flanks, for phase_blocks.tsv
    for k in np.where(is_seg)[0]:
        lo, hi = sorted([int(e['POS_1'].iat[k]), int(e['POS_2'].iat[k])])
        seg_pieces[k] = block_pieces(snp_idx, e['CHROM_1'].iat[k], lo, hi, bs)
        spans[e.index[k]].append((e['CHROM_1'].iat[k], lo, hi))
    for k in np.where(is_var)[0]:
        for side in ('1', '2'):
            c, pos, o = e[f'CHROM_{side}'].iat[k], e[f'POS_{side}'].iat[k], e[f'ORIENT_{side}'].iat[k]
            if o in ('+', '-') and pd.notna(pos):
                lo, hi = flank(c, pos, o)
                end_pieces[(k, side)] = block_pieces(snp_idx, c, lo, hi, bs)
                spans[e.index[k]].append((c, lo, hi))

    # ---- junction read labels ------------------------------------------------------------
    jcols = {c: np.full(n, np.nan) for c in ['NOV_A', 'NOV_B', 'NOV_U', 'phased_frac', 'frac_B']}
    jlab = np.full(n, '', dtype=object)
    for k in np.where(is_var)[0]:
        if e['EDGE_TYPE'].iat[k] == 'imputed_variant':
            jlab[k] = 'imputed'
            continue
        aid = e['AID'].iat[k]
        if adj_allele is None or aid not in adj_allele.index:
            jlab[k] = 'no_data'
            continue
        na, nb, nu = (float(x) for x in adj_allele.loc[aid])
        jcols['NOV_A'][k], jcols['NOV_B'][k], jcols['NOV_U'][k] = na, nb, nu
        tot = na + nb + nu
        jcols['phased_frac'][k] = (na + nb) / tot if tot else np.nan
        if na + nb < p.min_phased_reads:
            jlab[k] = 'unphased'
            continue
        fb = nb / (na + nb)
        jcols['frac_B'][k] = fb
        jlab[k] = 'B' if fb >= p.junction_purity else 'A' if fb <= 1 - p.junction_purity else 'mixed'

    # ---- phase-block orientation from pure junctions --------------------------------------
    votes = defaultdict(lambda: [0, 0])     # block -> [same, flip]
    if not p.no_phase_orient:
        for (k, side), pieces in end_pieces.items():
            if jlab[k] not in ('A', 'B'):
                continue
            for blk, ns, a, b in pieces:
                h = hap_call(baf_stats(a, b)[0], ns, p)
                if h in ('A', 'B'):
                    votes[blk][0 if h == jlab[k] else 1] += 1
    orient = {blk: (1 if s > f else -1 if f > s else 0) for blk, (s, f) in votes.items()}
    blocks_df = pd.DataFrame([{'phase_block': blk, 'votes_same': s, 'votes_flip': f,
                               'orientation': orient[blk]} for blk, (s, f) in sorted(votes.items())])

    # ---- method 1: segment edges ---------------------------------------------------------
    cols = {c: np.full(n, np.nan) for c in
            ['n_snps', 'A_count', 'B_count', 'BAF', 'BAF_lo', 'BAF_hi', 'depth_A', 'depth_B',
             'BAF_observed', 'n_blocks']}
    seg_hap = np.full(n, '', dtype=object)
    status = np.full(n, '', dtype=object)
    for k, pieces in seg_pieces.items():
        if not pieces or int(abs(e['POS_2'].iat[k] - e['POS_1'].iat[k])) <= 1:
            seg_hap[k] = 'no_span'
            continue
        ns, a, b, ok = orient_sum(pieces, orient)
        oa, ob = sum(x[2] for x in pieces), sum(x[3] for x in pieces)
        baf, blo, bhi = baf_stats(a, b)
        cols['n_snps'][k], cols['A_count'][k], cols['B_count'][k] = ns, a, b
        cols['BAF'][k], cols['BAF_lo'][k], cols['BAF_hi'][k] = baf, blo, bhi
        cols['BAF_observed'][k] = baf_stats(oa, ob)[0]
        cols['n_blocks'][k] = len(pieces)
        if not np.isnan(baf):
            w = e['WEIGHT'].iat[k]
            cols['depth_A'][k], cols['depth_B'][k] = w * (1 - baf), w * baf
        # a span across several unoriented blocks has no meaningful pooled BAF
        if not ok and sum(1 for x in pieces if x[1] > 0) > 1:
            seg_hap[k] = 'unknown'
        else:
            seg_hap[k] = hap_call(baf, ns, p)
        status[k] = 'oriented' if ok else 'observed'

    # ---- method 2: junction ends, expectation, consistency -------------------------------
    ecols = {c: np.full(n, np.nan) for c in ['BAF_end1', 'n_snps_end1', 'BAF_end2', 'n_snps_end2']}
    etxt = {c: np.full(n, '', dtype=object) for c in ['hap_end1', 'hap_end2', 'expected_hap']}
    consistent = np.full(n, None, dtype=object)
    used_for_orient = np.zeros(n, dtype=bool)
    for k in np.where(is_var)[0]:
        haps = []
        for side in ('1', '2'):
            pieces = end_pieces.get((k, side))
            if not pieces:
                haps.append('unknown')
                etxt[f'hap_end{side}'][k] = 'unknown'
                continue
            ns, a, b, ok = orient_sum(pieces, orient)
            baf = baf_stats(a, b)[0]
            ecols[f'BAF_end{side}'][k], ecols[f'n_snps_end{side}'][k] = baf, ns
            h = hap_call(baf, ns, p) if ok or sum(1 for x in pieces if x[1] > 0) <= 1 else 'unknown'
            etxt[f'hap_end{side}'][k] = h
            haps.append(h)
            if jlab[k] in ('A', 'B') and any(orient.get(x[0], 0) != 0 for x in pieces):
                used_for_orient[k] = True
        h1, h2 = haps
        exp = ('unknown' if 'unknown' in haps else 'ambiguous' if 'AB' in haps
               else h1 if h1 == h2 else 'crossing')
        etxt['expected_hap'][k] = exp
        lab = jlab[k]
        if lab in ('A', 'B', 'mixed'):
            if exp in ('A', 'B'):
                consistent[k] = lab == exp
            elif exp == 'crossing':
                # a crossing junction reports either end's haplotype ~50/50
                consistent[k] = lab == 'mixed'

    for d in (cols, jcols, ecols, etxt):
        for c, arr in d.items():
            e[c] = arr
    e['seg_hap'] = seg_hap
    e['phase_status'] = status
    e['junction_hap'] = jlab
    e['allele_consistent'] = consistent
    e['used_for_phase_orient'] = np.where(is_var, used_for_orient, None)
    return e, blocks_df, spans


def allele_summary(te, blocks_df):
    v = te[te['EDGE_TYPE'] == 'variant']
    r = te[(te['EDGE_TYPE'] == 'reference') & (te['seg_hap'] != 'no_span')]
    L = ["\nAllele annotation:"]
    if blocks_df is not None and len(blocks_df):
        L.append("  phase blocks (votes same/flip -> orientation):")
        for b in blocks_df.itertuples(index=False):
            L.append(f"    {b.phase_block}: {b.votes_same}/{b.votes_flip} -> "
                     f"{ {1: 'as observed', -1: 'FLIPPED', 0: 'undetermined'}[b.orientation] }")
    if len(r):
        L.append("  segment haplotype calls (reference edges): " +
                 ", ".join(f"{k}={n}" for k, n in r['seg_hap'].value_counts().items()))
    if len(v):
        L.append("  junction read labels: " +
                 ", ".join(f"{k}={n}" for k, n in v['junction_hap'].value_counts().items()))
        L.append("  expected from flanking BAF: " +
                 ", ".join(f"{k}={n}" for k, n in v['expected_hap'].value_counts().items()))
        ok = v['allele_consistent'] == True  # noqa: E712
        bad = v['allele_consistent'] == False  # noqa: E712
        indep = ~v['used_for_phase_orient'].astype(bool)
        L.append(f"  consistent: {ok.sum()} ({(ok & indep).sum()} not used to orient blocks), "
                 f"inconsistent: {bad.sum()}")
        for r_ in v[bad].itertuples(index=False):
            L.append(f"    ! {r_.AID}: reads A/B={int(r_.NOV_A)}/{int(r_.NOV_B)} but ends look "
                     f"{r_.hap_end1}/{r_.hap_end2} (BAF {r_.BAF_end1:.2f}/{r_.BAF_end2:.2f})")
    return "\n".join(L)


def node_statistics(nodes_df, edges_df):
    m = pd.melt(edges_df, id_vars=['EDGE_TYPE', 'WEIGHT'], value_vars=['NODE_1', 'NODE_2'],
                value_name='NODE_ID')
    depth = m[m['EDGE_TYPE'].isin(['reference', 'extremity'])].groupby('NODE_ID')['WEIGHT'].max()
    var = m[m['EDGE_TYPE'].isin(['variant', 'imputed_variant'])].groupby('NODE_ID')['WEIGHT'].sum()
    nd = nodes_df.copy()
    nd['node_depth'] = nd['NODE_ID'].map(depth).fillna(0.0)
    nd['var_support'] = nd['NODE_ID'].map(var).fillna(0.0)

    # Strategy 1: robust univariate
    M = nd['node_depth'].median()
    mad = max(median_abs_deviation(nd['node_depth'], scale='normal'), 1e-6)
    nd['strat1_Z'] = (nd['node_depth'] - M) / mad
    nd['strat1_pval'] = norm.sf(nd['strat1_Z'])

    # Strategy 2: bivariate Mahalanobis vs. low-depth background
    bg = nd[nd['node_depth'] <= nd['node_depth'].quantile(0.5)][['node_depth', 'var_support']].values
    allf = nd[['node_depth', 'var_support']].values
    if len(bg) >= 3:
        centroid = bg.mean(axis=0)
        cov = np.cov(bg, rowvar=False) + np.eye(2) * 1e-6
        inv = np.linalg.inv(cov)
        nd['strat2_DM'] = [mahalanobis(f, centroid, inv) for f in allf]
        nd['strat2_pval'] = chi2.sf(nd['strat2_DM'] ** 2, df=2)
    else:
        nd['strat2_DM'] = np.nan
        nd['strat2_pval'] = np.nan
    return nd


def amplified_runs(edges_df, chrom, threshold):
    """Maximal runs of consecutive reference edges on chrom with depth above threshold.

    Consecutive reference edges are joined by one extremity edge, so a run is contiguous
    reference sequence. Each run is a list of (lo, hi) edge spans, sorted.
    """
    ref = edges_df[(edges_df['EDGE_TYPE'] == 'reference') & (edges_df['CHROM_1'] == chrom)]
    lo = np.minimum(ref['POS_1'].values, ref['POS_2'].values)
    hi = np.maximum(ref['POS_1'].values, ref['POS_2'].values)
    w = ref['WEIGHT'].values
    runs, cur = [], []
    for k in np.argsort(lo, kind='stable'):
        if w[k] > threshold:
            cur.append((float(lo[k]), float(hi[k])))
        elif cur:
            runs.append(cur)
            cur = []
    if cur:
        runs.append(cur)
    return runs


def grow_interval(s, e, runs, p):
    """Grow a seed interval [s, e] along every amplified run it touches, at most
    p.max_extend bp on each side. Returns (s, e, [(run_lo, run_hi), ...]) with the runs it grew along."""
    new_s, new_e, touched = s, e, []
    for run in runs:
        rl, rh = run[0][0], max(h for _, h in run)
        if rl > e or rh < s:
            continue
        right = [h for _, h in run if e < h <= e + p.max_extend]
        left = [l for l, _ in run if s - p.max_extend <= l < s]
        if right:
            new_e = max(new_e, max(right) + p.local_buffer)
        if left:
            new_s = min(new_s, min(left) - p.local_buffer)
        if right or left:
            touched.append((rl, rh))
    return new_s, new_e, touched


def trim_graph(nodes_df, edges_df, p, amp_threshold=None):
    diploid_median = nodes_df['node_depth'].quantile(0.5)

    sv_mask = edges_df['EDGE_TYPE'].isin(SV_TYPES)
    seed_types = [t for t in SV_TYPES if t != 'imputed_variant'] if p.observed_seeds_only else SV_TYPES
    strong = edges_df[edges_df['EDGE_TYPE'].isin(seed_types) & (edges_df['WEIGHT'] >= p.strong_sv_support)]
    structural_seeds = set(strong['NODE_1']) | set(strong['NODE_2'])

    sig = set(nodes_df.loc[nodes_df['strat1_pval'] < p.seed_pval, 'NODE_ID'])
    deep = set(nodes_df.loc[nodes_df['node_depth'] >= diploid_median * p.seed_cn_mult, 'NODE_ID'])
    seeds = structural_seeds | (deep & sig)
    seed_df = nodes_df[nodes_df['NODE_ID'].isin(seeds)].dropna(subset=['POS']).sort_values('POS')

    # junction anchors grow along contiguous amplified reference sequence (--max-extend)
    max_extend = getattr(p, 'max_extend', 0)
    runs = {c: amplified_runs(edges_df, c, t) for c, t in (amp_threshold or {}).items()} if max_extend > 0 else {}
    grown = set()
    fixed, intervals = defaultdict(list), defaultdict(list)
    for nid, chrom, pos in zip(seed_df['NODE_ID'], seed_df['#CHR'], seed_df['POS']):
        s, e = pos - p.local_buffer, pos + p.local_buffer
        fixed[chrom].append([s, e])
        if nid in structural_seeds and runs.get(chrom):
            s, e, touched = grow_interval(s, e, runs[chrom], p)
            grown.update((chrom, rl, rh) for rl, rh in touched)
        intervals[chrom].append([s, e])
    struct_df = nodes_df[nodes_df['NODE_ID'].isin(structural_seeds)]

    def regions(intervals):
        valid = defaultdict(list)
        for chrom, ivs in intervals.items():
            ivs.sort(key=lambda x: x[0])
            merged = []
            for cur in ivs:
                if merged and cur[0] <= merged[-1][1] + p.max_merge_gap:
                    merged[-1][1] = max(merged[-1][1], cur[1])
                else:
                    merged.append(list(cur))
            sv_pos = struct_df.loc[struct_df['#CHR'] == chrom, 'POS'].values
            for s, e in merged:
                if np.any((sv_pos >= s) & (sv_pos <= e)):
                    valid[chrom].append([s, e])
        return valid

    valid = regions(intervals)

    cand = set()
    for nid, chrom, pos in zip(nodes_df['NODE_ID'], nodes_df['#CHR'], nodes_df['POS']):
        for s, e in valid.get(chrom, []):
            if s <= pos <= e:
                cand.add(nid)
                break

    in_region = edges_df['NODE_1'].isin(cand) & edges_df['NODE_2'].isin(cand)
    sv_jump = edges_df['EDGE_TYPE'].isin(seed_types) & (edges_df['WEIGHT'] >= p.jump_sv_support)
    te = edges_df[in_region | sv_jump].copy()

    G = nx.from_pandas_edgelist(te, 'NODE_1', 'NODE_2')
    keep = set()
    for comp in nx.connected_components(G):
        if len(comp) >= p.min_island_nodes:
            keep |= comp
    te = te[te['NODE_1'].isin(keep) & te['NODE_2'].isin(keep)].copy()
    tn = nodes_df[nodes_df['NODE_ID'].isin(set(te['NODE_1']) | set(te['NODE_2']))].copy()
    # report the runs growth added sequence on (not covered whole by the fixed-buffer regions);
    # a run is capped when no final region covers it whole
    def covers(regs, c, rl, rh):
        return any(s <= rl and rh <= e for s, e in regs.get(c, []))
    fixed = regions(fixed) if grown else {}
    grown = [(c, rl, rh, not covers(valid, c, rl, rh), amp_threshold[c])
             for c, rl, rh in sorted(grown) if not covers(fixed, c, rl, rh)]
    for c, rl, rh, capped, t in grown:
        print(f"  [extend] {c}:{int(rl)}-{int(rh)} amplified run (depth > {t:.2f})"
              + (f" CAP: not covered whole within --max-extend {max_extend} bp" if capped else ""))
    return tn, te, valid, grown


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

def summarize(tn, te, n_all, e_all, valid, grown=()):
    L = []
    L.append(f"Final Trimmed Nodes: {len(tn)} / {n_all}")
    L.append(f"Final Trimmed Edges: {len(te)} / {e_all}")
    L.append("=" * 50)
    L.append("FINAL MULTI-CHROMOSOMAL SUBGRAPH SUMMARY")
    L.append("=" * 50)
    chroms = sorted(tn['#CHR'].unique()) if len(tn) else []
    L.append(f"Total Nodes: {len(tn)}")
    L.append(f"Chromosomes Present ({len(chroms)}): {', '.join(chroms)}")
    if len(tn):
        L.append("\nNodes per Chromosome:\n" + tn['#CHR'].value_counts().to_string())
        L.append(f"\nTotal Edges: {len(te)}")
        L.append("\nEdge Types:\n" + te['EDGE_TYPE'].value_counts().to_string())
        L.append(f"\nInter-chromosomal SVs: {(te['CHROM_1'] != te['CHROM_2']).sum()}")
        ref = te[te['EDGE_TYPE'] == 'reference']
        L.append(f"\nTotal Genomic Length (Reference Edges): "
                 f"{np.abs(ref['POS_1'] - ref['POS_2']).sum() / 1e6:.2f} Megabases")
    L.append("\nCandidate regions:")
    for c, ivs in valid.items():
        for s, e in ivs:
            L.append(f"  {c}:{int(max(s, 0))}-{int(e)}")
    if grown:
        L.append("\nExtended along amplified runs:")
        for c, rl, rh, capped, t in grown:
            L.append(f"  {c}:{int(rl)}-{int(rh)} (depth > {t:.2f})" + (" CAP" if capped else ""))
    L.append("=" * 50)
    return "\n".join(L)


def plot_graph(tn, te, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.lines as mlines
    import matplotlib.patches as mpatches

    G = nx.from_pandas_edgelist(te, 'NODE_1', 'NODE_2', edge_attr=['EDGE_TYPE', 'WEIGHT'])
    nx.set_node_attributes(G, dict(zip(tn['NODE_ID'], tn['#CHR'])), 'chrom')
    chroms = sorted(tn['#CHR'].unique())
    cmap = plt.get_cmap('tab20')
    colors = {c: cmap(i / max(len(chroms), 1)) for i, c in enumerate(chroms)}

    plt.figure(figsize=(18, 14))
    pos = nx.spring_layout(G, k=0.15, iterations=50, seed=42)
    nx.draw_networkx_nodes(G, pos, node_size=60, edgecolors='white', alpha=0.9,
                           node_color=[colors.get(G.nodes[n].get('chrom'), 'grey') for n in G.nodes()])
    styles = {'extremity': ('black', 'solid', 2.5), 'variant': ('red', 'dashed', 2.0),
              'imputed_variant': ('orange', 'dashed', 2.0), 'reference': ('lightgray', 'dotted', 1.0)}
    for et, (col, ls, lw) in styles.items():
        el = [(u, v) for u, v, d in G.edges(data=True) if d.get('EDGE_TYPE') == et]
        if el:
            nx.draw_networkx_edges(G, pos, edgelist=el, edge_color=col, style=ls, width=lw, alpha=0.8)

    h = [mlines.Line2D([], [], color='black', linestyle='solid', linewidth=2.5, label='Extremity'),
         mlines.Line2D([], [], color='red', linestyle='dashed', linewidth=2.0, label='Variant Adjacency'),
         mlines.Line2D([], [], color='orange', linestyle='dashed', linewidth=2.0, label='Imputed Adjacency'),
         mlines.Line2D([], [], color='lightgray', linestyle='dotted', linewidth=1.5, label='Reference Backbone'),
         mpatches.Patch(color='none', label=' '),
         mpatches.Patch(color='none', label='--- Chromosomes ---')]
    h += [mlines.Line2D([], [], color='white', marker='o', markerfacecolor=colors[c],
                        markersize=10, label=c) for c in chroms]
    plt.legend(handles=h, loc='center left', bbox_to_anchor=(1, 0.5), fontsize=12)
    plt.title(f"Multi-Chromosomal ecDNA Subgraph Topology\nNodes: {G.number_of_nodes()} | "
              f"Edges: {G.number_of_edges()}", fontsize=16)
    plt.axis('off')
    plt.tight_layout()
    plt.savefig(path, dpi=120, bbox_inches='tight')
    plt.close()


def truth_coverage(te, truth_path, threshold):
    """Compare subgraph spans with ground-truth segments (TSV/BED: chrom, start, end in the first 3 cols)."""
    t = pd.read_csv(truth_path, sep='\t', header=None, comment=None)
    if not str(t.iloc[0, 1]).isdigit():  # first row is a header
        t = t.iloc[1:].reset_index(drop=True)
    t = t.iloc[:, :3].copy()
    t.columns = ['chrom', 'start', 'end']
    t['start'] = pd.to_numeric(t['start'])
    t['end'] = pd.to_numeric(t['end'])
    t['chrom'] = std_chr(t['chrom'])

    spans = defaultdict(list)
    for r in te[te['EDGE_TYPE'].isin(['reference', 'extremity'])].itertuples(index=False):
        if r.CHROM_1 == r.CHROM_2:
            s, e = sorted([r.POS_1, r.POS_2])
            spans[r.CHROM_1].append((s, e))
    merged = {}
    for c, ivs in spans.items():
        ivs.sort()
        m = [list(ivs[0])]
        for s, e in ivs[1:]:
            if s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        merged[c] = m

    def ov(c, s, e):
        s, e = min(s, e), max(s, e)
        return sum(max(0, min(e, me) - max(s, ms)) for ms, me in merged.get(c, []))

    t['length_bp'] = (t['end'] - t['start']).abs()
    t['overlap_bp'] = [ov(c, s, e) for c, s, e in zip(t['chrom'], t['start'], t['end'])]
    t['coverage_percent'] = 100 * t['overlap_bp'] / t['length_bp'].clip(lower=1)
    n = len(t)
    full = (t['coverage_percent'] >= threshold).sum()
    part = ((t['coverage_percent'] > 0) & (t['coverage_percent'] < threshold)).sum()
    miss = (t['coverage_percent'] == 0).sum()
    msg = (f"=== Truth Coverage ===\nsegments: {n}\n>= {threshold}% covered: {full} "
           f"({100 * full / max(n, 1):.1f}%)\npartial: {part}\nmissing: {miss}")
    return t, msg


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    io = ap.add_argument_group('input / output')
    io.add_argument('--sim-dir', required=True, help="Simulation <OUTDIR> (or its obs/ folder)")
    io.add_argument('--out-dir', required=True, help="Output folder (created if missing)")
    io.add_argument('--sample', default='first-tumor',
                    help="Depth column: 'first-tumor' (default), 'mean-tumor', a SAMPLE name, or a column index")
    io.add_argument('--depth-mode', choices=['tumor', 'normal-corrected'], default='tumor',
                    help="'tumor' = raw tumor depth (as in the notebook); 'normal-corrected' = "
                         "library-normalised tumor/normal ratio rescaled to tumor depth units")
    io.add_argument('--agg-bins', type=int, default=10,
                    help="Merge N consecutive windows before segmentation (default 10 -> 10 kb at 1 kb bins; 1 = off)")
    io.add_argument('--chroms', nargs='+', help="Skip discovery and build one subgraph on these chromosomes")
    io.add_argument('--amplicons', type=int, nargs='+',
                    help="Only build the k-th largest discovered amplicons (0-based ranks)")
    io.add_argument('--union', action='store_true',
                    help="Build a single subgraph over the union of all discovered chromosomes")
    io.add_argument('--truth-segments', help="Optional TSV/BED of true ecDNA segments for coverage check")
    io.add_argument('--no-plot', action='store_true', help="Skip writing subgraph.png")
    io.add_argument('--write-full', action='store_true', help="Also write the untrimmed graph")

    d = ap.add_argument_group('phase 1 (discovery)')
    d.add_argument('--min-sv-support', type=float, default=5, help="#NOV threshold (default 5)")
    d.add_argument('--min-component-nodes', type=int, default=5, help="Minimum breakpoint clusters in a component to call it an amplicon (default 5)")
    d.add_argument('--snap-dist', type=int, default=1000,
                   help="Merge breakpoints within this many bp into one discovery node (default 1000)")
    d.add_argument('--no-paths', action='store_true',
                   help="Ignore obs/path.tsv long-read walks during discovery")
    d.add_argument('--min-path-support', type=float, default=None,
                   help="#NOV threshold for path.tsv walks (default: same as --min-sv-support)")

    g = ap.add_argument_group('phase 2 (graph construction)')
    g.add_argument('--tolerance', type=int, default=1500, help="Reuse an existing extremity if a segment end is within this many bp, instead of imputing one (default 1500)")
    g.add_argument('--max-anchor-dist', type=int, default=100000, help="Max bp from an amplified segment start to the nearest observed extremity for an 'anchor' edge (default 100000)")
    g.add_argument('--mad-mult', type=float, default=1.5, help="Amplified if segment depth > median + MAD_MULT*MAD (default 1.5) ...")
    g.add_argument('--cn-mult', type=float, default=1.5, help="... or > median*CN_MULT, whichever threshold is lower (default 1.5)")
    g.add_argument('--penalty-scale', type=float, default=1.0, help="Multiplier on the BinSeg penalty var*log(n); higher = fewer breakpoints (default 1.0)")
    g.add_argument('--min-seg-bins', type=int, default=1, help="Minimum segment length in (aggregated) bins (default 1)")
    g.add_argument('--strong-sv-support', type=float, default=5, help="SV edge weight needed to be a structural seed (default 5)")
    g.add_argument('--jump-sv-support', type=float, default=2, help="SV edge weight needed to be kept when it leaves the candidate regions (default 2)")
    g.add_argument('--observed-seeds-only', action='store_true',
                   help="Only observed junctions (not imputed edges, whose weight is a depth) can be "
                        "structural seeds or anchor a candidate region")
    g.add_argument('--seed-pval', type=float, default=0.15, help="Robust-Z p-value cutoff for depth seeds (default 0.15)")
    g.add_argument('--seed-cn-mult', type=float, default=2.5, help="Depth seeds need node depth >= SEED_CN_MULT * median node depth (default 2.5)")
    g.add_argument('--local-buffer', type=int, default=25000, help="bp added on each side of every seed (default 25000)")
    g.add_argument('--max-merge-gap', type=int, default=1000000, help="Merge seed intervals closer than this many bp (default 1000000)")
    g.add_argument('--max-extend', type=int, default=5000000,
                   help="Grow each junction seed's interval along contiguous reference edges whose depth is "
                        "amplified (the segment threshold of --mad-mult / --cn-mult), at most this many bp on "
                        "each side; 0 = fixed --local-buffer only (default 5000000)")
    g.add_argument('--min-island-nodes', type=int, default=5, help="Drop connected pieces of the trimmed graph with fewer nodes (default 5)")
    al = ap.add_argument_group('allele annotation')
    al.add_argument('--no-alleles', action='store_true',
                    help="Skip allele annotation (snp.*allele.npz, adjacency_allele.tsv)")
    al.add_argument('--min-snps', type=int, default=3,
                    help="SNPs needed before a segment gets a haplotype call (default 3)")
    al.add_argument('--hap-baf-cutoff', type=float, default=0.25,
                    help="Segment is 'A' if BAF <= X, 'B' if BAF >= 1-X, else 'AB' (default 0.25)")
    al.add_argument('--min-phased-reads', type=int, default=5,
                    help="#NOV_A + #NOV_B needed to label a junction (default 5)")
    al.add_argument('--junction-purity', type=float, default=0.8,
                    help="Junction is 'A'/'B' if that haplotype has >= this share of phased reads, "
                         "else 'mixed' (default 0.8)")
    al.add_argument('--allele-flank', type=int, default=50000,
                    help="Max bp of segment read on each side of a junction for its end BAF (default 50000)")
    al.add_argument('--phase-block-size', type=int, default=1000000,
                    help="Phase-block grid in bp; observed A/B orientation may flip at each boundary "
                         "(simulation.yaml phase_block_length, default 1000000). 0 = one block per chromosome")
    al.add_argument('--no-phase-orient', action='store_true',
                    help="Do not re-orient phase blocks from junction reads; report observed-phase BAF")
    al.add_argument('--bp-pair-gap', type=int, default=10,
                    help="Breakpoints this close are treated as the same junction when bounding a flank (default 10)")
    g.add_argument('--coverage-threshold', type=float, default=80.0, help="Percent overlap that counts a truth segment as covered (default 80)")

    r = ap.add_argument_group('inputs for RCK ecDNA (rck_inputs.py)')
    r.add_argument('--no-rck-inputs', action='store_true', help="Do not write scale.json / cn_profile.tsv / paths.tsv / CN columns")
    r.add_argument('--rck-ploidy', default='auto', choices=['auto', '2', '4', '6'],
                   help="Tumor ploidy class for the depth scale: auto (fit, chosen jointly over tumor samples) or fixed")
    r.add_argument('--rck-depth-per-copy', type=float, default=None, help="Override the fitted depth per copy (gamma)")
    r.add_argument('--rck-junction-reads-per-copy', type=float, default=None, help="Override the junction reads per copy (theta)")

    c = ap.add_argument_group('clone copy-number profiles and the annotated DIAG (clone_profiles.py, rck_diag.py)')
    c.add_argument('--clone-profiles', choices=['none', 'truth', 'hatchet'], default='none',
                   help="Per-clone allele-specific copy numbers for RCK's multi-clone model, written with the subgraph "
                        "as <subgraph>/rck_input/ in RCK's input formats. 'truth' is the HATCHet stand-in on simulations "
                        "(truth/rck/rck.scnt.tsv and the U column of truth/proportions.tsv; the only use of truth/), "
                        "'hatchet' reads --hatchet-seg. 'none' (default) writes nothing extra")
    c.add_argument('--truth-dir', default=None,
                   help="Simulation folder holding truth/ for --clone-profiles truth (default: --sim-dir)")
    c.add_argument('--hatchet-seg', default=None, help="HATCHet best.seg.ucn for --clone-profiles hatchet")
    c.add_argument('--clone-sample', default=None,
                   help="Tumor sample whose clone proportions are used (default: the first tumor sample)")
    c.add_argument('--flank-bp', type=int, default=1_000_000,
                   help="Flank segment added on each side of every region of the DIAG (default 1000000)")
    c.add_argument('--refine-min-bp', type=int, default=500,
                   help="Split a segment at a clone copy-number change only if both parts keep this many bp (default 500)")
    c.add_argument('--scnb-max', type=int, default=None,
                   help="Upper copy-number bound in rck.scnb.tsv (default max(10, 2 x the largest input copy number))")
    c.add_argument('--diag-labeling-groups', choices=['none', 'block'], default='none',
                   help="block: add RCK labelling groups (agt=L) to rck.adjgroups.tsv, one per phase block and per-end "
                        "junction read label (junction_hap_obs_end1/2, A or B, from obs/adjacency_allele_ends.tsv), so RCK "
                        "puts those junction ends on one shared haplotype; groups never span two phase blocks. "
                        "'none' (default) writes none")
    return ap.parse_args()


def load_clone_profiles(args):
    """(profiles, profiles with the normal clone) for --clone-profiles, or (None, None)."""
    import clone_profiles as cp
    if args.clone_profiles == 'none':
        return None, None
    if args.no_alleles:
        sys.exit("--clone-profiles needs the SNP counts (the observed phase frame); drop --no-alleles")
    if args.clone_profiles == 'truth':
        run_dir = args.truth_dir or (os.path.dirname(os.path.normpath(args.sim_dir))
                                     if os.path.basename(os.path.normpath(args.sim_dir)) == 'obs' else args.sim_dir)
        prof = cp.load_truth_profiles(run_dir, args.clone_sample)
        prof_n = cp.load_truth_profiles(run_dir, args.clone_sample, include_normal=True)
        src = os.path.join(run_dir, 'truth', 'rck', 'rck.scnt.tsv')
    else:
        if not args.hatchet_seg:
            sys.exit("--clone-profiles hatchet needs --hatchet-seg")
        prof = cp.load_hatchet_profiles(args.hatchet_seg, args.clone_sample)
        prof_n = cp.load_hatchet_profiles(args.hatchet_seg, args.clone_sample, include_normal=True)
        src = args.hatchet_seg
    print(f"[clone-profiles] {args.clone_profiles}: {src}; sample {prof.attrs['sample']}, tumor clones "
          + ", ".join(f"{k} (u {u:g})" for k, u in prof.drop_duplicates('clone')[['clone', 'u']].itertuples(index=False)))
    return prof, prof_n


def write_rck_diag(out, te, phase_blocks, args):
    """<out>/rck_input/: the annotated DIAG in RCK's input formats (rck_diag.py)."""
    import rck_diag
    diag = rck_diag.build(te, args.profiles, args.profiles_n, args.snp_idx, block_size=args.phase_block_size,
                          flank_bp=args.flank_bp, refine_min_bp=args.refine_min_bp)
    paths_file = os.path.join(out, 'paths.tsv')
    paths = pd.read_csv(paths_file, sep='\t') if os.path.exists(paths_file) else None
    stats = rck_diag.write(os.path.join(out, rck_diag.DIR), diag, paths=paths, phase_blocks=phase_blocks,
                           scnb_max=args.scnb_max, labeling=getattr(args, 'diag_labeling_groups', 'none'))
    print(f"  DIAG ({rck_diag.DIR}/): {stats['segments']} segments ({stats['flank_segments']} flank, "
          f"{stats['cn_splits']} copy-number splits), {stats['novel_observed']} novel + {stats['novel_imputed']} imputed "
          f"adjacencies, {stats['molecule_groups']} molecule groups, "
          + (f"{stats['labeling_groups']} labelling groups, " if 'labeling_groups' in stats else "")
          + f"{stats['telomeres']} telomeres, "
          f"{stats['phase_blocks']} fragments, clones {', '.join(stats['clones'])}")


def run_one(name, target_chrs, adj, ext, win, args):
    out = os.path.join(args.out_dir, name)
    os.makedirs(out, exist_ok=True)
    print(f"\n##### {name}: {target_chrs}")

    nodes_df, edges_df, amp_threshold = build_full_graph(target_chrs, adj, ext, win, args)
    if edges_df.empty:
        print("  no edges built; skipping")
        return
    nodes_df = node_statistics(nodes_df, edges_df)
    if not args.no_alleles:
        edges_df, blocks_df, spans = annotate_alleles(nodes_df, edges_df, args.snp_idx, args.adj_allele, args)
        if getattr(args, 'adj_allele_ends', None) is not None:
            edges_df = annotate_end_labels(edges_df, args.adj_allele_ends, args)
    tn, te, valid, grown = trim_graph(nodes_df, edges_df, args, amp_threshold)
    if not args.no_alleles:
        # every block of the trimmed subgraph, voted or not (votes come from the whole graph)
        all_blocks = phase_block_table([sp for i in te.index for sp in spans.get(i, [])], blocks_df,
                                       args.snp_idx, args.phase_block_size)
        all_blocks.to_csv(os.path.join(out, 'phase_blocks.tsv'), sep='\t', index=False)

    summary = summarize(tn, te, len(nodes_df), len(edges_df), valid, grown)
    if not args.no_alleles:
        summary += allele_summary(te, blocks_df)
    if args.truth_segments:
        cov_df, msg = truth_coverage(te, args.truth_segments, args.coverage_threshold)
        cov_df.to_csv(os.path.join(out, 'truth_coverage.tsv'), sep='\t', index=False)
        summary += "\n" + msg
    print(summary)
    with open(os.path.join(out, 'summary.txt'), 'w') as fh:
        fh.write(f"target_chromosomes: {', '.join(target_chrs)}\n{summary}\n")

    tn.to_csv(os.path.join(out, 'nodes.tsv'), sep='\t', index=False)
    te.to_csv(os.path.join(out, 'edges.tsv'), sep='\t', index=False)
    if getattr(args, 'rck', None) is not None and len(te):
        scale = args.rck.write(out, tn, te)
        print(f"  RCK inputs: depth per copy {scale['depth_per_copy']:.3f}, junction reads per copy "
              f"{scale['junction_reads_per_copy'] if scale['junction_reads_per_copy'] is None else round(scale['junction_reads_per_copy'], 3)}, "
              f"purity {scale['purity']:.2f}, tumor ploidy {scale['tumor_ploidy']:.2f}, {scale['n_paths']} paths")
    if not args.no_alleles and len(te):
        segment_block_table(te, args.snp_idx, all_blocks, args, getattr(args, 'rck', None)).to_csv(
            os.path.join(out, 'segment_blocks.tsv'), sep='\t', index=False)
    if args.clone_profiles != 'none' and len(te):
        write_rck_diag(out, te, all_blocks, args)
    if args.write_full:
        nodes_df.to_csv(os.path.join(out, 'nodes_full.tsv'), sep='\t', index=False)
        edges_df.to_csv(os.path.join(out, 'edges_full.tsv'), sep='\t', index=False)
    if not args.no_plot and len(te):
        plot_graph(tn, te, os.path.join(out, 'subgraph.png'))
    print(f"  -> wrote {out}")


def main():
    args = parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    obs = resolve_obs_dir(args.sim_dir)
    adj, ext = load_svs(obs)
    win, tumor_cols = load_windows(obs, args.sample, args.depth_mode, args.agg_bins)
    args.snp_idx, args.adj_allele = {}, None
    if not args.no_alleles:
        args.snp_idx = load_snps(obs, tumor_cols)
        args.adj_allele = load_adjacency_alleles(obs)
    args.adj_allele_ends = None
    if args.diag_labeling_groups == 'block':
        args.adj_allele_ends = load_adjacency_allele_ends(obs)
        if args.adj_allele_ends is None:
            sys.exit("--diag-labeling-groups block needs obs/adjacency_allele_ends.tsv (per-end junction read labels; "
                     "written by src/simulation.py since yubi_CNP_ionic, or by a per-end haplotagger on real data)")

    args.rck = None
    args.profiles, args.profiles_n = load_clone_profiles(args)

    def rck_inputs(exclude):
        if args.no_rck_inputs:
            return None
        from rck_inputs import RCKInputs
        print("\n[rck-inputs] fitting depth per copy (purity / ploidy) from genome-wide depth and SNPs")
        return RCKInputs(obs, tumor_cols, ext, ploidy=args.rck_ploidy, depth_per_copy=args.rck_depth_per_copy,
                         junction_reads_per_copy=args.rck_junction_reads_per_copy, exclude=exclude)

    if args.chroms:
        args.rck = rck_inputs(())
        run_one('custom', [c if c.startswith('chr') else f'chr{c}' for c in args.chroms],
                adj, ext, win, args)
        return

    links, eid_pos = [], {}
    if not args.no_paths:
        mps = args.min_path_support if args.min_path_support is not None else args.min_sv_support
        links, eid_pos = load_paths(obs, ext, adj, mps)
    amps = discover_amplicons(adj, args.min_sv_support, args.min_component_nodes,
                              args.snap_dist, links, eid_pos)
    with open(os.path.join(args.out_dir, 'discovered_amplicons.json'), 'w') as fh:
        json.dump(amps, fh, indent=2)
    if not amps:
        sys.exit("No SV components passed the filters. Try lowering --min-sv-support or "
                 "--min-component-nodes (a simple circular ecDNA has only 2 breakpoint nodes), "
                 "or pass --chroms.")

    args.rck = rck_inputs([(c, int(s0), int(e0)) for a in amps for c, (s0, e0) in a['breakpoint_spans'].items()])
    if args.union:
        chrs = sorted({c for a in amps for c in a['target_chromosomes']})
        run_one('union', chrs, adj, ext, win, args)
        return
    ranks = args.amplicons if args.amplicons is not None else range(len(amps))
    for k in ranks:
        if k >= len(amps):
            print(f"[warn] amplicon rank {k} out of range ({len(amps)} found)")
            continue
        a = amps[k]
        run_one(f"amplicon_{k}", a['target_chromosomes'], adj, ext, win, args)


if __name__ == '__main__':
    main()