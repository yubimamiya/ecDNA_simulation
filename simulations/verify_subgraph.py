#!/usr/bin/env python3
"""
verify_subgraph.py

Score subgraph_construct.py output against a simulation's truth/ folder.

    python verify_subgraph.py --run-dir simulations/runs/demo4_clone3_ecdna --out-dir subgraphs/demo4

Truth used
    truth/aa/<species>_graph.txt   ecDNA segments (sequence edges with PredictedCopyCount > 0)
    truth/adjacency_clone.tsv      which junctions are ecDNA (IS_ECDNA), their SPECIES and PHASING
    truth/rck/rck.acnt.tsv         copies of every junction per phasing and clone: a junction the walk
                                   traverses with several phasings (PHASING keeps only the most
                                   common) is scored against all of them
    truth/rck/rck.scnt.tsv         A and B copies of every reference segment per clone: the summed
                                   haplotype composition of every ecDNA species (and chromosome)
                                   covering it, which segment calls are scored against
    truth/proportions.tsv          clone shares of the tumor sample the junction and SNP reads come from
    truth/phasing.tsv              true phase orientation XI per SNP (+1 = observed matches truth)
    obs/adjacency.tsv              junction coordinates and #NOV (for reporting)

Checked, for every output folder (<out-dir>/amplicon_k, union, custom):
    1. Segment recall      truth segments covered by reference/extremity edges (>= --coverage-threshold %)
    2. Junction recall     truth ecDNA junctions present as variant edges (matched by AID)
    3. Precision           bp and junctions in the subgraph that belong to another species or to no ecDNA
    4. Allele calls        seg_hap on reference edges in an ecDNA vs the call the truth A/B copies
                           predict (B share of the bulk copies, --hap-baf-cutoff as in
                           subgraph_construct.py; shares within HAP_MARGIN of the cutoff are
                           borderline, not scored; on an unoriented phase block, phase_status
                           "observed", the A/B frame is arbitrary and A and B count as the same
                           call); junction_hap on variant edges
                           vs the label the truth phasings predict for the reads (B share of the
                           junction's copies, --junction-purity)
    5. Phase blocks        phase_blocks.tsv orientation vs the majority XI of truth/phasing.tsv
    6. DIAG (rck_input/)   with --clone-profiles: segment, flank and copy-number-split counts, and the
                           per-clone copy numbers of rck.scnt.tsv against truth/rck/rck.scnt.tsv after
                           undoing the observed phase frame (majority XI of the segment's block; a
                           block without SNPs compares the unordered pair)

Writes <out-dir>/verify_segments.tsv (per truth segment x output folder) and prints a report.
Exit code 0 if every species is fully recovered by some output folder with no allele or phase
errors, 1 otherwise.
"""
import argparse
import ast
import glob
import json
import os
import re
import sys
from collections import defaultdict

import numpy as np
import pandas as pd


def std_chr(s):
    s = pd.Series(s).astype(str)
    return s.where(s.str.startswith('chr'), 'chr' + s)


# ---------------------------------------------------------------------------
# truth
# ---------------------------------------------------------------------------

def load_truth_segments(run_dir, min_cn):
    rows = []
    for f in sorted(glob.glob(os.path.join(run_dir, 'truth', 'aa', '*_graph.txt'))):
        species = os.path.basename(f).replace('_graph.txt', '')
        for line in open(f):
            if not line.startswith('sequence'):
                continue
            parts = line.rstrip('\n').split('\t')
            m1 = re.match(r'(\S+):(\d+)[+-]', parts[1])
            m2 = re.match(r'(\S+):(\d+)[+-]', parts[2])
            cn = float(parts[3])
            if not (m1 and m2) or cn <= min_cn:
                continue
            # AA is 1-based inclusive -> 0-based half-open
            rows.append({'species': species, 'chrom': m1.group(1),
                         'start': int(m1.group(2)) - 1, 'end': int(m2.group(2)), 'aa_cn': cn})
    if not rows:
        sys.exit(f"No truth segments found in {run_dir}/truth/aa/*_graph.txt")
    df = pd.DataFrame(rows)
    df['chrom'] = std_chr(df['chrom']).values
    return df


PHASINGS = ('AA', 'AB', 'BA', 'BB')


def tumor_clone_shares(run_dir):
    """Clone shares (U) of the first tumor sample in truth/proportions.tsv: the sample the simulator
    writes the junction reads for. {} when the file is missing."""
    f = os.path.join(run_dir, 'truth', 'proportions.tsv')
    if not os.path.exists(f):
        return {}
    p = pd.read_csv(f, sep='\t')
    p = p[p['KIND'] == 'clone']
    for sample, g in p.groupby('SAMPLE', sort=False):
        u = dict(zip(g['ID'].astype(str), g['U'].astype(float)))
        if u.get('normal', 0.0) < 1.0:
            return u
    return {}


def truth_phasing_copies(run_dir):
    """{AID: {phasing: bulk copies}} from truth/rck/rck.acnt.tsv: each clone's copies per phasing,
    weighted by the clone's share of the tumor sample. A junction the walk traverses with several
    phasings has several entries. {} when the file is missing (older runs)."""
    f = os.path.join(run_dir, 'truth', 'rck', 'rck.acnt.tsv')
    if not os.path.exists(f):
        return {}
    u = tumor_clone_shares(run_dir)
    out = {}
    for r in pd.read_csv(f, sep='\t').itertuples(index=False):
        m = re.search(r'cn=(\{.*\})', str(r.extra))
        if not m:
            continue
        copies = {}
        for clone, by_phasing in ast.literal_eval(m.group(1)).items():
            for ph, cn in by_phasing.items():
                copies[ph] = copies.get(ph, 0.0) + u.get(clone, 0.0) * float(cn)
        out[str(r.aid)] = {ph: c for ph, c in copies.items() if c > 0}
    return out


def truth_segment_haplotypes(run_dir):
    """Bulk A and B copies of the tumor sample per reference segment, from truth/rck/rck.scnt.tsv
    (each clone's copies weighted by its share, normal cells included, as the SNP reads are).
    Columns chrom, start (0-based), end, cn_A, cn_B; None when the file is missing (older runs)."""
    f = os.path.join(run_dir, 'truth', 'rck', 'rck.scnt.tsv')
    if not os.path.exists(f):
        return None
    u = tumor_clone_shares(run_dir)
    rows = []
    for r in pd.read_csv(f, sep='\t').itertuples(index=False):
        m = re.search(r'cn=(\{.*\})', str(r.extra))
        if not m:
            continue
        cn = ast.literal_eval(m.group(1))
        rows.append({'chrom': r.chr, 'start': int(r.start) - 1, 'end': int(r.end),
                     'cn_A': sum(u.get(c, 0.0) * float(h.get('A', 0)) for c, h in cn.items()),
                     'cn_B': sum(u.get(c, 0.0) * float(h.get('B', 0)) for c, h in cn.items())})
    df = pd.DataFrame(rows, columns=['chrom', 'start', 'end', 'cn_A', 'cn_B'])
    df['chrom'] = std_chr(df['chrom']).values
    return df


HAP_MARGIN = 0.05  # truth B shares this close to --hap-baf-cutoff (either side) are borderline


def expected_seg_hap(share, cutoff):
    """seg_hap that subgraph_construct.py's hap_call gives for a B share of the copies: 'A', 'B',
    'AB', or 'borderline' when the share is within HAP_MARGIN of a cutoff; '?' without a share."""
    if not np.isfinite(share):
        return '?'
    if min(abs(share - cutoff), abs(share - (1 - cutoff))) < HAP_MARGIN:
        return 'borderline'
    return 'A' if share <= cutoff else 'B' if share >= 1 - cutoff else 'AB'


def truth_seg_hap(seg_truth, owners, sp_hap, chrom, a, b, cutoff):
    """Expected seg_hap of a reference edge chrom:a-b inside the ecDNA species ``owners``: from the
    length-weighted truth A/B copies (seg_truth), or without them from the species' labels summed
    over every owner (one label if all agree, 'AB' if they differ, '?' if any is mixed)."""
    if seg_truth is not None:
        t = seg_truth[(seg_truth['chrom'] == chrom) & (seg_truth['start'] < b) & (seg_truth['end'] > a)]
        w = np.minimum(t['end'], b) - np.maximum(t['start'], a)
        ca, cb = float((w * t['cn_A']).sum()), float((w * t['cn_B']).sum())
        return expected_seg_hap(cb / (ca + cb) if ca + cb > 0 else np.nan, cutoff)
    labels = {sp_hap.get(o) for o in owners}
    if not labels <= {'A', 'B'}:
        return '?'
    return labels.pop() if len(labels) == 1 else 'AB'


def b_share(copies):
    """Expected share of B among a junction's phased reads: a same-haplotype copy reports its
    haplotype, a crossing copy either end's with equal probability (as the simulator draws them)."""
    total = sum(copies.values())
    return sum(c * ph.count('B') / 2 for ph, c in copies.items()) / total if total else np.nan


def read_label(share, purity):
    """junction_hap of subgraph_construct.py for a B share of the phased reads."""
    if not np.isfinite(share):
        return '?'
    return 'B' if share >= purity else 'A' if share <= 1 - purity else 'mixed'


def load_truth_junctions(run_dir):
    ac = pd.read_csv(os.path.join(run_dir, 'truth', 'adjacency_clone.tsv'), sep='\t')
    ac['AID'] = ac['AID'].astype(str)
    ac['IS_ECDNA'] = ac['IS_ECDNA'].astype(str).str.lower() == 'true'
    # PHASINGS: every phasing the junction is traversed with (PHASING alone without rck.acnt.tsv)
    copies = truth_phasing_copies(run_dir)
    full = [copies.get(aid) or {str(ph): 1.0} for aid, ph in zip(ac['AID'], ac['PHASING'])]
    ac['PHASINGS'] = [tuple(ph for ph in PHASINGS if ph in c) or tuple(c) for c in full]
    ac['B_SHARE'] = [b_share(c) for c in full]
    adj_f = os.path.join(run_dir, 'obs', 'adjacency.tsv')
    if os.path.exists(adj_f):
        adj = pd.read_csv(adj_f, sep='\t')
        adj['AID'] = adj['AID'].astype(str)
        ac = ac.merge(adj[['AID', 'EID-1', 'EID-2', '#NOV']], on='AID', how='left')
    return ac


def species_haplotype(junctions):
    """Single haplotype per species if all its junctions are AA or all BB, else 'mixed'."""
    out = {}
    for sp, g in junctions[junctions['IS_ECDNA']].groupby('SPECIES'):
        letters = set(''.join(''.join(p) for p in g['PHASINGS']))
        out[sp] = letters.pop() if len(letters) == 1 else 'mixed'
    return out


def truth_block_orientation(run_dir, block_size):
    f = os.path.join(run_dir, 'truth', 'phasing.tsv')
    if not os.path.exists(f):
        return None
    ph = pd.read_csv(f, sep='\t', usecols=['#CHR', 'POS', 'XI'])
    ph['#CHR'] = std_chr(ph['#CHR']).values
    blk = (ph['POS'] - 1) // block_size if block_size > 0 else 0
    ph['block'] = ph['#CHR'] + ':' + blk.astype(str) if block_size > 0 else ph['#CHR']
    g = ph.groupby('block')['XI'].agg(['mean', 'size'])
    g['truth_orientation'] = np.where(g['mean'] > 0, 1, -1)
    g['truth_purity'] = (1 + g['mean'].abs()) / 2
    return g


def check_diag(folder, run_dir, blocks_truth, block_size):
    """Check 6: the annotated DIAG of one folder, or None when it has no rck_input/."""
    import clone_profiles as cp
    import rck_diag
    d = os.path.join(folder, rck_diag.DIR)
    if not os.path.exists(os.path.join(d, rck_diag.SCNT)):
        return None
    stats = {}
    for line in open(os.path.join(d, rck_diag.LOG)):
        if not line.startswith('#') and '\t' in line:
            k, v = line.rstrip('\n').split('\t', 1)
            stats[k] = v
    scnt = pd.read_csv(os.path.join(d, rck_diag.SCNT), sep='\t')
    clones = [str(c) for c in pd.read_csv(os.path.join(d, rck_diag.PROPS), sep='\t')['clone']]
    index = cp.rows_by_chrom(cp.load_truth_profiles(run_dir))
    orient = blocks_truth['truth_orientation'].to_dict() if blocks_truth is not None else {}
    ok, wrong, partial, kinds = 0, [], 0, defaultdict(int)
    for c, s, e, extra in zip(scnt['chr'], scnt['start'], scnt['end'], scnt['extra']):
        kinds[extra.split('kind=')[-1]] += 1
        cn = cp.parse_cn_extra(extra)
        truth, frac = cp.interval_cn(index, c, s, e)
        partial += frac < 1.0
        o = orient.get(cp.block_name(c, s, block_size))
        bad = []
        for k in clones:
            a, b = cn[k]
            if o == -1:
                a, b = b, a
            ta, tb = truth[k]
            same = (a, b) == (ta, tb) if o is not None else sorted((a, b)) == sorted((ta, tb))
            if not same:
                bad.append(f"{k} {a}/{b} vs truth {ta}/{tb}")
        if bad:
            wrong.append(f"{c}:{s}-{e}: " + ", ".join(bad) + ("" if o is not None else " (block without SNPs)"))
        else:
            ok += 1
    return {'stats': stats, 'n': len(scnt), 'ok': ok, 'wrong': wrong, 'partial': partial, 'kinds': dict(kinds),
            'clones': clones}


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def overlap(intervals, s, e):
    return sum(max(0, min(e, b) - max(s, a)) for a, b in intervals)


# ---------------------------------------------------------------------------
# scoring one output folder
# ---------------------------------------------------------------------------

def score_folder(name, folder, segs, junc, sp_hap, blocks_truth, args, seg_truth=None):
    e = pd.read_csv(os.path.join(folder, 'edges.tsv'), sep='\t', low_memory=False)
    R = {'folder': name}
    span = e[e['EDGE_TYPE'].isin(['reference', 'extremity']) & (e['CHROM_1'] == e['CHROM_2'])]
    spans = defaultdict(list)
    for c, a, b in zip(span['CHROM_1'], span['POS_1'], span['POS_2']):
        spans[c].append((int(min(a, b)), int(max(a, b))))
    spans = {c: merge(v) for c, v in spans.items()}
    total_bp = sum(b - a for v in spans.values() for a, b in v)

    # 1. segment recall
    seg = segs.copy()
    seg['length'] = seg['end'] - seg['start']
    seg['covered_bp'] = [overlap(spans.get(c, []), s, t) for c, s, t in
                         zip(seg['chrom'], seg['start'], seg['end'])]
    seg['coverage_percent'] = 100 * seg['covered_bp'] / seg['length'].clip(lower=1)
    seg['folder'] = name

    # 3a. bp precision: which species does each covered bp belong to?
    truth_iv = defaultdict(lambda: defaultdict(list))
    for sp, c, s, t in zip(segs['species'], segs['chrom'], segs['start'], segs['end']):
        truth_iv[sp][c].append((s, t))
    truth_iv = {sp: {c: merge(v) for c, v in d.items()} for sp, d in truth_iv.items()}
    all_iv = defaultdict(list)
    for d in truth_iv.values():
        for c, v in d.items():
            all_iv[c] += v
    all_iv = {c: merge(v) for c, v in all_iv.items()}
    bp_by_species = {sp: sum(overlap(d.get(c, []), a, b) for c, v in spans.items() for a, b in v)
                     for sp, d in truth_iv.items()}
    in_any = sum(overlap(all_iv.get(c, []), a, b) for c, v in spans.items() for a, b in v)
    main_sp = max(bp_by_species, key=bp_by_species.get) if any(bp_by_species.values()) else None
    R.update(main_species=main_sp, total_bp=total_bp, non_ecdna_bp=total_bp - in_any,
             bp_by_species=bp_by_species)

    # 2/3b. junctions
    var = e[e['EDGE_TYPE'] == 'variant']
    have_aid = 'AID' in var.columns
    present = set(var['AID'].astype(str)) if have_aid else set()
    jt = junc.copy()
    jt['in_subgraph'] = jt['AID'].isin(present)
    R['junctions'] = jt
    R['background_junctions'] = jt[(~jt['IS_ECDNA']) & jt['in_subgraph']]

    # 4. allele calls
    allele = {'seg_ok': 0, 'seg_wrong': [], 'seg_unknown': 0, 'seg_borderline': 0, 'j_ok': 0, 'j_wrong': [],
              'j_other': 0}
    cutoff = getattr(args, 'hap_baf_cutoff', 0.25)
    if 'seg_hap' in e.columns:
        ref = e[(e['EDGE_TYPE'] == 'reference') & (e['seg_hap'].astype(str) != 'no_span')]
        for r in ref.itertuples(index=False):
            a, b = int(min(r.POS_1, r.POS_2)), int(max(r.POS_1, r.POS_2))
            if b - a <= 1:
                continue
            # every species covering this edge (>= 50% inside its truth segments)
            owners = [sp for sp, d in truth_iv.items() if overlap(d.get(r.CHROM_1, []), a, b) >= 0.5 * (b - a)]
            if not owners:
                continue
            want = truth_seg_hap(seg_truth, owners, sp_hap, r.CHROM_1, a, b, cutoff)
            if want == '?':
                continue
            call = str(r.seg_hap)
            if str(getattr(r, 'phase_status', '')) == 'observed' and call in ('A', 'B') and want in ('A', 'B'):
                call = want  # unoriented block: the frame, not the call, decides A or B
            if call in ('unknown', 'nan', ''):
                allele['seg_unknown'] += 1
            elif want == 'borderline':
                allele['seg_borderline'] += 1
            elif call == want:
                allele['seg_ok'] += 1
            else:
                allele['seg_wrong'].append(f"{r.CHROM_1}:{a}-{b} ({'+'.join(owners)}) called {call}, "
                                           f"truth {want}, BAF {r.BAF:.2f}, n_snps {r.n_snps:.0f}")
        if have_aid and 'junction_hap' in var.columns:
            lab = dict(zip(var['AID'].astype(str), var['junction_hap'].astype(str)))
            for r in jt[jt['IS_ECDNA'] & jt['in_subgraph']].itertuples(index=False):
                want, got = read_label(r.B_SHARE, getattr(args, 'junction_purity', 0.8)), lab.get(r.AID, '')
                if got in ('unphased', 'no_data', ''):
                    allele['j_other'] += 1
                elif got == want:
                    allele['j_ok'] += 1
                else:
                    allele['j_wrong'].append(f"{r.AID} ({r.SPECIES}) labelled {got}, truth {'+'.join(r.PHASINGS)}")
    R['allele'] = allele
    R['has_alleles'] = 'seg_hap' in e.columns

    # 5. phase blocks
    pb = os.path.join(folder, 'phase_blocks.tsv')
    R['blocks'] = None
    if blocks_truth is not None and os.path.exists(pb) and os.path.getsize(pb) > 1:
        b = pd.read_csv(pb, sep='\t')
        if len(b):
            b = b.merge(blocks_truth[['truth_orientation', 'truth_purity']], left_on='phase_block',
                        right_index=True, how='left')
            R['blocks'] = b
    return R, seg


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------

def report(results, segs_scored, segs, junc, sp_hap, args):
    ok_all = True
    thr = args.coverage_threshold
    species = sorted(segs['species'].unique())
    L = []
    L.append("=" * 72)
    L.append("TRUTH")
    for sp in species:
        s = segs[segs['species'] == sp]
        j = junc[junc['IS_ECDNA'] & (junc['SPECIES'] == sp)]
        L.append(f"  {sp}: {len(s)} segments, {(s['end'] - s['start']).sum() / 1e6:.2f} Mb on "
                 f"{', '.join(sorted(s['chrom'].unique()))}; {len(j)} junctions "
                 f"(#NOV {j['#NOV'].min():.0f}-{j['#NOV'].max():.0f}); haplotype {sp_hap.get(sp, '?')}")
    multi = junc[junc['IS_ECDNA'] & (junc['PHASINGS'].map(len) > 1)]
    for r in multi.itertuples(index=False):
        L.append(f"  NOTE: {r.AID} ({r.SPECIES}) is traversed with several phasings, "
                 f"{'+'.join(r.PHASINGS)} (truth PHASING keeps {r.PHASING}; scored against all)")
    bg = junc[~junc['IS_ECDNA']]
    if '#NOV' in bg.columns and len(bg):
        L.append(f"  background junctions: {len(bg)} (#NOV max {bg['#NOV'].max():.0f})")

    best = {}
    for R in results:
        name = R['folder']
        L.append("=" * 72)
        L.append(f"{name}: main species = {R['main_species']}")
        L.append(f"  subgraph span {R['total_bp'] / 1e6:.2f} Mb: " +
                 ", ".join(f"{sp} {bp / 1e6:.2f} Mb" for sp, bp in R['bp_by_species'].items()) +
                 f", not in any ecDNA {R['non_ecdna_bp'] / 1e6:.2f} Mb")
        for sp in species:
            s = segs_scored[(segs_scored['folder'] == name) & (segs_scored['species'] == sp)]
            full = (s['coverage_percent'] >= thr).sum()
            j = R['junctions']
            jj = j[j['IS_ECDNA'] & (j['SPECIES'] == sp)]
            L.append(f"  {sp}: segments >= {thr:.0f}% covered {full}/{len(s)}, "
                     f"junctions {jj['in_subgraph'].sum()}/{len(jj)}")
            score = (full, jj['in_subgraph'].sum())
            if sp not in best or score > best[sp][0]:
                best[sp] = (score, name, len(s), len(jj))
            if sp == R['main_species']:
                for r in s[s['coverage_percent'] < thr].itertuples(index=False):
                    L.append(f"    missing/partial {r.chrom}:{r.start}-{r.end} "
                             f"({r.coverage_percent:.0f}%)")
                for _, r in jj[~jj['in_subgraph']].iterrows():
                    L.append(f"    missing junction {r['AID']} {r.get('EID-1', '')} -> "
                             f"{r.get('EID-2', '')} (#NOV {r.get('#NOV', float('nan')):.0f})")
        others = [sp for sp in species if sp != R['main_species'] and R['bp_by_species'][sp] > 0]
        if others:
            L.append(f"  NOTE: also contains parts of {', '.join(others)} (shared chromosomes)")
        bgj = R['background_junctions']
        if len(bgj):
            L.append(f"  background junctions included: {len(bgj)} "
                     f"({', '.join(bgj['AID'].head(8))}{'...' if len(bgj) > 8 else ''})")
        if R['has_alleles']:
            a = R['allele']
            L.append(f"  allele: segment calls correct {a['seg_ok']}, wrong {len(a['seg_wrong'])}, "
                     f"unknown {a['seg_unknown']}, borderline {a['seg_borderline']}; junction labels correct {a['j_ok']}, "
                     f"wrong {len(a['j_wrong'])}, unphased {a['j_other']}")
            for w in a['seg_wrong'] + a['j_wrong']:
                L.append(f"    ! {w}")
            if a['seg_wrong'] or a['j_wrong']:
                ok_all = False
        else:
            L.append("  allele: no allele columns (run without --no-alleles to check)")
        b = R['blocks']
        if b is not None:
            called = b[b['orientation'] != 0]
            agree = (called['orientation'] == called['truth_orientation']).sum()
            L.append(f"  phase blocks: {agree}/{len(called)} oriented correctly, "
                     f"{(b['orientation'] == 0).sum()} undetermined")
            for r in called[called['orientation'] != called['truth_orientation']].itertuples(index=False):
                L.append(f"    ! block {r.phase_block}: called {r.orientation:+d}, truth "
                         f"{r.truth_orientation:+.0f} (truth purity {r.truth_purity:.2f})")
                ok_all = False

        D = R.get('diag')
        if D is not None:
            st = D['stats']
            L.append(f"  DIAG rck_input/: {D['n']} segments ({D['kinds'].get('flank', 0)} flank), "
                     f"{st.get('cn_splits', '?')} copy-number splits, {st.get('novel_observed', '?')} novel + "
                     f"{st.get('novel_imputed', '?')} imputed adjacencies, {st.get('molecule_groups', '?')} molecule "
                     f"groups, clones {', '.join(D['clones'])}")
            L.append(f"  DIAG copy numbers vs truth/rck/rck.scnt.tsv (frame undone): {D['ok']}/{D['n']} segments match"
                     f"; {D['partial']} overlap more than one truth row (slivers below --refine-min-bp, or truth gaps)")
            for w in D['wrong']:
                L.append(f"    ! {w}")
            if D['wrong']:
                ok_all = False

    L.append("=" * 72)
    L.append("VERDICT (best folder per species)")
    for sp in species:
        if sp not in best:
            L.append(f"  {sp}: not found in any folder")
            ok_all = False
            continue
        (full, jfound), name, nseg, nj = best[sp]
        good = full == nseg and jfound == nj
        ok_all &= good
        L.append(f"  {sp}: {'OK  ' if good else 'FAIL'} best folder {name}: "
                 f"segments {full}/{nseg}, junctions {jfound}/{nj}")
    L.append(f"  overall: {'PASS' if ok_all else 'CHECK ABOVE'}")
    return "\n".join(L), ok_all


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run-dir', required=True, help="Simulation run folder (contains truth/ and obs/)")
    ap.add_argument('--out-dir', required=True, help="subgraph_construct.py --out-dir")
    ap.add_argument('--coverage-threshold', type=float, default=80.0)
    ap.add_argument('--junction-purity', type=float, default=0.8,
                    help="Must match the value given to subgraph_construct.py (default 0.8)")
    ap.add_argument('--phase-block-size', type=int, default=1000000,
                    help="Must match the value given to subgraph_construct.py (default 1000000)")
    ap.add_argument('--hap-baf-cutoff', type=float, default=0.25,
                    help="Must match the value given to subgraph_construct.py (default 0.25)")
    ap.add_argument('--min-cn', type=float, default=0.0,
                    help="Ignore truth AA segments with PredictedCopyCount <= this (default 0: "
                         "drops segments deleted from the ecDNA)")
    args = ap.parse_args()

    segs = load_truth_segments(args.run_dir, args.min_cn)
    junc = load_truth_junctions(args.run_dir)
    sp_hap = species_haplotype(junc)
    blocks_truth = truth_block_orientation(args.run_dir, args.phase_block_size)
    seg_truth = truth_segment_haplotypes(args.run_dir)

    folders = sorted(d for d in glob.glob(os.path.join(args.out_dir, '*'))
                     if os.path.exists(os.path.join(d, 'edges.tsv')))
    if not folders:
        sys.exit(f"No */edges.tsv under {args.out_dir}")
    amp_f = os.path.join(args.out_dir, 'discovered_amplicons.json')
    if os.path.exists(amp_f):
        amps = json.load(open(amp_f))
        print(f"discovered_amplicons.json: {len(amps)} amplicon(s)")
        for k, a in enumerate(amps):
            print(f"  rank {k}: {a['node_count']} nodes, max #NOV {a.get('max_support', float('nan')):.0f}, "
                  f"{', '.join(a['target_chromosomes'])}")

    results, scored = [], []
    for f in folders:
        R, s = score_folder(os.path.basename(f), f, segs, junc, sp_hap, blocks_truth, args, seg_truth)
        R['diag'] = check_diag(f, args.run_dir, blocks_truth, args.phase_block_size)
        results.append(R)
        scored.append(s)
    scored = pd.concat(scored, ignore_index=True)
    scored.to_csv(os.path.join(args.out_dir, 'verify_segments.tsv'), sep='\t', index=False)
    text, ok = report(results, scored, segs, junc, sp_hap, args)
    print(text)
    with open(os.path.join(args.out_dir, 'verify_report.txt'), 'w') as fh:
        fh.write(text + "\n")
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()