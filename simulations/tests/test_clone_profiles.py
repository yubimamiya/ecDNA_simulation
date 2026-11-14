"""Tests for clone_profiles.py (HATCHet stand-in, observed phase frame) and rck_diag.py (the
annotated DIAG in RCK's input formats).

Run from simulations/: python -m unittest tests/test_clone_profiles.py
"""
import os
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import clone_profiles as cp  # noqa: E402
import rck_diag  # noqa: E402

C = 'chr17'


def write_truth(run_dir, rows, props):
    """rows: (chrom, start, end, {clone: (A, B)}); props: (SAMPLE, ID, U)."""
    os.makedirs(os.path.join(run_dir, 'truth', 'rck'))
    pd.DataFrame([{'chr': c, 'start': s, 'end': e,
                   'extra': 'cn={' + ', '.join(f"'{k}': {{'A': {a}, 'B': {b}}}" for k, (a, b) in cn.items()) + '}'}
                  for c, s, e, cn in rows]).to_csv(os.path.join(run_dir, 'truth', 'rck', 'rck.scnt.tsv'), sep='\t', index=False)
    p = [{'SAMPLE': s, 'KIND': 'clone', 'ID': i, 'U': u, 'V': u, 'GENOME_LENGTH': 1.0, 'CLONE': '', 'PSI': '', 'PHI': ''}
         for s, i, u in props]
    p.append({'SAMPLE': '.', 'KIND': 'ecdna_psi', 'ID': 'ecdna1', 'U': 1.0, 'V': '', 'GENOME_LENGTH': '', 'CLONE': 'clone1',
              'PSI': 20.0, 'PHI': ''})
    pd.DataFrame(p).to_csv(os.path.join(run_dir, 'truth', 'proportions.tsv'), sep='\t', index=False)


TRUTH_ROWS = [(C, 1, 3_000_000, {'normal': (1, 1), 'clone1': (1, 1), 'clone2': (1, 1)}),
              (C, 3_000_001, 4_000_000, {'normal': (1, 1), 'clone1': (11, 1), 'clone2': (6, 1)}),
              (C, 4_000_001, 4_500_000, {'normal': (1, 1), 'clone1': (11, 1), 'clone2': (1, 1)}),
              (C, 4_500_001, 10_000_000, {'normal': (1, 1), 'clone1': (1, 1), 'clone2': (1, 1)})]
TRUTH_PROPS = [('normal', 'normal', 1.0), ('tumor1', 'normal', 0.2), ('tumor1', 'clone1', 0.5), ('tumor1', 'clone2', 0.3),
               ('tumor2', 'normal', 0.1), ('tumor2', 'clone1', 0.1), ('tumor2', 'clone2', 0.8)]


class TestTruthProfiles(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        write_truth(self.tmp.name, TRUTH_ROWS, TRUTH_PROPS)

    def tearDown(self):
        self.tmp.cleanup()

    def test_tumor_clones_only_with_u_of_first_tumor_sample(self):
        t = cp.load_truth_profiles(self.tmp.name)
        self.assertEqual(list(t.columns), cp.COLUMNS)
        self.assertEqual(cp.clones_of(t), ['clone1', 'clone2'])
        self.assertEqual(t.attrs['sample'], 'tumor1')
        self.assertEqual(t.drop_duplicates('clone').set_index('clone')['u'].to_dict(), {'clone1': 0.5, 'clone2': 0.3})
        r = t[(t['start'] == 3_000_001) & (t['clone'] == 'clone1')].iloc[0]
        self.assertEqual((r['cn_A'], r['cn_B'], r['end']), (11, 1, 4_000_000))
        self.assertEqual(len(t), 2 * len(TRUTH_ROWS))

    def test_sample_choice_and_normal(self):
        t = cp.load_truth_profiles(self.tmp.name, 'tumor2', include_normal=True)
        self.assertEqual(t.drop_duplicates('clone').set_index('clone')['u'].to_dict(),
                         {'normal': 0.1, 'clone1': 0.1, 'clone2': 0.8})
        with self.assertRaises(ValueError):
            cp.load_truth_profiles(self.tmp.name, 'tumor9')

    def test_parse_cn_extra_with_other_fields(self):
        self.assertEqual(cp.parse_cn_extra("kind=x;cn={'c1': {'A': 2, 'B': 0}}"), {'c1': (2, 0)})
        with self.assertRaises(ValueError):
            cp.parse_cn_extra('kind=x')

    def test_change_points_and_interval_cn(self):
        idx = cp.rows_by_chrom(cp.load_truth_profiles(self.tmp.name))
        self.assertEqual(cp.change_points(idx, C).tolist(), [3_000_000, 4_000_000, 4_500_000])
        cn, frac = cp.interval_cn(idx, C, 3_999_001, 4_002_000)  # 1000 bp in row 2, 2000 in row 3
        self.assertEqual(cn['clone2'], (1, 1))
        self.assertAlmostEqual(frac, 2 / 3)
        cn, frac = cp.interval_cn(idx, C, 20_000_000, 20_000_100)  # beyond the rows: nearest row
        self.assertEqual((cn['clone1'], frac), ((1, 1), 0.0))
        self.assertEqual(cp.interval_cn(idx, 'chr1', 1, 2), (None, 0.0))


class TestHatchetProfiles(unittest.TestCase):
    def test_parse(self):
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, 'best.seg.ucn')
            pd.DataFrame([{'#CHR': '17', 'START': 0, 'END': 100, 'SAMPLE': 's1', 'cn_normal': '1|1', 'u_normal': 0.1,
                           'cn_clone1': '3|1', 'u_clone1': 0.9},
                          {'#CHR': '17', 'START': 0, 'END': 100, 'SAMPLE': 's2', 'cn_normal': '1|1', 'u_normal': 0.5,
                           'cn_clone1': '3|1', 'u_clone1': 0.5}]).to_csv(f, sep='\t', index=False)
            t = cp.load_hatchet_profiles(f)
            self.assertEqual(t.values.tolist(), [['chr17', 1, 100, 'clone1', 0.9, 3, 1]])
            self.assertEqual(cp.load_hatchet_profiles(f, 's2')['u'].tolist(), [0.5])
            self.assertEqual(len(cp.load_hatchet_profiles(f, include_normal=True)), 2)


class TestObservedFrame(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        write_truth(self.tmp.name, TRUTH_ROWS, TRUTH_PROPS)
        self.t = cp.load_truth_profiles(self.tmp.name)
        tn = cp.load_truth_profiles(self.tmp.name, include_normal=True)
        self.idx_n = cp.rows_by_chrom(tn)
        self.u_n = tn.drop_duplicates('clone').set_index('clone')['u'].to_dict()

    def tearDown(self):
        self.tmp.cleanup()

    def frame(self, flipped_blocks):
        """Observed counts: true BAF in block 3 is low (A amplified); blocks in flipped_blocks report it mirrored."""
        def counts(chrom, lo0, hi0):
            blk = lo0 // 1_000_000
            if blk == 3:
                a, b = (10, 90) if blk in flipped_blocks else (90, 10)
                return 100, a, b
            return 100, 50, 50
        spans = [(C, 3_000_001, 3_500_000), (C, 3_500_001, 4_000_000), (C, 2_000_001, 3_000_000)]
        return cp.observed_frame_blocks(self.idx_n, self.u_n, {}, 1_000_000, spans, counts=counts)

    def test_frame_follows_counts_not_truth(self):
        f = self.frame(flipped_blocks={3}).set_index('phase_block')
        self.assertEqual(f.loc['chr17:3', 'flip'], -1)
        self.assertEqual(f.loc['chr17:3', 'n_snps'], 200)
        self.assertEqual(f.loc['chr17:2', 'status'], 'undetermined')  # balanced copy numbers
        self.assertEqual(self.frame(flipped_blocks=set()).set_index('phase_block').loc['chr17:3', 'flip'], 1)

    def test_to_observed_frame_swaps_flipped_blocks(self):
        rows = self.t[self.t['start'] == 3_000_001].copy()
        out = cp.to_observed_frame(rows, self.frame(flipped_blocks={3}), 1_000_000)
        self.assertEqual(out[['cn_A', 'cn_B']].values.tolist(), [[1, 11], [1, 6]])
        self.assertEqual(rows[['cn_A', 'cn_B']].values.tolist(), [[11, 1], [6, 1]])  # input untouched

    def test_row_across_blocks_raises(self):
        with self.assertRaises(ValueError):
            cp.to_observed_frame(self.t, self.frame(set()), 1_000_000)

    def test_block_index_matches_simulator(self):
        self.assertEqual([cp.block_index(p, 1_000_000) for p in (1, 1_000_000, 1_000_001)], [0, 0, 1])


def edges(segments, junctions, extremities=()):
    """A trimmed-subgraph edge table: segments (start, end) on C; junctions (aid, pos1, o1, pos2, o2, reads, type);
    extremities (node, reads) set #REF on a node."""
    rows = [{'NODE_1': f"s{s}", 'NODE_2': f"e{e}", 'EDGE_TYPE': 'reference', 'WEIGHT': 10.0, 'CHROM_1': C, 'POS_1': s,
             'CHROM_2': C, 'POS_2': e} for s, e in segments]
    for aid, p1, o1, p2, o2, w, etype in junctions:
        rows.append({'NODE_1': f"n{p1}{o1}", 'NODE_2': f"n{p2}{o2}", 'EDGE_TYPE': etype, 'WEIGHT': w, 'AID': aid,
                     'ORIENT_1': o1, 'ORIENT_2': o2, 'CHROM_1': C, 'POS_1': p1, 'CHROM_2': C, 'POS_2': p2,
                     'junction_hap': 'A' if etype == 'variant' else 'imputed'})
    for node, w in extremities:
        rows.append({'NODE_1': node, 'NODE_2': node + 'x', 'EDGE_TYPE': 'extremity', 'WEIGHT': w, 'CHROM_1': C,
                     'POS_1': 0, 'CHROM_2': C, 'POS_2': 0})
    return pd.DataFrame(rows)


class TestDiagSegments(unittest.TestCase):
    def test_subgraph_segments_sorted_and_overlap_checked(self):
        te = edges([(3_000_001, 3_500_000), (2_000_001, 3_000_000)], [])
        self.assertEqual(rck_diag.subgraph_segments(te), [(C, 2_000_001, 3_000_000), (C, 3_000_001, 3_500_000)])
        with self.assertRaises(ValueError):
            rck_diag.subgraph_segments(edges([(1, 100), (50, 200)], []))

    def test_novel_adjacencies_drop_reference_joins_and_duplicates(self):
        te = edges([], [('v1', 100, '+', 500, '-', 30, 'variant'),
                        ('i1', 500, '-', 100, '+', 99, 'imputed_variant'),   # same positions as v1
                        ('i2', 200, '+', 201, '-', 50, 'imputed_variant'),   # the reference join at 200|201
                        ('i3', 300, '+', 100, '-', 40, 'imputed_variant')],
                   extremities=[('n100+', 7)])
        adjs, node_aid, msg = rck_diag.novel_adjacencies(te)
        self.assertEqual([a['aid'] for a in adjs], ['v1', 'i3'])
        self.assertEqual(adjs[0]['extra']['#REF'], '7,NA')
        self.assertEqual(adjs[0]['extra']['imputed'], 0)
        self.assertEqual(adjs[1]['extra']['imputed'], 1)
        self.assertEqual(node_aid[frozenset(('n500-', 'n100+'))], 'v1')
        self.assertEqual(len(msg), 2)
        self.assertEqual(dict(rck_diag.cut_points(adjs)), {C: {100, 499, 300, 99}})

    def test_flanks_fill_small_gaps_and_stop_at_large_ones(self):
        segs = [(C, 10_000_001, 11_000_000), (C, 11_500_001, 12_000_000), (C, 20_000_001, 21_000_000)]
        out = rck_diag.with_flanks(segs, {}, 1_000_000, chrom_end={C: 21_400_000})
        flanks = [(s, e) for c, s, e, k in out if k == 'flank']
        self.assertEqual(flanks, [(9_000_001, 10_000_000), (11_000_001, 11_250_000), (11_250_001, 11_500_000),
                                  (12_000_001, 13_000_000), (19_000_001, 20_000_000), (21_000_001, 21_400_000)])

    def test_flanks_around_an_adjacency_end_off_the_segments(self):
        out = rck_diag.with_flanks([(C, 5_000_001, 6_000_000)], {C: {8_000_000, 5_000_000}}, 100)
        self.assertEqual([(s, e, k) for c, s, e, k in out],
                         [(4_999_901, 5_000_000, 'flank'), (5_000_001, 6_000_000, 'subgraph'), (6_000_001, 6_000_100, 'flank'),
                          (7_999_901, 8_000_000, 'flank'), (8_000_001, 8_000_100, 'flank')])

    def test_refine_cuts(self):
        pieces = [(C, 999_001, 1_200_000, 'subgraph')]
        breaks = {C: np.array([999_100, 1_100_000, 1_199_800])}
        out, n = rck_diag.refine(pieces, {C: {1_150_000}}, breaks, 1_000_000, 500)
        # block end 1_000_000 and the adjacency cut always; CN breaks 999_100 (100 bp sliver) and
        # 1_199_800 (200 bp sliver) are skipped, 1_100_000 is kept
        self.assertEqual([(s, e) for _, s, e, _ in out],
                         [(999_001, 1_000_000), (1_000_001, 1_100_000), (1_100_001, 1_150_000), (1_150_001, 1_200_000)])
        self.assertEqual(n, 1)

    def test_telomeres_are_outer_ends(self):
        pieces = [(C, 1, 10, 'flank'), (C, 11, 20, 'subgraph'), (C, 100, 200, 'flank')]
        self.assertEqual(rck_diag.telomeres_of(pieces), [(C, 1, '-'), (C, 20, '+'), (C, 100, '-'), (C, 200, '+')])

    def test_molecule_groups(self):
        node_aid = {frozenset(('a_+', 'b_-')): 'v1', frozenset(('c_+', 'd_-')): 'v2', frozenset(('e_+', 'f_-')): 'i1'}
        paths = pd.DataFrame([{'PID': 'p1', 'PATH': 'x@-,a@+,b@-,c@+,d@-,y@+', '#NOV': 12},
                              {'PID': 'p2', 'PATH': 'x@-,a@+,b@-,y@+', '#NOV': 5},
                              {'PID': 'p3', 'PATH': 'x@-,a@+,b@-,e@+,f@-,y@+', '#NOV': 5}])
        groups, msg = rck_diag.molecule_groups(paths, node_aid, {'v1', 'v2'})
        self.assertEqual(groups, [{'gid': 'p1', 'aids': 'v1,v2', 'extra': 'agt=M;support=12'}])
        self.assertEqual(len(msg), 1)


class TestDiagWrite(unittest.TestCase):
    """build() + write() on a small two-clone case; the files are read back as RCK's readers do."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        write_truth(self.tmp.name, TRUTH_ROWS, TRUTH_PROPS)
        self.t = cp.load_truth_profiles(self.tmp.name)
        self.tn = cp.load_truth_profiles(self.tmp.name, include_normal=True)
        # one region 3.0-4.5 Mb whose segment 3.5-4.5 Mb spans a clone2 change at 4.0 Mb; a cycle junction
        self.te = edges([(3_000_001, 3_500_000), (3_500_001, 4_500_000)],
                        [('v1', 3_000_001, '-', 4_500_000, '+', 40, 'variant'),
                         ('i1', 3_500_000, '+', 3_000_001, '-', 60, 'imputed_variant')])

        def counts(chrom, lo0, hi0):
            return (100, 10, 90) if lo0 // 1_000_000 == 3 else (100, 50, 50)  # block 3 observed mirrored
        self.diag = rck_diag.build(self.te, self.t, self.tn, {}, flank_bp=1_000_000, counts=counts)
        self.out = os.path.join(self.tmp.name, 'rck_input')
        self.stats = rck_diag.write(self.out, self.diag, phase_blocks=pd.DataFrame(
            [{'phase_block': 'chr17:3', 'votes_same': 0, 'votes_flip': 2, 'orientation': -1}]))

    def tearDown(self):
        self.tmp.cleanup()

    def read(self, name):
        return pd.read_csv(os.path.join(self.out, name), sep='\t')

    def test_segments_flanks_and_copy_numbers(self):
        s = self.read(rck_diag.SCNT)
        spans = list(zip(s['start'], s['end']))
        self.assertEqual(spans, [(2_000_001, 3_000_000), (3_000_001, 3_500_000), (3_500_001, 4_000_000),
                                 (4_000_001, 4_500_000), (4_500_001, 5_000_000), (5_000_001, 5_500_000)])
        cn = [cp.parse_cn_extra(x) for x in s['extra']]
        # block 3 is mirrored in the observed frame; block 4 is not
        self.assertEqual(cn[1], {'clone1': (1, 11), 'clone2': (1, 6)})
        self.assertEqual(cn[3], {'clone1': (11, 1), 'clone2': (1, 1)})
        self.assertEqual(cn[0], {'clone1': (1, 1), 'clone2': (1, 1)})
        self.assertEqual([x.split('kind=')[1] for x in s['extra']], ['flank'] + ['subgraph'] * 3 + ['flank'] * 2)
        self.assertEqual(self.stats['cn_splits'], 0)  # 4.0 Mb is a phase-block end, cut anyway
        self.assertEqual(self.stats['flank_segments'], 3)

    def test_adjacency_files(self):
        a = self.read(rck_diag.ADJ)
        self.assertEqual(list(a.columns), rck_diag.ADJ_COLUMNS)
        self.assertEqual(a['aid'].tolist(), ['v1'])
        self.assertTrue(a['extra'].iloc[0].startswith('at=N;#NOV=40;'))
        for entry in a['extra'].iloc[0].split(';'):  # RCK splits every entry at '='
            self.assertEqual(len(entry.split('=')), 2)
        self.assertEqual(self.read(rck_diag.IMPUTED)['aid'].tolist(), ['i1'])

    def test_fragments_telomeres_bounds_proportions(self):
        f = self.read(rck_diag.FRAG)
        self.assertEqual(list(zip(f['start'], f['end'])), [(2_000_001, 3_000_000), (3_000_001, 4_000_000),
                                                           (4_000_001, 5_000_000), (5_000_001, 5_500_000)])
        self.assertIn('vote_orientation=-1', f['extra'].iloc[1])
        t = self.read(rck_diag.TEL)
        self.assertEqual(list(zip(t['coord'], t['strand'])), [(2_000_001, '-'), (5_500_000, '+')])
        b = self.read(rck_diag.SCNB)
        self.assertIn("'u': 22", b['extra'].iloc[0])  # max(10, 2 x 11)
        self.assertEqual(b['extra'].iloc[0][4:], self.read(rck_diag.SCNT)['extra'].iloc[0].split('cnb=')[1].split(';')[0])
        self.assertEqual(self.read(rck_diag.PROPS).values.tolist(), [['clone1', 0.5], ['clone2', 0.3]])
        self.assertEqual(len(self.read(rck_diag.GROUPS)), 0)

    def test_split_at_clone_change_inside_a_block(self):
        te = edges([(4_200_001, 4_800_000)], [('v1', 4_200_001, '-', 4_800_000, '+', 40, 'variant')])
        diag = rck_diag.build(te, self.t, self.tn, {}, flank_bp=100_000, counts=lambda c, lo, hi: (0, 0, 0))
        spans = [(r['start'], r['end'], r['kind']) for r in diag['segments']]
        self.assertIn((4_200_001, 4_500_000, 'subgraph'), spans)
        self.assertIn((4_500_001, 4_800_000, 'subgraph'), spans)
        self.assertEqual(diag['stats']['cn_splits'], 1)


class TestLabelingGroups(unittest.TestCase):
    """--diag-labeling-groups block: RCK labelling groups from junction_hap, within phase blocks."""
    # three contiguous segments: blocks b1 (two segments) and b2
    SEGS = [{'chrom': C, 'start': 1, 'end': 100, 'phase_block': 'b1'},
            {'chrom': C, 'start': 101, 'end': 200, 'phase_block': 'b1'},
            {'chrom': C, 'start': 201, 'end': 300, 'phase_block': 'b2'}]

    @staticmethod
    def adj(aid, p1, p2, hap):
        """``hap``: one label for both ends, or a (end1, end2) pair of per-end labels."""
        haps = hap if isinstance(hap, tuple) else (hap, hap)
        return {'aid': aid, 'chr1': C, 'coord1': p1[0], 'strand1': p1[1], 'chr2': C, 'coord2': p2[0], 'strand2': p2[1],
                'extra': {'junction_hap': 'NA', 'imputed': 0}, 'end_haps': haps}

    def test_none_writes_nothing(self):
        adjs = [self.adj('j1', (1, '-'), (200, '+'), 'A')]
        self.assertEqual(rck_diag.labeling_groups(adjs, self.SEGS, 'none'), ([], []))

    def test_one_group_per_block_and_label(self):
        adjs = [self.adj('j1', (1, '-'), (200, '+'), 'A'),     # both ends in b1
                self.adj('j2', (101, '-'), (300, '+'), 'A'),   # one end in b1, one in b2
                self.adj('j3', (100, '+'), (201, '-'), 'mixed')]
        groups, msg = rck_diag.labeling_groups(adjs, self.SEGS, 'block')
        self.assertEqual(len(groups), 1)
        g = groups[0]
        self.assertEqual(g['gid'], 'lab_b1_A')
        self.assertEqual(g['aids'], 'j1,j1,j2')
        self.assertIn('agt=L;agl=0,1,0;', g['extra'])
        self.assertTrue(any('b2/A has one end only' in m for m in msg))  # j2's other end: alone in b2

    def test_groups_that_rck_would_merge_are_dropped(self):
        # an A end at 100+ and a B end at 101- are the two sides of one reference adjacency: RCK's
        # refinement would merge their groups into a contradiction
        adjs = [self.adj('j1', (1, '-'), (100, '+'), 'A'),
                self.adj('j2', (101, '-'), (200, '+'), 'B')]
        groups, msg = rck_diag.labeling_groups(adjs, self.SEGS, 'block')
        self.assertEqual(groups, [])
        self.assertTrue(any('dropped groups b1/A, b1/B' in m for m in msg))
        # the same across blocks: 200+ (b1) and 201- (b2) are reference partners
        adjs = [self.adj('j1', (1, '-'), (200, '+'), 'A'),
                self.adj('j2', (201, '-'), (300, '+'), 'A')]
        groups, msg = rck_diag.labeling_groups(adjs, self.SEGS, 'block')
        self.assertEqual(groups, [])

    def test_crossing_junction_ends_go_to_different_groups(self):
        # j1 crosses haplotypes: end 1 reads A, end 2 reads B; both ends in b1
        adjs = [self.adj('j1', (1, '-'), (200, '+'), ('A', 'B')),
                self.adj('j2', (101, '-'), (150, '+'), ('A', 'A')),
                self.adj('j3', (60, '+'), (180, '-'), ('B', 'mixed'))]
        groups, _ = rck_diag.labeling_groups(adjs, [{'chrom': C, 'start': 1, 'end': 60, 'phase_block': 'b1'},
                                                    {'chrom': C, 'start': 61, 'end': 100, 'phase_block': 'b1'},
                                                    {'chrom': C, 'start': 101, 'end': 150, 'phase_block': 'b1'},
                                                    {'chrom': C, 'start': 151, 'end': 179, 'phase_block': 'b1'},
                                                    {'chrom': C, 'start': 180, 'end': 200, 'phase_block': 'b1'}], 'block')
        by_gid = {g['gid']: g for g in groups}
        self.assertEqual(sorted(by_gid), ['lab_b1_A', 'lab_b1_B'])
        self.assertEqual(by_gid['lab_b1_A']['aids'], 'j1,j2,j2')
        self.assertIn('agl=0,0,1;', by_gid['lab_b1_A']['extra'])
        self.assertEqual(by_gid['lab_b1_B']['aids'], 'j1,j3')
        self.assertIn('agl=1,0;', by_gid['lab_b1_B']['extra'])

    def test_no_per_end_labels_no_groups(self):
        a = self.adj('j1', (1, '-'), (200, '+'), 'A')
        a['end_haps'] = None
        groups, msg = rck_diag.labeling_groups([a], self.SEGS, 'block')
        self.assertEqual(groups, [])
        self.assertTrue(any('no per-end read labels' in m for m in msg))

    def test_per_end_read_labels(self):
        import types
        import subgraph_construct as sc
        p = types.SimpleNamespace(min_phased_reads=5, junction_purity=0.8)
        self.assertEqual([sc.end_read_label(*ab, p) for ab in ((9, 1), (1, 9), (5, 5), (2, 1))], ['A', 'B', 'mixed', 'unphased'])
        with tempfile.TemporaryDirectory() as d:
            pd.DataFrame([{'AID': 'j1', 'EID-1': 'chr17:100+', '#NOV_A-1': 9, '#NOV_B-1': 0,
                           'EID-2': 'chr17:500-', '#NOV_A-2': 0, '#NOV_B-2': 7}]).to_csv(
                os.path.join(d, 'adjacency_allele_ends.tsv'), sep='\t', index=False)
            ends = sc.load_adjacency_allele_ends(d)
            self.assertIsNone(sc.load_adjacency_allele_ends(os.path.join(d, 'missing')))
        edges = pd.DataFrame([{'EDGE_TYPE': 'variant', 'AID': 'j1', 'NODE_1': 'chr17:500-_-', 'NODE_2': 'chr17:100+_+'},
                              {'EDGE_TYPE': 'reference', 'AID': 'r', 'NODE_1': 'x_+', 'NODE_2': 'y_-'}])
        out = sc.annotate_end_labels(edges, ends, p)
        # NODE_1 is the adjacency's EID-2 here: ends are matched by extremity, not by column order
        self.assertEqual(list(out[['junction_hap_obs_end1', 'junction_hap_obs_end2']].iloc[0]), ['B', 'A'])
        self.assertEqual(out['junction_hap_obs_end1'].iloc[1], '')

    def test_groups_are_read_by_rck_format(self):
        adjs = [self.adj('j1', (1, '-'), (200, '+'), 'B')]
        groups, _ = rck_diag.labeling_groups(adjs, self.SEGS, 'block')
        extra = dict(kv.split('=') for kv in groups[0]['extra'].split(';'))
        self.assertEqual((extra['agt'], extra['agl']), ('L', '0,1'))


class TestNoneModeDefault(unittest.TestCase):
    def test_default_is_none(self):
        import subgraph_construct
        argv = sys.argv
        try:
            sys.argv = ['subgraph_construct.py', '--sim-dir', 'x', '--out-dir', 'y']
            args = subgraph_construct.parse_args()
        finally:
            sys.argv = argv
        self.assertEqual(args.clone_profiles, 'none')
        self.assertEqual(args.diag_labeling_groups, 'none')
        self.assertEqual(subgraph_construct.load_clone_profiles(args), (None, None))


if __name__ == '__main__':
    unittest.main()
