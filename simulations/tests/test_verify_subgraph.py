"""Tests for verify_subgraph.py's junction truth: every phasing a junction is traversed with.

A junction the walk traverses with several phasings (runs simulated with hap_labels per_step) has
one PHASING in truth/adjacency_clone.tsv, the most common, and all of them, per clone, in
truth/rck/rck.acnt.tsv. The read label is scored against the B share of all of them.

Segment calls are scored against the summed A/B copies of every species covering a segment
(truth/rck/rck.scnt.tsv), so a segment two species share on different haplotypes is AB.

Run from simulations/: python -m unittest tests/test_verify_subgraph.py
"""
import os
import sys
import tempfile
import unittest
from argparse import Namespace

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import verify_subgraph as vs  # noqa: E402


def acnt_row(aid, **cn):
    """rck.acnt.tsv row; cn maps clone -> {phasing: copies}."""
    full = {clone: {ph: by.get(ph, 0) for ph in vs.PHASINGS} for clone, by in cn.items()}
    return {'aid': aid, 'chr1': 'chr1', 'coord1': 1, 'strand1': '+', 'chr2': 'chr1', 'coord2': 2, 'strand2': '-',
            'extra': f"at=N;cn={full}"}


def write_run(directory, with_acnt=True):
    """Three ecDNA junctions of ecdna1 in a tumor of 20% normal, 50% clone1 and 30% clone2:
    j1 AA + BB (a junction copied onto both haplotypes), j2 AA + BA, j3 AB only."""
    truth = os.path.join(directory, 'truth')
    os.makedirs(os.path.join(truth, 'rck'))
    pd.DataFrame({'AID': ['j1', 'j2', 'j3'], 'ORIGIN_CLONE': 'ecdna', 'SHARED_CLONES': '.', 'N_CLONES': 0,
                  'PHASING': ['BB', 'AA', 'AB'], 'IS_ECDNA': True, 'SPECIES': 'ecdna1'}).to_csv(
        os.path.join(truth, 'adjacency_clone.tsv'), sep='\t', index=False)
    pd.DataFrame([
        {'SAMPLE': 'normal', 'KIND': 'clone', 'ID': 'normal', 'U': 1.0},
        {'SAMPLE': 'tumor1', 'KIND': 'clone', 'ID': 'normal', 'U': 0.2},
        {'SAMPLE': 'tumor1', 'KIND': 'clone', 'ID': 'clone1', 'U': 0.5},
        {'SAMPLE': 'tumor1', 'KIND': 'clone', 'ID': 'clone2', 'U': 0.3},
    ]).to_csv(os.path.join(truth, 'proportions.tsv'), sep='\t', index=False)
    if with_acnt:
        pd.DataFrame([
            acnt_row('j1', normal={}, clone1={'AA': 40, 'BB': 40}, clone2={'AA': 20, 'BB': 20}),
            acnt_row('j2', normal={}, clone1={'AA': 20, 'BA': 20}, clone2={'AA': 10, 'BA': 10}),
            acnt_row('j3', normal={}, clone1={'AB': 10}, clone2={'AB': 5}),
        ]).to_csv(os.path.join(truth, 'rck', 'rck.acnt.tsv'), sep='\t', index=False)
    return directory


class TruthPhasings(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.tmp.cleanup()

    def test_every_phasing_and_the_read_share(self):
        junc = vs.load_truth_junctions(write_run(self.tmp.name)).set_index('AID')
        self.assertEqual(junc.loc['j1', 'PHASINGS'], ('AA', 'BB'))
        self.assertEqual(junc.loc['j2', 'PHASINGS'], ('AA', 'BA'))
        self.assertEqual(junc.loc['j3', 'PHASINGS'], ('AB',))
        # j2: AA reports A, BA either end, so B is a quarter of the reads
        self.assertAlmostEqual(junc.loc['j1', 'B_SHARE'], 0.5)
        self.assertAlmostEqual(junc.loc['j2', 'B_SHARE'], 0.25)
        self.assertAlmostEqual(junc.loc['j3', 'B_SHARE'], 0.5)

    def test_bulk_copies_use_the_tumor_clone_shares(self):
        copies = vs.truth_phasing_copies(write_run(self.tmp.name))
        self.assertAlmostEqual(copies['j1']['AA'], 0.5 * 40 + 0.3 * 20)
        self.assertNotIn('AB', copies['j1'])

    def test_read_label_from_the_share(self):
        self.assertEqual(vs.read_label(0.5, 0.8), 'mixed')
        self.assertEqual(vs.read_label(0.25, 0.8), 'mixed')
        self.assertEqual(vs.read_label(0.1, 0.8), 'A')
        self.assertEqual(vs.read_label(0.95, 0.8), 'B')
        self.assertEqual(vs.read_label(np.nan, 0.8), '?')

    def test_without_acnt_the_one_phasing(self):
        junc = vs.load_truth_junctions(write_run(self.tmp.name, with_acnt=False)).set_index('AID')
        self.assertEqual(junc.loc['j1', 'PHASINGS'], ('BB',))
        self.assertAlmostEqual(junc.loc['j1', 'B_SHARE'], 1.0)
        self.assertEqual(vs.read_label(junc.loc['j3', 'B_SHARE'], 0.8), 'mixed')

    def test_mixed_label_on_a_multi_phasing_junction_is_correct(self):
        """The ctrl_dup_s702 case: reads 50/50 on a junction copied as AA and BB."""
        run = write_run(self.tmp.name)
        sub = os.path.join(self.tmp.name, 'union')
        os.makedirs(sub)
        pd.DataFrame([{'NODE_1': n, 'NODE_2': n + 'x', 'EDGE_TYPE': 'variant', 'WEIGHT': 100, 'CHROM_1': 'chr1',
                       'POS_1': 1, 'CHROM_2': 'chr1', 'POS_2': 2, 'AID': n, 'junction_hap': lab, 'seg_hap': ''}
                      for n, lab in (('j1', 'mixed'), ('j2', 'mixed'), ('j3', 'mixed'))]).to_csv(
            os.path.join(sub, 'edges.tsv'), sep='\t', index=False)
        junc = vs.load_truth_junctions(run)
        segs = pd.DataFrame({'species': ['ecdna1'], 'chrom': ['chr1'], 'start': [0], 'end': [10]})
        R, _ = vs.score_folder('union', sub, segs, junc, vs.species_haplotype(junc), None,
                               Namespace(coverage_threshold=80.0, junction_purity=0.8))
        self.assertEqual(R['allele']['j_ok'], 3)
        self.assertEqual(R['allele']['j_wrong'], [])



def scnt_row(chrom, start, end, **cn):
    """rck.scnt.tsv row (1-based start); cn maps clone -> {'A': copies, 'B': copies}."""
    return {'chr': chrom, 'start': start + 1, 'end': end, 'extra': f"cn={cn}"}


class SegmentCalls(unittest.TestCase):
    """ecdna1 (haplotype A, 20 copies) covers chr1:0-300; ecdna2, nested in it, covers chr1:100-200
    with 20 B copies. Normal cells and the chromosomes add one A and one B everywhere."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.run = write_run(self.tmp.name)
        norm = {'A': 1, 'B': 1}
        pd.DataFrame([
            scnt_row('chr1', 0, 100, normal=norm, clone1={'A': 21, 'B': 1}, clone2={'A': 21, 'B': 1}),
            scnt_row('chr1', 100, 200, normal=norm, clone1={'A': 21, 'B': 21}, clone2={'A': 21, 'B': 21}),
            scnt_row('chr1', 200, 300, normal=norm, clone1={'A': 21, 'B': 1}, clone2={'A': 21, 'B': 1}),
        ]).to_csv(os.path.join(self.run, 'truth', 'rck', 'rck.scnt.tsv'), sep='\t', index=False)
        self.segs = pd.DataFrame({'species': ['ecdna1', 'ecdna2'], 'chrom': 'chr1', 'start': [0, 100], 'end': [300, 200]})
        self.junc = pd.DataFrame({'AID': ['x'], 'IS_ECDNA': [True], 'SPECIES': ['ecdna1'], 'PHASINGS': [('AA',)],
                                  'B_SHARE': [0.0]})

    def tearDown(self):
        self.tmp.cleanup()

    def score(self, calls, status='oriented', seg_truth=True):
        sub = os.path.join(self.tmp.name, 'union')
        os.makedirs(sub, exist_ok=True)
        pd.DataFrame([{'NODE_1': f'n{a}', 'NODE_2': f'n{b}', 'EDGE_TYPE': 'reference', 'WEIGHT': 20, 'CHROM_1': 'chr1',
                       'POS_1': a, 'CHROM_2': 'chr1', 'POS_2': b, 'seg_hap': call, 'BAF': 0.5, 'n_snps': 10,
                       'phase_status': status} for (a, b), call in calls.items()]).to_csv(
            os.path.join(sub, 'edges.tsv'), sep='\t', index=False)
        sp_hap = {'ecdna1': 'A', 'ecdna2': 'B'}
        truth = vs.truth_segment_haplotypes(self.run) if seg_truth else None
        R, _ = vs.score_folder('union', sub, self.segs, self.junc, sp_hap, None,
                               Namespace(coverage_threshold=80.0), truth)
        return R['allele']

    def test_bulk_copies_from_scnt(self):
        t = vs.truth_segment_haplotypes(self.run)
        self.assertEqual(list(t['start']), [0, 100, 200])
        # 0.2 normal + 0.5 clone1 + 0.3 clone2
        self.assertAlmostEqual(t['cn_A'].iloc[1], 0.2 + 0.8 * 21)
        self.assertAlmostEqual(t['cn_B'].iloc[0], 1.0)

    def test_expected_call_and_borderline(self):
        self.assertEqual(vs.expected_seg_hap(0.05, 0.25), 'A')
        self.assertEqual(vs.expected_seg_hap(0.5, 0.25), 'AB')
        self.assertEqual(vs.expected_seg_hap(0.9, 0.25), 'B')
        self.assertEqual(vs.expected_seg_hap(0.27, 0.25), 'borderline')
        self.assertEqual(vs.expected_seg_hap(np.nan, 0.25), '?')

    def test_shared_segment_is_scored_against_both_species(self):
        """The nested segment carries A (ecdna1) and B (ecdna2) copies: AB is right, B is wrong."""
        a = self.score({(0, 100): 'A', (100, 200): 'AB', (200, 300): 'A'})
        self.assertEqual((a['seg_ok'], a['seg_wrong']), (3, []))
        a = self.score({(100, 200): 'B'})
        self.assertEqual(a['seg_ok'], 0)
        self.assertIn('ecdna1+ecdna2', a['seg_wrong'][0])

    def test_without_scnt_the_species_labels_are_summed(self):
        a = self.score({(0, 100): 'A', (100, 200): 'AB'}, seg_truth=False)
        self.assertEqual((a['seg_ok'], a['seg_wrong']), (2, []))

    def test_unoriented_block_frame_is_free(self):
        """On an unoriented block (phase_status observed) a pure call is right whichever letter."""
        a = self.score({(0, 100): 'B'}, status='observed')
        self.assertEqual(a['seg_ok'], 1)
        a = self.score({(0, 100): 'AB'}, status='observed')
        self.assertEqual(len(a['seg_wrong']), 1)


if __name__ == '__main__':
    unittest.main()
