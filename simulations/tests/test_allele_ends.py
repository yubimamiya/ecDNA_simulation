"""Tests for the simulator's per-end junction read table (src/emit_counts.py::_allele_end_table,
obs/adjacency_allele_ends.tsv).

Run from simulations/: python -m unittest tests/test_allele_ends.py
"""
import os
import sys
import types
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'src'))
import emit_counts  # noqa: E402


def grid(signs):
    """Two 1 Mb phase blocks on one chromosome, 1 kb bins, one het site per block with the given
    observed orientations (xi)."""
    bins = np.arange(2000)
    return types.SimpleNamespace(bin_chrom=np.zeros(2000, dtype=int), bin_start=bins * 1000,
                                 snp_bin=np.array([10, 1010]), snp_xi=np.array(signs, dtype=np.int8))


CFG = {'haplotypes': ['A', 'B'], 'bin_size': 1000, 'l0_grid': {'phase_block_length': 1_000_000}}


def tables(phase, n_a, n_b, bin1=5, bin2=1500):
    key = (bin1, '+', bin2, '-')
    adjacency = pd.DataFrame([{'AID': 'j1', 'EID-1': 'e1', 'EID-2': 'e2'}])
    allele = pd.DataFrame([{'AID': 'j1', '#NOV_A': n_a, '#NOV_B': n_b, '#NOV_U': 0}])
    return adjacency, allele, {key: {'total': sum(phase.values()), 'phase': phase}}, {key: 'j1'}


class TestAlleleEnds(unittest.TestCase):
    def run_table(self, phase, n_a, n_b, signs=(1, 1)):
        adjacency, allele, collapsed, aid_of_key = tables(phase, n_a, n_b)
        return emit_counts._allele_end_table(CFG, grid(signs), adjacency, allele, collapsed, aid_of_key,
                                             np.random.default_rng(0)).iloc[0]

    def test_crossing_junction_reads_go_to_their_end(self):
        row = self.run_table({('A', 'B'): 10.0}, n_a=6, n_b=8)
        self.assertEqual((row['#NOV_A-1'], row['#NOV_B-1'], row['#NOV_A-2'], row['#NOV_B-2']), (6, 0, 0, 8))

    def test_same_haplotype_junction_reads_split_between_ends(self):
        row = self.run_table({('B', 'B'): 10.0}, n_a=0, n_b=40)
        self.assertEqual(row['#NOV_A-1'] + row['#NOV_A-2'], 0)
        self.assertEqual(row['#NOV_B-1'] + row['#NOV_B-2'], 40)
        self.assertGreater(row['#NOV_B-1'], 0)
        self.assertGreater(row['#NOV_B-2'], 0)

    def test_observed_frame_of_each_block(self):
        # end 2's block is observed flipped (xi = -1): its B reads are reported as A
        row = self.run_table({('A', 'B'): 10.0}, n_a=6, n_b=8, signs=(1, -1))
        self.assertEqual((row['#NOV_A-1'], row['#NOV_B-1'], row['#NOV_A-2'], row['#NOV_B-2']), (6, 0, 8, 0))

    def test_block_without_het_site_gives_no_tagged_reads(self):
        adjacency, allele, collapsed, aid_of_key = tables({('A', 'A'): 1.0}, 10, 0, bin2=1500)
        g = grid((1, 1))
        g.snp_bin = np.array([10])
        g.snp_xi = np.array([1], dtype=np.int8)
        row = emit_counts._allele_end_table(CFG, g, adjacency, allele, collapsed, aid_of_key, np.random.default_rng(0)).iloc[0]
        self.assertEqual((row['#NOV_A-2'], row['#NOV_B-2']), (0, 0))


if __name__ == '__main__':
    unittest.main()
