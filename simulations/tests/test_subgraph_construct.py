"""Tests for subgraph_construct.trim_graph: candidate regions grown along amplified sequence.

Run from simulations/: python -m unittest tests/test_subgraph_construct.py
"""
import os
import sys
import unittest
from types import SimpleNamespace

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from subgraph_construct import trim_graph  # noqa: E402

CHROM = 'chrX'
THRESHOLD = 40.0


def backbone(points):
    """A one-chromosome graph from (position, depth of the reference edge to the next point).

    Every point is a 1 bp extremity with nodes <eid>_+ at pos and <eid>_- at pos + 1, joined by
    an extremity edge; consecutive extremities are joined by a reference edge, as in
    build_full_graph.
    """
    nodes, edges = [], []
    for i, (pos, _) in enumerate(points):
        eid = f"e{i}"
        nodes += [{'NODE_ID': f"{eid}_+", '#CHR': CHROM, 'POS': pos},
                  {'NODE_ID': f"{eid}_-", '#CHR': CHROM, 'POS': pos + 1}]
        edges.append({'NODE_1': f"{eid}_+", 'NODE_2': f"{eid}_-", 'EDGE_TYPE': 'extremity', 'WEIGHT': 0.0,
                      'CHROM_1': CHROM, 'POS_1': pos, 'CHROM_2': CHROM, 'POS_2': pos + 1})
    for i in range(len(points) - 1):
        (a, w), (b, _) = points[i], points[i + 1]
        edges.append({'NODE_1': f"e{i}_-", 'NODE_2': f"e{i + 1}_+", 'EDGE_TYPE': 'reference', 'WEIGHT': w,
                      'CHROM_1': CHROM, 'POS_1': a + 1, 'CHROM_2': CHROM, 'POS_2': b})
    return nodes, edges


def graph(points, junctions):
    """points as in backbone(); junctions are (index, orient, index, orient, reads) variant edges."""
    nodes, edges = backbone(points)
    for i, o1, j, o2, w in junctions:
        p1, p2 = points[i][0] + (o1 == '-'), points[j][0] + (o2 == '-')
        edges.append({'NODE_1': f"e{i}_{o1}", 'NODE_2': f"e{j}_{o2}", 'EDGE_TYPE': 'variant', 'WEIGHT': w,
                      'CHROM_1': CHROM, 'POS_1': p1, 'CHROM_2': CHROM, 'POS_2': p2})
    nodes_df, edges_df = pd.DataFrame(nodes), pd.DataFrame(edges)
    # node statistics that never make a depth seed, so only the junction ends seed
    nodes_df['node_depth'] = 0.0
    nodes_df['strat1_pval'] = 1.0
    return nodes_df, edges_df


def params(**kw):
    p = dict(observed_seeds_only=True, strong_sv_support=20, jump_sv_support=20, seed_pval=0.15,
             seed_cn_mult=2.5, local_buffer=25000, max_merge_gap=1000000, min_island_nodes=5,
             max_extend=5000000)
    p.update(kw)
    return SimpleNamespace(**p)


def covered(te, lo, hi):
    """bp of [lo, hi) covered by the subgraph's reference edges."""
    ref = te[te['EDGE_TYPE'] == 'reference']
    return sum(max(0, min(hi, b) - max(lo, a)) for a, b in zip(ref['POS_1'], ref['POS_2']))


# Background at depth 20 up to 10 Mb; a 1.6 Mb amplified stretch at depth 100 between two
# junction ends at 10.0 and 11.6 Mb, cut by segment boundaries at 10.4, 10.8 and 11.2 Mb;
# background again after 11.6 Mb. One junction joins the two ends (a simple circle).
POINTS = [(5_000_000, 20), (10_000_000, 100), (10_400_000, 100), (10_800_000, 100), (11_200_000, 100),
          (11_600_000, 20), (16_000_000, 20)]
JUNCTIONS = [(1, '-', 5, '+', 60)]


class TestGrowAlongAmplified(unittest.TestCase):

    def test_amplified_stretch_between_junction_ends_is_included(self):
        nodes_df, edges_df = graph(POINTS, JUNCTIONS)
        tn, te, valid, grown = trim_graph(nodes_df, edges_df, params(), {CHROM: THRESHOLD})
        # all four reference edges of the stretch (each 1 bp short of its segment: the 1 bp
        # extremity edges lie between them)
        self.assertEqual(covered(te, 10_000_001, 11_600_000), 1_600_000 - 4)
        # background on either side stays out
        self.assertEqual(covered(te, 5_000_000, 10_000_000), 0)
        self.assertEqual(covered(te, 11_600_001, 16_000_000), 0)
        self.assertEqual(len(grown), 1)
        self.assertFalse(grown[0][3])

    def test_fixed_buffer_only_without_growth(self):
        # --max-extend 0, or no thresholds: the old ±--local-buffer regions, which miss the middle
        nodes_df, edges_df = graph(POINTS, JUNCTIONS)
        for p, thr in ((params(max_extend=0), {CHROM: THRESHOLD}), (params(), None)):
            tn, te, valid, grown = trim_graph(nodes_df, edges_df, p, thr)
            self.assertEqual(grown, [])
            self.assertEqual(covered(te, 10_000_001, 11_600_000), 0)
            self.assertEqual([[int(s), int(e)] for s, e in valid[CHROM]],
                             [[9_975_001, 10_025_001], [11_575_000, 11_625_000]])

    def test_growth_stops_at_max_extend(self):
        nodes_df, edges_df = graph(POINTS, JUNCTIONS)
        # a merge gap below the 750 kb left between the grown ends, so only growth can fill it
        p = params(max_extend=400_000, max_merge_gap=100_000)
        tn, te, valid, grown = trim_graph(nodes_df, edges_df, p, {CHROM: THRESHOLD})
        # each end grows by one 400 kb segment: the left end reaches 10.4 Mb, the right end
        # 11.2 Mb, and the middle 10.4-11.2 Mb is left out and reported as capped
        self.assertEqual(covered(te, 10_000_001, 10_400_000), 400_000 - 1)
        self.assertEqual(covered(te, 11_200_001, 11_600_000), 400_000 - 1)
        self.assertEqual(covered(te, 10_400_001, 11_200_000), 0)
        self.assertTrue(grown[0][3])


if __name__ == '__main__':
    unittest.main()
