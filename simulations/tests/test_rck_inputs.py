"""Tests for rck_inputs.subgraph_paths: long-read paths clipped to the subgraph's resolution.

Run from simulations/: python -m unittest tests/test_rck_inputs.py
"""
import os
import sys
import tempfile
import unittest

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from rck_inputs import clip_path, subgraph_paths  # noqa: E402

# the v2 ctrl_dup_s702 subgraph's breakpoint extremities (no node at 57779999+/57780000-,
# a reference continuation that was a haplotype switch under per-step labels)
EIDS = {'chr16:57756000-', 'chr16:58774999+', 'chr16:60122000-', 'chr16:61476999+',
        'chr16:61477000-', 'chr16:62101999+'}


def toks(s):
    return s.split(',')


class ClipPathTest(unittest.TestCase):
    def test_all_nodes_unchanged(self):
        p = toks('chr16:57756000-@-,chr16:58774999+@+,chr16:60122000-@-,chr16:61476999+@+')
        self.assertEqual(clip_path(p, EIDS), p)

    def test_outer_read_ends_need_not_be_nodes(self):
        p = toks('chr16:57779999+@+,chr16:57756000-@-,chr16:61477000-@-,chr16:61900999+@+')
        self.assertEqual(clip_path(p, EIDS), p)

    def test_reference_continuation_merged(self):
        # 57756000..57779999 then 57780000..58774999 is one traversal of the subgraph
        p = toks('chr16:58774999+@+,chr16:57780000-@-,chr16:57779999+@+,chr16:57756000-@-,'
                 'chr16:61477000-@-,chr16:61900999+@+')
        self.assertEqual(clip_path(p, EIDS),
                         toks('chr16:58774999+@+,chr16:57756000-@-,chr16:61477000-@-,chr16:61900999+@+'))

    def test_only_reference_joins_dropped(self):
        p = toks('chr16:57756000-@-,chr16:57779999+@+,chr16:57780000-@-,chr16:58774999+@+')
        self.assertIsNone(clip_path(p, EIDS))

    def test_junction_outside_subgraph_dropped(self):
        p = toks('chr16:57756000-@-,chr16:58774999+@+,chr16:60122000-@-,chr16:60445999+@+,'
                 'chr1:100-@-,chr1:200+@+')
        self.assertIsNone(clip_path(p, EIDS))

    def test_non_adjacent_missing_extremity_dropped(self):
        # 60445999+ -> 60500000- is no reference continuation
        p = toks('chr16:60122000-@-,chr16:60445999+@+,chr16:60500000-@-,chr16:61476999+@+')
        self.assertIsNone(clip_path(p, EIDS))


class SubgraphPathsTest(unittest.TestCase):
    def test_table(self):
        rows = [('p1', 'chr16:58774999+@+,chr16:57780000-@-,chr16:57779999+@+,chr16:57756000-@-,'
                       'chr16:61477000-@-,chr16:61900999+@+', 6, 34),
                ('p2', 'chr1:1-@-,chr1:9+@+,chr1:20-@-,chr1:30+@+', 4, 5)]
        nodes = pd.DataFrame({'EID': sorted(EIDS)})
        with tempfile.TemporaryDirectory() as d:
            pd.DataFrame(rows, columns=['PID', 'PATH', 'NSTEP', '#NOV']).to_csv(
                os.path.join(d, 'path.tsv'), sep='\t', index=False)
            out = subgraph_paths(d, nodes)
        self.assertEqual(list(out['PID']), ['p1'])
        self.assertEqual(out.iloc[0]['NSTEP'], 4)
        self.assertEqual(out.iloc[0]['#NOV'], 34)


if __name__ == '__main__':
    unittest.main()
