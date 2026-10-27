"""Tests for the ecDNA haplotype labels of src/structures.py (l2_structures.hap_labels).

inherit_haplotypes gives every copy of a segment the haplotype of its source interval, so a
junction keeps one phasing however often the walk traverses it, and a fold-back never joins the
two haplotypes. label_haplotypes (per_step, the labels of runs made before hap_labels existed)
does neither.

Run from simulations/: python -m unittest tests/test_hap_labels.py
"""
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'src'))
from genome import Step, Walk, novel_multiset  # noqa: E402
from structures import inherit_haplotypes, label_haplotypes  # noqa: E402

HAPS = ('A', 'B')
BIN_CHROM = np.zeros(1000, dtype=int)  # one chromosome

# two source intervals of two segments each
INTERVALS = [(100, 300), (500, 700)]
SEGMENTS = [(100, 200), (200, 300), (500, 600), (600, 700)]


def tagged(*items):
    """Steps of the rearranged walk: (original segment index, strand), tagged as build_structures does."""
    return [Step(SEGMENTS[k][0], SEGMENTS[k][1], str(k), strand) for k, strand in items]


# a walk with an inverted duplication (fold-back) of segments 1-2 and a second copy of segment 0:
# 0+ 1+ 2+ 2- 1- 0+ 3+
FOLDED = tagged((0, 1), (1, 1), (2, 1), (2, -1), (1, -1), (0, 1), (3, 1))


def phasings_per_junction(steps):
    """{junction without haplotypes: set of phasings} of a circular walk."""
    out = {}
    for left, right in novel_multiset([Walk('w', steps, circular=True)], BIN_CHROM):
        out.setdefault((left[:2], right[:2]), set()).add(left[2] + right[2])
    return out


class InheritHaplotypes(unittest.TestCase):
    def test_copies_keep_their_source_haplotype(self):
        for seed in range(20):
            steps = inherit_haplotypes(FOLDED, SEGMENTS, INTERVALS, HAPS, 0.5, np.random.default_rng(seed))
            hap = {}
            for step in steps:
                hap.setdefault((step.lo, step.hi), set()).add(step.hap)
            self.assertTrue(all(len(h) == 1 for h in hap.values()), hap)

    def test_one_phasing_per_junction_and_no_crossing_foldback(self):
        for seed in range(20):
            steps = inherit_haplotypes(FOLDED, SEGMENTS, INTERVALS, HAPS, 0.5, np.random.default_rng(seed))
            for (left, right), phasings in phasings_per_junction(steps).items():
                self.assertEqual(len(phasings), 1, (seed, left, right, phasings))
                if left == right:  # a fold-back joins a segment copy to its own inverted copy
                    self.assertIn(phasings.pop(), ('AA', 'BB'))

    def test_switch_only_between_source_intervals(self):
        always = inherit_haplotypes(FOLDED, SEGMENTS, INTERVALS, HAPS, 1.0, np.random.default_rng(0), start='A')
        hap = {(s.lo, s.hi): s.hap for s in always}
        self.assertEqual([hap[seg] for seg in SEGMENTS], ['A', 'A', 'B', 'B'])
        never = inherit_haplotypes(FOLDED, SEGMENTS, INTERVALS, HAPS, 0.0, np.random.default_rng(0), start='B')
        self.assertEqual({s.hap for s in never}, {'B'})

    def test_same_draws_as_per_step_labels(self):
        """The random stream after labelling is unchanged, so later species and clones are too."""
        for seed in range(5):
            a, b = np.random.default_rng(seed), np.random.default_rng(seed)
            inherit_haplotypes(FOLDED, SEGMENTS, INTERVALS, HAPS, 0.5, a)
            label_haplotypes(FOLDED, HAPS, 0.5, b)
            self.assertEqual(a.random(), b.random())

    def test_per_step_labels_can_break_both(self):
        """What hap_labels inherit fixes: per_step labels give copies of a junction several
        phasings, or a fold-back across the haplotypes, for some seed."""
        broken = 0
        for seed in range(50):
            steps = label_haplotypes(FOLDED, HAPS, 0.5, np.random.default_rng(seed))
            found = phasings_per_junction(steps)
            broken += any(len(p) > 1 or (left == right and p & {'AB', 'BA'}) for (left, right), p in found.items())
        self.assertGreater(broken, 0)


if __name__ == '__main__':
    unittest.main()
