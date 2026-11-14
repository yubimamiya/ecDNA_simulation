"""Tests for per-species l2_structures values (src/structures.py per_species): target_size,
nest_size_fraction and num_breakpoints may be lists, one entry per species; a list repeating a
scalar draws the same species as the scalar.

Run from simulations/: python -m unittest tests/test_per_species.py
"""
import copy
import os
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / 'src'))
from io_utils import AuxFiles, load_config  # noqa: E402
from simulation import run_pipeline  # noqa: E402

REF = HERE.parent / 'data' / 'COLO320' / 'COLO320DM_0911' / 'GRCh38_reference'
DEMO = HERE / 'runs' / 'demo7_nestedcycles_ecdna'
AUX = AuxFiles(genome_size=REF / 'hg38.sizes', region_bed=REF / 'hg38.regions.bed')


def species(cfg):
    with tempfile.TemporaryDirectory() as tmp:
        state = run_pipeline(cfg, AUX, Path(tmp), ['grid', 'structures'])
    return state['structures']


def walks(items):
    return [(s.sid, s.intervals, s.num_breakpoints, [(x.lo, x.hi, x.hap, x.strand) for x in s.walk.steps])
            for s in items]


class PerSpecies(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg = load_config(DEMO / 'simulation.yaml')  # 2 nested species, target 3 Mb, 6 breakpoints
        cls.scalar = species(cls.cfg)

    def with_l2(self, **values):
        cfg = copy.deepcopy(self.cfg)
        cfg['l2_structures'].update(values)
        return cfg

    def test_repeated_list_equals_scalar(self):
        block = self.cfg['l2_structures']
        same = species(self.with_l2(target_size=[block['target_size']] * 2,
                                    nest_size_fraction=[None, block['nest_size_fraction']],
                                    num_breakpoints=[block['num_breakpoints']] * 2))
        self.assertEqual(walks(same), walks(self.scalar))

    def test_auto_breakpoints_use_the_species_target(self):
        """auto reads the species' own target_size entry, as the scalar reads the one value."""
        block = self.cfg['l2_structures']
        a = species(self.with_l2(num_breakpoints='auto'))
        b = species(self.with_l2(num_breakpoints=['auto', 'auto'], target_size=[block['target_size']] * 2))
        self.assertEqual(walks(a), walks(b))

    def test_per_species_values_are_used(self):
        separate = self.with_l2(nest_species=False, allow_interval_reuse=False, num_intervals=1,
                                target_size=[400_000, 2_000_000], num_breakpoints=[2, 7])
        got = species(separate)
        bin_size = self.cfg['bin_size']
        sizes = [sum(b - a for a, b in s.intervals) * bin_size for s in got]
        self.assertEqual([s.num_breakpoints for s in got], [2, 7])
        self.assertEqual(sizes, [400_000, 2_000_000])

    def test_nest_fraction_per_species(self):
        cfg = self.with_l2(num_species=3, num_intervals=1, nest_size_fraction=[None, 0.2, 0.6])
        got = species(cfg)
        bin_size = self.cfg['bin_size']
        sizes = [sum(b - a for a, b in s.intervals) * bin_size for s in got]
        self.assertEqual(sizes[1:], [int(sizes[0] * 0.2) // bin_size * bin_size, int(sizes[0] * 0.6) // bin_size * bin_size])

    def test_short_list_raises(self):
        with self.assertRaises(ValueError):
            species(self.with_l2(target_size=[1_000_000]))


if __name__ == '__main__':
    unittest.main()
