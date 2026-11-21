"""Tests for the allelic-sibling options (bench_IW_allelic; RCK results/bench_IW_allele/PLAN.md item 1):

  l2_structures.allelic_sibling            per-species null or the 0-based index of the source species
  l2_structures.sibling_footprint          >= 1 (default): the source's intervals; < 1: nested inside them
  l2_structures.sibling_haplotype          opposite | mixed, relative to the source per shared interval
  l3_mixture.ecdna_clone_weights_per_species  per-species override of ecdna_clone_weights

and the iw_allelic scenario set and seed checks. Defaults leave existing configs and runs unchanged:
UnchangedDefaults checks an existing bench_IW_intpsi config in-process (seconds) and every tracked
bench_IW / bench_IW_intpsi config as make_scenarios writes it; SIM_FULL_TESTS=1 also reruns
bench_IW_intpsi hard_S2_s15003 end to end (about a minute) and compares every truth/ and obs/ file with
the existing run (.gz by content, truth/aa without its timestamp line).

Run from simulations/: python -m unittest tests/test_allelic_sibling.py
"""
import copy
import gzip
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / 'src'))
sys.path.insert(0, str(HERE))
import make_scenarios  # noqa: E402
import mixture  # noqa: E402
import structures  # noqa: E402
from genome import Step  # noqa: E402
from io_utils import AuxFiles, load_config  # noqa: E402
from simulation import run_pipeline  # noqa: E402

REF = HERE.parent / 'data' / 'COLO320' / 'COLO320DM_0911' / 'GRCh38_reference'
AUX = AuxFiles(genome_size=REF / 'hg38.sizes', region_bed=REF / 'hg38.regions.bed')
EXISTING = 'hard_S2_s15003'  # a bench_IW_intpsi case: 2 nested species, per_sample, integer psi
CONFIG = HERE / 'configs' / 'bench_IW_intpsi' / (EXISTING + '.yaml')
RUN = HERE / 'runs' / 'bench_IW_intpsi' / EXISTING
STEPS = ['grid', 'clones', 'structures', 'mixture']


def run(cfg, steps=STEPS):
    with tempfile.TemporaryDirectory() as tmp:
        return run_pipeline(cfg, AUX, Path(tmp), steps)


def walks(items):
    return [(s.sid, s.intervals, s.segments, s.events, [(x.lo, x.hi, x.hap, x.strand) for x in s.walk.steps])
            for s in items]


def allelic_cfg(name, seed=None):
    seed = seed or make_scenarios.IW_ALLELIC_SEEDS[name][0]
    return make_scenarios.scenario_config(make_scenarios.load_base(make_scenarios.NESTED_BASE_CONFIG),
                                          'iw_allelic', name, seed)


def containing(intervals, lo, hi):
    return next(k for k, (a, b) in enumerate(intervals) if a <= lo and hi <= b)


class UnchangedDefaults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg = load_config(CONFIG)
        for key in ('allelic_sibling', 'sibling_footprint', 'sibling_haplotype'):
            assert key not in cls.cfg['l2_structures']
        assert 'ecdna_clone_weights_per_species' not in cls.cfg['l3_mixture']
        cls.base = run(cls.cfg)

    def test_explicit_nulls_equal_absent_keys(self):
        cfg = copy.deepcopy(self.cfg)
        cfg['l2_structures'].update(allelic_sibling=[None, None], sibling_footprint=0.5, sibling_haplotype='mixed')
        cfg['l3_mixture']['ecdna_clone_weights_per_species'] = [None, None]
        got = run(cfg)
        self.assertEqual(walks(got['structures']), walks(self.base['structures']))
        self.assertEqual(got['mixture'].psi, self.base['mixture'].psi)

    def test_override_equal_to_shared_weights_gives_the_same_psi(self):
        cfg = copy.deepcopy(self.cfg)
        shared = self.cfg['l3_mixture']['ecdna_clone_weights']
        cfg['l3_mixture']['ecdna_clone_weights_per_species'] = [list(shared), list(shared)]
        self.assertEqual(run(cfg)['mixture'].psi, self.base['mixture'].psi)

    @unittest.skipUnless((RUN / 'truth').is_dir(), 'existing bench_IW_intpsi run not present')
    def test_matches_the_existing_run(self):
        props = pd.read_csv(RUN / 'truth' / 'proportions.tsv', sep='\t')
        props = props[props['KIND'] == 'ecdna_psi']
        expected = {(r.ID, r.CLONE): float(r.PSI) for r in props.itertuples()}
        got = {(sid, cid): v for sid, per in self.base['mixture'].psi.items() for cid, v in per.items()}
        self.assertEqual(got, expected)
        ecdna = pd.read_csv(RUN / 'truth' / 'ecdna.tsv', sep='\t')
        for sp, row in zip(self.base['structures'], ecdna.itertuples()):
            self.assertEqual((sp.sid, len(sp.intervals), len(sp.walk.steps), ','.join(sp.events)),
                             (row.SPECIES, row.N_INTERVALS, row.N_STEPS, row.EVENTS))

    def test_existing_set_configs_byte_identical(self):
        """make_scenarios writes every tracked bench_IW / bench_IW_intpsi config exactly as tracked."""
        default = make_scenarios.load_base(make_scenarios.NESTED_BASE_CONFIG)
        checked = 0
        for set_name, folder in (('iw', 'bench_IW'), ('iw_intpsi', 'bench_IW_intpsi')):
            for path in sorted((HERE / 'configs' / folder).glob('*_s*.yaml')):
                name, seed = path.stem.rsplit('_s', 1)
                cfg = make_scenarios.scenario_config(default, set_name, name, int(seed))
                self.assertEqual(yaml.safe_dump(cfg, sort_keys=False), path.read_text(), msg=str(path))
                checked += 1
        self.assertGreater(checked, 24)


@unittest.skipUnless(os.environ.get('SIM_FULL_TESTS'), 'set SIM_FULL_TESTS=1 for the ~1 min end-to-end rerun')
@unittest.skipUnless((RUN / 'truth').is_dir(), 'existing bench_IW_intpsi run not present')
class FullRunUnchanged(unittest.TestCase):
    def test_existing_run_byte_identical(self):
        def content(path):
            data = gzip.open(path).read() if path.suffix == '.gz' else path.read_bytes()
            if 'aa' in path.parts:  # ecSimulator's header line carries a timestamp
                data = b'\n'.join(line for line in data.split(b'\n') if not line.startswith(b'# ecSimulator'))
            return data

        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable, str(HERE / 'src' / 'simulation.py'), '-c', str(CONFIG),
                            '-g', str(AUX.genome_size), '-b', str(AUX.region_bed), '-o', tmp, '--no-plots'],
                           check=True, capture_output=True)
            compared = 0
            for sub in ('truth', 'obs'):
                for path in sorted((RUN / sub).rglob('*')):
                    if not path.is_file():
                        continue
                    new = Path(tmp) / path.relative_to(RUN)
                    self.assertTrue(new.is_file(), msg=str(new))
                    self.assertEqual(content(new), content(path), msg=str(path.relative_to(RUN)))
                    compared += 1
            self.assertGreater(compared, 10)


class SiblingStructures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.runs = {name: run(allelic_cfg(name), ['grid', 'structures']) for name in make_scenarios.IW_ALLELIC_SCENARIOS}

    def pair(self, name):
        outer, sib = self.runs[name]['structures']
        return outer, sib

    def test_sibling_nested_in_source_with_own_breakpoints(self):
        for name in self.runs:
            outer, sib = self.pair(name)
            self.assertIsNone(outer.sibling_of)
            self.assertEqual(sib.sibling_of, 0)
            for lo, hi in sib.intervals:
                containing(outer.intervals, lo, hi)  # raises StopIteration if outside
            self.assertNotEqual(sib.segments, outer.segments)

    def test_interval_haps_recorded(self):
        for name in self.runs:
            for sp in self.pair(name):
                self.assertEqual(len(sp.interval_haps), len(sp.intervals))
                for step in sp.walk.steps:
                    k = containing(sp.intervals, step.lo, step.hi)
                    self.assertEqual(step.hap, sp.interval_haps[k])

    def test_opposite_on_every_shared_interval(self):
        for name in ('sib_opp_mirror', 'sib_opp_shared'):
            outer, sib = self.pair(name)
            for step in sib.walk.steps:
                source_hap = outer.interval_haps[containing(outer.intervals, step.lo, step.hi)]
                self.assertNotEqual(step.hap, source_hap)

    def test_mixed_has_one_of_each_when_two_intervals_are_shared(self):
        outer, sib = self.pair('sib_mixed_mirror')
        relation = {}
        for step in sib.walk.steps:
            k = containing(outer.intervals, step.lo, step.hi)
            relation.setdefault(k, set()).add(step.hap == outer.interval_haps[k])
        self.assertTrue(all(len(v) == 1 for v in relation.values()))  # one relation per shared interval
        self.assertGreaterEqual(len(relation), 2, 'pick a seed whose sibling shares two intervals')
        self.assertEqual(set().union(*relation.values()), {True, False})

    def test_full_footprint_takes_the_source_intervals(self):
        cfg = allelic_cfg('sib_opp_shared')
        cfg['l2_structures']['sibling_footprint'] = [None, 1.0]
        outer, sib = run(cfg, ['grid', 'structures'])['structures']
        self.assertEqual(sib.intervals, outer.intervals)

    def test_outer_species_unaffected_by_sibling_options(self):
        """The outer species is drawn before the sibling, so the options cannot change it."""
        a = self.pair('sib_opp_mirror')[0]
        cfg = allelic_cfg('sib_opp_mirror')
        cfg['l2_structures'].update(allelic_sibling=[None, None], sibling_haplotype='opposite')
        b = run(cfg, ['grid', 'structures'])['structures'][0]
        self.assertEqual(walks([a]), walks([b]))

    def test_bad_settings_raise(self):
        cfg = allelic_cfg('sib_opp_shared')
        for update in ({'allelic_sibling': [None, 1]}, {'allelic_sibling': [None, 'x']}, {'allelic_sibling': 0},
                       {'sibling_haplotype': 'same'}, {'hap_labels': 'per_step'}):
            bad = copy.deepcopy(cfg)
            bad['l2_structures'].update(update)
            with self.assertRaises(ValueError, msg=str(update)):
                run(bad, ['grid', 'structures'])


class SiblingHaplotypesUnit(unittest.TestCase):
    SOURCE = [(0, 100), (200, 300)]
    HAPS = ['A', 'B']

    def label(self, segments, intervals, mode, seed=0):
        steps = [Step(lo, hi, str(k), 1) for k, (lo, hi) in enumerate(segments)]
        got = []
        out = structures.sibling_haplotypes(steps, segments, intervals, self.SOURCE, self.HAPS, ('A', 'B'), mode,
                                            np.random.default_rng(seed), interval_labels=got)
        return [s.hap for s in out], got

    def test_opposite(self):
        haps, per_interval = self.label([(10, 40), (40, 60), (210, 250)], [(10, 60), (210, 250)], 'opposite')
        self.assertEqual(haps, ['B', 'B', 'A'])
        self.assertEqual(per_interval, ['B', 'A'])

    def test_mixed_is_a_proper_subset(self):
        for seed in range(20):
            haps, _ = self.label([(10, 40), (210, 250)], [(10, 40), (210, 250)], 'mixed', seed)
            relation = [h != s for h, s in zip(haps, self.HAPS)]
            self.assertEqual(sorted(relation), [False, True])

    def test_mixed_with_one_shared_interval_falls_back_to_opposite(self):
        with self.assertLogs(structures.log, 'WARNING'):
            haps, _ = self.label([(10, 40), (50, 60)], [(10, 40), (50, 60)], 'mixed')
        self.assertEqual(haps, ['B', 'B'])

    def test_segment_outside_the_source_raises(self):
        with self.assertRaises(ValueError):
            self.label([(150, 160)], [(150, 160)], 'opposite')


class PerSpeciesWeights(unittest.TestCase):
    BLOCK = {'abundance_mode': 'per_sample', 'ecdna_burden': 20.0, 'ecdna_clone_weights': [1.0, 0.5],
             'per_cell_sampling': False}
    U = {'c1': 0.5, 'c2': 0.3}

    def abundance(self, block=None, shares=(0.6, 0.4), **extra):
        block = dict(block or self.BLOCK, **extra)
        return mixture._abundance(block, ['e1', 'e2'], list(shares), ['c1', 'c2'], self.U, None)

    def bulk(self, psi, sid):
        return sum(self.U[c] * psi[sid][c] for c in self.U)

    def test_mirror_weights_and_bulk_copies_per_species(self):
        psi = self.abundance(ecdna_clone_weights_per_species=[[1.0, 0.25], [0.25, 1.0]])
        self.assertAlmostEqual(psi['e1']['c2'] / psi['e1']['c1'], 0.25)
        self.assertAlmostEqual(psi['e2']['c1'] / psi['e2']['c2'], 0.25)
        self.assertAlmostEqual(self.bulk(psi, 'e1'), 20.0 * 0.6)
        self.assertAlmostEqual(self.bulk(psi, 'e2'), 20.0 * 0.4)

    def test_null_entry_uses_the_shared_weights(self):
        base = self.abundance()
        psi = self.abundance(ecdna_clone_weights_per_species=[None, [0.25, 1.0]])
        self.assertEqual(psi['e1'], base['e1'])
        self.assertNotEqual(psi['e2'], base['e2'])

    def test_integer_psi_stays_whole(self):
        psi = self.abundance(ecdna_clone_weights_per_species=[[1.0, 0.25], [0.25, 1.0]], integer_psi=True)
        for per in psi.values():
            for value in per.values():
                self.assertEqual(value, int(value))
                self.assertGreaterEqual(value, 1)

    def test_per_positive_cell(self):
        block = {'abundance_mode': 'per_positive_cell', 'num_ecdna_units': 10, 'ecdna_clone_weights': None,
                 'per_cell_sampling': False}
        psi = self.abundance(block, ecdna_clone_weights_per_species=[[1.0, 0.25], None])
        self.assertAlmostEqual(np.mean(list(psi['e1'].values())), 10 * 0.6)
        self.assertEqual(psi['e2'], {'c1': 10 * 0.4, 'c2': 10 * 0.4})

    def test_bad_override_raises(self):
        for bad in ([[1.0, 0.5]], {'e1': [1, 1]}, 'x'):
            with self.assertRaises(ValueError):
                self.abundance(ecdna_clone_weights_per_species=bad)


class AllelicSet(unittest.TestCase):
    def test_seed_blocks_do_not_overlap_bench_iw(self):
        iw = {s for block in make_scenarios.IW_SEEDS.values() for s in block}
        allelic = [s for block in make_scenarios.IW_ALLELIC_SEEDS.values() for s in block]
        self.assertEqual(len(allelic), len(set(allelic)))
        self.assertFalse(iw & set(allelic))

    def test_config_is_hard_s2_intpsi_plus_sibling_keys(self):
        default = make_scenarios.load_base(make_scenarios.NESTED_BASE_CONFIG)
        seed = make_scenarios.IW_ALLELIC_SEEDS['sib_opp_mirror'][0]
        allelic = make_scenarios.scenario_config(default, 'iw_allelic', 'sib_opp_mirror', seed)
        hard = make_scenarios.scenario_config(default, 'iw_intpsi', 'hard_S2', seed)
        l2a, l2h = allelic['l2_structures'], hard['l2_structures']
        self.assertEqual(l2a.pop('allelic_sibling'), [None, 0])
        self.assertEqual(l2a.pop('sibling_haplotype'), 'opposite')
        self.assertEqual(l2a.pop('sibling_footprint'), l2h['nest_size_fraction'])
        self.assertEqual(l2a, l2h)
        weights = allelic['l3_mixture'].pop('ecdna_clone_weights_per_species')
        self.assertEqual(weights, [[1.0, 0.25], [0.25, 1.0]])
        self.assertEqual(allelic['l3_mixture'], hard['l3_mixture'])
        allelic['bench_iw'].pop('scenario')
        for key in ('l2_structures', 'l3_mixture'):
            allelic.pop(key), hard.pop(key)
        self.assertEqual(allelic, hard)  # clone_seed, clone proportions, read model, everything else

    def test_control_has_no_override(self):
        cfg = allelic_cfg('sib_opp_shared')
        self.assertNotIn('ecdna_clone_weights_per_species', cfg['l3_mixture'])
        self.assertEqual(cfg['l3_mixture']['ecdna_clone_weights'], [1.0, 0.5])


class SeedCheckHelpers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import bench_nested
        cls.bn = bench_nested

    def test_hap_overlap(self):
        sib = {'chr1': [(10, 50, 'B'), (60, 80, 'A')]}
        src = {'chr1': [(0, 40, 'A'), (40, 100, 'A')]}
        self.assertEqual(self.bn.hap_overlap(sib, src), (40, 20))

    def test_min_gap(self):
        self.assertEqual(self.bn.min_gap({'chr1': [5000, 9000]}, {'chr1': [7000, 12000], 'chr2': [5000]}), 2000)
        self.assertEqual(self.bn.min_gap({'chr1': [5000]}, {'chr2': [5000]}), float('inf'))


if __name__ == '__main__':
    unittest.main()
