"""Tests for l3_mixture.integer_psi (src/mixture.py): each clone's ecDNA copies (psi) rounded to a
whole number, at least 1 for a carrier, before phi and the reads are formed; absent or false keeps
the real-valued psi; nothing else in the pipeline changes.

Why: writers._clone_cn_with_ecdna always folds round(psi) into the clone karyotypes (truth/rck/,
the multi-clone route's --clone-profiles truth input), while the reads and truth tables carry psi
itself. With integer_psi the three agree (bench_IW_intpsi, CHANGELOG 2026-11-14).

Run from simulations/: python -m unittest tests/test_integer_psi.py
"""
import copy
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / 'src'))
import mixture  # noqa: E402
from io_utils import AuxFiles, load_config  # noqa: E402
from simulation import run_pipeline  # noqa: E402
from writers import _clone_cn_with_ecdna  # noqa: E402

REF = HERE.parent / 'data' / 'COLO320' / 'COLO320DM_0911' / 'GRCh38_reference'
AUX = AuxFiles(genome_size=REF / 'hg38.sizes', region_bed=REF / 'hg38.regions.bed')
# a tracked bench_IW config: 4 species, per_sample abundance, clone weights [1, 0.5], real psi
CONFIG = HERE / 'configs' / 'bench_IW' / 'hard_S4_s16006.yaml'
STEPS = ['grid', 'clones', 'structures', 'mixture']


def run(cfg):
    with tempfile.TemporaryDirectory() as tmp:
        return run_pipeline(cfg, AUX, Path(tmp), STEPS)


def walks(items):
    return [(s.sid, [(x.lo, x.hi, x.hap, x.strand) for x in s.walk.steps]) for s in items]


class IntegerPsiPipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg = load_config(CONFIG)
        assert 'integer_psi' not in cls.cfg['l3_mixture']
        cls.real = run(cls.cfg)
        cfg = copy.deepcopy(cls.cfg)
        cfg['l3_mixture']['integer_psi'] = True
        cls.cfg_int = cfg
        cls.whole = run(cfg)

    def test_psi_is_rounded_real_psi(self):
        real, whole = self.real['mixture'].psi, self.whole['mixture'].psi
        self.assertEqual(set(real), set(whole))
        rounded_any = False
        for sid in real:
            for cid, value in real[sid].items():
                self.assertEqual(whole[sid][cid], float(max(1, int(np.rint(value)))))
                self.assertEqual(whole[sid][cid], int(whole[sid][cid]))
                rounded_any |= value != whole[sid][cid]
        self.assertTrue(rounded_any, 'the config should have fractional psi to begin with')

    def test_false_is_the_default(self):
        cfg = copy.deepcopy(self.cfg)
        cfg['l3_mixture']['integer_psi'] = False
        self.assertEqual(run(cfg)['mixture'].psi, self.real['mixture'].psi)

    def test_other_layers_unchanged(self):
        self.assertEqual(walks(self.real['structures']), walks(self.whole['structures']))
        for cid in self.real['clones'].cn:
            np.testing.assert_array_equal(self.real['clones'].cn[cid], self.whole['clones'].cn[cid])
        self.assertEqual(self.real['mixture'].u_ecdna, self.whole['mixture'].u_ecdna)
        self.assertEqual(self.real['mixture'].positive, self.whole['mixture'].positive)

    def test_karyotypes_carry_psi_itself(self):
        """With integer psi, round(psi) in the karyotypes is psi: input and truth agree."""
        state, mix = self.whole, self.whole['mixture']
        folded = _clone_cn_with_ecdna(self.cfg_int, state['grid'], state['clones'], state['structures'], mix)
        for sid, per_clone in mix.psi.items():
            for cid, value in per_clone.items():
                self.assertEqual(int(np.rint(value)), value)
        for cid in mix.positive:
            extra = folded[cid][0] - state['clones'].cn[cid].astype(np.int64)
            expected = sum(int(mix.psi[s.sid][cid]) * mixture_cn(s, state['grid'], self.cfg_int) for s in state['structures'])
            np.testing.assert_array_equal(extra, expected)

    def test_tumour_burden_and_cn_use_whole_psi(self):
        """phi_s = sum_k u_k psi_k with the whole psi, and the tumour copy number (what the reads
        are drawn from) moves by exactly sum_s (phi_s whole - phi_s real) x species copies."""
        real, whole = self.real['mixture'], self.whole['mixture']
        t_real, t_whole = real.samples[1], whole.samples[1]
        expected_cn = np.zeros_like(t_real.cn)
        for item in self.whole['structures']:
            sid = item.sid
            phi = sum(t_whole.u.get(cid, 0.0) * psi for cid, psi in whole.psi[sid].items())
            self.assertAlmostEqual(t_whole.burden[sid], phi, places=12)
            expected_cn += (t_whole.burden[sid] - t_real.burden[sid]) * mixture_cn(item, self.whole['grid'], self.cfg)
        np.testing.assert_allclose(t_whole.cn - t_real.cn, expected_cn, atol=1e-9)
        self.assertGreater(np.abs(expected_cn).max(), 0)


def mixture_cn(item, grid, cfg):
    from writers import cn_per_bin
    return cn_per_bin([item.walk], grid.nbins, tuple(cfg['haplotypes']))


class IntegerPsiUnit(unittest.TestCase):
    BLOCK = {'abundance_mode': 'per_sample', 'ecdna_burden': 10.0, 'ecdna_clone_weights': [1.0, 0.5],
             'per_cell_sampling': False}

    def abundance(self, **extra):
        block = dict(self.BLOCK, **extra)
        return mixture._abundance(block, ['e1', 'e2'], [0.97, 0.03], ['c1', 'c2'], {'c1': 0.5, 'c2': 0.3}, None)

    def test_carrier_keeps_one_copy(self):
        real = self.abundance()
        self.assertLess(real['e2']['c2'], 0.5)  # would round to 0
        self.assertEqual(self.abundance(integer_psi=True)['e2']['c2'], 1.0)

    def test_rejects_non_bool(self):
        for bad in ('yes', 1, None):
            with self.assertRaises(ValueError):
                self.abundance(integer_psi=bad)


if __name__ == '__main__':
    unittest.main()
