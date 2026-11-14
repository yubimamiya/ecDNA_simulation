"""Tests for clone_seed (src/io_utils.py layer_seed): runs that differ only in random_seed share the
grid, phasing, clone tree, clone CNPs and (explicit) clone proportions, while their ecDNA differ.

The runs stop after the mixture layer (about a second each); the count layer is what takes a minute.
Without clone_seed, the in-process run is compared with the tracked demo8 truth/, which HEAD
reproduced byte for byte before clone_seed existed. SIM_FULL_TESTS=1 also reruns demo8 end to end
(about 70 s) and compares every tracked truth/ and obs/ table it writes (.gz by content, truth/aa/
without its timestamp line; truth/aa/ needs the third_party/ecSimulator submodule initialised).

Run from simulations/: python -m unittest tests/test_clone_seed.py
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

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / 'src'))
from io_utils import AuxFiles, layer_seed, load_config  # noqa: E402
from simulation import run_pipeline  # noqa: E402

REF = HERE.parent / 'data' / 'COLO320' / 'COLO320DM_0911' / 'GRCh38_reference'
DEMO = HERE / 'runs' / 'demo8_nestedcycles_ecdna'
AUX = AuxFiles(genome_size=REF / 'hg38.sizes', region_bed=REF / 'hg38.regions.bed')
STEPS = ['grid', 'clones', 'structures', 'segments', 'mixture']
PROPORTIONS = [[0.2, 0.5, 0.3]]  # normal + 2 tumour clones (demo8 has num_clones 3)
GRID_ARRAYS = ('bin_chrom', 'bin_start', 'bin_end', 'bin_region', 'snp_bin', 'snp_pos', 'snp_alt_hap',
               'snp_block', 'snp_xi')


def demo_cfg(**top):
    cfg = load_config(DEMO / 'simulation.yaml')
    cfg.update(top)
    return cfg


def simulate(cfg):
    with tempfile.TemporaryDirectory() as tmp:
        return run_pipeline(cfg, AUX, Path(tmp), STEPS)


def clone_bp_profile(state):
    """{clone: [(chrom, start, end, A, B)]}, maximal runs of equal copy number in bp, from the bins."""
    grid = state['grid']
    out = {}
    for cid, cn in state['clones'].cn.items():
        cut = np.flatnonzero((np.diff(grid.bin_chrom) != 0) | (np.diff(cn, axis=1) != 0).any(axis=0)) + 1
        starts, ends = np.r_[0, cut], np.r_[cut, grid.nbins]
        out[cid] = [(grid.chroms[grid.bin_chrom[lo]], int(grid.bin_start[lo]), int(grid.bin_end[hi - 1]),
                     int(cn[0, lo]), int(cn[1, lo])) for lo, hi in zip(starts, ends)]
    return out


def clones_table(state):
    """truth/clones.tsv as write_truth builds it: one row per L2b segment (which ecDNA breakpoints refine)."""
    grid, seg = state['grid'], state['segments']
    rows = []
    for index, (lo, hi) in enumerate(zip(seg.seg_first, seg.seg_last)):
        row = {'SID': index + 1, '#CHR': grid.chroms[grid.bin_chrom[lo]], 'START': int(grid.bin_start[lo]),
               'END': int(grid.bin_end[hi - 1]), 'NBINS': int(hi - lo)}
        for cid, array in state['clones'].cn.items():
            row[f'A_{cid}'] = int(np.rint(array[0, lo:hi].mean()))
            row[f'B_{cid}'] = int(np.rint(array[1, lo:hi].mean()))
        rows.append(row)
    return pd.DataFrame(rows)


def segment_profile_in_bp(table):
    """clones.tsv rows merged into maximal runs of equal (A, B) for every clone, so segment ids drop out."""
    cols = [c for c in table.columns if c.startswith(('A_', 'B_'))]
    merged = []
    for row in table.to_dict('records'):
        key = (row['#CHR'], tuple(row[c] for c in cols))
        if merged and merged[-1][0] == key and merged[-1][2] == row['START']:
            merged[-1][2] = row['END']
        else:
            merged.append([key, row['START'], row['END']])
    return [(key[0], start, end, key[1]) for key, start, end in merged]


def clone_proportions(state):
    return [(s.name, cid, round(u, 12)) for s in state['mixture'].samples for cid, u in sorted(s.u.items())]


def species_walks(state):
    return [(sp.sid, [(st.lo, st.hi, st.hap, st.strand) for st in sp.walk.steps]) for sp in state['structures']]


def content(path):
    """File bytes, decompressed for .gz, without the '# ecSimulator <version> <time>' line of the
    truth/aa/ files: both carry the time of writing."""
    data = gzip.decompress(path.read_bytes()) if path.suffix == '.gz' else path.read_bytes()
    if data.startswith(b'# ecSimulator '):
        data = data.split(b'\n', 1)[-1]
    return data


def events(state):
    return [(e.eid, e.etype, e.clone, e.order, e.chrom, e.start, e.end, e.hap, e.nbins, e.delta_a, e.delta_b)
            for e in state['clones'].events]


class LayerSeed(unittest.TestCase):
    def test_offsets_without_and_with_clone_seed(self):
        cfg = {'random_seed': 7}
        self.assertEqual([layer_seed(cfg, x) for x in ('grid', 'clones', 'structures', 'mixture', 'counts',
                                                       'allele_ends')], [7, 8, 9, 10, 11, 48])
        cfg['clone_seed'] = None
        self.assertEqual(layer_seed(cfg, 'grid'), 7)
        cfg['clone_seed'] = 100
        self.assertEqual([layer_seed(cfg, x) for x in ('grid', 'clones', 'structures', 'mixture', 'counts',
                                                       'allele_ends')], [100, 101, 9, 10, 11, 48])

    def test_load_config_rejects_a_non_integer_clone_seed(self):
        with tempfile.TemporaryDirectory() as tmp:
            text = (DEMO / 'simulation.yaml').read_text()
            for bad in ('"3"', '1.5', 'true'):
                path = Path(tmp) / 'c.yaml'
                path.write_text(text + f'\nclone_seed: {bad}\n')
                with self.assertRaises(ValueError):
                    load_config(path)
            path.write_text(text + '\nclone_seed: null\n')
            self.assertIsNone(load_config(path)['clone_seed'])


class SharedClones(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        runs = []
        for seed in (7, 8):
            cfg = demo_cfg(random_seed=seed, clone_seed=7)
            cfg['l3_mixture'] = dict(cfg['l3_mixture'], clone_proportions=copy.deepcopy(PROPORTIONS))
            runs.append(simulate(cfg))
        cls.a, cls.b = runs

    def test_same_grid_and_phasing(self):
        ga, gb = self.a['grid'], self.b['grid']
        self.assertEqual(ga.chroms, gb.chroms)
        for name in GRID_ARRAYS:
            np.testing.assert_array_equal(getattr(ga, name), getattr(gb, name), err_msg=name)

    def test_same_clone_tree_and_events(self):
        self.assertEqual(self.a['clones'].newick(), self.b['clones'].newick())
        self.assertEqual(events(self.a), events(self.b))

    def test_same_clone_cnps_in_bp(self):
        self.assertEqual(clone_bp_profile(self.a), clone_bp_profile(self.b))
        ta, tb = clones_table(self.a), clones_table(self.b)
        self.assertEqual(segment_profile_in_bp(ta), segment_profile_in_bp(tb))

    def test_segment_ids_differ(self):
        """L2b merges ecDNA breakpoints, so the segment tables differ though the profiles above agree."""
        self.assertFalse(clones_table(self.a)[['START', 'END']].equals(clones_table(self.b)[['START', 'END']]))

    def test_same_clone_proportions(self):
        self.assertEqual(clone_proportions(self.a), clone_proportions(self.b))
        tumor1 = {cid: u for s, cid, u in clone_proportions(self.a) if s == 'tumor1'}
        self.assertEqual(tumor1, {'normal': 0.2, 'clone1': 0.5, 'clone2': 0.3})

    def test_ecdna_structures_differ(self):
        self.assertNotEqual(species_walks(self.a), species_walks(self.b))


class UnsetIsUnchanged(unittest.TestCase):
    """clone_seed unset reproduces the tracked demo8 truth/ (made before clone_seed existed)."""

    @classmethod
    def setUpClass(cls):
        cls.unset = simulate(demo_cfg())
        cls.truth = DEMO / 'truth'

    def test_clone_tree(self):
        self.assertEqual(self.unset['clones'].newick() + '\n', (self.truth / 'clone_tree.nwk').read_text())

    def test_clones_table(self):
        expected = pd.read_csv(self.truth / 'clones.tsv', sep='\t')
        pd.testing.assert_frame_equal(clones_table(self.unset), expected, check_dtype=False)

    def test_phasing(self):
        grid = self.unset['grid']
        expected = pd.read_csv(self.truth / 'phasing.tsv', sep='\t')
        np.testing.assert_array_equal(grid.snp_pos, expected['POS'])
        np.testing.assert_array_equal(np.where(grid.snp_alt_hap == 1, 'B', 'A'), expected['ALT_HAP'])
        np.testing.assert_array_equal(grid.snp_xi, expected['XI'])
        np.testing.assert_array_equal(grid.snp_block, expected['BLOCK'])

    def test_clone_proportions(self):
        expected = pd.read_csv(self.truth / 'proportions.tsv', sep='\t')
        expected = expected[expected['KIND'] == 'clone']
        got = {(s, c): u for s, c, u in clone_proportions(self.unset)}
        for row in expected.itertuples():
            self.assertAlmostEqual(got[(row.SAMPLE, row.ID)], row.U, places=9)

    def test_clone_seed_equal_to_random_seed_is_the_same_run(self):
        same = simulate(demo_cfg(clone_seed=demo_cfg()['random_seed']))
        self.assertEqual(clone_bp_profile(same), clone_bp_profile(self.unset))
        self.assertEqual(species_walks(same), species_walks(self.unset))
        self.assertEqual(clone_proportions(same), clone_proportions(self.unset))


@unittest.skipUnless(os.environ.get('SIM_FULL_TESTS'), 'set SIM_FULL_TESTS=1 for the ~70 s end-to-end rerun')
class FullRunUnchanged(unittest.TestCase):
    def test_demo8_truth_and_obs_byte_identical(self):
        tracked = subprocess.run(['git', 'ls-files', 'truth', 'obs'], cwd=DEMO, check=True, capture_output=True,
                                 text=True).stdout.split()
        self.assertTrue(tracked)
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable, str(HERE / 'src' / 'simulation.py'), '-c', str(DEMO / 'simulation.yaml'),
                            '-g', str(AUX.genome_size), '-b', str(AUX.region_bed), '-o', tmp, '--no-plots'],
                           check=True, capture_output=True)
            # NB: truth/aa/ needs the third_party/ecSimulator submodule and the mixture files come from truth_mixture.py,
            # so compare the tracked files this rerun wrote, which must include the core truth tables.
            written = [f for f in tracked if (Path(tmp) / f).is_file()]
            core = {f'truth/{x}' for x in ('clones.tsv', 'clone_tree.nwk', 'events.tsv', 'ecdna.tsv', 'phasing.tsv',
                                           'proportions.tsv', 'segments.tsv', 'walks.walk')}
            self.assertLessEqual(core, set(written))
            differ = [f for f in written if content(DEMO / f) != content(Path(tmp) / f)]
            self.assertEqual(differ, [])
            seeds = pd.read_csv(Path(tmp) / 'truth' / 'seeds.tsv', sep='\t')
            self.assertEqual(set(seeds['SEED_KEY']), {'random_seed'})


if __name__ == '__main__':
    unittest.main()
