"""Tests for simulations/truth_mixture.py on demo6 (two unnested species) and demo7 (nested).

Run from simulations/: python -m unittest tests/test_truth_mixture.py
"""
import os
import sys
import tempfile
import unittest

import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import truth_mixture as tm  # noqa: E402

RUNS = os.path.join(HERE, "runs")
DEMO6 = os.path.join(RUNS, "demo6_cycle2_ecdna")
DEMO7 = os.path.join(RUNS, "demo7_nestedcycles_ecdna")


def edges(path, kind):
    out = {}
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if f[0] == kind:
                a, b = f[1].split("->")
                out[(a, b)] = float(f[2])
    return out


def read(path):
    with open(path) as handle:
        return handle.read()


def sequences(path):
    with open(path) as handle:
        return [line.rstrip("\n").split("\t") for line in handle if line.startswith("sequence")]


@unittest.skipUnless(os.path.isdir(DEMO6) and os.path.isdir(DEMO7), "demo runs not present")
class TestTruthMixture(unittest.TestCase):
    def build(self, run):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        index = tm.write_all(run, tmp.name)
        return tmp.name, index

    def test_demo6_two_amplicons(self):
        """Two species on chr15 and chr17 are two amplicons, as ecSimulator writes one graph per amplicon."""
        out, index = self.build(DEMO6)
        self.assertEqual(list(index["species"]), ["ecdna2", "ecdna1"])  # ordered by position: chr15 first
        sample, amplicons, warnings = tm.build(DEMO6)
        self.assertEqual(sample, "tumor1")
        self.assertEqual(warnings, [])  # background + PHI x coverage = segments.tsv totals
        for amp in amplicons:
            sp = amp.species[0]
            graph = os.path.join(out, "mixture_amplicon{i}_graph.txt".format(i=amp.index))
            # every junction of the species at 8 copies per cell (PHI), nothing else in the amplicon
            species_edges = edges(os.path.join(DEMO6, "truth", "aa", sp.name + "_graph.txt"), "discordant")
            self.assertEqual(edges(graph, "discordant"), {k: 8.0 for k in species_edges})
            # 1 (other allele) + 1 (background) + 8 copies on every segment; B carries ecdna2, A ecdna1
            cn = pd.read_csv(os.path.join(out, "mixture_amplicon{i}_segments.tsv".format(i=amp.index)), sep="\t")
            self.assertTrue((cn["cn"] == 10.0).all())
            self.assertTrue(((cn["cn_b"] if sp.name == "ecdna2" else cn["cn_a"]) == 9.0).all())

    def test_demo6_silent_boundary_merged(self):
        """ecdna2's segments 1 and 2 meet at chr15:50256000 without a junction or a copy-number
        change: one mixture segment, so no method is asked to find that boundary."""
        out, _ = self.build(DEMO6)
        seqs = sequences(os.path.join(out, "mixture_amplicon1_graph.txt"))
        self.assertEqual([(s[1], s[2]) for s in seqs], [("chr15:50227001-", "chr15:52099000+"), ("chr15:52659001-", "chr15:52725000+"),
                                                        ("chr15:52725001-", "chr15:52786000+")])
        cycles = read(os.path.join(out, "mixture_amplicon1_cycles.txt"))
        self.assertIn("Segments=2+,1-,3-;Species=ecdna2", cycles)  # 3+,2-,1-,4- over the merged segments
        self.assertIn("Copy_count=8.0;Length=1999000", cycles)

    def test_demo7_nested_one_amplicon(self):
        out, index = self.build(DEMO7)
        self.assertEqual(len(index), 1)
        self.assertEqual(index["species"].iloc[0], "ecdna1,ecdna2")
        sample, amplicons, warnings = tm.build(DEMO7)
        self.assertEqual(warnings, [])
        amp = amplicons[0]
        phi = {sp.name: sp.phi for sp in amp.species}
        graph = os.path.join(out, "mixture_amplicon1_graph.txt")
        disc = edges(graph, "discordant")
        self.assertEqual(len(disc), 10)  # 4 of ecdna1 + 6 of ecdna2, none shared
        # ecdna2 duplicates chr4:171429001-171470000: its tandem junction once per copy
        self.assertAlmostEqual(disc[("chr4:171429001-", "chr4:171470000+")], phi["ecdna2"])
        self.assertAlmostEqual(disc[("chr4:171136001-", "chr4:187227000+")], phi["ecdna1"])
        # the duplicated segment: background 2 + ecdna1 once + ecdna2 twice
        seqs = {(s[1], s[2]): float(s[3]) for s in sequences(graph)}
        self.assertAlmostEqual(seqs[("chr4:171429001-", "chr4:171470000+")], 2 + phi["ecdna1"] + 2 * phi["ecdna2"])
        self.assertAlmostEqual(seqs[("chr4:171136001-", "chr4:171429000+")], 2 + phi["ecdna1"])
        # node balance: the concordant edge left at chr4:186439000 is the background's 2 copies
        conc = edges(graph, "concordant")
        self.assertAlmostEqual(conc[("chr4:186439000+", "chr4:186439001-")], 2.0)
        # each species walk keeps its length over the mixture segments
        cycles = read(os.path.join(out, "mixture_amplicon1_cycles.txt")).splitlines()
        segs = {f.split("\t")[1]: f.split("\t") for f in cycles if f.startswith("Segment\t")}
        for line in cycles:
            if line.startswith("Cycle="):
                parts = dict(p.split("=", 1) for p in line.split(";"))
                length = sum(int(segs[t[:-1]][4]) - int(segs[t[:-1]][3]) + 1 for t in parts["Segments"].split(","))
                self.assertEqual(length, int(parts["Length"]))

    def test_infinite_sites_in_truth(self):
        """demo7's ecdna2 uses chr4:171429001- in two junctions (its duplication): the mixture
        keeps both, so a scorer counts the extremity once for each."""
        sample, amplicons, _ = tm.build(DEMO7)
        uses = [k for k in amplicons[0].discordant if ("chr4", 171429001, "-") in k]
        self.assertEqual(len(uses), 2)


if __name__ == "__main__":
    unittest.main()
