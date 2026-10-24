#!/usr/bin/env python3
"""Estimate junction reads per copy (theta) for a subgraph where rck_inputs.py could not.

rck_inputs.junction_scale needs at least 5 background extremities; demo5 has only 3, so
scale.json came out with junction_reads_per_copy = null. This prints three estimates:

    A) the simulator's own theta_bp, gamma_frag * E[(L - 2 * min_anchor)_+]  (uses the config)
    B) junction_scale's background estimator without the n >= 5 floor, listing each extremity
    C) mean ecDNA junction #NOV / ecDNA copies per cell from segment depth   (no truth)

demo5 gives A 6.50, B 4.22 (6.26 without the chr3 telomere-end extremity, whose #REF is 0)
and C 6.58; the subgraph was rebuilt with --rck-junction-reads-per-copy 6.5.

Run from simulations/:
    python runs/demo5_cycle1_ecdna/subgraph/estimate_junction_theta.py \
        --run runs/demo5_cycle1_ecdna --config simulation.yaml
"""

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
import yaml

SIM = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
sys.path.insert(0, os.path.join(SIM, 'src'))
sys.path.insert(0, SIM)
from emit_counts import read_length_model, expected_overhang  # noqa: E402
import rck_inputs as ri  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True, help="Simulation <OUTDIR>")
    ap.add_argument('--config', required=True, help="simulation.yaml the run was made with")
    ap.add_argument('--amplicon', default='amplicon_0', help="Subgraph folder under <run>/subgraph")
    ap.add_argument('--flank-cn', type=float, default=2.0, help="Background CN subtracted from amplified segments")
    args = ap.parse_args()

    cfg = yaml.safe_load(open(args.config))
    b = cfg['l4_counts']
    lengths = read_length_model(cfg, np.random.default_rng(cfg['random_seed'] + 4))
    theta_sim = float(b['gamma_frag']) * expected_overhang(lengths, 2 * float(b['min_anchor']))
    print('A) simulator theta_bp (truth): %.3f' % theta_sim)

    sub = os.path.join(args.run, 'subgraph')
    amp = os.path.join(sub, args.amplicon)
    gamma = json.load(open(os.path.join(amp, 'scale.json')))['depth_per_copy']
    obs = ri.Observations(os.path.join(args.run, 'obs'))
    t = obs.tumors[0]
    ext = pd.read_csv(os.path.join(args.run, 'obs', 'extremity.tsv'), sep='\t')
    amps = json.load(open(os.path.join(sub, 'discovered_amplicons.json')))
    exclude = [(c, s, e) for a in amps for c, (s, e) in a['breakpoint_spans'].items()]

    # NB: same filters as rck_inputs.junction_scale, without its n >= 5 floor.
    pos_col = 'POS0' if 'POS0' in ext else 'START'
    ref = cn = 0.0
    for chrom, pos, nref in zip(ri._std_chr(ext['#CHR']), ext[pos_col].astype(int), ext['#REF'].astype(float)):
        if any(c == chrom and s - 1_000_000 <= pos <= e + 1_000_000 for c, s, e in exclude):
            continue
        d = obs.mean_depth(chrom, pos - 25_000, pos + 25_000, [t])
        if not np.isfinite(d) or not 0.5 <= d / gamma <= 8.0:
            continue
        print('   bg extremity %s:%d  #REF=%d  CN=%.2f  -> %.2f' % (chrom, pos, nref, d / gamma, nref / (d / gamma)))
        ref += nref
        cn += d / gamma
    print('B) background estimator (n >= 5 floor removed): %s' % ('%.3f' % (ref / cn) if cn > 0 else 'NA'))

    e = pd.read_csv(os.path.join(amp, 'edges.tsv'), sep='\t')
    seg = e[e.EDGE_TYPE == 'reference'].copy()
    seg['len'] = (seg.POS_2 - seg.POS_1).abs()
    hot = seg[seg.CN_TOTAL > 3 * args.flank_cn]
    ec_cn = np.average(hot.CN_TOTAL, weights=hot.len) - args.flank_cn
    nov = e[e.EDGE_TYPE == 'variant'].WEIGHT
    print('   amplified segment CN %.2f -> ecDNA copies/cell %.2f; junction #NOV %s'
          % (ec_cn + args.flank_cn, ec_cn, list(nov)))
    print('C) ecDNA junctions: mean #NOV / ecDNA CN = %.3f' % (nov.mean() / ec_cn))


if __name__ == '__main__':
    main()
