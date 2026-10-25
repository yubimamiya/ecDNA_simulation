#!/usr/bin/env python3
"""check_segment_blocks.py: consistency checks of a subgraph folder's segment_blocks.tsv.

    python check_segment_blocks.py <subgraph folder> [<subgraph folder> ...]

For every reference edge of edges.tsv that is not a phantom (seg_hap != no_span):
  1. its pieces tile the edge span [min(POS_1, POS_2), max(POS_1, POS_2)) exactly, in order;
  2. the summed piece n_snps / A_count / B_count equal the edge's n_snps / A_count / B_count.
     A_count / B_count are oriented by the block orientation (-1 swaps, 0 and 1 keep), the same
     rule annotate_alleles() applies to the edge, so this holds for every edge; edges whose
     pieces are all in oriented blocks are counted separately in the report;
  3. a single-piece edge has the edge's CN_TOTAL / CN_A / CN_B;
  4. each piece's orientation is its block's orientation in phase_blocks.tsv, and every block
     of segment_blocks.tsv is listed there.
Exits 1 on any failure.
"""

import os
import sys

import numpy as np
import pandas as pd

KEYS = ['NODE_1', 'NODE_2', 'CHROM_1', 'POS_1', 'POS_2']


def check(folder):
    edges = pd.read_csv(os.path.join(folder, 'edges.tsv'), sep='\t')
    pieces = pd.read_csv(os.path.join(folder, 'segment_blocks.tsv'), sep='\t')
    blocks = pd.read_csv(os.path.join(folder, 'phase_blocks.tsv'), sep='\t')
    errors = []
    orient = dict(zip(blocks['phase_block'], blocks['orientation']))
    missing = sorted(set(pieces['phase_block']) - set(orient))
    if missing:
        errors.append(f"blocks missing from phase_blocks.tsv: {missing}")
    bad = pieces[pieces['orientation'] != pieces['phase_block'].map(orient).fillna(0)]
    if len(bad):
        errors.append(f"{len(bad)} pieces whose orientation differs from phase_blocks.tsv")

    ref = edges[(edges['EDGE_TYPE'] == 'reference') & (edges['seg_hap'] != 'no_span')]
    by_edge = {k: g.sort_values('piece_start') for k, g in pieces.groupby('edge_index')}
    n_oriented = 0
    for idx, e in ref.iterrows():
        g = by_edge.get(idx)
        tag = f"edge {idx} {e['CHROM_1']}:{int(e['POS_1'])}-{int(e['POS_2'])}"
        if g is None:
            errors.append(f"{tag}: no pieces")
            continue
        if any(g[k].iloc[0] != e[k] for k in KEYS) or (g[KEYS].nunique() > 1).any():
            errors.append(f"{tag}: piece keys differ from edges.tsv")
        lo, hi = sorted([int(e['POS_1']), int(e['POS_2'])])
        starts, ends = g['piece_start'].to_numpy(), g['piece_end'].to_numpy()
        if starts[0] != lo or ends[-1] != hi or (starts[1:] != ends[:-1]).any() or \
                ((ends - starts) != g['piece_length'].to_numpy()).any() or (ends <= starts).any():
            errors.append(f"{tag}: pieces do not tile [{lo}, {hi})")
        for col in ('n_snps', 'A_count', 'B_count'):
            if int(g[col].sum()) != int(np.nan_to_num(e[col])):
                errors.append(f"{tag}: summed piece {col} {int(g[col].sum())} != edge {e[col]}")
        n_oriented += bool((g['orientation'] != 0).all())
        if len(g) == 1:
            for col in ('CN_TOTAL', 'CN_A', 'CN_B'):
                a, b = g[col].iloc[0], e[col]
                if not ((pd.isna(a) and pd.isna(b)) or (pd.notna(a) and pd.notna(b) and abs(a - b) < 1e-9)):
                    errors.append(f"{tag}: single piece {col} {a} != edge {b}")
    print(f"{folder}: {len(ref)} edges, {len(pieces)} pieces, {n_oriented} edges entirely in oriented blocks, "
          f"{len(blocks)} phase blocks ({(blocks['orientation'] == 0).sum()} unoriented)")
    for msg in errors:
        print("  FAIL " + msg)
    return not errors


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    ok = all([check(f) for f in sys.argv[1:]])
    print("OK" if ok else "FAILED")
    sys.exit(0 if ok else 1)
