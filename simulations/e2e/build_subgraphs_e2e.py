#!/usr/bin/env python3
"""Union subgraph and multi-clone DIAG from BAM-derived observations (bench_IW_intpsi end-to-end, 2026-11-15).

    python e2e/build_subgraphs_e2e.py --obs-run OBS_RUN_DIR --out OUT_DIR [--cnp]

OBS_RUN_DIR is obs_from_bam.py's output (obs/ + truth link). Builds the subgraph bench_IW_intpsi used
(bench_IW.py: bench_nested.SUBGRAPH_FLAGS + EXTRA_SUBGRAPH_FLAGS, and with --cnp its CNP_FLAGS), with one
difference: bench_nested passes --rck-junction-reads-per-copy 6.5, the count layer's own theta (reads per
junction copy), which the reads do not share (they carry about 2.4x more junction reads per copy). The flag is
dropped (Yubi, 2026-11-15), so nothing from the simulator's truth sets the scale:
  * the bulk route: rck_inputs.junction_scale fits theta from background extremities; when it cannot (too few
    outside the amplicons, as here), scale.json has no theta and rck-ecdna estimates it itself
    (rck.ecdna.scale.estimate_junction_scale);
  * the multi-clone route: theta is not read unless --mc-junction-weight > 0 (default 0; not set by the bench).
OUT_DIR gets the layout bench_nested.build_subgraph writes (OUT_DIR/union, truth_segments.bed, logs) and
build_e2e.json (the command). Run with a python that has the simulator's dependencies (ruptures, networkx, scipy).
"""
import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = os.path.dirname(HERE)
sys.path.insert(0, SIM)
import bench_IW  # noqa: E402  (its EXTRA_SUBGRAPH_FLAGS and CNP_FLAGS; bench_IW configures bench_nested only as a script)
import bench_nested as bn  # noqa: E402
import verify_subgraph  # noqa: E402


def flags(cnp):
    f = list(bn.SUBGRAPH_FLAGS) + list(bench_IW.EXTRA_SUBGRAPH_FLAGS)
    i = f.index("--rck-junction-reads-per-copy")
    del f[i:i + 2]
    return f + (list(bench_IW.CNP_FLAGS) if cnp else [])


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--obs-run", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--cnp", action="store_true")
    a = p.parse_args(argv)
    record = os.path.join(a.out, "build_e2e.json")
    need = os.path.join(a.out, "union", "rck_input", "rck.scnt.tsv") if a.cnp else os.path.join(a.out, "union", "scale.json")
    if os.path.exists(record) and os.path.exists(need):
        print(a.out + ": built already")
        return
    os.makedirs(a.out, exist_ok=True)
    bed = os.path.join(a.out, "truth_segments.bed")  # subgraph_construct's truth-coverage report only
    if not os.path.exists(bed):
        verify_subgraph.load_truth_segments(a.obs_run, 0.0)[["chrom", "start", "end"]].to_csv(bed, sep="\t", index=False)
    cmd = [sys.executable, os.path.join(SIM, "subgraph_construct.py"), "--sim-dir", a.obs_run, "--out-dir", a.out,
           "--truth-segments", bed] + flags(a.cnp)
    with open(os.path.join(a.out, "subgraph_construct.log"), "w") as handle:
        subprocess.run(cmd, check=True, stdout=handle, stderr=subprocess.STDOUT)
    with open(record, "w") as handle:
        json.dump({"command": cmd, "dropped": ["--rck-junction-reads-per-copy 6.5"]}, handle, indent=2)
    print(a.out, "built")


if __name__ == "__main__":
    main()
