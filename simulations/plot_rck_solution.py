"""Plot an RCK solution (rck.scnt.tsv and rck.acnt.tsv) for one clone and chromosome: the total
copy-number profile and the adjacencies as arcs.

    python plot_rck_solution.py RUN_DIR [--clone clone1] [--chrom chr8] [--out PNG]

RUN_DIR is the run folder; the solution is read from RUN_DIR/rck_out/output/ unless --scnt and
--acnt are given. The plot goes to RUN_DIR/<clone>_<chrom>_reconstruction.png by default.
"""
import argparse
import os
import sys

import pandas as pd
import ast
import re
import matplotlib.pyplot as plt
import matplotlib.patches as patches

def parse_rck_scnt(filepath, clone_id):
    records = []
    with open(filepath) as f:
        for line in f:
            if line.startswith('#'): continue
            parts = line.strip().split('\t')
            if len(parts) < 4: continue
            
            # Safely parse coordinates (automatically skips the header row)
            try:
                chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            except ValueError:
                continue
                
            extra_str = parts[3]
            match = re.search(r"cn=(\{.*\})", extra_str)
            if match:
                try:
                    cn_dict = ast.literal_eval(match.group(1))
                    if clone_id in cn_dict:
                        cA = cn_dict[clone_id].get('A', 0)
                        cB = cn_dict[clone_id].get('B', 0)
                        records.append((chrom, start, end, cA, cB, cA + cB))
                except Exception:
                    pass
    return pd.DataFrame(records, columns=['chr', 'start', 'end', 'A', 'B', 'total_cn'])

def parse_rck_acnt(filepath, clone_id, min_cn=1):
    records = []
    with open(filepath) as f:
        for line in f:
            if line.startswith('#'): continue
            parts = line.strip().split('\t')
            if len(parts) < 8: continue
            
            # Safely parse coordinates (automatically skips the header row)
            try:
                aid, chr1, pos1, strand1, chr2, pos2, strand2 = parts[:7]
                pos1, pos2 = int(pos1), int(pos2)
            except ValueError:
                continue
                
            extra_str = parts[7]
            match = re.search(r"cn=(\{.*\})", extra_str)
            if match:
                try:
                    cn_dict = ast.literal_eval(match.group(1))
                    if clone_id in cn_dict:
                        clone_cns = cn_dict[clone_id]
                        total_adj_cn = sum(clone_cns.values())
                        if total_adj_cn >= min_cn:
                            records.append((aid, chr1, pos1, strand1, chr2, pos2, strand2, total_adj_cn))
                except Exception:
                    pass
    return pd.DataFrame(records, columns=['aid', 'chr1', 'pos1', 'strand1', 'chr2', 'pos2', 'strand2', 'cn'])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dir", help="run folder with the RCK solution under rck_out/output/")
    ap.add_argument("--clone", default="clone1", help="clone to plot (default clone1)")
    ap.add_argument("--chrom", default="chr8", help="chromosome to plot (default chr8)")
    ap.add_argument("--scnt", help="segment copy numbers (default RUN_DIR/rck_out/output/rck.scnt.tsv)")
    ap.add_argument("--acnt", help="adjacency copy numbers (default RUN_DIR/rck_out/output/rck.acnt.tsv)")
    ap.add_argument("--out", help="output image (default RUN_DIR/<clone>_<chrom>_reconstruction.png)")
    args = ap.parse_args()
    CLONE_ID, TARGET_CHR = args.clone, args.chrom
    SCNT_PATH = args.scnt or os.path.join(args.run_dir, "rck_out", "output", "rck.scnt.tsv")
    ACNT_PATH = args.acnt or os.path.join(args.run_dir, "rck_out", "output", "rck.acnt.tsv")
    for path in (SCNT_PATH, ACNT_PATH):
        if not os.path.exists(path):
            sys.exit(f"{path} not found")

    # --- DATA PROCESSING ---
    print(f"Parsing RCK solution for {CLONE_ID}...")
    scnt_df = parse_rck_scnt(SCNT_PATH, CLONE_ID)
    acnt_df = parse_rck_acnt(ACNT_PATH, CLONE_ID)

    # Filter for our target chromosome
    scnt_chr = scnt_df[scnt_df['chr'] == TARGET_CHR].sort_values('start')
    acnt_chr = acnt_df[(acnt_df['chr1'] == TARGET_CHR) & (acnt_df['chr2'] == TARGET_CHR)]

    if scnt_chr.empty:
        print(f"No segments found for {TARGET_CHR}. Check your chromosome naming.")
        sys.exit(1)

    # --- PLOTTING ---
    fig, ax = plt.subplots(figsize=(12, 6))

    # 1. Plot the Copy Number Profile (Step Plot)
    for _, row in scnt_chr.iterrows():
        ax.hlines(y=row['total_cn'], xmin=row['start'], xmax=row['end'], 
                  color='black', linewidth=2, label='Total CN' if _ == 0 else "")
        ax.vlines(x=row['end'], ymin=0, ymax=row['total_cn'], color='grey', linestyle='--', alpha=0.5)

    # 2. Trace the high-copy SV adjacencies (Arcs)
    max_cn = scnt_chr['total_cn'].max() if not scnt_chr.empty else 10

    for _, row in acnt_chr.iterrows():
        p1, p2 = row['pos1'], row['pos2']
        cn = row['cn']

        # Calculate arc height dynamically
        distance = abs(p2 - p1)
        arc_height = max_cn + (distance / scnt_chr['end'].max()) * max_cn * 0.5

        style = "Simple,tail_width=1.5,head_width=6,head_length=8"
        kw = dict(arrowstyle=style, color="red", alpha=0.6)

        rad = 0.3 if row['strand1'] != row['strand2'] else -0.3

        arc = patches.FancyArrowPatch((p1, row['cn']), (p2, row['cn']), 
                                      connectionstyle=f"arc3,rad={rad}", **kw)
        ax.add_patch(arc)

        mid_x = (p1 + p2) / 2
        ax.text(mid_x, row['cn'] + (arc_height * 0.1), f"CN: {cn}", 
                color='red', ha='center', fontsize=9, fontweight='bold')

    # Formatting
    ax.set_title(f"RCK Inferred Karyotype for {CLONE_ID} ({TARGET_CHR})", fontsize=14)
    ax.set_xlabel(f"Genomic Position on {TARGET_CHR} (bp)", fontsize=12)
    ax.set_ylabel("Inferred Copy Number", fontsize=12)
    ax.set_ylim(0, max_cn * 1.5)

    plt.tight_layout()
    output_img = args.out or os.path.join(args.run_dir, f"{CLONE_ID}_{TARGET_CHR}_reconstruction.png")
    plt.savefig(output_img, dpi=300)
    print(f"Plot saved successfully to: {output_img}")


if __name__ == "__main__":
    main()
