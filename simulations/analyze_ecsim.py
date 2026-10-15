import os
import pandas as pd
import numpy as np
import scipy.sparse

def load_matrix(path):
    """Loads UGP .npz matrices, handling both scipy.sparse and standard numpy arrays."""
    try:
        return scipy.sparse.load_npz(path).toarray()
    except Exception:
        with np.load(path) as data:
            return data[data.files[0]]

def run_analysis(run_dir="runs/demo_1clone_1ecdna"):
    print(f"--- Analyzing ecDNA simulation in {run_dir} ---\n")
    
    # Check for tumor index (usually 1, normal is 0)
    samples = pd.read_csv(f"{run_dir}/obs/windows/sample_ids.tsv", sep='\t')
    tumor_idx = samples[samples['sample_type'] != 'normal'].index[0]
    
    # ==========================================
    # 1. Allelic Imbalance (BAF Skew)
    # ==========================================
    print("1. ALLELIC IMBALANCE (BAF SKEW)")
    snps = pd.read_csv(f"{run_dir}/obs/windows/snp.tsv.gz", sep='\t')
    b_allele = load_matrix(f"{run_dir}/obs/windows/snp.Ballele.npz")[:, tumor_idx]
    t_allele = load_matrix(f"{run_dir}/obs/windows/snp.Tallele.npz")[:, tumor_idx]
    
    # Calculate BAF per SNP
    valid_mask = t_allele > 0
    baf = np.full(t_allele.shape, np.nan)
    baf[valid_mask] = b_allele[valid_mask] / t_allele[valid_mask]
    snps['BAF'] = baf
    snps['BAF_skew'] = np.abs(snps['BAF'] - 0.5)
    
    # Load truth segments to find amplified regions
    segments = pd.read_csv(f"{run_dir}/truth/segments.tsv", sep='\t')
    segments['total_CN'] = segments['CN_A'] + segments['CN_B']
    
    # Reconstruct the UGP coordinate string to match snp.tsv.gz
    # Format: chr1#10000-122026000
    segments['ugp_seg_id'] = segments['#CHR'] + '#' + segments['START'].astype(str) + '-' + segments['END'].astype(str)
    
    # Compare highly amplified segments to background
    median_cn = segments['total_CN'].median()
    ecDNA_segments = segments[segments['total_CN'] > median_cn * 3] # Heuristic for amplification
    
    if not ecDNA_segments.empty:
        amplified_segs = ecDNA_segments['ugp_seg_id'].unique()
        amp_snps = snps[snps['seg_id'].isin(amplified_segs)]
        neutral_snps = snps[~snps['seg_id'].isin(amplified_segs)]
        
        print(f"Neutral region mean BAF skew:   {neutral_snps['BAF_skew'].mean():.3f} (Expect near 0.0)")
        print(f"Amplified region mean BAF skew: {amp_snps['BAF_skew'].mean():.3f} (Expect near 0.5, representing BAF ~1.0 or ~0.0)")
    else:
        print("No highly amplified segments found in truth/segments.tsv.")
        
    print("\n")

    # ==========================================
    # 2. Junction Phasing Concordance
    # ==========================================
    print("2. JUNCTION PHASING CONCORDANCE")
    adj = pd.read_csv(f"{run_dir}/obs/adjacency.tsv", sep='\t')
    adj_allele = pd.read_csv(f"{run_dir}/obs/adjacency_allele.tsv", sep='\t')
    
    # Merge structural variants with their allele counts
    merged_adj = adj.merge(adj_allele, on='AID')
    
    # Filter for novel junctions with support
    sv_junctions = merged_adj[merged_adj['#NOV'] > 0].copy()
    
    if not sv_junctions.empty:
        # Calculate percentage of reads belonging to the dominant haplotype
        sv_junctions['dominant_allele_reads'] = sv_junctions[['#NOV_A', '#NOV_B']].max(axis=1)
        sv_junctions['phased_reads_total'] = sv_junctions['#NOV_A'] + sv_junctions['#NOV_B']
        
        phased_svs = sv_junctions[sv_junctions['phased_reads_total'] > 0].copy()
        phased_svs['haplotype_purity'] = phased_svs['dominant_allele_reads'] / phased_svs['phased_reads_total']
        
        print(f"Mean SV haplotype purity: {phased_svs['haplotype_purity'].mean():.2%} (Expect near 100%)")
        print("Top 3 highly supported junctions and their allele counts:")
        top_svs = phased_svs.sort_values('#NOV', ascending=False).head(3)
        print(top_svs[['AID', '#NOV_A', '#NOV_B', 'haplotype_purity']].to_string(index=False))
    else:
        print("No supported novel adjacencies found.")
        
    print("\n")

    # ==========================================
    # 3. Extremity VAF Saturation
    # ==========================================
    print("3. EXTREMITY VAF SATURATION")
    ext = pd.read_csv(f"{run_dir}/obs/extremity.tsv", sep='\t')
    
    # Look at extremities with high novel adjacency support
    ext_svs = ext[ext['#NOV'] > 0].copy()
    if not ext_svs.empty:
        top_ext = ext_svs.sort_values('#NOV', ascending=False).head(5)
        print("Top 5 SV boundaries by novel read support:")
        print(top_ext[['EID', '#REF', '#NOV', 'VAF']].to_string(index=False))
        print(f"Mean VAF of top 5 boundaries: {top_ext['VAF'].mean():.3f} (Expect near 1.0 due to high ecDNA multiplicity)")
    else:
        print("No extremities with novel support found.")

    print("\n")

    # ==========================================
    # 4. Topological Circularity
    # ==========================================
    print("4. TOPOLOGICAL CIRCULARITY (TRUTH WALKS)")
    walk_path = f"{run_dir}/truth/walks.walk"
    if os.path.exists(walk_path):
        with open(walk_path, 'r') as f:
            walks = f.read().strip().split('>')
            for w in walks:
                if 'circular=true' in w:
                    lines = w.strip().split('\n')
                    print(f"Found circular ecDNA structure: {lines[0]}")
                    print(f"Walk segments: {lines[1][:80]}...") # Print first 80 chars of walk
                    break
    else:
        print(f"Could not find {walk_path}")

if __name__ == "__main__":
    run_analysis()