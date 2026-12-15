import os
import sys
import pandas as pd
import numpy as np
import pyranges as pr
import gzip

# ==========================================
# 1. Fast FASTA length reader (helper)
# ==========================================
def get_fasta_lengths(fa_path):
    lengths = {}
    curr_id = None
    curr_len = 0
    open_func = gzip.open if str(fa_path).endswith('.gz') else open
    try:
        with open_func(fa_path, 'rt') as f:
            for line in f:
                if line.startswith('>'):
                    if curr_id:
                        lengths[curr_id] = curr_len
                    curr_id = line[1:].strip().split()[0]
                    curr_len = 0
                else:
                    curr_len += len(line.strip())
        if curr_id:
            lengths[curr_id] = curr_len
    except Exception as e:
        print(f"  [WARN] Could not read FASTA: {fa_path}. Error: {e}")
    return lengths

# ==========================================
# 2. Extract Genome ID from Contig
# ==========================================
def get_genome_id(contig_id):
    if pd.isna(contig_id):
        return None
    return str(contig_id).rsplit('_', 1)[0]

# ==========================================
# 3. Robust GFF3 parser (tolerates 9-vs-1 column errors)
# ==========================================
def parse_gff_robustly(gff_path):
    """
    Line-by-line parse of the raw file, skipping comments and stopping
    immediately at ##FASTA. Avoids column-count errors caused by the DNA
    sequence section appended at the end of the file.
    """
    valid_features = {'CDS', 'gene', 'ncRNA', 'tRNA', 'rRNA', 'tmRNA'}
    data = []
    total_genes_counts = {}
    
    open_func = gzip.open if str(gff_path).endswith('.gz') else open
    
    try:
        with open_func(gff_path, 'rt') as f:
            for line in f:
                # Stop at the appended FASTA sequence section
                if line.startswith('##FASTA'):
                    break
                # Skip regular comment lines
                if line.startswith('#'):
                    continue
                    
                parts = line.strip('\n').split('\t')
                
                # Require exactly 9 columns to skip malformed lines
                if len(parts) == 9:
                    feature = parts[2]
                    chrom = parts[0]
                    
                    if feature in valid_features:
                        # PyRanges needs 0-based intervals
                        start = int(parts[3]) - 1
                        end = int(parts[4])
                        length = end - start
                        
                        data.append((chrom, start, end, length))
                        total_genes_counts[chrom] = total_genes_counts.get(chrom, 0) + 1
                        
        genes_df = pd.DataFrame(data, columns=['Chromosome', 'Start', 'End', 'Gene_Length'])
        return genes_df, total_genes_counts
        
    except Exception as e:
        print(f"  [WARN] Failed to parse GFF: {gff_path}. Error: {e}")
        return pd.DataFrame(), {}

# ==========================================
# 4. Vectorized interval computation core logic
# ==========================================
def process_side(df, ref_col, pos_col, prefix, db_cache, window_half=5000, overlap_thresh=0.5):
    n_rows = len(df)
    res_gene_count = np.full(n_rows, np.nan)
    res_window_ratio = np.full(n_rows, np.nan)
    res_gene_ratio = np.full(n_rows, np.nan)
    
    windows_data = []
    
    for idx, row in df.iterrows():
        contig = row[ref_col]
        pos = row[pos_col]
        genome = get_genome_id(contig)
        
        if pd.isna(contig) or pd.isna(pos) or genome not in db_cache:
            continue
            
        g_data = db_cache[genome]
        contig_len = g_data['lengths'].get(contig, np.nan)
        
        if pd.isna(contig_len):
            continue
            
        start = max(1, pos - window_half)
        end = min(contig_len, pos + window_half)
        w_len = end - start + 1
        
        res_window_ratio[idx] = w_len / contig_len
        
        if contig not in g_data['total_genes']:
            res_gene_count[idx] = 0
            res_gene_ratio[idx] = 0.0
            continue
            
        windows_data.append({
            'Chromosome': contig,
            'Start': start - 1, 
            'End': end,         
            'Window_ID': idx,
            'Contig_Total_Genes': g_data['total_genes'][contig]
        })
        
    if not windows_data:
        return res_gene_count, res_window_ratio, res_gene_ratio
        
    df_windows = pd.DataFrame(windows_data)
    pr_windows = pr.PyRanges(df_windows)
    
    involved_genomes = set(get_genome_id(c) for c in df_windows['Chromosome'])
    all_genes = pd.concat([db_cache[g]['genes_df'] for g in involved_genomes if not db_cache[g]['genes_df'].empty], ignore_index=True)
    
    if all_genes.empty:
        df_windows['gene_count'] = 0
    else:
        pr_genes = pr.PyRanges(all_genes)
        joined = pr_windows.join(pr_genes).df
        
        if not joined.empty:
            overlap_starts = np.maximum(joined['Start'], joined['Start_b'])
            overlap_ends = np.minimum(joined['End'], joined['End_b'])
            overlap_lens = overlap_ends - overlap_starts
            
            valid_mask = (overlap_lens / joined['Gene_Length']) >= overlap_thresh
            valid_overlaps = joined[valid_mask]
            
            counts = valid_overlaps.groupby('Window_ID').size()
            df_windows = df_windows.set_index('Window_ID')
            df_windows['gene_count'] = counts
            df_windows['gene_count'] = df_windows['gene_count'].fillna(0)
            df_windows = df_windows.reset_index()
        else:
            df_windows['gene_count'] = 0
            
    for _, row in df_windows.iterrows():
        idx = int(row['Window_ID'])
        count = row['gene_count']
        res_gene_count[idx] = count
        res_gene_ratio[idx] = count / row['Contig_Total_Genes']
        
    return res_gene_count, res_window_ratio, res_gene_ratio

# ==========================================
# 5. Main workflow (Slurm-parallel version)
# ==========================================
import argparse

def main():
    parser = argparse.ArgumentParser(description="HGT Breakpoint Analyzer (Slurm Parallel Version)")
    parser.add_argument("paths_tsv", help="Path to sample_acc_paths.tsv")
    parser.add_argument("gff_dir", help="Directory containing GFF files")
    parser.add_argument("fa_dir", help="Directory containing FASTA files")
    parser.add_argument("out_dir", help="Output directory")
    # Parallel chunking parameters
    parser.add_argument("--task_id", type=int, default=0, help="Slurm Array Task ID (0-based)")
    parser.add_argument("--total_tasks", type=int, default=1, help="Total number of Slurm tasks")
    
    args = parser.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    
    print(f"[*] Reading sample list: {args.paths_tsv}")
    try:
        sample_df = pd.read_csv(args.paths_tsv, sep='\t')
    except Exception as e:
        print(f"Error: cannot read {args.paths_tsv}. {e}")
        sys.exit(1)
        
    if 'Absolute_Path' not in sample_df.columns:
        print("Error: 'Absolute_Path' column not found in sample_acc_paths.tsv!")
        sys.exit(1)

    # --- Parallel logic: slice the table by task_id ---
    # numpy splits the full table into total_tasks chunks; this script only takes its own chunk
    chunks = np.array_split(sample_df, args.total_tasks)
    if args.task_id >= len(chunks):
        print(f"Task ID {args.task_id} out of range (0-{len(chunks)-1}); nothing to do.")
        sys.exit(0)
        
    my_chunk = chunks[args.task_id]
    bkp_files = my_chunk['Absolute_Path'].tolist()
    
    print(f"[*] Slurm node assignment: chunk {args.task_id + 1}/{args.total_tasks}, {len(bkp_files)} files.")
    
    db_cache = {}
    
    for i, bkp_file in enumerate(bkp_files, 1):
        filename = os.path.basename(bkp_file)
        print(f"[{i}/{len(bkp_files)}] Processing: {filename} ...")
        
        if not os.path.exists(bkp_file):
            print(f"  [Skip] File does not exist: {bkp_file}")
            continue
            
        try:
            df_bkp = pd.read_csv(bkp_file, sep=',', skiprows=1) 
        except Exception as e:
            print(f"  [Read error] Cannot read {bkp_file}: {e}")
            continue
        
        if 'cross_split_reads' in df_bkp.columns:
            df_bkp = df_bkp[df_bkp['cross_split_reads'] >= 2].copy()
            
        if df_bkp.empty:
            continue
            
        df_bkp = df_bkp.reset_index(drop=True)
        
        all_contigs = pd.concat([df_bkp['from_ref'], df_bkp['to_ref']]).dropna().unique()
        all_genomes = set(get_genome_id(c) for c in all_contigs)
        
        for genome in all_genomes:
            if genome not in db_cache:
                gff_path = os.path.join(args.gff_dir, f"{genome}.gff") 
                fa_path = os.path.join(args.fa_dir, f"{genome}.fa")    
                
                lengths = get_fasta_lengths(fa_path) if os.path.exists(fa_path) else {}
                genes_df, total_genes_per_contig = pd.DataFrame(), {}
                
                if os.path.exists(gff_path):
                    genes_df, total_genes_per_contig = parse_gff_robustly(gff_path)
                
                db_cache[genome] = {
                    'lengths': lengths,
                    'genes_df': genes_df,
                    'total_genes': total_genes_per_contig
                }
                
        # Core computation
        from_gc, from_wr, from_gr = process_side(df_bkp, 'from_ref', 'from_pos', 'from', db_cache)
        to_gc, to_wr, to_gr = process_side(df_bkp, 'to_ref', 'to_pos', 'to', db_cache)
        
        df_bkp['from_10kb_genes'] = from_gc
        df_bkp['from_window_len_ratio'] = from_wr
        df_bkp['from_gene_ratio'] = from_gr
        
        df_bkp['to_10kb_genes'] = to_gc
        df_bkp['to_window_len_ratio'] = to_wr
        df_bkp['to_gene_ratio'] = to_gr
        
        out_file = os.path.join(args.out_dir, f"analyzed_{filename}")
        df_bkp.to_csv(out_file, sep='\t', index=False)

    print(f"\n[DONE] All samples assigned to Slurm task ID {args.task_id} finished!")

if __name__ == "__main__":
    main()
