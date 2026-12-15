#!/usr/bin/env python3
import os
import sys
import argparse
import pandas as pd
import numpy as np
import pyranges as pr
import gzip
from Bio.Seq import Seq

# ==========================================
# 1. Fast FASTA sequence reader (helper)
# ==========================================
def get_fasta_sequences(fa_path):
    """Read whole-contig sequences so that coordinates can be sliced later"""
    seqs = {}
    curr_id = None
    curr_seq = []
    open_func = gzip.open if str(fa_path).endswith('.gz') else open
    try:
        with open_func(fa_path, 'rt') as f:
            for line in f:
                if line.startswith('##FASTA'):
                    break
                if line.startswith('>'):
                    if curr_id:
                        seqs[curr_id] = "".join(curr_seq)
                    curr_id = line[1:].strip().split()[0]
                    curr_seq = []
                else:
                    curr_seq.append(line.strip())
        if curr_id:
            seqs[curr_id] = "".join(curr_seq)
    except Exception as e:
        print(f"  [WARN] Could not read FASTA: {fa_path}. Error: {e}")
    return seqs

# ==========================================
# 2. Extract Genome ID from Contig
# ==========================================
def get_genome_id(contig_id):
    if pd.isna(contig_id):
        return None
    return str(contig_id).rsplit('_', 1)[0]

# ==========================================
# 3. Robust GFF3 parser that also grabs Strand and ID
# ==========================================
def parse_gff_robustly(gff_path):
    valid_features = {'CDS', 'gene', 'ncRNA', 'tRNA', 'rRNA', 'tmRNA'}
    data = []
    
    open_func = gzip.open if str(gff_path).endswith('.gz') else open
    
    try:
        with open_func(gff_path, 'rt') as f:
            for line in f:
                if line.startswith('##FASTA'): break
                if line.startswith('#'): continue
                    
                parts = line.strip('\n').split('\t')
                
                if len(parts) == 9:
                    chrom, _, feature, start_str, end_str, _, strand, _, attr = parts
                    
                    if feature in valid_features:
                        start = int(start_str) - 1 # PyRanges and Python slicing are both 0-based
                        end = int(end_str)
                        length = end - start
                        
                        # Extract gene ID
                        gene_id = "unknown"
                        for field in attr.split(';'):
                            if field.startswith('ID='): 
                                gene_id = field[3:]
                                break
                            elif field.startswith('locus_tag='): 
                                gene_id = field[10:]
                                break
                            elif field.startswith('Name='):
                                gene_id = field[5:]
                                break
                        
                        if gene_id == "unknown":
                            gene_id = f"gene_{start}_{end}"
                            
                        data.append((chrom, start, end, length, strand, gene_id, feature))
                        
        genes_df = pd.DataFrame(data, columns=['Chromosome', 'Start', 'End', 'Gene_Length', 'Strand', 'Gene_ID', 'Feature'])
        return genes_df
        
    except Exception as e:
        print(f"  [WARN] Failed to parse GFF: {gff_path}. Error: {e}")
        return pd.DataFrame()

# ==========================================
# 4. Biological translation engine (via Biopython)
# ==========================================
def extract_and_translate(contig_seq, start, end, strand):
    """Slice the sequence by coordinates, handle strand, and translate to amino acids"""
    if not contig_seq or start >= len(contig_seq):
        return "", ""
        
    # Slice nucleotides
    raw_nuc = contig_seq[max(0, start):min(len(contig_seq), end)]
    my_seq = Seq(raw_nuc)
    
    # Reverse complement for the minus strand
    if strand == '-':
        my_seq = my_seq.reverse_complement()
        
    nuc_final = str(my_seq)
    
    # Translate amino acids (Bacterial Table 11)
    # Pad with N if the length is not a multiple of 3 to avoid Biopython errors
    pad = len(my_seq) % 3
    if pad != 0:
        my_seq = my_seq + Seq("N" * (3 - pad))
        
    try:
        aa_final = str(my_seq.translate(table=11, cds=False))
    except Exception:
        aa_final = ""
        
    return nuc_final, aa_final

# ==========================================
# 5. Core logic to find window-overlapping genes (returns an intersection DataFrame)
# ==========================================
def get_window_overlaps(df, ref_col, pos_col, side_name, db_cache, window_half=5000, overlap_thresh=0.5):
    windows_data = []
    for idx, row in df.iterrows():
        contig = row[ref_col]
        pos = row[pos_col]
        genome = get_genome_id(contig)
        
        if pd.isna(contig) or pd.isna(pos) or genome not in db_cache:
            continue
            
        g_data = db_cache[genome]
        contig_len = len(g_data['sequences'].get(contig, ""))
        
        if contig_len == 0:
            continue
            
        start = max(1, pos - window_half)
        end = min(contig_len, pos + window_half)
        
        windows_data.append({
            'Chromosome': contig,
            'Start': start - 1, 
            'End': end,         
            'Event_ID': idx,       # which breakpoint event in the table
            'Side': side_name      # from or to
        })
        
    if not windows_data:
        return pd.DataFrame()
        
    df_windows = pd.DataFrame(windows_data)
    pr_windows = pr.PyRanges(df_windows)
    
    involved_genomes = set(get_genome_id(c) for c in df_windows['Chromosome'])
    all_genes = pd.concat([db_cache[g]['genes_df'] for g in involved_genomes if not db_cache[g]['genes_df'].empty], ignore_index=True)
    
    if all_genes.empty:
        return pd.DataFrame()
        
    pr_genes = pr.PyRanges(all_genes)
    joined = pr_windows.join(pr_genes).df
    
    if joined.empty:
        return pd.DataFrame()
        
    # Compute actual overlap length to apply the 50% threshold
    overlap_starts = np.maximum(joined['Start'], joined['Start_b'])
    overlap_ends = np.minimum(joined['End'], joined['End_b'])
    overlap_lens = overlap_ends - overlap_starts
    
    valid_mask = (overlap_lens / joined['Gene_Length']) >= overlap_thresh
    valid_overlaps = joined[valid_mask].copy()
    
    return valid_overlaps

# ==========================================
# 6. Main workflow (Slurm-parallel version)
# ==========================================
def main():
    parser = argparse.ArgumentParser(description="HGT Sequence Extractor (Slurm Parallel Version)")
    parser.add_argument("paths_tsv", help="Path to sample_acc_paths.tsv")
    parser.add_argument("gff_dir", help="Directory containing GFF files")
    parser.add_argument("fa_dir", help="Directory containing FASTA files")
    parser.add_argument("out_dir", help="Output directory")
    parser.add_argument("--task_id", type=int, default=0, help="Slurm Array Task ID (0-based)")
    parser.add_argument("--total_tasks", type=int, default=1, help="Total number of Slurm tasks")
    
    args = parser.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    
    print(f"[*] Reading sample list: {args.paths_tsv}")
    try:
        sample_df = pd.read_csv(args.paths_tsv, sep='\t')
        if 'Absolute_Path' not in sample_df.columns:
            print("Error: 'Absolute_Path' column not found!")
            sys.exit(1)
    except Exception as e:
        print(f"Error: cannot read {args.paths_tsv}. {e}")
        sys.exit(1)

    chunks = np.array_split(sample_df, args.total_tasks)
    if args.task_id >= len(chunks):
        print(f"Task ID {args.task_id} out of range.")
        sys.exit(0)
        
    my_chunk = chunks[args.task_id]
    bkp_files = my_chunk['Absolute_Path'].tolist()
    
    print(f"[*] Node handles chunk {args.task_id + 1}/{args.total_tasks}, {len(bkp_files)} files.")
    
    db_cache = {}
    
    for i, bkp_file in enumerate(bkp_files, 1):
        filename = os.path.basename(bkp_file)
        base_name = filename.replace('.csv', '').replace('.tsv', '').replace('.txt', '')
        print(f"[{i}/{len(bkp_files)}] Extracting sequences: {filename} ...")
        
        if not os.path.exists(bkp_file):
            continue
            
        try:
            df_bkp = pd.read_csv(bkp_file, sep=',', skiprows=1) 
        except Exception as e:
            continue
        
        if 'cross_split_reads' in df_bkp.columns:
            df_bkp = df_bkp[df_bkp['cross_split_reads'] >= 2].copy()
            
        if df_bkp.empty:
            continue
            
        df_bkp = df_bkp.reset_index(drop=True)
        
        # --- 1. Refresh the database cache ---
        all_contigs = pd.concat([df_bkp['from_ref'], df_bkp['to_ref']]).dropna().unique()
        all_genomes = set(get_genome_id(c) for c in all_contigs)
        
        for genome in all_genomes:
            if genome not in db_cache:
                gff_path = os.path.join(args.gff_dir, f"{genome}.gff") 
                fa_path = os.path.join(args.fa_dir, f"{genome}.fa")    
                
                seqs = get_fasta_sequences(fa_path) if os.path.exists(fa_path) else {}
                genes_df = parse_gff_robustly(gff_path) if os.path.exists(gff_path) else pd.DataFrame()
                
                db_cache[genome] = {'sequences': seqs, 'genes_df': genes_df}
                
        # --- Prepare output file handles ---
        fna_window_path = os.path.join(args.out_dir, f"{base_name}_window_genes.fna")
        faa_window_path = os.path.join(args.out_dir, f"{base_name}_window_genes.faa")
        fna_contig_path = os.path.join(args.out_dir, f"{base_name}_contig_genes.fna")
        faa_contig_path = os.path.join(args.out_dir, f"{base_name}_contig_genes.faa")
        
        with open(fna_window_path, 'w') as fw_nuc, open(faa_window_path, 'w') as fw_aa, \
             open(fna_contig_path, 'w') as fc_nuc, open(faa_contig_path, 'w') as fc_aa:
             
            # ==========================================
            # Task A: extract all genes on all contigs involved
            # ==========================================
            for contig in all_contigs:
                genome = get_genome_id(contig)
                if genome in db_cache:
                    g_data = db_cache[genome]
                    contig_seq = g_data['sequences'].get(contig, "")
                    genes_df = g_data['genes_df']
                    
                    if not genes_df.empty and contig_seq:
                        contig_genes = genes_df[genes_df['Chromosome'] == contig]
                        for _, g_row in contig_genes.iterrows():
                            # Extract and translate
                            nuc_seq, aa_seq = extract_and_translate(contig_seq, g_row['Start'], g_row['End'], g_row['Strand'])
                            
                            if nuc_seq:
                                # Normalized FASTA header: >Sample_Contig_GeneID Location
                                header = f">{base_name}_{contig}_{g_row['Gene_ID']} {contig}:{g_row['Start']+1}-{g_row['End']}({g_row['Strand']}) {g_row['Feature']}"
                                fc_nuc.write(f"{header}\n{nuc_seq}\n")
                                fc_aa.write(f"{header}\n{aa_seq}\n")

            # ==========================================
            # Task B: extract genes overlapping the 10 kb breakpoint window
            # ==========================================
            from_overlaps = get_window_overlaps(df_bkp, 'from_ref', 'from_pos', 'from', db_cache)
            to_overlaps = get_window_overlaps(df_bkp, 'to_ref', 'to_pos', 'to', db_cache)
            all_overlaps = pd.concat([from_overlaps, to_overlaps], ignore_index=True)
            
            if not all_overlaps.empty:
                for _, ol_row in all_overlaps.iterrows():
                    contig = ol_row['Chromosome']
                    genome = get_genome_id(contig)
                    contig_seq = db_cache[genome]['sequences'].get(contig, "")
                    
                    # Note: after the join, the gene's original start/end columns become Start_b and End_b
                    nuc_seq, aa_seq = extract_and_translate(contig_seq, ol_row['Start_b'], ol_row['End_b'], ol_row['Strand'])
                    
                    if nuc_seq:
                        # Normalized FASTA header: >Sample_EventID_Side_GeneID Location
                        header = f">{base_name}_Event{ol_row['Event_ID']}_{ol_row['Side']}_{ol_row['Gene_ID']} {contig}:{ol_row['Start_b']+1}-{ol_row['End_b']}({ol_row['Strand']})"
                        fw_nuc.write(f"{header}\n{nuc_seq}\n")
                        fw_aa.write(f"{header}\n{aa_seq}\n")

    print(f"\n[DONE] Sequence extraction and translation finished for Slurm task ID {args.task_id}!")

if __name__ == "__main__":
    main()
