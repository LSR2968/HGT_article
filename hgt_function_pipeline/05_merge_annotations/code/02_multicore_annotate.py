#!/usr/bin/env python3
import pandas as pd
import os
import sys
import argparse
import time
import multiprocessing as mp

# ==========================================
# Globals (shared across forked worker processes)
# ==========================================
df_egg_global = None
df_dbcan_global = None
out_dir_global = ""

def init_worker(egg, dbcan, out):
    """
    Pool initializer: worker processes inherit the DataFrame references loaded
    by the parent, so all workers share one physical copy via copy-on-write.
    """
    global df_egg_global, df_dbcan_global, out_dir_global
    df_egg_global = egg
    df_dbcan_global = dbcan
    out_dir_global = out

def process_single_file(file_path):
    """Task executed by each worker process"""
    try:
        df_sample = pd.read_csv(file_path, sep='\t')
        if df_sample.empty:
            return None
            
        sample_name = df_sample['Sample_Name'].iloc[0]
        
        # 1. Left-join eggNOG in memory
        df_merged = pd.merge(
            df_sample, df_egg_global, 
            left_on='Representative_Seq', right_on='query', how='left'
        )
        if 'query' in df_merged.columns:
            df_merged.drop(columns=['query'], inplace=True)

        # 2. Left-join dbCAN in memory
        df_merged = pd.merge(
            df_merged, df_dbcan_global, 
            left_on='Representative_Seq', right_on='Gene ID', how='left'
        )
        if 'Gene ID' in df_merged.columns:
            df_merged.drop(columns=['Gene ID'], inplace=True)

        # 3. Fill missing values and save
        df_merged.fillna('-', inplace=True)
        out_file = os.path.join(out_dir_global, f"annotated_{sample_name}.tsv")
        df_merged.to_csv(out_file, sep='\t', index=False)
        
        return True
    except Exception as e:
        return f"Error: {e}"

def load_annotation_dbs(eggnog_file, dbcan_file):
    print("[*] Loading eggNOG and dbCAN annotation tables once in the parent process...")
    
    if os.path.exists(eggnog_file):
        with open(eggnog_file, 'r') as f:
            for line in f:
                if line.startswith('#query'):
                    egg_cols = line.strip('#\n').split('\t')
                    break
        df_egg = pd.read_csv(eggnog_file, sep='\t', comment='#', names=egg_cols)
        target_egg_cols = ['query', 'PFAMs', 'KEGG_ko', 'EC', 'GOs', 'COG_category']
        avail_egg = [c for c in target_egg_cols if c in df_egg.columns]
        df_egg_sub = df_egg[avail_egg]
    else:
        df_egg_sub = pd.DataFrame(columns=['query'])

    if os.path.exists(dbcan_file):
        df_dbcan = pd.read_csv(dbcan_file, sep='\t')
        target_dbcan_cols = ['Gene ID', 'Recommend Results']
        avail_dbcan = [c for c in target_dbcan_cols if c in df_dbcan.columns]
        df_dbcan_sub = df_dbcan[avail_dbcan]
    else:
        df_dbcan_sub = pd.DataFrame(columns=['Gene ID'])
        
    print(f"[*] Loaded. eggNOG rows: {len(df_egg_sub)}, dbCAN rows: {len(df_dbcan_sub)}.")
    return df_egg_sub, df_dbcan_sub

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--split_dir", required=True, help="Directory with per-sample tables from step 04")
    parser.add_argument("--eggnog", required=True, help="eggNOG annotation file")
    parser.add_argument("--dbcan", required=True, help="dbCAN annotation file")
    parser.add_argument("--out_dir", required=True, help="Output directory")
    parser.add_argument("--threads", type=int, default=40, help="Number of CPU cores to use")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    # 1. List all per-sample files
    all_files = [os.path.join(args.split_dir, f) for f in os.listdir(args.split_dir) if f.startswith("mapping_")]
    print(f"[*] Found {len(all_files)} sample files to process.")

    # 2. Load the annotation tables in the parent process
    df_egg, df_dbcan = load_annotation_dbs(args.eggnog, args.dbcan)

    # 3. Start the process pool
    print(f"[*] Starting process pool with {args.threads} workers ...")
    start_time = time.time()
    
    pool = mp.Pool(processes=args.threads, initializer=init_worker, initargs=(df_egg, df_dbcan, args.out_dir))
    
    # imap_unordered dispatches tasks as soon as workers are free
    completed = 0
    for result in pool.imap_unordered(process_single_file, all_files):
        completed += 1
        if completed % 100 == 0 or completed == len(all_files):
            print(f"    Completed: {completed} / {len(all_files)} samples ...")

    pool.close()
    pool.join()
    
    end_time = time.time()
    print(f"\n[DONE] Merged annotations for {len(all_files)} samples in {end_time - start_time:.2f} s.")

if __name__ == "__main__":
    main()
