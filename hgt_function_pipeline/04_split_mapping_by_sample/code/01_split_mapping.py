#!/usr/bin/env python3
import pandas as pd
import os
import time

def split_mapping_table(mapping_file, output_dir):
    print(f"[*] Splitting full mapping table: {mapping_file}")
    start_time = time.time()
    
    os.makedirs(output_dir, exist_ok=True)
    
    # 1. Load the full table into memory at once
    print("[*] Loading table into memory (may take a few seconds)...")
    df_map = pd.read_csv(mapping_file, sep='\t')
    
    # 2. Group by sample name
    grouped = df_map.groupby('Sample_Name')
    total_samples = len(grouped)
    print(f"[*] Loaded. Found {total_samples} samples. Splitting ...")
    
    # 3. Write one small file per sample
    count = 0
    for sample, df_group in grouped:
        # Replace characters that may be invalid in file names
        safe_sample_name = str(sample).replace('/', '_').replace('\\', '_')
        out_path = os.path.join(output_dir, f"mapping_{safe_sample_name}.tsv")
        
        df_group.to_csv(out_path, sep='\t', index=False)
        count += 1
        
        if count % 200 == 0:
            print(f"    Split {count} / {total_samples} samples ...")
            
    end_time = time.time()
    print(f"\n[DONE] Per-sample tables saved to `{output_dir}`. Elapsed: {end_time - start_time:.2f} s.")

if __name__ == "__main__":
    MAPPING_TSV = "../../03_cluster_and_annotate/output/cdhit_cluster_mapping.tsv" # full mapping table
    OUTPUT_DIR = "../output/split_mappings"           # output directory for per-sample files
    split_mapping_table(MAPPING_TSV, OUTPUT_DIR)
