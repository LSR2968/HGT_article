#!/usr/bin/env python3
import os
import sys
import argparse
import time
import pandas as pd
import numpy as np
import multiprocessing as mp
from collections import defaultdict

def parse_cog_smartly(val):
    """Parse COG categories, including eggNOG strings without commas such as 'KLU'"""
    val = str(val).strip()
    if not val or val == '-': return []
    # If there is no comma and the string is all letters, split into single letters ['K', 'L', 'U']
    if ',' not in val and val.isalpha():
        return list(val)
    # Otherwise use regular comma separation
    return [x.strip() for x in val.split(',')]

def parse_standard(val):
    """Standard comma-separated parsing (for PFAM and KO)"""
    val = str(val).strip()
    if not val or val == '-': return []
    return [x.strip() for x in val.split(',')]

def process_sample(args):
    """Per-sample parser: split by Side and apply 1/N weighting"""
    filepath, sample_name = args
    try:
        # Read the Side column as well
        df = pd.read_csv(filepath, sep='\t', usecols=['Side', 'PFAMs', 'KEGG_ko', 'COG_category'])
        if len(df) == 0:
            return sample_name, {}

        # Features for each Side of this sample
        side_results = {}

        # Split the data flow by Side (e.g. 'from' and 'to')
        for side_val, df_side in df.groupby('Side'):
            total_genes = len(df_side)
            if total_genes == 0:
                continue

            feature_dict = defaultdict(float)

            def count_features(col_name, prefix, parse_func):
                if col_name not in df_side.columns: return
                for val in df_side[col_name].dropna():
                    items = parse_func(val)
                    n = len(items)
                    if n > 0:
                        weight = 1.0 / n  # 1/N weighting
                        for item in items:
                            feature_dict[f"{prefix}:{item}"] += weight

            # Extract and weight counts
            count_features('PFAMs', 'PFAM', parse_standard)
            count_features('KEGG_ko', 'KO', parse_standard)
            count_features('COG_category', 'COG', parse_cog_smartly)

            # Convert to proportions; denominator = total genes on this Side
            for k in feature_dict:
                feature_dict[k] /= total_genes

            side_results[side_val] = dict(feature_dict)

        return sample_name, side_results
    except Exception as e:
        return sample_name, {"Error": str(e)}

def main():
    parser = argparse.ArgumentParser(description="Build Meta-analysis Feature Matrix (Side-specific)")
    parser.add_argument("--anno_dir", required=True, help="Directory containing annotated_xxx.tsv files")
    parser.add_argument("--out_dir", required=True, help="Output directory")
    parser.add_argument("--threads", type=int, default=16, help="Number of worker processes")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    log_file = os.path.join(args.out_dir, "matrix_build_side.log")

    def logger(msg):
        print(msg)
        with open(log_file, 'a') as f:
            f.write(msg + "\n")

    logger("="*60)
    logger(f"[START] Building metagenomic feature matrix (split by Side)")
    logger(f"Time: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    logger(f"Params: threads={args.threads}")
    logger("="*60)

    # 1. Scan files
    file_list = []
    for f in os.listdir(args.anno_dir):
        if f.startswith("annotated_") and f.endswith(".tsv"):
            # Compatible with your sample naming convention
            sample_name = f.replace("annotated_", "").replace(".acc.tsv", "").replace(".tsv", "")
            file_list.append((os.path.join(args.anno_dir, f), sample_name))
    
    logger(f"[*] Found {len(file_list)} annotated sample files.")

    # 2. Extract features in parallel
    logger("[*] Extracting features per Side and applying 1/N weighting in parallel ...")
    start_time = time.time()
    
    # Two-level dict: Side -> sample -> features; supports any Side names (from/to/left/right)
    global_side_features = defaultdict(dict)
    
    with mp.Pool(args.threads) as pool:
        completed = 0
        for s_name, res_dict in pool.imap_unordered(process_sample, file_list):
            if "Error" not in res_dict:
                for side_name, features in res_dict.items():
                    global_side_features[side_name][s_name] = features
            else:
                logger(f"[WARN] Failed to parse sample {s_name}: {res_dict['Error']}")
                
            completed += 1
            if completed % 100 == 0 or completed == len(file_list):
                logger(f"    -> Progress: {completed} / {len(file_list)}")
                
    logger(f"[*] Parallel extraction elapsed: {time.time() - start_time:.2f} s.")

    # 3. Build one raw matrix per Side
    logger("\n[*] Building global raw feature matrices (per Side) ...")
    
    for side_name, samples_dict in global_side_features.items():
        logger(f"\n>> Processing Side: [{side_name}] ...")
        
        # from_dict(orient='index') is the fastest way to build a Sample x Feature matrix
        df_raw = pd.DataFrame.from_dict(samples_dict, orient='index').fillna(0.0)
        
        raw_shape = df_raw.shape
        raw_pfam = sum(1 for c in df_raw.columns if c.startswith('PFAM:'))
        raw_ko   = sum(1 for c in df_raw.columns if c.startswith('KO:'))
        raw_cog  = sum(1 for c in df_raw.columns if c.startswith('COG:'))

        logger(f"[{side_name}] Matrix size: {raw_shape[0]} samples x {raw_shape[1]} features")
        logger(f"   |- PFAM features: {raw_pfam}")
        logger(f"   |- KO features:   {raw_ko}")
        logger(f"   |- COG features:  {raw_cog}")

        # Per-side output names, e.g. FeatureMatrix_Raw_from.tsv, FeatureMatrix_Raw_to.tsv
        out_raw = os.path.join(args.out_dir, f"FeatureMatrix_Raw_{side_name}.tsv")
        df_raw.index.name = "Sample_Name"
        df_raw.to_csv(out_raw, sep='\t')
        logger(f"[DONE] [{side_name}] raw matrix saved to: {out_raw}")

if __name__ == "__main__":
    main()
