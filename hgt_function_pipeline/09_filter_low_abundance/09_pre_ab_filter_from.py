#!/usr/bin/env python3
import pandas as pd
import os
import sys

def apply_dual_filter(raw_matrix_file, metadata_file, out_file, min_abundance=1e-4, min_prevalence=0.10):
    print("="*60)
    print("[START] Dual filtering of the metagenomic feature matrix")
    print(f"Params: mean proportion >= {min_abundance*100}% | cohort prevalence >= {min_prevalence*100}%")
    print("="*60)

    # ==========================================
    # 1. Load data and clean sample names
    # ==========================================
    print(f"\n[Step 1] Reading raw matrix and metadata...")
    try:
        df_raw = pd.read_csv(raw_matrix_file, sep='\t', index_col=0)
        df_meta = pd.read_csv(metadata_file, sep='\t')
        
        # Strip .acc suffix and whitespace to make sample names match
        df_raw.index = df_raw.index.astype(str).str.replace('.acc', '', regex=False).str.strip()
        df_meta['Sample_Name'] = df_meta['Sample_Name'].astype(str).str.replace('.acc', '', regex=False).str.strip()
        
        # Intersect samples
        overlap = list(set(df_raw.index).intersection(set(df_meta['Sample_Name'])))
        df_raw = df_raw.loc[overlap]
        
        print(f"  -> Aligned {len(overlap)} samples.")
        print(f"  -> Total raw features: {df_raw.shape[1]}")
    except Exception as e:
        print(f"[ERROR] Data loading failed: {e}")
        sys.exit(1)

    # ==========================================
    # 2. Filter 1: global mean proportion
    # ==========================================
    print(f"\n[Step 2] Applying mean-proportion filter (threshold: {min_abundance*100}%)...")
    
    # Global mean per feature
    mean_proportions = df_raw.mean()
    
    # Keep features with mean >= threshold
    features_pass_abund = mean_proportions[mean_proportions >= min_abundance].index
    df_abund_filtered = df_raw[features_pass_abund]
    
    print(f"  -> Features retained: {len(features_pass_abund)}")
    print(f"  -> Low-abundance features removed: {df_raw.shape[1] - len(features_pass_abund)}")

    if len(features_pass_abund) == 0:
        print("[WARN] All features were removed by the abundance filter; terminating.")
        sys.exit(0)

    # ==========================================
    # 3. Filter 2: cohort-aware prevalence
    # ==========================================
    print(f"\n[Step 3] Applying cohort-aware prevalence filter (threshold: {min_prevalence*100}%)...")
    
    # Binarize
    df_presence = (df_abund_filtered > 0).astype(int)
    
    # Attach cohort labels
    df_meta_clean = df_meta[['Sample_Name', 'Cohort']].drop_duplicates()
    df_merged = df_presence.merge(df_meta_clean, left_index=True, right_on='Sample_Name')
    
    # Prevalence within each cohort
    df_features_only = df_merged.drop(columns=['Sample_Name'])
    prevalence_by_cohort = df_features_only.groupby('Cohort').mean()
    
    # Max prevalence across cohorts for each feature
    max_prevalence = prevalence_by_cohort.max(axis=0)
    
    # Keep features exceeding the threshold in at least one cohort
    features_pass_final = max_prevalence[max_prevalence >= min_prevalence].index
    df_final = df_abund_filtered[features_pass_final]
    
    print(f"  -> Features retained: {len(features_pass_final)}")
    print(f"  -> Low-prevalence features removed: {len(features_pass_abund) - len(features_pass_final)}")

    # ==========================================
    # 4. Summary and save
    # ==========================================
    print(f"\n[Step 4] Saving results")
    os.makedirs(os.path.dirname(out_file) if os.path.dirname(out_file) else '.', exist_ok=True)
    df_final.to_csv(out_file, sep='\t')
    
    print(f"  -> Final matrix: {df_final.shape[0]} samples x {df_final.shape[1]} features")
    
    # Count remaining features per annotation type
    final_cols = df_final.columns
    print(f"  |- PFAM features: {sum(c.startswith('PFAM:') for c in final_cols)}")
    print(f"  |- KO features:   {sum(c.startswith('KO:') for c in final_cols)}")
    print(f"  |- COG features:  {sum(c.startswith('COG:') for c in final_cols)}")
    
    print(f"\n[DONE] Dual-filtered matrix saved to: {out_file}")

if __name__ == "__main__":
    # Input/output paths
    RAW_MATRIX = "../07_feature_matrix/meta_analysis_matrix/FeatureMatrix_Raw_from.tsv"
    METADATA = "../metadata.txt"
    OUT_MATRIX = "./meta_analysis_matrix/FeatureMatrix_Filtered_Dual_from.tsv"
    
    # Run the filter
    apply_dual_filter(
        raw_matrix_file=RAW_MATRIX, 
        metadata_file=METADATA, 
        out_file=OUT_MATRIX, 
        min_abundance=0.0001,  # 0.01%
        min_prevalence=0.10    # 10%
    )
