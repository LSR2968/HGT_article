#!/usr/bin/env python3
import pandas as pd
import re
import sys
import os

def parse_cdhit_clstr(clstr_file, output_file):
    if not os.path.exists(clstr_file):
        print(f"[ERROR] File not found: {clstr_file}")
        sys.exit(1)

    mapping_data = []
    current_cluster = None
    cluster_members = []
    representative = None

    print(f"[*] Parsing clustering file: {clstr_file} ...")

    # 1. Parse the .clstr file line by line
    with open(clstr_file, 'r') as f:
        for line in f:
            if line.startswith('>Cluster'):
                # Save the previous cluster
                if current_cluster is not None and representative is not None:
                    for member in cluster_members:
                        mapping_data.append({
                            'Cluster_ID': current_cluster,
                            'Representative_Seq': representative,
                            'Original_Seq': member
                        })
                
                current_cluster = line.strip().replace('>', '')
                cluster_members = []
                representative = None
            else:
                # Sequence name format: "0  1200nt, >BM424..._Event12_from... *"
                if ">" in line:
                    seq_name = line.split('>')[1].split('...')[0].strip()
                    cluster_members.append(seq_name)
                    
                    if line.strip().endswith('*'):
                        representative = seq_name

    # Save the last cluster as well
    if current_cluster is not None and representative is not None:
        for member in cluster_members:
            mapping_data.append({
                'Cluster_ID': current_cluster,
                'Representative_Seq': representative,
                'Original_Seq': member
            })

    df = pd.DataFrame(mapping_data)
    print(f"[*] Initial parsing done: {len(df)} sequence mapping records.")

    # 2. Split sequence names into traceable fields
    print("[*] Extracting sample name, event ID and side by regex ...")
    
    # Matches the header format: SampleName_EventXXX_from_GeneID
    pattern = re.compile(r'(.+)_Event(\d+)_(from|to)_(.+)')

    def extract_info(seq_name):
        match = pattern.search(seq_name)
        if match:
            return pd.Series([match.group(1), int(match.group(2)), match.group(3), match.group(4)])
        else:
            return pd.Series([None, None, None, None])

    # Append the four parsed columns
    df[['Sample_Name', 'Event_ID', 'Side', 'Gene_ID']] = df['Original_Seq'].apply(extract_info)

    # 3. Save as a structured TSV table
    df.to_csv(output_file, sep='\t', index=False)
    
    print(f"\n[DONE] Mapping table saved to: {output_file}")
    print(f"[*] Summary: {df['Cluster_ID'].nunique()} representative clusters covering {len(df)} original breakpoint genes.")

if __name__ == "__main__":
    # Edit the input file name to match your own clustering output
    # (the amino-acid clustering result is used here as an example)
    INPUT_CLSTR = "./output/non_redundant_window_proteins.faa.clstr"
    OUTPUT_TSV = "./output/cdhit_cluster_mapping.tsv"
    
    parse_cdhit_clstr(INPUT_CLSTR, OUTPUT_TSV)
