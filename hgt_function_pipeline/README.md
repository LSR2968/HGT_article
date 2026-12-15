# hgt_function_pipeline

A workflow for profiling **horizontal gene transfer (HGT) breakpoint regions gene annotation** in human gut metagenomes from localHGT output.

Starting from per-sample HGT breakpoint tables, the pipeline:

1. quantifies gene content in 10 kb windows around each breakpoint (`from` / `to` sides);
2. extracts, translates and clusters the window genes with CD-HIT;
3. merges eggNOG and dbCAN annotations and builds sample × feature (PFAM / KO / COG) abundance matrices;
4. filters low-abundance / low-prevalence features.

```
run_new_project.sh           master script: creates <PROJECT>_Run workspace, submits all steps as a Slurm dependency chain
00_extract_localhgt_paths    list *_acc.csv breakpoint files + cohort metadata
01_filter_and_window_stats   genes per 10 kb breakpoint window & window/contig ratios
02_extract_gene_sequences    extract window/contig genes, translate
03_cluster_and_annotate      CD-HIT clustering + cluster mapping table (+ dbCAN / eggNOG jobs in the master script)
04_split_mapping_by_sample   split mapping table into per-sample tables
05_merge_annotations         left-join eggNOG + dbCAN annotations per sample
07_feature_matrix            sample x feature proportion matrix, per Side, 1/N weighted
09_filter_low_abundance      dual filter: mean proportion >= 0.01% & cohort prevalence >= 10%
```

## Requirements

- Linux + Slurm (`sbatch`, `squeue`), `rsync`, bash
- Python 3.10 with `pandas`, `numpy`, `pyranges`, `biopython` (see `environment.yml`)
- CD-HIT (`cd-hit`, protein mode)
- Reference data (not included):
  - UHGG v2.0.2 genome GFF + FASTA (`{genome}.gff`, `{genome}.fa` per genome)
  - An annotation database directory (rsynced into `03_cluster_and_annotate/annotation/`) containing
    `dbCAN/` (with `run_dbcam.sh`) and `eggnog/` (with `run_egg.sh`)
  - eggNOG-mapper annotation (`*.emapper.annotations`) and dbCAN `overview.tsv`

```bash
conda env create -f environment.yml
conda activate hgt-pipeline
```

## Quick start

### One-shot mode (master script)

```bash
bash run_new_project.sh <PROJECT_NAME>          # start from step 00
bash run_new_project.sh <PROJECT_NAME> 5        # resume from step 05 (START_STEP = 5)
```

The master script copies the template into `${BASE_DIR}/${PROJECT_NAME}_Run`, links the project's
`LocalHGT`/`localHGT` directory, creates the needed `logs/` and `*_results/` directories and submits
steps as a Slurm `afterok` dependency chain.

### Step-by-step mode

All paths inside scripts are relative to their own directory, so run the commands **from each step directory**. Slurm scripts contain an `EDIT HERE` block for conda env names and reference database paths — edit these first.

```bash
# 00: build sample_acc_paths.tsv (and ../metadata.txt) from a directory tree of *_acc.csv files
cd 00_extract_localhgt_paths && bash extract_path.sh

# 01: Slurm array, 40 chunks
cd ../01_filter_and_window_stats && sbatch run_hgt_array.slurm

# 02: Slurm array, 40 chunks (extract + translate window genes)
cd ../02_extract_gene_sequences && sbatch run_hgt_extract.slurm

# 03: CD-HIT clustering of all *_window_genes.faa, then parse the .clstr file
cd ../03_cluster_and_annotate && sbatch cluster.slurm
python create_mapping_table.py

# 04: split the full mapping table into per-sample files
cd ../04_split_mapping_by_sample/code && python 01_split_mapping.py

# 05: merge eggNOG + dbCAN annotations
cd ../../05_merge_annotations/code && sbatch run_multicore.slurm

# 07: build sample x feature matrices (per Side)
cd ../../07_feature_matrix/code && sbatch run_python.sh

# 09: dual abundance + prevalence filter
cd ../../09_filter_low_abundance && python 09_pre_ab_filter_from.py
```

## Repository layout

```
environment.yml
.gitignore
LICENSE
README.md
run_new_project.sh
├── 00_extract_localhgt_paths/
├── 01_filter_and_window_stats/
├── 02_extract_gene_sequences/
├── 03_cluster_and_annotate/
├── 04_split_mapping_by_sample/code/
├── 05_merge_annotations/code/
├── 07_feature_matrix/code/
└── 09_filter_low_abundance/
```
## License

MIT — see [`LICENSE`](LICENSE).

## Citation

If you use this pipeline, please cite the accompanying manuscript (to be added) and the tools it builds on: WAAFLE, CD-HIT, eggNOG-mapper, dbCAN.
