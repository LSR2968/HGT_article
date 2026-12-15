# hgt-pipeline

A Snakemake-free, Slurm-friendly workflow for profiling **horizontal gene transfer (HGT) breakpoint regions** in human gut metagenomes.

Starting from per-sample HGT breakpoint tables, the pipeline:

1. quantifies gene content in 10 kb windows around each breakpoint (`from` / `to` sides);
2. extracts, translates and clusters the window genes with CD-HIT;
3. merges eggNOG and dbCAN annotations and builds sample × feature (PFAM / KO / COG) abundance matrices;
4. filters low-abundance / low-prevalence features.

```
run_new_project.sh           master script: creates <PROJECT>_Run workspace, submits all steps as a Slurm dependency chain
00_extract_localhgt_paths    list *_acc.csv breakpoint files + cohort metadata
01_filter_and_window_stats   genes per 10 kb breakpoint window & window/contig ratios
02_extract_gene_sequences    extract window/contig genes, translate (bacterial code 11)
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

Copy this repository to `TEMPLATE_DIR` on the cluster, edit the `EDIT HERE` block at the top of
`run_new_project.sh` (`BASE_DIR`, `TEMPLATE_DIR`, `ANNOTATION_DB_DIR`, `PUBLIC_DATA_ROOT`) and the
`EDIT HERE` blocks in the Slurm scripts, then:

```bash
bash run_new_project.sh <PROJECT_NAME>          # start from step 00
bash run_new_project.sh <PROJECT_NAME> 5        # resume from step 05 (START_STEP = 5)
```

The master script copies the template into `${BASE_DIR}/${PROJECT_NAME}_Run`, links the project's
`LocalHGT`/`localHGT` directory, creates the needed `logs/` and `*_results/` directories and submits
steps 00–09 as a Slurm `afterok` dependency chain (steps 06 and 08 are optional summary steps and
are not part of this repository).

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

# 05: merge eggNOG + dbCAN annotations (multiprocessing on one fat node)
cd ../../05_merge_annotations/code && sbatch run_multicore.slurm

# 07: build sample x feature matrices (per Side)
cd ../../07_feature_matrix/code && sbatch run_python.sh

# 09: dual abundance + prevalence filter
cd ../../09_filter_low_abundance && python 09_pre_ab_filter_from.py
```

## Input / output conventions

| Convention | Description |
|---|---|
| Breakpoint table | One `*_acc.csv` per sample. Column names used: `from_ref`, `from_pos`, `to_ref`, `to_pos`, `cross_split_reads` (rows with `< 2` are dropped). |
| Sample name | Derived from the file name by stripping the `acc.csv` suffix and an optional `.` / `_`. |
| Side | HGT events are split into `from` and `to` sides; all downstream matrices are written per side. |
| Feature names | `PFAM:<id>`, `KO:<id>`, `COG:<letter>`. |
| Feature weighting | For each gene, annotation identifiers are weighted by `1/N` (N = number of identifiers of that type on the gene), then divided by the number of genes on that Side. |
| Window | ±5 kb around the breakpoint (10 kb window); a gene counts if ≥ 50% of its length overlaps the window. |
| Placeholders | `cohort_A`, `cohort_B`, `results/…`, `/path/to/...` and `YOUR_...` mark paths/metadata that must be adapted to your own data. No study-specific cohort IDs are included. |

## Repository layout

```
environment.yml
.gitignore
LICENSE
CITATION.cff
CHANGELOG.md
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

## Known issues (kept as-is from the original scripts)

These were left unchanged during translation:

- `01_filter_and_window_stats/run_hgt_array.slurm` and `02_extract_gene_sequences/run_hgt_extract.slurm` assume 40 array tasks (`--array=0-39` and `--total_tasks 40`); adjust both together.
- Conda environment names are not uniform across the original scripts: `run_new_project.sh` and `run_multicore.slurm` use `python-3.8`, while `run_hgt_array.slurm` / `run_hgt_extract.slurm` use `bed_map` (and `cluster.slurm` uses `CD_hit`). Unify them or create all named environments.
- `run_new_project.sh` uses `cp -r "$TEMPLATE_DIR" "$WORK_DIR"` when starting from step 0; if `TEMPLATE_DIR` is a git checkout, `.git/` and documentation files are copied as well.
- `run_new_project.sh` expects `run_dbcam.sh` (file name spelled this way in the annotation DB) and `run_egg.sh` inside the synced annotation directory; they are not part of this repository.

## License

MIT — see [`LICENSE`](LICENSE).

## Citation

If you use this pipeline, please cite the accompanying manuscript (to be added) and the tools it builds on: WAAFLE, CD-HIT, eggNOG-mapper, dbCAN.
