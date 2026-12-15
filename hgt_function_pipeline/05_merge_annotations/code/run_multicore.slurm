#!/bin/bash
#SBATCH --job-name=FatNode_Anno
#SBATCH --output=logs/fatnode_%j.out
#SBATCH --error=logs/fatnode_%j.err
#SBATCH --nodes=1                      # single node
#SBATCH --ntasks=1                     # one main task
#SBATCH --cpus-per-task=20             # CPU cores to request (adjust to your node: 40-96 is fine)

# Print node hardware information
echo "Allocated node: $HOSTNAME"
echo "Allocated CPU cores: $SLURM_CPUS_PER_TASK"

# >>> EDIT HERE: adjust conda env and paths for your system <<<
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate python-3.8
SPLIT_DIR="../../04_split_mapping_by_sample/output/split_mappings"
EGGNOG_FILE="../../03_cluster_and_annotate/annotation/eggnog/eggnog.emapper.annotations"
DBCAN_FILE="../../03_cluster_and_annotate/annotation/dbCAN/output/overview.tsv"
OUT_DIR="../annotated_results"

# Run Python, passing the Slurm-allocated core count to --threads
python 02_multicore_annotate.py \
    --split_dir $SPLIT_DIR \
    --eggnog $EGGNOG_FILE \
    --dbcan $DBCAN_FILE \
    --out_dir $OUT_DIR \
    --threads $SLURM_CPUS_PER_TASK
