#!/bin/bash
#SBATCH --job-name=HGT_Batch        # job name
#SBATCH --output=logs/hgt_%A_%a.out # stdout log (create the logs/ directory first)
#SBATCH --error=logs/hgt_%A_%a.err  # stderr log
#SBATCH --array=0-39                # 40 sub-tasks, IDs 0..39
#SBATCH --cpus-per-task=1           # pandas/pyranges is single-threaded; 1 core is enough

# Print current task info
echo "Starting Job ID: $SLURM_JOB_ID, Task ID: $SLURM_ARRAY_TASK_ID"

# >>> EDIT HERE: adjust conda env and database paths for your system <<<
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate bed_map

# 2. Path variables
PATHS_TSV="../00_extract_localhgt_paths/sample_acc_paths.tsv"
GFF_DIR="/path/to/database/UHGG_v2.0.2/all_genomes_gff"
FA_DIR="/path/to/database/UHGG_v2.0.2/all_genomes_fa"
OUT_DIR="./extract_results"

# 3. Run Python
# $SLURM_ARRAY_TASK_ID is passed to Python, which claims its own chunk of files
python ./extract_seq.py "$PATHS_TSV" "$GFF_DIR" "$FA_DIR" "$OUT_DIR" \
    --task_id $SLURM_ARRAY_TASK_ID \
    --total_tasks 40

echo "Task $SLURM_ARRAY_TASK_ID completed!"
