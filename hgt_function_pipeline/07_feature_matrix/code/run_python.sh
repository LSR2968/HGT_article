#!/bin/bash
#SBATCH --ntasks-per-node=20
#SBATCH --output=logs/matrix_%j.out
#SBATCH --error=logs/matrix_%j.err

# >>> EDIT HERE: adjust conda env and paths for your system <<<
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate python-3.8
python 04_annotation_matrix_split.py  --anno_dir ../../05_merge_annotations/annotated_results/  --out_dir ../meta_analysis_matrix  --threads 20
