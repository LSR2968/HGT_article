#!/bin/bash
# Strict mode: stop on error
set -euo pipefail

# ==========================================
# Arguments and validation
# ==========================================
if [ $# -eq 0 ]; then
    echo "Error: please provide a project name!"
    echo "Usage: ./run_new_project.sh <project_name> [start_step]"
    echo "Example: ./run_new_project.sh PRJNA12345"
    exit 1
fi

PROJECT_NAME=$1
START_STEP=${2:-0}

# >>> EDIT HERE: adapt the paths below to your system <<<
BASE_DIR="/path/to/localHGT"
TEMPLATE_DIR="${BASE_DIR}/Pipeline_Template"
ANNOTATION_DB_DIR="${BASE_DIR}/annotation_db"
PUBLIC_DATA_ROOT="/path/to/public_data/PanCancerData"

# Working directory of the new project
WORK_DIR="${BASE_DIR}/${PROJECT_NAME}_Run"

echo "=========================================="
echo "    Automated analysis pipeline | project: ${PROJECT_NAME}"
echo "=========================================="
JOB1="none"; JOB2="none"; JOB3_CLUSTER="none"; JOB3_MAP="none"; JOB3_DBCAN="none"; JOB3_EGG="none"
JOB4="none"; JOB5="none"; JOB7="none"; JOB9="none"
# ==========================================
# Prepare workspace
# ==========================================
# If starting from step 0, create a new directory; otherwise resume in the existing directory
if [ "$START_STEP" -eq 0 ]; then
    if [ -d "$WORK_DIR" ]; then
        echo "Warning: directory $WORK_DIR already exists; clean it up or choose another project name!"
        exit 1
    fi
    cp -r "$TEMPLATE_DIR" "$WORK_DIR"
else
    if [ ! -d "$WORK_DIR" ]; then
        echo "Error: directory $WORK_DIR not found; cannot resume!"
        exit 1
    fi
    # Overwrite scripts that may have been updated, keeping existing results
    cp -r "$TEMPLATE_DIR"/* "$WORK_DIR"/
fi
cd "$WORK_DIR"

# submit_job: ignores dependency placeholders of skipped steps
submit_job() {
    local job_name=$1
    local dependency=$2
    shift 2

    # Remove "none" and ":" from the dependency; if empty, submit without dependency
    local clean_dep=$(echo "$dependency" | sed 's/none//g' | sed 's/://g')

    if [[ -z "$clean_dep" ]]; then
        sbatch --parsable --job-name="$job_name" "$@"
    else
        sbatch --parsable --dependency=afterok:"$dependency" --job-name="$job_name" "$@"
    fi
}
# ==========================================
# Job submission pipeline
# ==========================================

## Step 00: create symlink and extract paths (run locally)
if [ "$START_STEP" -le 1 ]; then
echo "[Step 00] Linking ${PROJECT_NAME} data and extracting paths"
cd 00_extract_localhgt_paths

BASE="${PUBLIC_DATA_ROOT}/${PROJECT_NAME}"
if [ -d "${BASE}/LocalHGT" ]; then
    ln -s "${BASE}/LocalHGT" ./${PROJECT_NAME}
elif [ -d "${BASE}/localHGT" ]; then
    ln -s "${BASE}/localHGT" ./${PROJECT_NAME}
else
    echo "Error: Neither LocalHGT nor localHGT found in ${BASE}"
    exit 1
fi
bash extract_path.sh


cd ..
else
    echo "[Skip] Step 00 skipped"
fi
## Step 01: filter and compute window coverage ratios
if [ "$START_STEP" -le 2 ]; then
echo "[Step 01] Submitting step 01_filter_and_window_stats"
cd 01_filter_and_window_stats
mkdir -p logs analyzed_results
JOB1=$(submit_job "${PROJECT_NAME}_step01" "none" "run_hgt_array.slurm")
cd ..
echo "  -> Job ID: $JOB1"
else
    echo "[Skip] Step 01 skipped"
fi
## Step 02: extract gene sequences

if [ "$START_STEP" -le 3 ]; then
echo "[Step 02] Submitting step 02_extract_gene_sequences (waiting for step 01)"
cd 02_extract_gene_sequences
mkdir -p logs extract_results
JOB2=$(submit_job "${PROJECT_NAME}_step02" "$JOB1" "run_hgt_extract.slurm")
cd ..
echo "  -> Job ID: $JOB2"
else
    echo "[Skip] Step 02 skipped"
fi
## Step 03: clustering and gene annotation
if [ "$START_STEP" -le 4 ]; then
echo "[Step 03] Processing step 03_cluster_and_annotate"
cd 03_cluster_and_annotate
mkdir -p logs

JOB3_CLUSTER=$(submit_job "${PROJECT_NAME}_cluster" "$JOB2" "cluster.slurm")
echo "  -> Clustering job ID: $JOB3_CLUSTER"

JOB3_MAP=$(submit_job "${PROJECT_NAME}_map" "$JOB3_CLUSTER" --wrap="cd $(pwd) && source \$(conda info --base)/etc/profile.d/conda.sh && conda activate python-3.8 && python create_mapping_table.py")
echo "  -> Mapping table job ID: $JOB3_MAP"

mkdir -p annotation
echo "  -> Syncing external annotation database..."
rsync -a --exclude='output/' --exclude='input/' --exclude='previous_run*' "$ANNOTATION_DB_DIR"/ ./annotation/ > logs/rsync_db.log

cd annotation/dbCAN
mkdir -p output
JOB3_DBCAN=$(submit_job "${PROJECT_NAME}_dbcan" "$JOB3_MAP" "run_dbcam.sh")
cd ../..

cd annotation/eggnog
JOB3_EGG=$(submit_job "${PROJECT_NAME}_egg" "$JOB3_MAP" "run_egg.sh")
cd ../..
echo "  -> Annotation job IDs: dbCAN($JOB3_DBCAN), eggNOG($JOB3_EGG)"
cd ..
else
    echo "[Skip] Step 03 skipped"
fi
## Step 04: split cluster-to-gene mapping by sample
if [ "$START_STEP" -le 5 ]; then
echo "[Step 04] Submitting step 04_split_mapping_by_sample (waiting for annotation jobs)"
cd 04_split_mapping_by_sample
mkdir -p code output
JOB4=$(submit_job "${PROJECT_NAME}_split" "${JOB3_DBCAN}:${JOB3_EGG}" --wrap="cd $(pwd)/code && source \$(conda info --base)/etc/profile.d/conda.sh && conda activate python-3.8 && python 01_split_mapping.py")
cd ..
echo "  -> Job ID: $JOB4"
else
    echo "[Skip] Step 04 skipped"
fi
## Step 05: merge gene annotation tables
if [ "$START_STEP" -le 6 ]; then
echo "[Step 05] Submitting step 05_merge_annotations"
cd 05_merge_annotations
mkdir -p code/logs
cd code
JOB5=$(submit_job "${PROJECT_NAME}_merge" "$JOB4" "run_multicore.slurm")
cd ../..
echo "  -> Job ID: $JOB5"
else
    echo "[Skip] Step 05 skipped"
fi
## Step 06: summary of sample annotations (not part of this repository)
if [ "$START_STEP" -le 7 ]; then
echo "[Step 06] Optional summary step not included; skipped"
else
    echo "[Skip] Step 06 skipped"
fi

## Step 07: build annotation proportion matrices
if [ "$START_STEP" -le 8 ]; then

echo "[Step 07] Submitting step 07_feature_matrix"
cd 07_feature_matrix/code
JOB7=$(submit_job "${PROJECT_NAME}_matrix" "$JOB5" "run_python.sh")
cd ../..
echo "  -> Job ID: $JOB7"
else
    echo "[Skip] Step 07 skipped"
fi
## Step 08: abundance distribution summary (not part of this repository)
if [ "$START_STEP" -le 9 ] ; then
echo "[Step 08] Optional summary step not included; skipped"
else
    echo "[Skip] Step 08 skipped"
fi
## Step 09: filter low-abundance features
if [ "$START_STEP" -le 10 ]; then
echo "[Step 09] Submitting step 09_filter_low_abundance"
cd 09_filter_low_abundance
JOB9=$(submit_job "${PROJECT_NAME}_filter" "$JOB7" --wrap="cd $(pwd) && source \$(conda info --base)/etc/profile.d/conda.sh && conda activate python-3.8 && python 09_pre_ab_filter_from.py")
cd ..
echo "  -> Job ID: $JOB9"
else
    echo "[Skip] Step 09 skipped"
fi
echo "=========================================="
echo " All jobs for ${PROJECT_NAME} were submitted to the pipeline!"
echo " Check job status with: squeue -u \$USER"
echo "=========================================="
