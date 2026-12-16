## metaphlan
````bash
#!/bin/bash
#SBATCH --ntasks-per-node=30
#SBATCH --job-name=PRJEB7774_mpa
#SBATCH --output=./log/PRJNA832909_mpa_%j.log
#SBATCH --error=./err/PRJNA832909_mpa_%j.err

source /opt/app/anaconda3/bin/activate
conda activate qiime2-2023.2

# --- Path config ---
COHORT_DIR="/home/share/PublicData/MGSdata/PanCancerData/PRJNA832909/kneaddata"
PROJECT_ROOT=$(dirname "$COHORT_DIR")
MPA_ROOT="${PROJECT_ROOT}/metaphlan"
COHORT_NAME=$(basename "$PROJECT_ROOT")

# --- Parallel config ---
P_NUM=5
T_NUM=6

mkdir -p ./log ./err "$MPA_ROOT"

# Get samples
SAMPLES=$(find "$COHORT_DIR" -maxdepth 1 -mindepth 1 -type d ! -name "*log*" ! -name "*fastqc*" -exec basename {} \;)

FIFO="/tmp/mpa_${COHORT_NAME}_$$.fifo"
mkfifo "$FIFO"
exec 3<>"$FIFO"
rm "$FIFO"
for ((i=0; i<P_NUM; i++)); do echo; done >&3

for s in $SAMPLES; do
    SAMPLE_DIR="${COHORT_DIR}/${s}"
    FINAL_TXT="${MPA_ROOT}/${s}.profiled_metagenome.txt"
    
    # Check breakpoint
    if [[ -s "$FINAL_TXT" ]]; then
        continue
    fi

    # Set input fastq
    R1="${SAMPLE_DIR}/${s}_paired_1.fastq"
    R2="${SAMPLE_DIR}/${s}_paired_2.fastq"

    if [[ ! -f "$R1" || ! -f "$R2" ]]; then
        echo "[MISSING] $s"
        continue
    fi

    read -u3
    {
        # Run metaphlan
        metaphlan "${R1},${R2}" \
            --bowtie2out "${MPA_ROOT}/${s}.bowtie2.bz2" \
            --nproc $T_NUM \
            --input_type fastq \
            --bowtie2db /groups/g5840087/home/share/metaphlan_databases/ \
            --index mpa_vOct22_CHOCOPhlAnSGB_202212 \
            -t rel_ab_w_read_stats \
            -o "$FINAL_TXT"
            
        echo >&3
    } &
done

wait
exec 3<&-
exec 3>&-

# Merge all profiled metagenome tables
echo "[MERGE] Merging all abundance tables..."
merge_metaphlan_tables.py "${MPA_ROOT}"/*.profiled_metagenome.txt > "${MPA_ROOT}/${COHORT_NAME}_profiled_metagenome.txt"
echo "[DONE] Merge completed."

````

