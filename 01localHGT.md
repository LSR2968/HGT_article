## 批量对齐kneaddata
````bash
#!/bin/bash
#SBATCH --ntasks-per-node=60   
#SBATCH --job-name=26531_seqkit
#SBATCH --output=seqkit_kd_%j.log
#SBATCH --error=seqkit_kd_%j.err

source /opt/app/miniforge3/bin/activate
conda activate /home/xiashufen/.conda/envs/localhgt2

# ==========================================
# 只需修改这一个核心路径即可通用
# ==========================================
COHORT_DIR="/home/share/PublicData/MGSdata/PanCancerData/PRJEB26531/kneaddata"

P_NUM=5   
T_NUM=12  

# 逻辑：寻找COHORT_DIR下的所有一级子目录，并排除包含 "log" 或 "fastqc" 的干扰项
SAMPLES=$(find "$COHORT_DIR" -maxdepth 1 -mindepth 1 -type d ! -name "*log*" ! -name "*fastqc*" -exec basename {} \;)

FIFO="/tmp/seq_kd_$$.fifo"
mkfifo "$FIFO"
exec 3<>"$FIFO"
rm "$FIFO"

for ((i=0; i<P_NUM; i++)); do echo; done >&3

# ===== 循环排序 =====
for s in $SAMPLES; do
    read -u3
    {
        # 定义该样本实际所在的绝对路径目录
        SAMPLE_DIR="${COHORT_DIR}/${s}"
        
        FQ1="${SAMPLE_DIR}/${s}_paired_1.fastq"
        FQ2="${SAMPLE_DIR}/${s}_paired_2.fastq"
        
        OUT1="${SAMPLE_DIR}/${s}_paired_sortName_1.fastq"
        OUT2="${SAMPLE_DIR}/${s}_paired_sortName_2.fastq"
        
        # 检查双端原始文件是否存在
        if [ -f "$FQ1" ] && [ -f "$FQ2" ]; then
            echo "Processing sample: $s at $(date)"
            
            # 运行 SeqKit 字母序排序
            seqkit sort -n "$FQ1" -j $T_NUM -o "$OUT1"
            seqkit sort -n "$FQ2" -j $T_NUM -o "$OUT2"
            
            echo "Finished sample: $s"
        else
            echo "Warning: Missing paired fastq files for sample: $s in $SAMPLE_DIR"
        fi
        
        echo >&3
    } &
done

wait
exec 3>&-
echo "Cohort $COHORT_DIR processing completed successfully at $(date)!"

````


## 双端加起来大于15GB抽平至10GB
```bash
#!/bin/bash
#SBATCH --ntasks-per-node=40   
#SBATCH --job-name=seqtk_sub
#SBATCH --output=seqtk_sub_%j.log
#SBATCH --error=seqtk_sub_%j.err

source /opt/app/anaconda3/bin/activate
conda activate seqtk

# ==========================================
# 只需修改这一个核心路径即可通用
# ==========================================
COHORT_DIR="/home/share/PublicData/MGSdata/PanCancerData/PRJNA505228/kneaddata"

TARGET_READS=15000000
SEED=66
THREAD_NUM=40     

# 设置临时目录
export TMPDIR=$HOME/tmp/${SLURM_JOB_ID}
mkdir -p "$TMPDIR"

FIFO_FILE="$TMPDIR/fifo_$$"
mkfifo $FIFO_FILE
exec 3<>$FIFO_FILE
rm -f $FIFO_FILE

for ((i=1; i<=${THREAD_NUM}; i++)); do echo; done >&3

# ===== 自动筛选出双端文件总和大于 15G 的样本 =====
TASK_LIST="$TMPDIR/large_samples_to_process.txt"
> "$TASK_LIST" 
SAMPLES=$(find "$COHORT_DIR" -maxdepth 1 -mindepth 1 -type d ! -name "*log*" ! -name "*fastqc*" -exec basename {} \;)

for s in $SAMPLES; do
    FQ1="${COHORT_DIR}/${s}/${s}_paired_sortName_1.fastq"
    FQ2="${COHORT_DIR}/${s}/${s}_paired_sortName_2.fastq"
    
    # 确保排好序的双端文件都存在
    if [[ -f "$FQ1" && -f "$FQ2" ]]; then
        # 获取文件大小（字节数 Byte）
        SIZE1=$(stat -c%s "$FQ1")
        SIZE2=$(stat -c%s "$FQ2")
        TOTAL_SIZE=$((SIZE1 + SIZE2))
        
        # 15 GB = 15 * 1024 * 1024 * 1024 = 16106127360 字节
        if [ $TOTAL_SIZE -gt 16106127360 ]; then
            GB_SIZE=$(awk "BEGIN {print $TOTAL_SIZE/1024/1024/1024}")
            echo "筛选到大样本: $s (双端总计: ${GB_SIZE} GB)"
            echo "$s $FQ1 $FQ2" >> "$TASK_LIST"
        fi
    fi
done

TOTAL_TASKS=$(wc -l < "$TASK_LIST")


# ===== 循环并发处理 =====
while read -r sample fq1 fq2; do
    [ -z "$sample" ] && continue
    
    read -u3
    {
        DIR=$(dirname "$fq1")
        
        # 按照命名规范输出在原 sorted 文件夹下
        out1="${DIR}/${sample}_sorted_sub_1.fastq"
        out2="${DIR}/${sample}_sorted_sub_2.fastq"
        
        echo "[Start] 正在抽平: $sample"
        
        # 运行 seqtk 抽平
        seqtk sample -s $SEED "$fq1" $TARGET_READS > "$out1"
        seqtk sample -s $SEED "$fq2" $TARGET_READS > "$out2"
        
        echo "[Done] 样本 $sample 抽平成功！"
        echo >&3
    } &
done < "$TASK_LIST"

wait
exec 3<&-
exec 3>&-


````

## localHGT
````bash
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8

source /opt/app/anaconda3/etc/profile.d/conda.sh || exit 1
conda activate /home/xiashufen/.conda/envs/localhgt2 || exit 1

set -euo pipefail

REF="/groups/g5840105/home/share/metagenomics_pipeline/Database/LocalHGT_ref/UHGG_v2.0.2_representative.fasta"
OUT_ROOT="/groups/g5840105/home/xiashufen/hgt/localhgt/localhgt_batch/"

SAMPLE_LIST="$1"
PROJECT_ID="$2"

SAMPLE_DIR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLE_LIST")

[[ -n "$SAMPLE_DIR" && -d "$SAMPLE_DIR" ]] || {
    echo "[FAILED] 样本目录不存在: $SAMPLE_DIR"
    exit 1
}

s=$(basename "$SAMPLE_DIR")
S_OUT="${OUT_ROOT}/${PROJECT_ID}/${s}"

ACC_FILE="${S_OUT}/${s}.acc.csv"
FINAL_FILE="${S_OUT}/${s}_complete_HGT_event.csv"

# ===== 检查是否已经完成 =====
if [[ -s "$ACC_FILE" && -s "$FINAL_FILE" ]]; then
    echo "[SKIP] ${PROJECT_ID}/${s} 已完成"
    exit 0
fi

# ===== 确认FASTQ输入 =====
if [[ -f "${SAMPLE_DIR}/${s}_sorted_sub_1.fastq" ]]; then
    R1="${SAMPLE_DIR}/${s}_sorted_sub_1.fastq"
    R2="${SAMPLE_DIR}/${s}_sorted_sub_2.fastq"
elif [[ -f "${SAMPLE_DIR}/${s}_paired_sortName_1.fastq" ]]; then
    R1="${SAMPLE_DIR}/${s}_paired_sortName_1.fastq"
    R2="${SAMPLE_DIR}/${s}_paired_sortName_2.fastq"
else
    echo "[MISSING] ${PROJECT_ID}/${s} 未找到输入FASTQ"
    exit 1
fi

[[ -s "$R1" && -s "$R2" ]] || {
    echo "[MISSING] ${PROJECT_ID}/${s} FASTQ文件不存在或为空"
    exit 1
}

mkdir -p "$S_OUT"

echo "[RUNNING] Project=$PROJECT_ID Sample=$s"
echo "[INFO] Node=$(hostname) CPUs=$SLURM_CPUS_PER_TASK"
echo "[INFO] Start=$(date)"
echo "[INFO] Output=$S_OUT"

# ===== LocalHGT bkp =====
localhgt bkp \
    --fq1 "$R1" \
    --fq2 "$R2" \
    -r "$REF" \
    -t "$SLURM_CPUS_PER_TASK" \
    -s "$s" \
    -o "${S_OUT}/"

[[ -s "$ACC_FILE" ]] || {
    echo "[FAILED] ${PROJECT_ID}/${s} 未生成acc文件"
    exit 1
}

# ===== LocalHGT event =====
EVENT_TMP="${S_OUT}/${s}_complete_HGT_event.running.csv"

rm -f "$EVENT_TMP"

localhgt event \
    -r "$REF" \
    -b "${S_OUT}/" \
    -f "$EVENT_TMP"

[[ -s "$EVENT_TMP" ]] || {
    echo "[FAILED] ${PROJECT_ID}/${s} 未生成event输出"
    exit 1
}

mv "$EVENT_TMP" "$FINAL_FILE"
````


