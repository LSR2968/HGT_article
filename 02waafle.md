### megahit
```bash
#!/bin/bash
#SBATCH --ntasks-per-node=64
#SBATCH --job-name=MH_JOBID
#SBATCH --output=MH_JOBID_%j.log
#SBATCH --error=MH_JOBID_%j.err

#### 环境与工具配置 ####
source /opt/app/anaconda3/bin/activate
conda activate /groups/g5840105/home/share/Tools/Conda_env/metagenomics

samtools="/groups/g5840105/home/share/Tools/Conda_env/metagenomics/bin/samtools"
bbmap_dir="/groups/g5840105/home/share/metagenomics_pipeline/Tools/bbmap"

# ==========================================
# 核心队列路径
# ==========================================
COHORT_DIR="COHORT_PATH_PLACEHOLDER"

P_NUM=8   
T_NUM=8  

PROJECT_ROOT=$(dirname "$COHORT_DIR")
OUT_ROOT="${PROJECT_ROOT}/megahit"
COHORT_NAME=$(basename "$PROJECT_ROOT")

# 提取当前队列下合法的样本名
SAMPLES=$(find "$COHORT_DIR" -maxdepth 1 -mindepth 1 -type d ! -name "*log*" ! -name "*fastqc*" -exec basename {} \;)

FIFO="/tmp/mh_final_${COHORT_NAME}_$$.fifo"
mkfifo "$FIFO"
exec 3<>"$FIFO"
rm "$FIFO"

for ((i=0; i<P_NUM; i++)); do echo; done >&3

# ===== 核心计算循环 =====
for s in $SAMPLES; do
    SAMPLE_DIR="${COHORT_DIR}/${s}"
    S_OUT="${OUT_ROOT}/${s}"
    FINAL_COV_FILE="${S_OUT}/${s}_cov.txt"
    
    if [[ -s "$FINAL_COV_FILE" ]]; then
        echo "[SKIP] 样本 $s 已完美组装并计算完覆盖度，自动跳过。"
        continue
    fi
    
 
    R1="${SAMPLE_DIR}/${s}_paired_sortName_1.fastq"
    R2="${SAMPLE_DIR}/${s}_paired_sortName_2.fastq"
    
    if [[ ! -f "$R1" || ! -f "$R2" ]]; then
        echo "[MISSING] 样本 $s 未找到测序数据，跳过。"
        continue
    fi
    

    read -u3
    {
      
        if [ -d "$S_OUT" ]; then
            rm -rf "$S_OUT"
        fi
        
        mkdir -p "$OUT_ROOT"
        
        echo "[START] 样本: $s | 开始时间: $(date)"
        
        # 1. 运行 MEGAHIT 组装 (注意：-o 后面必须带斜杠，MEGAHIT 会自己创建这个样本夹)
        megahit -1 "$R1" -2 "$R2" -t $T_NUM -o "${S_OUT}/" --out-prefix "$s" --min-contig-len 200
        
        # 2. 检查组装是否成功
        if [[ -s "${S_OUT}/${s}.contigs.fa" ]]; then
            echo "[ALIGN] 样本: $s -> 正在运行 BBMap 比对与 samtools 提取..."
            
            ${bbmap_dir}/bbwrap.sh ref="${S_OUT}/${s}.contigs.fa" in="$R1" in2="$R2" out="${S_OUT}/${s}_aln.sam.gz" kfilter=22 subfilter=15 maxindel=80
            ${bbmap_dir}/pileup.sh in="${S_OUT}/${s}_aln.sam.gz" out="$FINAL_COV_FILE"
            ${samtools} view -u -f4 "${S_OUT}/${s}_aln.sam.gz" | ${samtools} bam2fq -s "${S_OUT}/${s}_unmapped.se.fq" - > "${S_OUT}/${s}_unmapped.pe.fq"
            
            echo "[SUCCESS] 样本: $s"
        else
            echo "[FAILED] 样本: $s MEGAHIT 组装未产生有效的 contigs.fa 文件。"
        fi

        echo >&3
    } &
done

wait
exec 3<&-
exec 3>&-
````


### waafle
````bash
#!/bin/bash
#SBATCH --ntasks-per-node=64
#SBATCH --job-name=${COHORT_ID}_wf
#SBATCH --output=./log/${COHORT_ID}_wf_%j.log
#SBATCH --error=./err/${COHORT_ID}_wf_%j.err

#### 环境与数据库配置 ####
source /opt/app/anaconda3/bin/activate
conda activate waafle

chocophlan2Dir="/groups/g5840105/home/share/metagenomics_pipeline/Database/chocophlan2"

# 队列路径
COHORT_DIR="$path"

P_NUM=8   
T_NUM=8

PROJECT_ROOT=\$(dirname "\$COHORT_DIR")
MEGAHIT_ROOT="\${PROJECT_ROOT}/megahit"
WAAFLE_ROOT="\${PROJECT_ROOT}/waafle"
COHORT_NAME=\$(basename "\$PROJECT_ROOT")

# 直接去 megahit 目录下抓取成功生成了样本夹的样本名
SAMPLES=\$(find "\$MEGAHIT_ROOT" -maxdepth 1 -mindepth 1 -type d ! -name "*log*" ! -name "*fastqc*" -exec basename {} \;)
TOTAL_SAMPLES=\$(echo "\$SAMPLES" | wc -w)

# ===== 自动提前建好日志目录，防止 sbatch 报错 =====
mkdir -p ./log ./err

FIFO="/tmp/waafle_final_\${COHORT_NAME}_\$\$.fifo"
mkfifo "\$FIFO"
exec 3<>\$FIFO
rm "\$FIFO"

for ((i=0; i<P_NUM; i++)); do echo; done >&3

# ===== 核心计算循环 =====
for s in \$SAMPLES; do
    SAMPLE_MEG_DIR="\${MEGAHIT_ROOT}/\${s}"
    SAMPLE_WAF_DIR="\${WAAFLE_ROOT}/\${s}"
    
    # 最终完整性检查标志文件
    FINAL_QC_FILE="\${SAMPLE_WAF_DIR}/\${s}.lgt.tsv.qc_pass"
    
    CONTIGS_FA="\${SAMPLE_MEG_DIR}/\${s}.contigs.fa"
    R1="\${COHORT_DIR}/\${s}/\${s}_paired_sortName_1.fastq"
    R2="\${COHORT_DIR}/\${s}/\${s}_paired_sortName_2.fastq"
    

    read -u3
    {
        
        if [ -d "\$SAMPLE_WAF_DIR" ]; then
            rm -rf "\$SAMPLE_WAF_DIR"/*
        else
            mkdir -p "\$SAMPLE_WAF_DIR"
        fi
        
        echo "[START] 样本: \$s | 开始完整 WaaFLE 流程时间: \$(date)"
        
       
        (
            # 过滤短 contigs
            seqkit seq -m 1000 --threads \$T_NUM "\$CONTIGS_FA" > "\${SAMPLE_WAF_DIR}/\${s}.contigs.filtered.fa"
            
            cd "\$SAMPLE_WAF_DIR" || exit 1
            
            echo "  -> [Step 1/5] 正在运行 waafle_search (BLAST) ..."
            waafle_search "\${s}.contigs.filtered.fa" "\${chocophlan2Dir}/chocophlan2" --threads \$T_NUM
            
            if [[ -s "\${s}.blastout" ]]; then
                echo "  -> [Step 2/5] 正在运行 waafle_genecaller ..."
                waafle_genecaller "\${s}.blastout"
                
                echo "  -> [Step 3/5] 正在运行 waafle_orgscorer ..."
                waafle_orgscorer "\${s}.contigs.filtered.fa" "\${s}.blastout" "\${s}.gff" "\${chocophlan2Dir}/chocophlan2_taxonomy.tsv" --basename "\$s"
                
                echo "  -> [Step 4/5] 正在运行 waafle_junctions (Bowtie2 回比) ..."
                waafle_junctions "\${s}.contigs.filtered.fa" "\${s}.gff" --reads1 "\$R1" --reads2 "\$R2" --threads \$T_NUM --basename "\$s"
                
                echo "  -> [Step 5/5] 正在运行 waafle_qc ..."
                waafle_qc "\${s}.lgt.tsv" "\${s}.junctions.tsv"
                

                if [[ -s "\$FINAL_QC_FILE" ]]; then
                    rm -f "\${s}.sam" *.bt2 "\${s}.contigs.filtered.fa"
                else
                    echo "[ERROR] 样本: \$s 流程走完，但未检测到最终的 \${s}.lgt.tsv.qc_pass 报表。"
                fi
            else
                echo "[ERROR] 样本: \$s 在 waafle_search 阶段未生成有效的比对产物。"
            fi
        )
        
        echo >&3
    } &
done

wait
exec 3<&-
exec 3>&-

````


