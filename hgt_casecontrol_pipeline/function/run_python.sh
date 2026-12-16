#!/bin/bash
#SBATCH --job-name=FigC_PPnonPP
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --output=slurm-%j.out
set -eo pipefail

source /opt/app/anaconda3/bin/activate
conda activate for_bed

cd /groups/g5840105/home/xiashufen/hgt/function_ana/figC/pp_vs_nonpp_pipeline_20261101/code/

ANNOT=/groups/g5840105/home/xiashufen/hgt/function_ana/figC/annotated_2667
META=/groups/g5840105/home/xiashufen/hgt/function_ana/input/genomes-all_metadata_UHGGv2.tsv
SAMP=/groups/g5840105/home/xiashufen/hgt/function_ana/figC/valid_samples.txt
KONAME=/groups/g5840105/home/xiashufen/hgt/function_ana/input/ko_description.txt

for item in "$ANNOT" "$META" "$SAMP" "$KONAME"; do
    test -e "$item" || { echo "缺失输入: $item" >&2; exit 1; }
done

ANNOT="$ANNOT" SAMP="$SAMP" python3 - <<'PY'
import os
from pathlib import Path
import pandas as pd

s = pd.read_csv(os.environ['SAMP'], sep='\t', dtype=str)
assert {'sample', 'cohort', 'group'}.issubset(s.columns), s.columns.tolist()
assert len(s) == 2667, f'metadata样本数={len(s)}'
assert s['sample'].notna().all() and s['sample'].is_unique, '样本名缺失/重复'

annot = Path(os.environ['ANNOT'])
missing = [x for x in s['sample'] if not (annot / f'annotated_{x}.acc.tsv').is_file()]
assert not missing, f'无法读取原始注释文件（前10例）: {missing[:10]}'

files = list(annot.glob('annotated_*.tsv'))
assert len(files) == len(s), f'注释目录文件数={len(files)}, metadata={len(s)}'

print(f'[QC] metadata={len(s)}，cohort={s.cohort.nunique()}，annotated={len(files)}')
print(s.group.value_counts().to_string())
PY

# ---------- [1] 跨物种HGT事件白名单 ----------
python3 08d_drop_same_species_events.py \
  --annot "$ANNOT" \
  --genome-meta "$META" \
  --species-col Species_rep \
  --out same_species_whitelist.tsv

# ---------- [2] P-P事件白名单 ----------
python3 14_b1_event_whitelist.py \
  --annot "$ANNOT" \
  --metadata "$META" \
  --phylum Proteobacteria \
  --out b1_events.tsv \
  --threads 32

# ---------- [2.5] 核对P-P是否属于跨物种事件 ----------
python3 - <<'PY'
import pandas as pd

cross = pd.read_csv('same_species_whitelist.tsv', sep='\t', dtype=str)
pp = pd.read_csv('b1_events.tsv', sep='\t', dtype=str)

A = set(zip(cross.iloc[:, 0], cross.iloc[:, 1]))
B = set(zip(pp.iloc[:, 0], pp.iloc[:, 1]))

print(f'[QC] 跨物种事件={len(A)}, P-P事件={len(B)}, P-P不在跨物种白名单中={len(B-A)}')
assert not (B-A), f'两套白名单定义不一致（前10例）: {list(B-A)[:10]}'
PY

# ---------- [3] 构建P-P的KO功能矩阵 ----------
python3 08_annot_layer_matrices.py \
  --annot "$ANNOT" \
  --side from \
  --event-keep b1_events.tsv \
  --layers ko \
  --outdir layer_b1_ko

# ---------- [4] 构建non-P-P的KO功能矩阵 ----------
python3 08_annot_layer_matrices.py \
  --annot "$ANNOT" \
  --side from \
  --event-keep same_species_whitelist.tsv \
  --event-drop b1_events.tsv \
  --layers ko \
  --outdir layer_nonpp_ko

# ---------- [5] P-P vs non-P-P功能差异分析 ----------
python3 20_pp_vs_nonpp_functional_C3.py \
  --pp      layer_b1_ko/matrix_ko.long.tsv \
  --nonpp   layer_nonpp_ko/matrix_ko.long.tsv \
  --samples "$SAMP" \
  --names   "$KONAME" \
  --min-prev 0.02 \
  --mw-min-prev-both 0.01 \
  --boot     0 \
  --outdir   ko_pp_vs_nonpp3

# ---------- [6] 检查输出 ----------
printf '\n[FINISHED] FigC主要输出：\n'
ls -lh ko_pp_vs_nonpp3/
