#!/usr/bin/env python3
# ==============================================================================
# 08d_drop_same_species_events.py
# 在 annotated 层做"事件级同物种剔除" (复用 03_HGT_ProteoBoth 的判据, 去掉
# Proteo 限定, 变成通用口径):
#   每个 (Sample_Name, Event_ID) 内, 统计 from 侧基因的物种集合 与 to 侧基因的
#   物种集合; 若两侧存在相同物种 (同物种不同基因组, 含同基因组) -> 该事件剔除;
#   保留条件: 两侧物种均非空 且 无交集 (跨物种).
# 物种判定: Gene_ID -> MGYG 基因组 -> GENOME_META (UHGGv2 官方表) 的物种列.
#
# 输出: 白名单 tsv (sample \t event_id, 保留事件) + 统计 (总事件/保留/同物种剔除)
# 供 08_annot_layer_matrices.py --event-keep 使用 (只统计保留事件的行,
# 分母自动重归一 -> 相对丰度正确).
#
# 用法:
#   python 08d_drop_same_species_events.py \
#       --annot .../annotated_results --genome-meta genomes-all_metadata_UHGGv2_full.tsv \
#       [--species-col Species_rep] [--out whitelist.tsv]
# ==============================================================================
import argparse, glob, os, re, sys
from collections import defaultdict
import pandas as pd

DROP = {"", "-", ".", "nan", "None", "NA", "na", "null"}

def norm_sample(nm):
    nm = os.path.basename(nm)
    nm = re.sub(r"^annotated_", "", nm)
    nm = re.sub(r"\.acc\.tsv$|\.tsv$", "", nm)
    return nm.strip()

def genome_of(gene_id):
    """Gene_ID -> MGYG 基因组 id (与 phylum_matrix.py extract_genome_from_gene_id
    同款: 兼容 'MGYG..._..:pos-pos' 坐标与 'MGYG..._contig'(genome_contig) 两形态,
    统一取 rsplit('_') 前的 genome 段)"""
    if pd.isna(gene_id):
        return None
    s = str(gene_id).strip()
    if not s:
        return None
    m = re.search(r"(MGYG\d+_\d+):\d+-\d+", s)
    if m:
        return m.group(1).rsplit("_", 1)[0]
    if "_" in s:
        return s.rsplit("_", 1)[0]
    return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annot", required=True, help="annotated_*.tsv 目录")
    ap.add_argument("--genome-meta", required=True, help="UHGGv2 genomes-all_metadata 表")
    ap.add_argument("--genome-col", default="Genome")
    ap.add_argument("--species-col", default="Species_rep")
    ap.add_argument("--out", default="same_species_whitelist.tsv")
    a = ap.parse_args()

    files = sorted(glob.glob(os.path.join(a.annot, "annotated_*.tsv")))
    if not files:
        files = sorted(glob.glob(os.path.join(a.annot, "*.tsv")))
    if not files:
        sys.exit(f"annotated 目录无 tsv: {a.annot}")

    # ---- 1. GENOME_META: genome -> species ----
    meta = pd.read_csv(a.genome_meta, sep="\t", low_memory=False)
    ok_g = a.genome_col in meta.columns and a.species_col in meta.columns
    if not ok_g:
        sys.exit(f"metadata 缺列: 需 '{a.genome_col}' 与 '{a.species_col}' (现有: {list(meta.columns)[:12]}...)")
    g2s = {}
    for g, sp in zip(meta[a.genome_col].astype(str), meta[a.species_col].astype(str)):
        sp = sp.strip()
        if sp and sp not in DROP and sp.lower() != "nan":
            g2s[g] = sp
    print(f"[meta] {len(g2s)} 基因组有物种注释 (列 {a.species_col})")

    # ---- 2. 逐文件累计 (sample, event) 的 from/to 物种集合 ----
    ev_fr = defaultdict(set)   # (sample,event) -> from 侧物种
    ev_to = defaultdict(set)   # (sample,event) -> to 侧物种
    want = {"Event_ID", "Side", "Gene_ID"}
    n_files = 0
    for f in files:
        smp = norm_sample(f)
        try:
            d = pd.read_csv(f, sep="\t", usecols=lambda c: c in want, on_bad_lines="skip")
        except Exception as e:
            print(f"  [跳过] {os.path.basename(f)}: {e}")
            continue
        d = d.dropna(subset=["Event_ID"])
        gids = d["Gene_ID"].map(genome_of)
        sps = gids.map(g2s)
        for ev, side, sp in zip(d["Event_ID"], d["Side"], sps):
          if pd.isna(ev) or pd.isna(sp):
            continue
          side = str(side).strip().lower()
          if side not in ("from", "to"):
            continue
          
          key = (smp, int(ev))
          
          if side == "from":
            ev_fr[key].add(str(sp))
          else:
            ev_to[key].add(str(sp))
        n_files += 1
    print(f"[annot] {n_files} 文件, {len(ev_fr)} (sample,event) 事件")

    # ---- 3. 判定: 保留 = 双侧非空且无交集(跨物种) ----
    n_keep = n_same = n_missing = 0
    kept, dropped = [], []
    for key in sorted(set(ev_fr) | set(ev_to)):
        fs, ts = ev_fr.get(key, set()), ev_to.get(key, set())
        if not fs or not ts:
            n_missing += 1
            dropped.append(key)
        elif fs & ts:
            n_same += 1
            dropped.append(key)
        else:
            n_keep += 1
            kept.append(key)
    print(f"\n[判定] 事件 {n_keep+n_same+n_missing} 个:")
    print(f"   保留(跨物种)      : {n_keep} ({n_keep/max(n_keep+n_same+n_missing,1)*100:.1f}%)")
    print(f"   剔除-同物种      : {n_same} ({n_same/max(n_keep+n_same,1)*100:.1f}% of 双侧有注释)")
    print(f"   剔除-侧缺失物种  : {n_missing}")

    with open(a.out, "w") as fo:
        fo.write("sample\tevent_id\n")
        for smp, ev in kept:
            fo.write(f"{smp}\t{ev}\n")
    print(f"\n白名单已写: {a.out} ({len(kept)} 事件)")
    # 预览几个剔除的同物种例子
    ex = [k for k in dropped if k in ev_fr and k in ev_to and (ev_fr[k] & ev_to[k])][:3]
    for k in ex:
      print(f"   例剔除: sample={k[0]} event={k[1]} "f"from_sp={sorted(map(str, ev_fr[k]))[:2]} "f"to_sp={sorted(map(str, ev_to[k]))[:2]}")
        
if __name__ == "__main__":
    main()
