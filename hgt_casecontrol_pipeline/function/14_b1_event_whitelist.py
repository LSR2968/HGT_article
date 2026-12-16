#!/usr/bin/env python3
# ==============================================================================
# 14_b1_event_whitelist.py
# 生成 B1 事件白名单: 双侧基因全属 Proteobacteria + 跨物种(= 门内转移)
#
#   用途: 喂给 08_annot_layer_matrices.py 的 --event-keep, 生成 **B1 口径的
#         样本 x KO 矩阵**(而非 A1 全事件口径), 供单 KO 生存/免疫关联使用。
#
#   判定逻辑与 10_cargo_cooccurrence.py / 13 号的 L2 完全一致(同一套代码语义):
#     1) 事件内 from 侧与 to 侧都有基因
#     2) from/to 两侧基因全部属于同一个目标门(默认 Proteobacteria)
#     3) from 侧物种集合 与 to 侧物种集合 无交集(跨物种, 已天然排除同种不同基因组)
#
#   输出格式与 08d_drop_same_species_events.py 一致(两列: sample \t Event_ID),
#   因此可直接替换使用。
#
#   用法:
#     python 14_b1_event_whitelist.py \
#       --annot .../annotated_results \
#       --metadata genomes-all_metadata_UHGGv2.tsv \
#       --phylum Proteobacteria \
#       --out b1_events.tsv [--threads 32]
#
#   跑完接着(生成 B1 的样本xKO 矩阵):
#     python 08_annot_layer_matrices.py --annot .../annotated_results \
#       --event-keep b1_events.tsv --layers ko --outdir layer_b1_ko
#     -> layer_b1_ko/matrix_ko.long.tsv  (1/N 矫正, sample x KO)
#
#   然后统计候选 KO 的样本级流行度(决定能否做 Cox):
#     见脚本末尾打印的分位数, 或对 matrix_ko.long.tsv 直接 groupby
# ==============================================================================
import argparse, glob, os, re, sys, time
import multiprocessing as mp
import pandas as pd

def norm_sample(nm):
    nm = os.path.basename(nm)
    nm = re.sub(r"^annotated_", "", nm)
    nm = re.sub(r"\.acc\.(tsv|csv)$|\.(tsv|csv)$", "", nm)
    return nm.strip()

def genome_of(gene_id):
    if pd.isna(gene_id):
        return None
    s = str(gene_id).strip()
    m = re.search(r"(MGYG\d+_\d+):\d+-\d+", s)
    if m:
        return m.group(1).rsplit("_", 1)[0]
    if "_" in s:
        return s.rsplit("_", 1)[0]
    return None

def phylum_of_lineage(lineage):
    if pd.isna(lineage):
        return None
    for level in str(lineage).split(";"):
        level = level.strip()
        if level.startswith("p__"):
            return level[3:]
    return None

_G = {}
def _init(g2phy, g2sp, target):
    _G.update(g2phy=g2phy, g2sp=g2sp, target=target)

def _process_file(f):
    smp = norm_sample(f)
    try:
        d = pd.read_csv(f, sep="\t",
                        usecols=lambda c: c in ("Event_ID", "Side", "Gene_ID"),
                        dtype={"Event_ID": str}, on_bad_lines="error")
        need = {"Event_ID", "Side", "Gene_ID"}
        if not need.issubset(d.columns):
            raise ValueError(f"缺少列 {need - set(d.columns)}")
    except Exception as e:
        raise RuntimeError(f"无法读取注释文件: {f}: {e}") from e
    d = d.dropna(subset=["Event_ID"])
    if d.empty:
        return None, 0, 0
    d = d.reset_index(drop=True)
    n_all = int(d["Event_ID"].nunique())

    geno = d["Gene_ID"].map(genome_of)
    ph = geno.map(_G["g2phy"]).fillna("__NA__").to_numpy()
    sp = (geno.map(_G["g2sp"]).fillna("__NA__").to_numpy()
          if _G["g2sp"] is not None else None)
    side = d["Side"].astype(str).str.strip().str.lower().to_numpy()
    E = d["Event_ID"].to_numpy()
    fr = (side == "from"); to = (side == "to")
    tgt = (ph == _G["target"])

    sfr = pd.Series(fr); sto = pd.Series(to); ev = pd.Series(E)
    n_fr = sfr.groupby(ev).transform("sum").to_numpy()
    n_to = sto.groupby(ev).transform("sum").to_numpy()
    v_fr = (sfr & pd.Series(~tgt)).groupby(ev).transform("sum").to_numpy()
    v_to = (sto & pd.Series(~tgt)).groupby(ev).transform("sum").to_numpy()
    both_side = (n_fr > 0) & (n_to > 0)
    all_tgt = both_side & (v_fr == 0) & (v_to == 0)

    keep = []
    for evid, idx in d.groupby("Event_ID").indices.items():
        if not both_side[idx][0]:
            continue
        if sp is not None:
            sf = set(sp[idx][fr[idx]]) - {"__NA__"}
            st = set(sp[idx][to[idx]]) - {"__NA__"}
            if not sf or not st or (sf & st):
                continue
        if all_tgt[idx][0]:
            keep.append(evid)
    if not keep:
        return None, n_all, 0
    return {smp: keep}, n_all, len(keep)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annot", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--phylum", default="Proteobacteria")
    ap.add_argument("--out", default="b1_events.tsv")
    ap.add_argument("--threads", type=int, default=max(1, os.cpu_count() or 4))
    a = ap.parse_args()
    t0 = time.time()

    md = pd.read_csv(a.metadata, sep="\t", low_memory=False)
    if not {"Genome", "Lineage"}.issubset(md.columns):
        sys.exit(f"metadata 缺列: {list(md.columns)[:12]}")
    g2phy = dict(zip(md["Genome"].astype(str), md["Lineage"].map(phylum_of_lineage)))
    if "Species_rep" not in md.columns:
        sys.exit("UHGG元数据缺少 Species_rep，无法判定跨物种事件")
    g2sp = {str(g).strip(): str(sp).strip()
            for g, sp in zip(md["Genome"], md["Species_rep"])
            if pd.notna(g) and pd.notna(sp)
            and str(sp).strip().lower() not in ("", "-", ".", "nan", "none", "na", "null")}
    n_t = sum(1 for v in g2phy.values() if v == a.phylum)
    print(f"[metadata] {len(g2phy)} 基因组 | {a.phylum} {n_t} "
          f"({100*n_t/max(len(g2phy),1):.1f}%) | 物种映射 {'是' if g2sp else '无'}")

    files = sorted(glob.glob(os.path.join(a.annot, "annotated_*.tsv")))
    if not files:
        files = sorted(glob.glob(os.path.join(a.annot, "*.tsv")))
    if not files:
        sys.exit(f"annotated 无文件: {a.annot}")
    print(f"[run] {len(files)} 文件, {a.threads} 进程")
    nproc = min(a.threads, max(1, len(files)))

    rows = []
    n_all = n_b1 = 0
    with mp.Pool(nproc, initializer=_init, initargs=(g2phy, g2sp, a.phylum)) as pool:
        done = 0
        for r, na, nb in pool.imap_unordered(_process_file, files,
                                             chunksize=max(1, len(files)//(nproc*4))):
            if r:
                for smp, evs in r.items():
                    rows.extend((smp, e) for e in evs)
            n_all += na; n_b1 += nb
            done += 1
            if done % 500 == 0 or done == len(files):
                print(f"  {done}/{len(files)} ({time.time()-t0:.0f}s)", flush=True)

    w = pd.DataFrame(rows, columns=["sample", "Event_ID"])
    w.to_csv(a.out, sep="\t", index=False)

    print(f"\n[B1 白名单] 总事件 {n_all} -> B1 事件 {n_b1} "
          f"({100*n_b1/max(n_all,1):.2f}%) | 涉及 {w['sample'].nunique() if len(w) else 0} 个样本")
    if len(w):
        per = w.groupby("sample").size()
        print(f"  每样本 B1 事件数: 中位 {per.median():.0f} 均值 {per.mean():.1f} "
              f"P75 {per.quantile(.75):.0f} max {per.max()}")
        print(f"  零 B1 事件样本: {len(set(pd.Series([norm_sample(f) for f in files])) - set(w['sample']))}")
    print(f"\n输出: {a.out}  ({len(w)} 行) | {time.time()-t0:.0f}s")
    print("\n下一步:")
    print(f"  python 08_annot_layer_matrices.py --annot <annot> "
          f"--event-keep {a.out} --layers ko --outdir layer_b1_ko")

if __name__ == "__main__":
    main()
