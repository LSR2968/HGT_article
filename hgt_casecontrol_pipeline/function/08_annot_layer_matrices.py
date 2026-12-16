#!/usr/bin/env python3
# ==============================================================================
# 08_annot_layer_matrices.py
# 注释层网格: 从 annotated_*.tsv (05 步产物, eggNOG 精简注释) 按不同功能注释层
# 各自生成 样本 x term 相对比例矩阵 (长表), 用于逐层荟萃对比, 找出哪个注释库
# 的荟萃结果最合适 (替代 S1 手工集合争论的实证方案)
#
# 层 (term 来自对应列或外部映射):
#   pfam    PFAMs 列 (短名, 逗号分隔)
#   clan    PFAMs -> Pfam-A.clans.tsv.gz (短名->clan_id), 无 clan 家族不计
#   ko      KEGG_ko 列 (去 ko: 前缀)
#   pathway KEGG_ko -> KO_MAP_PATHWAY (两列 tsv: ko, term)
#   module  KEGG_ko -> KO_MAP_MODULE  (两列 tsv: ko, term)
#   ec      EC 列 (清洗后保留完整 EC)
#   go      GOs 列 (全 GO, 不做祖先传播; 稀疏预警见 layer_report)
#   goslim  GOs 列 + go-basic.obo.gz + goslim 文件 -> GO 祖先传播落到 slim term
#   cog     COG_category 列 (字母)
#   cazy    CAZy 列 (若 annotated 有此列) 或 --cazy-col 指定 (如 Recommend Results)
#
# 归一口径: 每基因行按本层命中的 term 数 1/N 分摊计数, 再除以该样本总基因行数
#           (与 07 步相对比例矩阵同口径, 各层可直接比较)
# 用法:
#   python 08_annot_layer_matrices.py --annot annotated_results/ --outdir layer_mat \
#          [--clans refs/Pfam-A.clans.tsv.gz] \
#          [--ko-map-pathway ko2pathway.tsv] [--ko-map-module ko2module.tsv] \
#          [--go-obo go-basic.obo.gz --goslim goslim_generic.obo] \
#          [--cazy-col CAZy] [--layers pfam,clan,ko,pathway,module,ec,go,goslim,cog,cazy]
# ==============================================================================
import argparse, glob, gzip, os, re, sys, time
from collections import defaultdict
import pandas as pd
import numpy as np

DROP = {"", "-", ".", "nan", "None", "NA", "na", "null"}

def norm_sample(nm):
    nm = os.path.basename(nm)
    nm = re.sub(r"^annotated_", "", nm)
    nm = re.sub(r"\.acc\.tsv$|\.tsv$", "", nm)
    return nm.strip()

def split_terms(v):
    """把注释单元格拆成 term 列表; 兼容 ',' ';' 与 [EC:..] 等杂散格式"""
    if pd.isna(v):
        return []
    out = []
    for part in re.split(r"[,;]", str(v)):
        p = part.strip()
        if p in DROP:
            continue
        p = re.sub(r"^EC:\s*", "", p)
        p = p.strip()
        if p and p not in DROP:
            out.append(p)
    return out

def clean_ko(v):
    return v.replace("ko:", "").replace("KO:", "").strip()

def load_two_col_map(f, ko_prefix_ok=True):
    """两列映射文件(任意表头, 首列 ko 次列 term); 返回 {ko: set(term)}"""
    d = pd.read_csv(f, sep="\t", header=0)
    m = {}
    for a, b in zip(d.iloc[:, 0].astype(str), d.iloc[:, 1].astype(str)):
        a = clean_ko(a)
        if a in DROP or b in DROP:
            continue
        m.setdefault(a, set()).add(b)
    return m

# ---------------- GO slim 支持 ----------------
def parse_obo_gz(f):
    """go-basic.obo.gz -> {go_id: set(is_a)}"""
    isa = {}
    with gzip.open(f, "rt") as fh:
        cur = None
        for line in fh:
            line = line.rstrip("\n")
            if line == "[Term]":
                cur = {"id": None, "isa": []}
            elif line == "[Typedef]":
                # Typedef 块不收集; 此时 cur 可能为 None(前块已关闭), 勿再访问
                cur = None
            elif cur is not None:
                if line.startswith("id: "):
                    cur["id"] = line[4:].strip()
                elif line.startswith("is_a: "):
                    cur["isa"].append(line.split(" ")[1])
                elif line == "" and cur["id"]:
                    isa.setdefault(cur["id"], set()).update(cur["isa"])
                    cur = None
        if cur is not None and cur["id"]:
            isa.setdefault(cur["id"], set()).update(cur["isa"])
    return isa

def parse_slim(f):
    slim = set()
    for line in open(f):
        if line.startswith("id: GO:"):
            slim.add(line.strip().split()[1])
    return slim

def first_slim_ancestor(go, isa, slim, cache):
    if go in cache:
        return cache[go]
    seen = set()
    stack = [go]
    hit = None
    while stack and hit is None:
        cur = stack.pop()
        if cur in seen:
            continue
        seen.add(cur)
        if cur in slim:
            hit = cur
            break
        stack.extend(isa.get(cur, ()))
    cache[go] = hit
    return hit

# ---------------- 主流程 ----------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annot", required=True, help="annotated_*.tsv 目录")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--clans", default="refs/Pfam-A.clans.tsv.gz")
    ap.add_argument("--ko-map-pathway", default=None)
    ap.add_argument("--ko-map-module", default=None)
    ap.add_argument("--go-obo", default=None)
    ap.add_argument("--goslim", default=None)
    ap.add_argument("--cazy-col", default="CAZy")
    ap.add_argument("--layers", default="pfam,clan,ko,pathway,module,ec,go,goslim,cog,cazy")
    ap.add_argument("--side", default="both", choices=["both", "from", "to"])
    ap.add_argument("--event-keep", default=None,
                    help="08d 输出的白名单 tsv (sample\\tevent_id): 只统计保留事件的行")
    ap.add_argument("--event-drop", default=None,
                    help="事件黑名单 tsv (sample\\tevent_id): 排除这些事件的行。"
                         "与 --event-keep 同时使用时即『白名单减去黑名单』(差集)，"
                         "例如: --event-keep 跨物种白名单 --event-drop B1白名单 "
                         "= 跨物种但非门内(非 P-P) 的事件池")
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    files = sorted(glob.glob(os.path.join(a.annot, "annotated_*.tsv")))
    if not files:
        files = sorted(glob.glob(os.path.join(a.annot, "*.tsv")))
    if not files:
        sys.exit(f"annotated 目录无 tsv: {a.annot}")
    layers = [x.strip() for x in a.layers.split(",") if x.strip()]

    # 列探测(以首文件为准) + 该列是否真实存在的报告
    head = pd.read_csv(files[0], sep="\t", nrows=3)
    have_col = lambda c: c in head.columns

    # 外部映射装载
    clan_map = {}
    if "clan" in layers:
        try:
            cl = pd.read_csv(a.clans, sep="\t", header=None, comment="#",
                             names=["pfam_acc", "clan_acc", "clan_id", "pfam_id", "desc"],
                             on_bad_lines="skip")
            cm = cl[(cl["clan_acc"].notna()) & (~cl["clan_acc"].astype(str).str.strip().isin(["-", ""]))]
            clan_map = dict(zip(cm["pfam_id"], cm["clan_id"]))
            print(f"[clan] 载入映射 {len(clan_map)} 家族(有 clan)")
        except Exception as e:
            print(f"[clan] 映射载入失败, 本层跳过: {e}")
            clan_map = None
        if clan_map is None:
            layers.remove("clan")

    ko_map = {}
    skipped = []          # (层, 尝试路径, 原因)
    for key, f, label in [("pathway", a.ko_map_pathway, "KO->pathway"),
                          ("module", a.ko_map_module, "KO->module")]:
        if key in layers:
            if f and os.path.exists(f):
                m = load_two_col_map(f)
                # 每 KO 可多 term -> 1/N 分摊在计数时已处理(取该 KO 的全部 term 做集合)
                ko_map[key] = m
                print(f"[{key}] 载入 {label} {sum(len(v) for v in m.values())} 条映射, {len(m)} KO")
            else:
                reason = "未传参数" if not f else \
                    f"文件不存在 (cwd={os.getcwd()}, 尝试={os.path.abspath(f)})"
                print(f"[{key}] {label} 映射载入失败 -> 本层跳过. 原因: {reason}")
                skipped.append((key, str(f), reason))
                layers.remove(key)

    isa = slim = None
    if "goslim" in layers:
        if a.go_obo and a.goslim and os.path.exists(a.go_obo) and os.path.exists(a.goslim):
            print("[goslim] 解析 go-basic.obo.gz ...")
            isa = parse_obo_gz(a.go_obo)
            slim = parse_slim(a.goslim)
            print(f"[goslim] {len(isa)} GO terms, slim {len(slim)} terms")
        else:
            reason = (("未传 --go-obo/--goslim") if not (a.go_obo and a.goslim)
                      else f"文件不存在 (cwd={os.getcwd()}, obo={os.path.abspath(a.go_obo)}, slim={os.path.abspath(a.goslim)})")
            print(f"[goslim] 载入失败 -> 本层跳过. 原因: {reason}")
            skipped.append(("goslim", f"{a.go_obo},{a.goslim}", reason))
            layers.remove("goslim")

    # 需要读取的列
    col_cfg = {"pfam": "PFAMs", "clan": "PFAMs", "ko": "KEGG_ko", "ec": "EC",
               "go": "GOs", "goslim": "GOs", "cog": "COG_category", "cazy": a.cazy_col}
    use_cols = set()
    for L in layers:
        if L in col_cfg:
            use_cols.add(col_cfg[L])
        else:
            use_cols.add({"pathway": "KEGG_ko", "module": "KEGG_ko"}[L])
    use_cols.discard(None)
    want_side = "Side" in head.columns

    # 事件白名单 (08d 同物种剔除输出): (sample, event_id) -> 保留
    keep_ev = None
    if a.event_keep:
        kd = pd.read_csv(a.event_keep, sep="\t", dtype=str)
        keep_ev = set()
        for s, e in zip(kd.iloc[:, 0].astype(str), kd.iloc[:, 1].astype(str)):
            keep_ev.add((norm_sample(s), e.strip()))
        print(f"[event-keep] 载入白名单 {len(keep_ev)} 个事件 (来源: {a.event_keep})")
        use_cols.add("Event_ID")

    # 事件黑名单: (sample, event_id) -> 排除；与 --event-keep 同时用时即取差集
    drop_ev = None
    if a.event_drop:
        dd = pd.read_csv(a.event_drop, sep="\t", dtype=str)
        drop_ev = set()
        for s, e in zip(dd.iloc[:, 0].astype(str), dd.iloc[:, 1].astype(str)):
            drop_ev.add((norm_sample(s), e.strip()))
        print(f"[event-drop] 载入排除列表 {len(drop_ev)} 个事件 (来源: {a.event_drop})")
        use_cols.add("Event_ID")

    # 逐文件累计: layer -> (sample -> Counter(term -> w))
    accum = {L: defaultdict(lambda: defaultdict(float)) for L in layers}
    gene_total = defaultdict(int)   # sample -> 总基因行数
    map_rows = {L: 0 for L in layers}
    diag_shown = set()

    t0 = time.time()
    # 
    for i, f in enumerate(files):
        smp = norm_sample(f)
        d = pd.read_csv(f, sep="\t", usecols=lambda c: c in use_cols or c == "Side",
                        on_bad_lines="skip")
        if want_side and a.side != "both" and "Side" in d.columns:
            d = d[d["Side"] == a.side]
        if keep_ev is not None:
            if "Event_ID" not in d.columns:
                sys.exit(f"annotated 缺 Event_ID 列, 无法按事件白名单过滤: {f}")
            d = d[d["Event_ID"].astype(str).str.strip().map(
                lambda e: (smp, e) in keep_ev).fillna(False)]
        if drop_ev is not None:
            if "Event_ID" not in d.columns:
                sys.exit(f"annotated 缺 Event_ID 列, 无法按事件黑名单过滤: {f}")
            d = d[~d["Event_ID"].astype(str).str.strip().map(
                lambda e: (smp, e) in drop_ev).fillna(False)]
        if d.empty:
            continue
        d = d.reset_index(drop=True)
        gene_total[smp] += len(d)
        for L in layers:
            if L in ("pathway", "module"):
                col = "KEGG_ko"
            else:
                col = col_cfg[L]
            if col not in d.columns:
                continue
            # ---- 向量化: 一列一次展开, 避免逐行 python 循环 (3942 文件必须) ----
            t = d[col].fillna("").astype(str).str.strip()
            t = t.str.split(r"[,;]").explode().str.strip()
            t = t[~t.isin(DROP) & (t != "")]
            if t.empty:
                continue
            if L == "ko":
                t = t.map(clean_ko)
                t = t[t != ""]
            elif L in ("pathway", "module"):
                mp = ko_map[L]
                t = t.map(clean_ko)                       # 剥 ko: 前缀再查映射
                t = t[t != ""]
                t = t.map(lambda x: mp.get(x, ())).explode()   # KO->set(term) 展开
            elif L == "clan":
                t = t.map(clan_map.get)
            elif L == "goslim":
                t = t.map(lambda x: first_slim_ancestor(x, isa, slim, {}) if str(x).startswith("GO:") else None)
            t = t.dropna()
            t = t[t != ""]
            if t.empty:
                continue
            # 1/N 分摊: N = 每基因行去重后的 term 数
            df = t.to_frame("term")
            df["row"] = df.index
            df = df.drop_duplicates(["row", "term"])
            n = df.groupby("row")["term"].transform("size")
            acc = accum[L][smp]
            for term, w in zip(df["term"], 1.0 / n):
                acc[term] += w
            map_rows[L] += df["row"].nunique()
        # 诊断: 打印前 2 个文件的列样例
        if len(diag_shown) < 2:
            for L in layers:
                col = col_cfg.get(L, "KEGG_ko")
                if col in d.columns and (L, i) not in diag_shown:
                    ex = [x for x in d[col].dropna().astype(str).head(5) if x not in DROP]
                    if ex:
                        print(f"[diag:{os.path.basename(f)}] {L} 列={col} 样例={ex[:3]}")
                        diag_shown.add((L, i))
        if (i + 1) % 500 == 0:
            print(f"  已处理 {i+1}/{len(files)} 样本 ({time.time()-t0:.0f}s)", flush=True)
    print(f"完成读入 {len(gene_total)} 样本, {len(files)} 文件 ({time.time()-t0:.0f}s)")

    # 写出每层长表 + 汇总
    report = []
    for L in layers:
        n_terms_tot = len(set().union(*[set(c.keys()) for c in accum[L].values()])) if accum[L] else 0
        rows = []
        for smp, cnt in accum[L].items():
            denom = max(gene_total.get(smp, 0), 1)
            for t, w in cnt.items():
                rows.append((smp, t, w / denom))
        if rows:
            out = pd.DataFrame(rows, columns=["sample", "feature", "value"])
            out = out[out["value"] > 0]
            out.to_csv(os.path.join(a.outdir, f"matrix_{L}.long.tsv"),
                       sep="\t", index=False)
            nnz = len(out) / (out["sample"].nunique() * out["feature"].nunique())
            report.append({"layer": L, "samples": out["sample"].nunique(),
                           "features": out["feature"].nunique(),
                           "n_nonzero": len(out),
                           "nonzero_rate": round(nnz, 5),
                           "gene_map_rate": round(map_rows[L] / max(gene_total_s(gene_total, out), 1), 4),
                           "notes": ""})
        else:
            report.append({"layer": L, "samples": len(gene_total), "features": 0,
                           "n_nonzero": 0, "nonzero_rate": 0, "gene_map_rate": 0,
                           "notes": "empty"})
        print(f"[{L}] features={report[-1]['features']} nonzero={report[-1]['n_nonzero']} "
              f"rate={report[-1]['nonzero_rate']}")
    pd.DataFrame(report).to_csv(os.path.join(a.outdir, "layer_report.tsv"),
                                sep="\t", index=False)
    if skipped:
        print("\n[警告] 以下层被跳过(原因见上): " +
              ", ".join(f"{s[0]}(尝试 {s[1]})" for s in skipped))
    print(f"输出: {a.outdir}/matrix_*.long.tsv + layer_report.tsv")

def gene_total_s(gt, out):
    """写报告辅助: 该层有记录的样本的基因总数"""
    smps = set(out["sample"]) if len(out) else set()
    return sum(v for k, v in gt.items() if k in smps)

if __name__ == "__main__":
    main()
