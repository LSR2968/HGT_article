Fig. 3（ICI 治疗线）当前状态说明
=====================================
更新：2026-11-19 16:55　生成：WorkBuddy 会话
本文件取代同目录已过时的 README_索引.md（2026-11-03 版）。

一、渲染入口与产物
------------------
渲染脚本：Fig4_render_V6.R（本目录）
  · 槽位尺寸 = 拼版落位尺寸（A 93.3×85.2、B 91.1×85.2、C 52.2×98.7、
    E 52.2×98.7、F 94.8×85.2、G 89.6×85.2 mm；D 独立脚本 79.9×98.7）
  · 输出链：ggplot → svglite(.svg) → rsvg-convert → PDF（不用 cairo_pdf，
    避免字形推进量量化导致字距不均）
  · 收尾自动调用 tools/Fig4_normalize_spacing.py：按 Arial 真实度量重排
    textLength 重分配导致的个别字距偏差（每次渲染都会跑，勿手动跳过）
产物：Fig4_<面板>_V4layout.pdf/.svg（D 为 Fig4_D_forest.pdf/.png）

二、七个面板的脚本与数据
------------------
A  Fig4_panel_A_cohorts.R     癌种 × R/NR 堆叠条；n 斜体标签（ggtext）
B  Fig4_panel_B_pcoa.R         Hellinger PCA + 边缘箱线图 + PERMANOVA
C  Fig4_C_consistency_V6.R    CC 显著属对在 ICI 中的方向一致性（χ²）
   └ 数据：therapy/timeseries3/data/ts3_CC_vs_ICI_genus_shared.csv
D  Fig4_D_forest.R            12 单元门水平随机效应森林图（剔除 HCC 单元）
   └ 副标题 P + adjP（BH 族=69 个门-门对）；合并效应灰虚线
E  Fig4_panel_E_baseline.R 667 例基线 Prot-Prot 频率（log10(x+1e-4)，
   零值置于 floor，无 0 刻度）
F  Fig4_panel_F_data.R          属对 Δ 哑铃图（Δ=末次治疗后-基线；
   展示 diff 前 16 对；inset=83 个可评估对箱线图；P=0.031）
G  Fig4_panel_G_trajectory.R  PRJNA505228 纵向箱线图（0/7/30/90 天，
   配对 6 患者 22 样本；LMM 交互 P=0.027）

三、拼版
------------------
A4（210×297mm），三行 A|B / C|D|E / F|G，行高 85.2/98.7/85.2mm，
行距 4mm，边距 10mm。拼版脚本由会话生成（PyMuPDF show_pdf_page，
面板按落位尺寸 1:1 嵌入，无缩放）。当前成品：
  Fig4_assembly_A4_V13.pdf / .png（600dpi）
历史版本 V9–V12 与全部面板快照在 versions/（时间戳命名）。

四、C 图数据链与 CC 更新待办（2026-11-19 卡在此处）
------------------
数据链：
  hgt_shufen2/02CaseControl_Meta.R（属水平段）
    → hgt_shufen2/res/genus_MetaRes_V4.RData（res_df：
      tax_pair/k/SMD/CI/P_val/adjP）
    → therapy/timeseries3/CC_vs_ICI_genus_consistency.R
      （与 ICI 属对 inner_join → 2×2 卡方）
    → timeseries3/data/ts3_CC_vs_ICI_genus_shared.csv → C 面板
待办：CC 数据已更新为 meta_with_acc20261013.RData（n=2667：
  CRC 831 / Control 1494 / PDAC 144 / NBT 42 / NKTCL 42 / Breast 61，
  19 个项目；文件已在 hgt_shufen2/）。该输入只有 valid_samples，
  属对计数需 01 步读取服务器 acc.csv（/eaas/... 路径），本地跑不了。
  两个选项：
  A. 服务器已重跑 02 → 下载 res/genus_MetaRes_V4.RData，本地改
     CC_vs_ICI_genus_consistency.R 第 25 行加载路径后重跑一致性 → 出 C
  B. 下载 data/261013/ 目录（01 输出）→ 本地按 02 属水平段重跑
     （prevalence>=5% 且 >=3 队列过滤 → 零填充 → proportion →
      metacont REML→DL → BH），再跑一致性 → 出 C
注意：phylum_rerun/ 里的门水平重跑（10-22）用的是旧 meta_with_acc，
不是 261013 新数据。

五、稿件对应
------------------
Introduction+RESULTS_v1119.docx = 扁平化修订（无修订痕迹）+
  方法学整理版（R/NR 顺序、BH 族 69、G 入组 6 患者 22 样本、
  图版引用统一 Fig. 3A–G）。原 v1118.docx 保留修订痕迹未动。
仍待定：D 图符号约定（稿件取负 vs 图为正 SMD）；属水平 BH
  校正族在 C 图更新后需重新核对（新 2667 集的属对数会变）。
