# Figure 4 V30 —— 面板 → 脚本 → 数据 对照

拼版链：V27 → **V28**（7 面板整版，`tools/Fig4_assemble_main.py`）→ **V29**（只换 C 为已发表面板）→ **V30**（只换 D，FDR = 0.050）。

| 面板 | V30 内所用文件 | 绘图脚本（构建函数） | 渲染/出口脚本 | 关键参数 | 输入数据 |
|---|---|---|---|---|---|
| A 队列构成 | Fig4_A_cohorts_V6.pdf | Fig4_panel_A_cohorts.R（render_panel_A） | Fig4_render_A.R | — | data/meta_with_acc_therapy.RData 的 valid_samples（667） |
| B PCoA + PERMANOVA | Fig4_B_PCoA_V10.pdf | Fig4_panel_B_pcoa.R（render_panel_B） | Fig4_render_B.R | AXES <- c(1,3)；N_PERM_ADONIS = 9999；FIG4_PHY_RDS 默认 data/all_acc_PhylumV2.rds | 门水平属对矩阵 + 元数据 |
| C 方向一致性 | Fig4_C_consistency_published.pdf | Fig4_panel_C_functions.R（build_panel_C / plot_panel_C） | Fig4_render_C_consistency.R（FIG4_C_SHARED 指向已发表共享表） | FIG4_C_SHARED=timeseries3/data/ts3_CC_vs_ICI_genus_shared_newCC_published.csv；C_P_CUT=0.05 | S5（973 对）+ 261013 属矩阵重跑 ICI meta（tools/Fig4_build_ICI_suffixC.R 生成） |
| D 森林图 | Fig4_D_forest_v14_FDR050.pdf | Fig4_render_D_forest_base.R → 改 FDR 格式的三位小数版 Fig4_render_D_forest.R | 同左（Rscript 直接跑） | EXCLUDE_PRJ=PRJNA505228；OUT_SUFFIX=_v14；LABEL_PLAIN=dup；SORT_BY_DISEASE=1 | data/all_acc_PhylumV2.rds + data/meta_with_acc_therapy.RData；输出 V2_ggplot_CaseNR_v14/ForestPlots_Phylum/Proteobacteria_to_Proteobacteria.pdf，再拷为 Fig4_D_forest_v14_FDR050.pdf |
| E 基线 Prot–Prot 频率 | Fig4_E_baseline_PP_V9.pdf | Fig4_panel_E_baseline.R（render_panel_E） | Fig4_render_E_G.R | FIG4_E_SCOPE=all_baseline（默认，n=667） | 门水平属对矩阵 + 元数据（PERSAMPLE_G 仅在切换 E_SCOPE 时需要） |
| F Top-20 哑铃 | Fig4_F_dumbbell_v28.pdf | Fig4_panel_F_functions.R（render_panel_F_v4b，build_F_data 在 Fig4_panel_F_data.R） | Fig4_render_F.R | TOP_N_PAIRS=20；F 的口径在 Fig4_panel_F_data.R | longi_ici_20260917/data_longi/ 下 all_acc_Genus_longi.rds、all_results_clean_Phylum_longi.rds、genus_phylum_map.tsv |
| G HCC 轨迹 | Fig4_G_trajectory_V7.pdf | Fig4_panel_G_trajectory.R（render_panel_G） | Fig4_render_E_G.R | TRAJ_PRJ="PRJNA505228"（Fig4_common_shared.R L92） | longi_ici_20260917/genus_pair_detail.csv（FIG4_PAIRDETAIL / read_pair_detail()） |

公共文件：`Fig4_common_shared.R`（路径、主题、read_meta、save_panel 等）。

## 同名多版本时哪个匹配 V30

文本词集合相似度（V30 槽位 vs 候选 PDF）：

| 面板 | 候选 | 相似度 |
|---|---|---|
| C | published C / older C | 0.964 / 0.556 → **published C** |
| D | v14 / v12 | 0.972 / 0.919 → **v14** |
| F | v28 / v26 | 1.000 / 0.933 → **v28** |
| B | PCoA_V10 / PCA_V8 | 0.950 / 0.333 → **V10** |
| A | V6 vs V5 | 文本相同（内容一致，仅版式版本号）→ 用 **V6** |
| E | V9 vs V8 | 文本相同 → 用 **V9** |
| G | V7 | 1.000 |

## 两处“改过一处”的记录

- C：V29 用 `FIG4_C_SHARED` 指向 `ts3_CC_vs_ICI_genus_shared_newCC_published.csv`，出图前由 `tools/Fig4_build_ICI_suffixC.R` 用 261013 带 GSTD 后缀的属对矩阵、按 S5 的 973 对重跑 ICI 侧 meta 生成（971 对）。
- D：v14 与 v12 的差别只在 FDR 的显示格式（两名小数 → 三名），数据同为 `EXCLUDE_PRJ=PRJNA505228` 的 12 个队列单元；脚本 `Fig4_render_D_forest.R` 由 `Fig4_render_D_forest_base.R` 复制后仅改 `sprintf(", FDR = %.3f", adjp)` 一行。

## 拼版

- V28 生成：`tools/Fig4_assemble_main.py --base Fig4_assembly_A4_V27.pdf --out Fig4_assembly_A4_V28.pdf --panel A:Fig4_A_cohorts_V6.pdf:28.35,28.35,296.92,269.72 --panel B:Fig4_B_PCoA_V10.pdf:... --panel C:... --panel D:Fig4_D_forest_v12.pdf:... --panel E:... --panel F:... --panel G:...`
- V29：同脚本，仅 `--panel C:Fig4_C_consistency_published.pdf:28.35,281.06,176.31,560.84`
- V30：同脚本，仅 `--panel D:Fig4_D_forest_v14_FDR050.pdf:176.31,281.06,402.78,560.83`
