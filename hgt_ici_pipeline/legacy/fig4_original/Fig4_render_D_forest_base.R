## ============================================================================
##  03therapy_meta_Vqi_ggplot.R
##  与 03therapy_meta_Vqi.R **完全相同的 Meta 分析**，但把森林图从
##  meta::forest() 改成 ggplot2 风格（点大小=权重、颜色=疾病、红色竖线=合并效应）
##
##  ⚠ 本文件是**新建**的，不改动 03therapy_meta_Vqi.R
##  ⚠ 统计部分（metacont 参数、防线 1/2/3、REML→DL 降级）与原脚本逐字保持一致，
##     只替换出图部分
##
##  运行：LC_ALL=en_US.UTF-8 Rscript 03therapy_meta_Vqi_ggplot.R
##  输出：V2_ggplot/ForestPlots_Phylum/{pair}.pdf|png
##        V2_ggplot/ForestPlots_Genus/{pair}.pdf|png
##        V2_ggplot/phylum_MetaRes_therapy.RData（与原脚本同结构的统计表）
## ============================================================================
rm(list = ls())

## Therapy directory is supplied via THERAPY_DIR (no machine-specific default).
BASE <- Sys.getenv("THERAPY_DIR", ".")
if (!file.exists(file.path(BASE, "data", "meta_with_acc_therapy.RData"))) {
  stop("Set THERAPY_DIR to the therapy directory containing data/meta_with_acc_therapy.RData",
       call. = FALSE)
}
setwd(BASE)

suppressPackageStartupMessages({
  library(tidyverse); library(meta); library(ggplot2); library(scales)
})

load("./data/splitreads_threshold_therapy.RData")   # final_acc_meta
load("./data/meta_with_acc_therapy.RData")          # valid_samples

## ---------------------------------------------------------------------------
## 方向开关（必须在使用前定义）
##   原脚本：Experimental = R，Control = NR → SMD = (R − NR)/SD
##   TRUE  ：Experimental = NR，Control = R  → SMD = (NR − R)/SD
##           即原 SMD 的**相反数**；|SMD|、CI 宽度、P 值全部不变
## ---------------------------------------------------------------------------
SWAP_CASE_CONTROL <- TRUE

DIR_CAPTION <- if (SWAP_CASE_CONTROL) {
  "Case = NR (experimental), Control = R. SMD > 0 = enriched in Case (NR); SMD < 0 = enriched in Control (R)"
} else {
  "Case = R (experimental), Control = NR. SMD > 0 = enriched in Case (R); SMD < 0 = enriched in Control (NR)"
}

## ---- 可选开关（环境变量；默认空 = 与原来完全一致）----
## EXCLUDE_PRJ : 逗号分隔的队列 ID，从分析中剔除（如 "PRJNA505228"）
## PAIR_ONLY   : 只算/只画指定 pair（如 "Proteobacteria_to_Proteobacteria"），大幅提速
## OUT_SUFFIX  : 输出目录后缀，避免覆盖原结果
EXCLUDE_PRJ <- Filter(nzchar, strsplit(Sys.getenv("EXCLUDE_PRJ", ""), ",")[[1]])
PAIR_ONLY   <- Sys.getenv("PAIR_ONLY", "")
OUT_SUFFIX  <- Sys.getenv("OUT_SUFFIX", "")
## 参考老师示例图的排版：y 轴只写 ProjectID、按癌种分组排序
LABEL_MODE       <- Sys.getenv("LABEL_PLAIN", "0")   # "0"/"1"/"dup"
LABEL_PLAIN      <- LABEL_MODE == "1"
SORT_BY_DISEASE  <- Sys.getenv("SORT_BY_DISEASE", "0") == "1"
if (length(EXCLUDE_PRJ)) cat("[排除队列]", paste(EXCLUDE_PRJ, collapse = ", "), "\n")
if (nzchar(PAIR_ONLY))   cat("[只算 pair]", PAIR_ONLY, "\n")

## 输出目录：按方向分开放，避免两版混在一起
OUT <- file.path(BASE, paste0(if (SWAP_CASE_CONTROL) "V2_ggplot_CaseNR" else "V2_ggplot_CaseR",
                              OUT_SUFFIX))
dir.create(file.path(OUT, "ForestPlots_Phylum"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "ForestPlots_Genus"),  recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 1. 构建 clean 数据（与 03therapy_meta_Vqi.R 第 26–54 行逻辑一致）
## ---------------------------------------------------------------------------
build_clean <- function(acc_rds, meta_info) {
  acc <- readRDS(acc_rds)
  colnames(acc)[3] <- "RunID"
  acc$number <- as.numeric(acc$number)

  merged <- merge(acc, meta_info[, c("RunID", "Disease", "Age", "Gender", "BMI", "Country")],
                  by = "RunID")
  totals <- merged %>% group_by(RunID) %>% summarise(total_hgt = sum(number), .groups = "drop")

  merged %>%
    select(RunID, tax_pair, number) %>%
    complete(RunID = unique(merged$RunID), tax_pair = unique(merged$tax_pair),
             fill = list(number = 0)) %>%
    left_join(totals, by = "RunID") %>%
    mutate(total_hgt = ifelse(is.na(total_hgt), 0, total_hgt),
           proportion = ifelse(total_hgt > 0, number / total_hgt, 0)) %>%
    left_join(meta_info %>% select(ProjectID, RunID, Disease, Response,
                                   Age, Gender, BMI, Country), by = "RunID") %>%
    mutate(Group2 = ifelse(is.na(Response), NA_character_,
                           ifelse(Response == "R", "R", "NR"))) %>%
    filter(!is.na(Group2))
}

cohort_summary <- function(clean) {
  clean %>%
    group_by(tax_pair, ProjectID, Disease, Group2) %>%
    summarise(n_studies = n(), mean_prop = mean(proportion, na.rm = TRUE),
              sd_prop = sd(proportion, na.rm = TRUE), .groups = "drop") %>%
    split(.$tax_pair) %>%
    lapply(function(x) x %>% pivot_wider(names_from = Group2,
                                         values_from = c(n_studies, mean_prop, sd_prop)))
}

## ---------------------------------------------------------------------------
## 2. 单个 pair 的 Meta 分析（统计参数与原脚本一致，仅按 SWAP_CASE_CONTROL 交换）
## ---------------------------------------------------------------------------
## 生成 y 轴标签（在 mutate 外算，避免 ave() 在 mutate 里被当成组内序号）
.make_label <- function(pid, dis) {
  pid <- as.character(pid); dis <- as.character(dis)
  ## LABEL_PLAIN = "dup"：仅当同一 ProjectID 出现多次时补癌种，其余保持纯 accession
  if (identical(LABEL_MODE, "dup")) {
    n_dup <- ave(seq_along(pid), pid, FUN = length)
    return(ifelse(n_dup > 1, paste0(pid, " (", dis, ")"), pid))
  }
  if (!LABEL_PLAIN) return(paste0(pid, " (", dis, ")"))
  n_dup <- ave(seq_along(pid), pid, FUN = length)
  i_dup <- ave(seq_along(pid), pid, FUN = seq_along)
  ifelse(n_dup > 1, paste0(pid, letters[i_dup]), pid)
}

run_meta <- function(df) {
  ## 防线 1
  if (!"n_studies_R" %in% colnames(df) || !"n_studies_NR" %in% colnames(df)) return(NULL)
  ## 可选：剔除指定队列（在算 SMD 之前，合并效应与 I² 都会随之改变）
  if (length(EXCLUDE_PRJ)) df <- df %>% filter(!ProjectID %in% EXCLUDE_PRJ)

  ## 防线 2
  df <- df %>%
    filter(!is.na(n_studies_R) & !is.na(n_studies_NR) &
             n_studies_R >= 2 & n_studies_NR >= 2 &
             !is.na(sd_prop_R) & !is.na(sd_prop_NR) &
             (sd_prop_R > 0 | sd_prop_NR > 0)) %>%
    ## 癌种缩写，与面板 A 的 x 轴标签一致（Melanoma → MEL）
    mutate(Disease = {
      .a <- c(Melanoma = "MEL", GC = "GC", GYN = "GYN", NEN = "NEN",
              NSCLC = "NSCLC", UGB = "UGB", HCC = "HCC")
      .d <- as.character(Disease)
      ifelse(.d %in% names(.a), unname(.a[.d]), .d)
    }) %>%
    mutate(StudyLabel = .make_label(ProjectID, Disease)) %>%
    ## 用 unique() 定水平：LABEL_PLAIN=1 时同一 ProjectID 会带 a/b/c 后缀，仍须唯一
    mutate(StudyLabel = factor(StudyLabel,
                               levels = unique(StudyLabel[order(Disease, ProjectID)])))

  ## 防线 3
  if (nrow(df) < 2) return(NULL)

  ## 按开关决定谁做实验组
  if (SWAP_CASE_CONTROL) {
    args <- list(n.e = df$n_studies_NR, mean.e = df$mean_prop_NR, sd.e = df$sd_prop_NR,
                 n.c = df$n_studies_R,  mean.c = df$mean_prop_R,  sd.c = df$sd_prop_R)
  } else {
    args <- list(n.e = df$n_studies_R,  mean.e = df$mean_prop_R,  sd.e = df$sd_prop_R,
                 n.c = df$n_studies_NR, mean.c = df$mean_prop_NR, sd.c = df$sd_prop_NR)
  }

  do_fit <- function(tau) {
    do.call(metacont, c(args, list(
      data = df, sm = "SMD", method.smd = "Hedges",
      common = FALSE, random = TRUE,
      method.tau = tau, method.random.ci = "HK",
      studlab = df$StudyLabel, subgroup = df$Disease, title = "pair")))
  }
  tryCatch(do_fit("REML"), error = function(e1) tryCatch(do_fit("DL"), error = function(e2) NULL))
}

## ---------------------------------------------------------------------------
## 3. ggplot 森林图（目标样式）
## ---------------------------------------------------------------------------
## 图例键：三段虚线（默认的虚线图案会在键宽处被截断，末端留下一个小点）
two_dash_key <- function(data, params, size) {
  grid::segmentsGrob(
    x0 = c(0.06, 0.54), x1 = c(0.40, 0.88),
    y0 = 0.5, y1 = 0.5,
    gp = grid::gpar(col = "grey35", lwd = 1.1)
  )
}

PAL <- c("Breast Neoplasms" = "#5DCAA5", "CRC" = "#D85A30", "HCC" = "#7F77DD",
         "NKTCL" = "#D4537E", "Neuroblastoma" = "#97C459", "PDAC" = "#EF9F27",
         "GC" = "#1D9E75", "GYN" = "#378ADD", "NEN" = "#BA7517",
         "NSCLC" = "#A32D2D", "UGB" = "#888780", "Melanoma" = "#185FA5",
         "MEL" = "#185FA5")

forest_gg <- function(fit, pair_title, adjp = NA_real_, show_subgroup_note = TRUE) {
  d <- tibble(
    study  = as.character(fit$studlab),
    SMD    = as.numeric(fit$TE),
    lo     = as.numeric(fit$lower),
    hi     = as.numeric(fit$upper),
    weight = as.numeric(fit$w.random),
    group  = as.character(fit$subgroup)
  ) %>% filter(is.finite(SMD), is.finite(lo), is.finite(hi))

  ## 排序：默认按 SMD 降序；SORT_BY_DISEASE=1 时按癌种分组、组内按 SMD 降序
  if (SORT_BY_DISEASE) {
    d <- d %>% arrange(group, desc(SMD))
  } else {
    d <- d %>% arrange(desc(SMD))
  }
  ## ★ 用独立 .yid 承载每一行：LABEL_PLAIN=1 时 PRJEB49516 会重复出现，
  ##   若直接 factor(study) 它们会被折叠成同一行
  d <- d %>% mutate(.yid = factor(make.unique(as.character(study)),
                                  levels = rev(make.unique(as.character(study)))))

  pooled <- c(est = as.numeric(fit$TE.random),
              lo  = as.numeric(fit$lower.random),
              hi  = as.numeric(fit$upper.random),
              p   = as.numeric(fit$pval.random))

  ## 箭头按 0 两侧各占一半来定位（不再用居中排空格的做法）
  .xr <- range(c(d$lo, d$hi, 0), na.rm = TRUE)
  .xL <- .xr[1] / 2
  .xR <- .xr[2] / 2

  sub <- sprintf("P = %s%s",
                 format.pval(pooled["p"], digits = 2, eps = 1e-16),
                 if (is.finite(adjp))
                   sprintf(", FDR = %s", format.pval(adjp, digits = 2, eps = 1e-16)) else "")

  ## 颜色：优先用预设调色板，缺失的疾病补灰色
  grps <- unique(d$group)
  cols <- PAL[grps]; cols[is.na(cols)] <- "#B4B2A9"; names(cols) <- grps

  ggplot(d, aes(x = SMD, y = .yid)) +
    ## 红色实线 = 0（无效线）。按用户要求**不再画合并效应线** ——
    ## 合并效应已在副标题里给出（Overall SMD / 95% CI / P）。
    ## 红色实线 = 0（无效线），不进图例
    geom_vline(xintercept = 0, colour = "#C0392B", linewidth = 0.7) +
    ## 灰色虚线 = 合并效应，线本身画在 pooled 处；图例由下方不可见的 hline 提供，
    ## 这样图例键是「横排三段虚线」，比竖线更易读
    geom_vline(xintercept = pooled["est"], colour = "grey35",
               linewidth = 0.4, linetype = "22") +
    geom_hline(aes(yintercept = NA_real_, linetype = "Pooled"),
               colour = "grey35", linewidth = 0.4, key_glyph = two_dash_key) +
    scale_linetype_manual(name = NULL, values = c("Pooled" = "22"),
                          guide = guide_legend(order = 3,
                                               keywidth = unit(14, "pt"),
                                               override.aes = list(linewidth = 0.5))) +
    geom_errorbarh(aes(xmin = lo, xmax = hi, colour = group), height = 0, linewidth = 0.5) +
    geom_point(aes(size = weight, colour = group)) +
    scale_colour_manual(values = cols, name = "Cancer Type",
                        guide = guide_legend(order = 1)) +
    scale_size_continuous(range = c(1.5, 6), name = "Meta Weight",
                          breaks = pretty_breaks(3),
                          guide = guide_legend(order = 2)) +
    scale_x_continuous(name = NULL,
                       expand = expansion(mult = c(0.02, 0.02))) +
    ## 底部不再标注方向箭头（按用户要求整行删除）
    ## SMD 以 0 刻度居中，并靠近箭头行
    annotate("text", x = 0, y = -Inf, vjust = 3.6, hjust = 0.5, size = 9 / .pt,
             colour = "black", label = "SMD") +
    coord_cartesian(clip = "off") +
    labs(title = gsub("_to_", "-", pair_title), subtitle = sub) +
    scale_y_discrete(labels = function(x) sub("\\.[0-9]+$", "", x)) +
    theme_minimal(base_size = 9) +
    theme(plot.margin = margin(4, 2, 34, 2),
          legend.box.margin = margin(0, 0, 0, 0),
          legend.spacing.y = unit(2, "pt"),
          legend.key.height = unit(10, "pt"),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 8.5, hjust = 0.5),
          plot.subtitle = element_text(size = 7, hjust = 0.5, colour = "grey25"),
          axis.title.y = element_blank(),
          axis.text.y = element_text(size = 7, colour = "black"),

          legend.position = "right",
          legend.title = element_text(size = 7),
          legend.text = element_text(size = 7))
}

## 图下方补箭头（用 x 轴标题两行实现）
forest_gg_arrows <- function(p) {
  lab <- if (SWAP_CASE_CONTROL) {
    "Standardized Mean Difference (SMD)\n\u2190Enriched in R                Enriched in NR\u2192"
  } else {
    "Standardized Mean Difference (SMD)\n\u2190Enriched in NR                Enriched in R\u2192"
  }
  p + labs(x = lab)
}

## ---------------------------------------------------------------------------
## 4. 主循环
## ---------------------------------------------------------------------------
run_level <- function(acc_rds, level_name, out_subdir, res_file,
                      plot_adjP = 0.05, plot_top = 20, max_plots = 60) {
  cat(sprintf("\n================ %s ================\n", level_name))
  clean <- build_clean(acc_rds, valid_samples)
  smd_list <- cohort_summary(clean)
  pairs <- names(smd_list)
  if (nzchar(PAIR_ONLY)) pairs <- intersect(pairs, PAIR_ONLY)
  cat("待分析配对数:", length(pairs), "\n")

  ## --- 第一遍：只算统计量，不出图（21425 个属水平 pair 全出图会跑不完）---
  out_list <- list()
  fits <- list()
  for (pair in pairs) {
    fit <- run_meta(smd_list[[pair]])
    if (is.null(fit)) next
    fits[[pair]] <- fit
    out_list[[pair]] <- tibble(
      tax_pair = pair, k = fit$k,
      SMD = fit$TE.random, CI_lower = fit$lower.random, CI_upper = fit$upper.random,
      P_val = fit$pval.random, I2 = fit$I2, P_het = fit$pval.Q)
  }
  res <- bind_rows(out_list) %>% arrange(P_val) %>% mutate(adjP = p.adjust(P_val, method = "BH"))
  save(res, file = file.path(OUT, paste0(sub("\\.RData$", "", res_file), OUT_SUFFIX, ".RData")))
  cat("Meta 完成:", nrow(res), "个 pair\n")

  ## --- 第二遍：只给筛选出的 pair 出图 ---
  sel <- res %>% filter(adjP < plot_adjP | row_number() <= plot_top) %>%
    arrange(P_val) %>% slice_head(n = max_plots)
  cat("出图配对数:", nrow(sel), "（FDR <", plot_adjP, "或 P 值前", plot_top, "，上限", max_plots, "）\n")

  for (i in seq_len(nrow(sel))) {
    pair <- sel$tax_pair[i]
    fit <- fits[[pair]]
    p <- forest_gg(fit, pair, adjp = sel$adjP[i])
    h <- max(3.2, 1.4 + 0.24 * fit$k) * (79.9 / 88)   # 按落位宽度等比缩放
    fn <- gsub("/", "_", pair)
    ## PDF 走 SVG→rsvg-convert，避免 cairo 的字形推进量量化
    svg_f <- file.path(OUT, out_subdir, paste0(fn, ".svg"))
    pdf_f <- file.path(OUT, out_subdir, paste0(fn, ".pdf"))
    svg_ok <- tryCatch({ ggsave(svg_f, p, width = 79.9/25.4, height = h,
                                device = svglite::svglite); TRUE },
                       error = function(e) FALSE)
    conv <- FALSE
    if (svg_ok && nzchar(Sys.which("rsvg-convert")))
      conv <- tryCatch(system2(Sys.which("rsvg-convert"),
                               c("-f", "pdf", "-o", shQuote(pdf_f), shQuote(svg_f)),
                               stdout = FALSE, stderr = FALSE) == 0,
                       error = function(e) FALSE)
    if (!conv)
      ggsave(pdf_f, p, width = 79.9/25.4, height = h, device = cairo_pdf)
    ggsave(file.path(OUT, out_subdir, paste0(fn, ".png")), p,
           width = 79.9/25.4, height = h, dpi = 300)
  }
  ## 与其它面板一致：渲染后统一字距（svglite 的 textLength 会被 rsvg 重分配）
  nrm <- file.path(if (exists(".this_dir")) .this_dir else getwd(),
                   "tools", "Fig4_normalize_spacing.py")
  if (file.exists(nrm) && nzchar(Sys.which("python3"))) {
    pdfs <- list.files(file.path(OUT, out_subdir), pattern = "\\.pdf$", full.names = TRUE)
    if (length(pdfs))
      system2(Sys.which("python3"), c(nrm, shQuote(pdfs)), stdout = FALSE, stderr = FALSE)
  }
  cat("已出图:", nrow(sel), "张\n")
  invisible(res)
}

## 选择要跑哪个层级（"phylum" / "genus"）。属水平有 21425 个配对，
## 全部跑 metacont 会非常慢（实测会被超时杀掉），建议按需分开跑。
RUN_LEVELS <- c("phylum")

if ("phylum" %in% RUN_LEVELS)
  res_phylum <- run_level("./data/all_acc_PhylumV2.rds", "门水平 Phylum",
                          "ForestPlots_Phylum", "phylum_MetaRes_therapy_ggplot.RData")

if ("genus" %in% RUN_LEVELS)
  res_genus <- run_level("./data/all_acc_GenusV2.rds", "属水平 Genus",
                         "ForestPlots_Genus", "genus_MetaRes_therapy_ggplot.RData",
                         plot_adjP = 0.05, plot_top = 20, max_plots = 40)

if (exists("res_phylum")) {
  cat("\n=== 门水平结果（前 10）===\n")
  print(as.data.frame(head(res_phylum, 10)), digits = 4, row.names = FALSE)
}
cat("\n输出目录:", OUT, "\n")
