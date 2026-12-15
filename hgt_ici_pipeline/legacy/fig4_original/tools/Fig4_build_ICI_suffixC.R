#!/usr/bin/env Rscript
# =============================================================================
# tools/Fig4_build_ICI_suffixC.R —— 路线 B：ICI 侧用「带 GTDB 后缀」的属对重跑 meta
#
#   与路线 A（tools/build_CC_newC.R，把 CC 侧去后缀去凑 ICI）相反：
#   本脚本让 ICI 侧回到 GTDB 原生命名，与 Table S5 的 973 对精确对齐，
#   不需要剥后缀、不产生「多属并一属」的冲突。
#
#   输入 ① S5：TableS5_Case_genus_meta（973 对，A&B，带 _A/_B 后缀）
#   输入 ② ICI 属对计数矩阵：data/261013/2_Genus_freq_raw.csv（667 样本 × 24,347 对，保留后缀）
#   输入 ③ 样本元数据：data/meta_with_acc_therapy.RData（valid_samples）
#
#   统计口径与 03therapy_meta_Vqi_ggplot.R 完全一致：
#     proportion = 该属对计数 / 该样本全部属对计数
#     队列单元 = ProjectID × Disease；每单元每组 n≥2 才纳入
#     metacont(sm="SMD", method.smd="Hedges", common=FALSE, random=TRUE,
#              method.tau=REML→DL 降级, method.random.ci="HK")
#     方向约定 n.e = R、n.c = NR（与 C 面板 ICI_SMD>0 ⇒ R 更高 一致）
#
#   输出：timeseries3/data/ts3_CC_vs_ICI_genus_shared_newCC_published.csv
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(readxl); library(meta)
})

WD   <- Sys.getenv("HGT_ROOT", ".")
TH   <- file.path(WD, "code/hgt/therapy")
XLSX <- Sys.getenv("HGT_SUPPLEMENTARY_XLSX",
                   file.path(WD, "文章投稿/hgt投稿/SupplementaryTables_v261126.xlsx"))
MAT  <- file.path(TH, "data/261013/2_Genus_freq_raw.csv")
META <- file.path(TH, "data/meta_with_acc_therapy.RData")
OUT  <- file.path(TH, "timeseries3/data")

## ---- 1. S5：新版 CC 属对 ----
## 矩阵与 S5 同用 "A&B" 命名（GTDB 后缀保留），因此直接沿用，不做分隔符转换
cc <- read_excel(XLSX, sheet = "TableS5_Case_genus_meta") %>%
  transmute(key = tax_pair,                       # "Blautia_A&TF01-11"
            tax_pair = gsub("&", "_to_", tax_pair),  # 仅用于出表显示
            CC_SMD = SMD, CC_P = P_val, CC_adjP = FDR)

## ---- 2. 矩阵表头，取出需要保留的列 ----
hdr <- names(read_csv(MAT, n_max = 0, show_col_types = FALSE))
need <- intersect(cc$key, hdr)
cat(sprintf("S5 %d 对 | 矩阵 %d 对 | 精确同名命中 %d 对（%.1f%%）\n",
            nrow(cc), length(hdr) - 1, length(need), 100 * length(need) / nrow(cc)))

## ---- 3. 读入矩阵（全列，用于计算每样本总数），再裁剪 ----
cat("读取属对矩阵 ...\n")
mat <- read_csv(MAT, show_col_types = FALSE,
                col_types = cols(TargetID = col_character(), .default = col_double()))
tot <- rowSums(as.matrix(mat[, -1]))
mat <- mat[, c("TargetID", need)]
cat(sprintf("  矩阵 %d 样本 × %d 属对；每样本总计数中位数 %.0f\n",
            nrow(mat), ncol(mat) - 1, median(tot)))

## ---- 4. 比例 = 计数 / 该样本全部属对计数 ----
prop <- mat %>% mutate(total = tot, .after = TargetID) %>%
  filter(total > 0) %>%
  mutate(across(-c(TargetID, total), ~ .x / total))

## ---- 5. 元数据与分组 ----
e <- new.env(); load(META, envir = e)
vs <- e$valid_samples %>%
  transmute(TargetID = RunID, ProjectID, Disease, Group2 = ifelse(Response == "R", "R", "NR"))

long <- prop %>%
  select(-total) %>%
  inner_join(vs, by = "TargetID") %>%
  pivot_longer(-c(TargetID, ProjectID, Disease, Group2),
               names_to = "key", values_to = "proportion")
cat(sprintf("  长表 %d 行 | 样本 %d | 队列单元 %d\n",
            nrow(long), n_distinct(long$TargetID),
            n_distinct(paste(long$ProjectID, long$Disease))))

## ---- 6. 队列级汇总 + metacont ----
cohort <- long %>%
  group_by(key, ProjectID, Disease, Group2) %>%
  summarise(n = n(), m = mean(proportion), s = sd(proportion), .groups = "drop") %>%
  pivot_wider(names_from = Group2, values_from = c(n, m, s))

fit_one <- function(df) {
  df <- df %>% filter(!is.na(n_R), !is.na(n_NR), n_R >= 2, n_NR >= 2,
                      !is.na(s_R), !is.na(s_NR), (s_R > 0 | s_NR > 0))
  if (nrow(df) < 2) return(NULL)
  args <- list(n.e = df$n_R, mean.e = df$m_R, sd.e = df$s_R,
               n.c = df$n_NR, mean.c = df$m_NR, sd.c = df$s_NR,
               data = df, sm = "SMD", method.smd = "Hedges",
               common = FALSE, random = TRUE, method.random.ci = "HK",
               studlab = paste(df$ProjectID, df$Disease, sep = "|"),
               subgroup = df$Disease)
  f <- tryCatch(do.call(metacont, c(args, list(method.tau = "REML"))),
                error = function(e) NULL)
  if (is.null(f)) f <- tryCatch(do.call(metacont, c(args, list(method.tau = "DL"))),
                                error = function(e) NULL)
  if (is.null(f)) return(NULL)
  tibble(SMD = as.numeric(f$TE.random), P = as.numeric(f$pval.random),
         lo = as.numeric(f$lower.random), hi = as.numeric(f$upper.random),
         k = f$k, I2 = as.numeric(f$I2))
}

cat("逐属对 metacont（约 ", nrow(cc), " 对）...\n", sep = "")
splits <- split(cohort, cohort$key)
res <- lapply(seq_along(splits), function(i) {
  if (i %% 200 == 0) cat(sprintf("  %d / %d\n", i, length(splits)))
  out <- fit_one(splits[[i]])
  if (is.null(out)) return(NULL)
  bind_cols(tibble(key = names(splits)[i]), out)
}) %>% bind_rows()

## ---- 7. 合并两侧结果 ----
shared <- cc %>%
  inner_join(res %>% rename(ICI_SMD = SMD, ICI_P = P, ICI_lo = lo, ICI_hi = hi,
                            ICI_k = k, ICI_I2 = I2),
             by = "key") %>%
  mutate(CC_dir  = ifelse(CC_SMD > 0, "CASE", "CTRL"),
         ICI_dir = ifelse(ICI_SMD > 0, "R", "NR"),
         consistent = (CC_dir == "CASE" & ICI_dir == "NR") |
                      (CC_dir == "CTRL" & ICI_dir == "R"))

write.csv(shared, file.path(OUT, "ts3_CC_vs_ICI_genus_shared_newCC_published.csv"), row.names = FALSE)
cat(sprintf("\n写出已发表 C 面板共享表：%d 行 → %s\n", nrow(shared),
            file.path(OUT, "ts3_CC_vs_ICI_genus_shared_newCC_published.csv")))

## ---- 8. 2×2 与卡方 ----
s <- shared %>% filter(CC_P < 0.05, is.finite(CC_SMD), is.finite(ICI_SMD))
tb <- table(factor(ifelse(s$CC_SMD > 0, "case", "control"), levels = c("case", "control")),
            factor(ifelse(s$ICI_SMD < 0, "NR", "R"), levels = c("NR", "R")))
a <- tb["case", "NR"]; b <- tb["case", "R"]; c2 <- tb["control", "NR"]; d <- tb["control", "R"]
chi <- suppressWarnings(chisq.test(matrix(c(a, b, c2, d), nrow = 2, byrow = TRUE), correct = TRUE))
fish <- fisher.test(matrix(c(a, b, c2, d), nrow = 2, byrow = TRUE))
cat(sprintf("2×2：n=%d（case %d / ctrl %d）| case NR %.1f%% | ctrl NR %.1f%%\n",
            sum(tb), a + b, c2 + d, 100 * a / (a + b), 100 * c2 / (c2 + d)))
cat(sprintf("      chi2(Yates) P = %.2e | Fisher P = %.2e | OR = %.2f\n",
            chi$p.value, fish$p.value, unname(fish$estimate)))
cat(sprintf("ICI 侧：%d 对可算 meta（占 S5 的 %.1f%%），k 中位 %d\n",
            nrow(shared), 100 * nrow(shared) / nrow(cc), median(shared$ICI_k)))
