rm(list=ls())
setwd("/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/meta/case_control/")

load("./data/261013/all_acc_phylum.RData")
load("./data/meta_with_acc20261013.RData")

colnames(all_acc_phylum)[1] <- "RunID"

###===============Meta Analysis======================
###==========门水平==========
length(unique(all_acc_phylum$RunID))
final_acc_merged <- merge(all_acc_phylum,valid_samples[,c("RunID","ProjectID","Disease", "Age", "Gender", "BMI", "Country")],by="RunID")
length(unique(final_acc_merged$RunID))

final_acc_merged$ProjectID <- as.character(final_acc_merged$ProjectID)
final_acc_merged$ProjectID <- ifelse(final_acc_merged$ProjectID%in%c("PRJNA531273","PRJNA397112"),"PRJNA531273+PRJNA397112",final_acc_merged$ProjectID)
final_acc_merged$ProjectID <- as.factor(final_acc_merged$ProjectID)
table(final_acc_merged$ProjectID)

dis_map <- final_acc_merged %>%
  dplyr::select(ProjectID, Disease) %>%
  dplyr::distinct() %>%
  dplyr::group_by(ProjectID) %>%
  dplyr::summarise(Disease = paste(sort(unique(Disease)), collapse = "_"), .groups = "drop")

## 算一下case/ctrl比例
final_acc_merged$Dis_group <- dis_map$Disease[match(final_acc_merged$ProjectID,dis_map$ProjectID)]
tmp <- final_acc_merged %>% distinct(RunID,ProjectID,Disease,Dis_group)
table(tmp$Dis_group,tmp$Disease)


# # 计算相对丰度 (proportion) 并进行零值补全 
# # 统计每个样本的总 HGT 事件数
# sample_totals <- final_acc_merged %>%
#   group_by(RunID) %>%
#   dplyr::summarise(total_hgt = sum(number), .groups = 'drop')

# 提取所有样本和所有 Pair 组合
all_samples <- unique(final_acc_merged$RunID)
all_pairs <- unique(final_acc_merged$tax_pair) # V1=93 V2=160 V3=75 V4=122 V5=134

# # 构建完整矩阵，补全未检测到的 HGT 为 0，然后计算 proportion
# all_results_clean <- final_acc_merged %>%
#   dplyr::select(RunID, tax_pair, number) %>%
#   complete(RunID = all_samples, tax_pair = all_pairs, fill = list(number = 0)) %>%
#   left_join(sample_totals, by = "RunID") %>%
#   dplyr::mutate(
#     total_hgt = ifelse(is.na(total_hgt), 0, total_hgt),
#     proportion = ifelse(total_hgt > 0, number / total_hgt, 0)
#   )

all_results_clean <- final_acc_merged %>%
  dplyr::select(RunID, tax_pair, freq_by_reads) %>%
  tidyr::complete(RunID = all_samples, tax_pair = all_pairs, fill = list(freq_by_reads = 0)) %>%
  dplyr::rename(proportion = freq_by_reads)


meta_info <- valid_samples %>% select(ProjectID, RunID, Disease, Age, Gender, BMI, Country)
str(meta_info)
meta_info$ProjectID <- as.character(meta_info$ProjectID)
meta_info$ProjectID <- ifelse(meta_info$ProjectID%in%c("PRJNA531273","PRJNA397112"),"PRJNA531273+PRJNA397112",meta_info$ProjectID)
meta_info$ProjectID <- as.factor(meta_info$ProjectID)
table(meta_info$ProjectID)

all_results_clean <- merge(all_results_clean,meta_info,by="RunID")


# 定义分组并计算均值和标准差 (SD)
all_results_clean <- all_results_clean %>%
  mutate(Group2 = ifelse(Disease =='Control', "CTRL", "CASE"))

table(all_results_clean$ProjectID,all_results_clean$Group2)


cohort_summary_smd <- all_results_clean %>%
  dplyr::group_by(tax_pair, ProjectID, Group2) %>%
  dplyr::summarise(
    n_studies      = n(),                                  # 样本量
    mean_prop      = mean(proportion, na.rm = TRUE),       # 均值
    sd_prop        = sd(proportion, na.rm = TRUE),         # SD
    .groups        = 'drop'
  )

# 拆分列表并长宽转换
cohort_summary_smd_list <- split(cohort_summary_smd, cohort_summary_smd$tax_pair)
cohort_summary_smd_list <- lapply(cohort_summary_smd_list, function(x){
  x %>% pivot_wider(names_from = Group2, values_from = c(n_studies, mean_prop, sd_prop))
})

####=========门水平批量meta和出图========
library(meta)
library(grid)
out_dir1 <- "./MetaRes/20261019/CaseControl_ForestPlots_Phylum_All"
out_dir2 <- "./MetaRes/20261019/CaseControl_ForestPlots_Phylum_Subgroup"

if (!dir.exists(out_dir1)) dir.create(out_dir1)
if (!dir.exists(out_dir2)) dir.create(out_dir2)

out_list <- list()
smd_list <- cohort_summary_smd_list
pairs <- names(smd_list)

pair <- "Proteobacteria&Proteobacteria"

for (pair in pairs) {
  
  df <- smd_list[[pair]]
  
  # 踢掉无数据的异常队列
  df <- df %>%
    filter(!is.na(n_studies_CASE) & !is.na(n_studies_CTRL) & n_studies_CASE > 0 & n_studies_CTRL > 0)
  
  if (nrow(df) < 2) next
  
  df <- df %>%
    left_join(dis_map, by = "ProjectID") %>%
    arrange(Disease, ProjectID)
  
  df$ProjectID <- factor(df$ProjectID, levels = df$ProjectID)
  
  # 执行 Meta 分析
  fit <- tryCatch({
    metacont(
      n.e = n_studies_CASE, mean.e = mean_prop_CASE, sd.e = sd_prop_CASE,
      n.c = n_studies_CTRL, mean.c = mean_prop_CTRL, sd.c = sd_prop_CTRL,
      data = df, sm = "SMD", method.smd = "Hedges",
      common = FALSE, random = TRUE,
      method.tau = "REML", method.random.ci = "HK",
      studlab = ProjectID, subgroup = Disease, title = pair
    )
  }, error = function(e1) {
    tryCatch({
      metacont(
        n.e = n_studies_CASE, mean.e = mean_prop_CASE, sd.e = sd_prop_CASE,
        n.c = n_studies_CTRL, mean.c = mean_prop_CTRL, sd.c = sd_prop_CTRL,
        data = df, sm = "SMD", method.smd = "Hedges",
        common = FALSE, random = TRUE,
        method.tau = "DL", method.random.ci = "HK", 
        studlab = ProjectID, subgroup = Disease, title = pair
      )
    }, error = function(e2) {
      return(NULL) 
    })
  })
  
  if (is.null(fit)) next
  
  # Leave-one-out 寻找最高异质性队列 
  loo <- tryCatch(metainf(fit), error = function(e) NULL)
  
  if (is.null(loo)) {
    het_cohort <- NA_character_
    i2_drop <- NA_real_
  } else {
    idx <- which.min(loo$I2)
    het_cohort <- loo$studlab[idx]
    i2_drop <- loo$I2[idx]
  }
  
  # 保存核心统计量
  out_list[[pair]] <- tibble(
    tax_pair = pair,
    k = fit$k,
    SMD = fit$TE.random,
    CI_lower = fit$lower.random,
    CI_upper = fit$upper.random,
    P_val = fit$pval.random,
    I2 = fit$I2,
    P_het = fit$pval.Q,
    Het_Cohort = het_cohort,
    I2_without = i2_drop
  )
  
  # 整体队列森林图 (按疾病排序，但不显示亚组菱形)
  # ==========================================
  pdf_file1 <- file.path(out_dir1, paste0(pair, ".pdf"))
  pdf(file = pdf_file1, width = 12, height = 5 + (nrow(df) * 0.4))
  
  forest(fit, subgroup = FALSE)
  grid.text(pair, x = 0.5, y = 0.82, gp = gpar(fontsize = 15, fontface = "bold"))
  
  dev.off()
  
  # 疾病分组森林图 (显示各疾病亚组的菱形和异质性检验)
  # ==========================================
  pdf_file2 <- file.path(out_dir2, paste0(pair, ".pdf"))
  pdf(file = pdf_file2, width = 12, height = 5 + (nrow(df) * 0.4))
  
  # 默认 subgroup = TRUE，加上 test.subgroup = TRUE 显示亚组间差异 P 值
  forest(fit, subgroup = TRUE, test.subgroup = TRUE)
  grid.text(pair, x = 0.5, y = 0.82, gp = gpar(fontsize = 15, fontface = "bold"))
  
  dev.off()
}

# 导出总体结果表
res_df <- bind_rows(out_list) %>% arrange(P_val)
res_df$adjP <- p.adjust(res_df$P_val,method = "BH")

save(res_df, file = "./MetaRes/20261019/phylum_MetaRes.RData")

## 记得存P-P的fit
save(fit,file = "./MetaRes/20261019/PP_MetaFit.RData")

###==========属水平Meta Analysis==========
# all_acc_genus <- readRDS("./data/all_acc_GenusV4.rds")
# colnames(all_acc_genus)[3] <- "RunID"
load("./data/261013/all_acc_genus_full.RData")
all_acc_genus <- all_acc_genus_full
colnames(all_acc_genus)[1] <- "RunID"
final_acc_merged <- merge(all_acc_genus,valid_samples[,c("RunID", "ProjectID","Disease", "Age", "Gender", "BMI", "Country")],by="RunID")

total_n_samples <- length(unique(valid_samples$RunID))

# 统计每个 Genus Pair 的样本检出率与队列覆盖度
pair_stats <- final_acc_merged %>%
  dplyr::group_by(tax_pair) %>%
  dplyr::summarise(
    n_samples_detected = n_distinct(RunID),          # 在多少个样本中被检出
    n_cohorts_detected = n_distinct(ProjectID),      # 在多少个队列中被检出
    .groups = "drop"
  ) %>%
  mutate(prevalence = n_samples_detected / total_n_samples)

# 条件A：全局检出率 > 10% 
# 条件B：至少在 3 个以上的队列中出现过
threshold_prev <- 0.05
threshold_cohort <- 3

pairs_keep <- pair_stats %>%
  filter(prevalence >= threshold_prev & n_cohorts_detected >= threshold_cohort) %>%
  pull(tax_pair)

filtered_acc <- final_acc_merged %>% filter(tax_pair %in% pairs_keep)

# # 统计每个样本的总 HGT 事件数
# sample_totals <- final_acc_merged %>%
#   group_by(RunID) %>%
#   summarise(total_hgt = sum(number), .groups = 'drop')

all_samples <- unique(valid_samples$RunID)

# all_results_clean <- filtered_acc %>%
#   select(RunID, tax_pair, number) %>%
#   complete(RunID = all_samples, tax_pair = pairs_keep, fill = list(number = 0)) %>%
#   left_join(sample_totals, by = "RunID") %>%
#   mutate(
#     total_hgt = ifelse(is.na(total_hgt), 0, total_hgt),
#     proportion = ifelse(total_hgt > 0, number / total_hgt, 0)
#   )

all_results_clean <- filtered_acc %>%
  dplyr::select(RunID, tax_pair, freq_by_reads) %>%
  tidyr::complete(RunID = all_samples, tax_pair = pairs_keep, fill = list(freq_by_reads = 0)) %>% # 保留过了0.1检出率的pair
  dplyr::rename(proportion = freq_by_reads)

meta_info <- valid_samples %>% select(ProjectID, RunID, Disease, Age, Gender, BMI, Country)
str(meta_info)
meta_info$ProjectID <- as.character(meta_info$ProjectID)
meta_info$ProjectID <- ifelse(meta_info$ProjectID%in%c("PRJNA531273","PRJNA397112"),"PRJNA531273+PRJNA397112",meta_info$ProjectID)
meta_info$ProjectID <- as.factor(meta_info$ProjectID)
table(meta_info$ProjectID)

all_results_clean <- all_results_clean %>% 
  left_join(meta_info, by = "RunID") %>%
  mutate(Group2 = ifelse(Disease == 'Control', "CTRL", "CASE"))

# 定义分组并计算均值和标准差 (SD)
table(all_results_clean$ProjectID,all_results_clean$Group2)

cohort_summary_smd <- all_results_clean %>%
  dplyr::group_by(tax_pair, ProjectID, Group2) %>%
  dplyr::summarise(
    n_studies      = n(),                                  # 样本量
    mean_prop      = mean(proportion, na.rm = TRUE),       # 均值
    sd_prop        = sd(proportion, na.rm = TRUE),         # SD
    .groups        = 'drop'
  )

cohort_summary_smd_list <- split(cohort_summary_smd, cohort_summary_smd$tax_pair)
cohort_summary_smd_list <- lapply(cohort_summary_smd_list, function(x){
  x %>% pivot_wider(names_from = Group2, values_from = c(n_studies, mean_prop, sd_prop))
})


####=========属水平批量meta ======== 
library(meta)
library(grid)

out_list <- list()
smd_list <- cohort_summary_smd_list
pairs <- names(smd_list)

for (i in 1:length(pairs)) {
  
  pair <- pairs[i]
  df <- smd_list[[pair]]
  
  # 数据清洗 (剔除引发除以 0 的队列)
  df <- df %>%
    filter(
      !is.na(n_studies_CASE) & !is.na(n_studies_CTRL) & 
        n_studies_CASE >= 2 & n_studies_CTRL >= 2 &           # 必须 >=2 才能算 SD，否则 SD 是 NA
        !is.na(sd_prop_CASE) & !is.na(sd_prop_CTRL) & 
        (sd_prop_CASE > 0 | sd_prop_CTRL > 0)                 # 两组的 SD 不能同时为 0
    )
  
  if (nrow(df) < 2) next # 清洗后队列数不足 2 则跳过
  
  df <- df %>%
    left_join(dis_map, by = "ProjectID") %>%
    arrange(Disease, ProjectID)
  
  df$ProjectID <- factor(df$ProjectID, levels = df$ProjectID)
  
  fit <- tryCatch({
    metacont(
      n.e = n_studies_CASE, mean.e = mean_prop_CASE, sd.e = sd_prop_CASE,
      n.c = n_studies_CTRL, mean.c = mean_prop_CTRL, sd.c = sd_prop_CTRL,
      data = df, sm = "SMD", method.smd = "Hedges",
      common = FALSE, random = TRUE,
      method.tau = "REML", method.random.ci = "HK",
      studlab = ProjectID, subgroup = Disease, title = pair
    )
  }, error = function(e1) {
    tryCatch({
      metacont(
        n.e = n_studies_CASE, mean.e = mean_prop_CASE, sd.e = sd_prop_CASE,
        n.c = n_studies_CTRL, mean.c = mean_prop_CTRL, sd.c = sd_prop_CTRL,
        data = df, sm = "SMD", method.smd = "Hedges",
        common = FALSE, random = TRUE,
        method.tau = "DL", method.random.ci = "HK", # 改用 DL 算法
        studlab = ProjectID, subgroup = Disease, title = pair
      )
    }, error = function(e2) {
      return(NULL) 
    })
  })
  
  if (is.null(fit)) next 
  
  # Leave-one-out 也需加套容错 (剔除某个后可能导致剩余数据不收敛)
  loo <- tryCatch(metainf(fit), error = function(e) NULL)
  
  if (is.null(loo)) {
    het_cohort <- NA_character_
    i2_drop <- NA_real_
  } else {
    idx <- which.min(loo$I2)
    het_cohort <- loo$studlab[idx]
    i2_drop <- loo$I2[idx]
  }
  
  # 保存核心统计量
  out_list[[pair]] <- tibble(
    tax_pair = pair,
    k = fit$k,
    SMD = fit$TE.random,
    CI_lower = fit$lower.random,
    CI_upper = fit$upper.random,
    P_val = fit$pval.random,
    I2 = fit$I2,
    P_het = fit$pval.Q, # pvalue of heterogeneity
    Het_Cohort = het_cohort, # highest heterogeneity cohort
    I2_without = i2_drop,
    Method = fit$method.tau  
  )
}

res_df <- bind_rows(out_list) %>% arrange(P_val)
res_df$adjP <- p.adjust(res_df$P_val,method = "BH")

save(res_df, file = "./MetaRes/20261019/genus_005MetaRes.RData")







