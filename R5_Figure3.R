rm(list=ls())
setwd("D:/Desktop/HGT/")

library(vegan)
library(ggplot2)
library(RColorBrewer)
library(grid)
library(ggpubr)
library(dplyr)
library(ggrepel)
library(forcats)
source("D:/Desktop/HCC_bigmeta/from_shijie/theme_nature.r")

##==== 门水平原始频率矩阵 ====
load("./data/meta_with_acc20261013.RData")
pca_mat <- read.csv("./data/261025/1_Phylum_freq_raw.csv",row.names = "TargetID", check.names = FALSE)
out_dir <- "./Figure/Figure3/Phylum_raw/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

meta_df <- as.data.frame(valid_samples)
meta_df$TargetID <- as.character(meta_df$TargetID)
stopifnot(!anyDuplicated(meta_df$TargetID), !anyDuplicated(rownames(pca_mat)))
stopifnot(all(rownames(pca_mat) %in% meta_df$TargetID))
meta_df <- meta_df[match(rownames(pca_mat), meta_df$TargetID), , drop = FALSE]

## PRJNA531273、PRJNA397112来自同一研究
meta_df$ProjectID <- as.character(meta_df$ProjectID)
meta_df$ProjectID[meta_df$ProjectID %in% c("PRJNA531273", "PRJNA397112")] <- "PRJNA531273+PRJNA397112"
meta_df$ProjectID <- factor(meta_df$ProjectID)
meta_df$Disease <- as.character(meta_df$Disease)
stopifnot(!anyNA(meta_df$Disease), !anyNA(meta_df$ProjectID))
meta_df$Group <- factor(ifelse(meta_df$Disease == "Control", "CTRL", "CASE"),levels = c("CTRL", "CASE"))

## 分类变量按分类处理；Age、BMI按连续变量处理
for (cov in c("Continent", "Gender")) {
  x <- trimws(as.character(meta_df[[cov]]))
  x[tolower(x) %in% c("", "na", "n/a", "unknown", "missing")] <- NA_character_
  meta_df[[cov]] <- factor(x)
}
for (cov in c("Age", "BMI")) {
  meta_df[[cov]] <- as.numeric(as.character(meta_df[[cov]]))
  meta_df[[cov]][!is.finite(meta_df[[cov]])] <- NA_real_
}

pca_mat <- as.matrix(pca_mat)
storage.mode(pca_mat) <- "double"

pca_mat <- pca_mat[, colSums(pca_mat) > 0, drop = FALSE]

##==== Figure3A：Bray-Curtis PCoA及整体PERMANOVA ====
set.seed(666)
dist_bray <- vegdist(pca_mat, method = "bray")

hgt_adonis_bray <- adonis2(dist_bray ~ Group, data = meta_df, permutations = 999)

hgt_adonis <- hgt_adonis_bray
p_val <- as.numeric(hgt_adonis$`Pr(>F)`[1])
r_squared <- as.numeric(hgt_adonis$R2[1])

pcoa_res <- cmdscale(dist_bray, k = 3, eig = TRUE)
var_exp <- 100 * pcoa_res$eig[1:3] / sum(pcoa_res$eig[pcoa_res$eig > 0])
write.csv(data.frame(Axis = seq_along(pcoa_res$eig), Eigenvalue = pcoa_res$eig),
          file.path(out_dir, "PCoA_eigenvalues.csv"), row.names = FALSE)

plot_df <- as.data.frame(pcoa_res$points)
names(plot_df) <- c("PC1", "PC2", "PC3")
plot_df$TargetID <- rownames(plot_df)
plot_df <- cbind(plot_df, meta_df[match(plot_df$TargetID, meta_df$TargetID),
                                  setdiff(names(meta_df), "TargetID"), drop = FALSE])

col1 <- c("CTRL" = "#2482BC", "CASE" = "#e73133")
p <- ggplot(plot_df, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2, alpha = 0.7) +
  stat_ellipse(type = "norm", level = 0.95, linetype = 2, linewidth = 1) +
  labs(x = paste0("PCo1 (", round(var_exp[1], 2), "%)"),
       y = paste0("PCo2 (", round(var_exp[2], 2), "%)"), color = "Group") +
  scale_color_manual(values = col1) + theme_classic() +
  theme(legend.position = "top") +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.2,
           label = paste0("PERMANOVA\nP = ", signif(p_val, 3),
                          "\nR² = ", signif(r_squared, 3)))
print(p)

write.csv(plot_df, file.path(out_dir, "PCoA_coordinates.csv"), row.names = FALSE)
write.csv(as.data.frame(hgt_adonis), file.path(out_dir, "Overall_PERMANOVA.csv"))



##==== 前三个PCoA轴的Case/Control差异 ====
pc_stats <- data.frame(
  PC = paste0("PC", 1:3),
  Pval = sapply(paste0("PC", 1:3), function(pc) {
    wilcox.test(plot_df[[pc]] ~ plot_df$Group,
                exact=FALSE)$p.value}))
# pc_stats$adjP <- p.adjust(pc_stats$Pval, method="BH")
pc_stats

##==== 主图：保留已有内容，增加完整外围边框 ====
p_main <- p +
  theme(
    panel.border=element_rect(color="black", fill=NA, linewidth=0.7),
    panel.background=element_rect(fill="white", color=NA),
    panel.grid=element_blank(),
    axis.line=element_blank(),
    legend.position="none",
    plot.margin=margin(5, 5, 5, 5)
  )

##==== 读取现有PCoA图的坐标范围，便于两侧箱线图对齐 ====
p_range <- ggplot_build(p)
x_range <- p_range$layout$panel_params[[1]]$x.range
y_range <- p_range$layout$panel_params[[1]]$y.range
##==== 上方PCo1箱线图 ====
p_box1 <- ggplot(plot_df, aes(Group, PC1, fill=Group)) +
  geom_boxplot(width=0.5, outlier.shape=NA, alpha=0.8) +
  scale_fill_manual(values=col1) +
  scale_color_manual(values=col1) +
  stat_compare_means(
    method="wilcox.test",
    method.args=list(exact=FALSE),
    comparisons=list(c("CTRL", "CASE")),
    label="p.format",
    label.y=x_range[2] - diff(x_range) * 0.03,
    tip.length=0.02, size=4
  ) +
  coord_flip(ylim=x_range, expand=FALSE, clip="off") +
  labs(x=NULL, y=NULL) +
  theme_classic(base_size=12) +
  theme(
    legend.position="none",
    axis.text.x=element_blank(),
    axis.ticks.x=element_blank(),
    axis.line.x=element_blank(),
    plot.margin=margin(5, 15, 5, 5)
  )
p_top <- p_box1 +
  theme(
    panel.border=element_rect(color="black", fill=NA, linewidth=0.7),
    panel.background=element_rect(fill="white", color=NA),
    panel.grid=element_blank(),
    axis.line=element_blank(),
    axis.text.x=element_blank(),
    axis.ticks.x=element_blank(),
    axis.text.y=element_text(color="black", size=11),
    axis.ticks.y=element_blank(),
    plot.margin=margin(5, 5, 5, 5)
  )

##==== 右侧PCo2箱线图 ====
p_box2 <- ggplot(plot_df, aes(Group, PC2, fill=Group)) +
  geom_boxplot(width=0.5, outlier.shape=NA, alpha=0.8) +
  scale_fill_manual(values=col1) +
  scale_color_manual(values=col1) +
  stat_compare_means(
    method="wilcox.test",
    method.args=list(exact=FALSE),
    comparisons=list(c("CTRL", "CASE")),
    label="p.format",
    label.y=y_range[2] - diff(y_range) * 0.03,
    tip.length=0.02, size=4
  ) +
  coord_cartesian(ylim=y_range, expand=FALSE, clip="off") +
  labs(x=NULL, y=NULL) +
  theme_classic(base_size=12) +
  theme(
    legend.position="none",
    axis.text.y=element_blank(),
    axis.ticks.y=element_blank(),
    axis.line.y=element_blank(),
    plot.margin=margin(15, 10, 5, 5)
  )
p_right <- p_box2 +
  theme(
    panel.border=element_rect(color="black", fill=NA, linewidth=0.7),
    panel.background=element_rect(fill="white", color=NA),
    panel.grid=element_blank(),
    axis.line=element_blank(),
    axis.text.y=element_blank(),
    axis.ticks.y=element_blank(),
    axis.text.x=element_text(
      color="black", size=11, angle=90, hjust=1, vjust=0.5
    ),
    axis.ticks.x=element_blank(),
    plot.margin=margin(5, 5, 5, 5)
  )

##==== 四格排版：右上角留空 ====
p_comb <- wrap_plots(
  A=p_top,
  B=plot_spacer(),
  C=p_main,
  D=p_right,
  design="AB
          CD",
  widths=c(4, 1),
  heights=c(1, 4)
)

p_comb

ggsave(file.path(out_dir, "Figure3A_PCoA_with_two_axis_boxplots.pdf"),p_comb, width=9, height=8)


##==== Figure3B：每种疾病及其对应Control的单因素PERMANOVA ====
project_mapping <- unique(meta_df[meta_df$Group == "CASE", c("ProjectID", "Disease")])
stopifnot(!anyDuplicated(project_mapping$ProjectID))
meta_df$Target_Disease <- project_mapping$Disease[
  match(meta_df$ProjectID, project_mapping$ProjectID)]
stopifnot(!anyNA(meta_df$Target_Disease))

covariates <- c("Group", "Continent", "Age", "Gender", "BMI")
cohorts <- unique(meta_df$Target_Disease)
res_list <- list()
set.seed(666)

for (cohort in cohorts) {
  cat(cohort, "\n")
  meta_cohort <- meta_df[meta_df$Target_Disease == cohort, , drop = FALSE]
  
  for (cov in covariates) {
    ## 每个变量单独排除缺失值；样本不足10或变量只有一个取值时不计算
    sub_meta <- droplevels(meta_cohort[!is.na(meta_cohort[[cov]]), , drop = FALSE])
    ad_res <- NULL
    reason <- ""
    if (nrow(sub_meta) < 10) {
      reason <- "有效样本不足10"
    } else if (length(unique(sub_meta[[cov]])) < 2) {
      reason <- "变量只有一种取值"
    } else if (is.factor(sub_meta[[cov]]) && nlevels(sub_meta[[cov]]) >= nrow(sub_meta)) {
      reason <- "分类水平数等于样本数，缺少残差自由度"
    } else {
      sub_mat <- pca_mat[sub_meta$TargetID, , drop = FALSE]
      sub_dist <- vegdist(sub_mat, method = "bray")
      f <- as.formula(paste("sub_dist ~", cov))
      ad_res <- tryCatch(adonis2(f, data = sub_meta, permutations = 999),
                         error = function(e) e)
      if (inherits(ad_res, "error")) {
        reason <- conditionMessage(ad_res)
        ad_res <- NULL
      }
    }
    
    res_list[[length(res_list) + 1]] <- data.frame(
      Dataset = cohort, Cov = cov, N = nrow(sub_meta),
      R2 = if (is.null(ad_res)) NA_real_ else ad_res$R2[1],
      Pval = if (is.null(ad_res)) NA_real_ else ad_res$`Pr(>F)`[1], Reason = reason)
  }
}


df <- do.call(rbind, res_list)
df$adjP <- NA_real_
ii <- which(is.finite(df$Pval))
df$adjP[ii] <- p.adjust(df$Pval[ii], method = "BH")
df$stars <- ifelse(is.na(df$Pval), "", ifelse(df$Pval < 0.001, "***",
                                              ifelse(df$Pval < 0.01, "**", ifelse(df$Pval < 0.05, "*", ""))))
df$varExpPct <- ifelse(is.finite(df$R2), sprintf("%.2f%%", df$R2 * 100), "")
df$Dataset <- factor(df$Dataset, levels = cohorts)
df$Cov <- factor(df$Cov, levels = rev(covariates))

colors <- colorRampPalette(brewer.pal(9, "Blues"))(100)
alpha <- 2
beta <- 0.08
colorvalues <- pbeta(seq(0, 1, length.out = length(colors)), alpha, beta)
df$lblcolor <- ifelse(qbeta(df$R2, alpha, beta) < 0.8, "black", "white")
df$lblcolor[is.na(df$lblcolor)] <- "black"

p_multi_adonis <- ggplot(df, aes(Dataset, Cov)) +
  geom_tile(aes(fill = R2), width = 0.97, height = 0.95) +
  geom_text(aes(label = varExpPct, color = lblcolor), size = 3.4, nudge_y = -0.13) +
  geom_text(aes(label = stars, color = lblcolor), size = 4, nudge_y = 0.15) +
  scale_fill_gradientn(colors = colors, values = colorvalues, limits = c(0, 1),
                       na.value = "white") +
  scale_color_manual(values = c(black = "black", white = "white")) +
  scale_x_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) +
  guides(color = "none", fill = guide_colourbar(title = bquote(R^2),
                                                barheight = unit(40, "mm"), label.position = "left")) +
  theme_nature() +
  theme(axis.text.x = element_text(angle = -17, hjust = 0.5, face = "bold", size = 12),
        axis.text.y = element_text(size = 12, face = "bold"),
        panel.border = element_rect(fill = NA), legend.position = "left",
        axis.ticks.y = element_blank())

print(p_multi_adonis)
ggsave(file.path(out_dir, "Figure3B_Clinical_PERMANOVA.pdf"),p_multi_adonis, width = 8, height = 5.5)
write.csv(df, file.path(out_dir, "Clinical_PERMANOVA.csv"), row.names = FALSE)
save(df, pca_mat, meta_df, pcoa_res, hgt_adonis,file = file.path(out_dir, "CaseControl_PCoA_PERMANOVA.RData"))




#====Figure3C: MetaRes火山图=====
load("./data/MetaRes/Phylum_Raw/phylum_MetaRes.RData")

adjP_threshold <- 0.05

plot_df <- res_df %>%
  mutate(
    Significance = case_when(
      adjP < adjP_threshold & SMD > 0 ~ "Enriched in CASE",
      adjP < adjP_threshold & SMD < 0 ~ "Enriched in CTRL",
      TRUE ~ "Not Significant"
    ),
    Label = chartr("_&", " -", as.character(tax_pair)),
    Label = if_else(adjP < adjP_threshold, Label, "", missing = "")
  )

p_volcano <- ggplot(plot_df, aes(x = SMD, y = -log10(adjP))) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed", color = "grey50", linewidth = 0.6
  ) +
  geom_hline(
    yintercept = -log10(adjP_threshold),
    linetype = "dashed", color = "grey50", linewidth = 0.6
  ) +
  geom_point(aes(color = Significance), size = 4, alpha = 0.8) +
  scale_color_manual(
    values = c(
      "Enriched in CASE" = "#e74c3c",
      "Enriched in CTRL" = "#3498db",
      "Not Significant"  = "grey80"
    )
  ) +
  geom_text_repel(
    aes(label = Label),
    size = 4.8,
    fontface = "plain",
    color = "black",
    box.padding = 0.65,
    point.padding = 0.4,
    min.segment.length = 0,
    segment.color = "grey50",
    segment.size = 0.35,
    max.overlaps = Inf,
    seed = 123,
    show.legend = FALSE
  ) +
  labs(
    x = "SMD",
    y = expression(-log[10]("FDR")),
    color = NULL
  ) +
  theme_bw(base_size = 15) +
  theme(
    axis.title = element_text(face = "bold"),
    legend.position = "top",
    legend.text = element_text(size = 12, face = "plain"),
    panel.grid.major = element_line(color = "grey95"),
    panel.grid.minor = element_blank()
  )

print(p_volcano)

ggsave("./Figure/Figure3/Phylum_raw/Figure3C_MetaVolcano.pdf",p_volcano,width = 10,height = 10)


##====Figure3D: P-P森林版=====
dis_map <- meta_df %>%
  dplyr::select(ProjectID, Disease) %>%
  dplyr::distinct() %>%
  dplyr::group_by(ProjectID) %>%
  dplyr::summarise(Disease = paste(sort(unique(Disease)), collapse = "_"), .groups = "drop")

load("./data/MetaRes/Phylum_Raw/PP_MetaFit.RData")
load("./data/MetaRes/Phylum_AdjMPA/PP_MetaFit.RData")

cohort_data <- data.frame(
  ProjectID = fit$studlab,
  SMD       = fit$TE,
  CI_low    = fit$lower,
  CI_high   = fit$upper,
  Weight    = fit$w.random  
) %>%
  dplyr::left_join(dis_map, by = "ProjectID") %>%
  dplyr::filter(!is.na(Disease))

meta_smd   <- fit$TE.random
meta_lower <- fit$lower.random
meta_upper <- fit$upper.random
meta_pval  <- fit$pval.random

cohort_data$ProjectID <- gsub("PRJNA531273\\+PRJNA397112","PRJNA531273",cohort_data$ProjectID)
cohort_data$Disease <- gsub("Control","",cohort_data$Disease)
cohort_data$Disease <- gsub("_","",cohort_data$Disease)
cohort_data <- cohort_data %>%
  dplyr::arrange(Disease, SMD) %>%
  dplyr::mutate(ProjectID = factor(ProjectID, levels = ProjectID))

cohort_data <- cohort_data %>%
  dplyr::mutate(Disease = dplyr::case_when(
    Disease == "CRC" ~ "CRC",
    Disease == "PDAC" ~ "PDAC",
    Disease == "NKTCL" ~ "NKTCL",
    Disease == "Neuroblastoma" ~ "NB",
    Disease == "Breast Neoplasms" ~ "BC",
    TRUE ~ Disease 
  ))



p_lollipop <- ggplot(cohort_data, aes(x = SMD, y = ProjectID, color = Disease)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "red", size = 1, alpha = 0.6) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, size = 0.7, alpha = 0.7) +
  geom_point(aes(size = Weight), shape = 16, alpha = 0.9) +
  scale_color_brewer(palette = "Set2") +
  labs(
    title = "Proteobacteria-Proteobacteria",
    subtitle = paste0("Overall SMD = ", round(meta_smd, 2), 
                      ", 95% CI [", round(meta_lower, 2), " - ", round(meta_upper, 2), "]",
                      ", P-value = ", signif(meta_pval, 3)),
    x = "SMD",
    y = "Cohorts",
    size = "Meta Weight",
    color = "Disease"
  ) +
  
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(face = "bold", color = "#c0392b", hjust = 0.5, size = 12),
    axis.title.x = element_text(face = "bold", margin = margin(t = 10)),
    axis.title.y = element_blank(), # 取消 y 轴大标题，直接展示队列名
    axis.text.y = element_text(face = "bold", size = 10),
    panel.grid.major.x = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "gray95", linetype = "dotted"),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

print(p_lollipop)

ggsave("./Figure/Figure3/Phylum_raw/FigureSup1_PP_PanCancer_Lollipop.pdf", p_lollipop, width = 10, height = 7, dpi = 300)




##==== Figure3E：提取P-P底下的属水平meta结果 ====
load("./data/MetaRes/Phylum_Raw/genus_005MetaRes.RData")
res_genus <- res_df

all_acc_genus <- readRDS("./data/261025/all_acc_genus.rds")
tmp <- as.data.frame(all_acc_genus)

tmp <- tmp[tmp$TargetID %in% valid_samples$TargetID, , drop = FALSE]

tmp$from_genus[is.na(tmp$from_genus)] <- "Unclassified"
tmp$to_genus[is.na(tmp$to_genus)] <- "Unclassified"

tmp$tax_pair <- paste(pmin(tmp$from_genus, tmp$to_genus),
                      pmax(tmp$from_genus, tmp$to_genus), sep = "&")

## 一个属对名称下的记录是否全部来自P-P
pp_check <- aggregate(is_intra_proteo ~ tax_pair, data = tmp, FUN = all)
pp_pairs <- pp_check$tax_pair[pp_check$is_intra_proteo]

res_pp <- res_genus[res_genus$tax_pair %in% pp_pairs, , drop = FALSE]
res_pp <- res_pp[is.finite(res_pp$SMD) & is.finite(res_pp$P_val) & is.finite(res_pp$adjP), ,drop = FALSE]

res_pp$Direction <- "Not significant"
res_pp$Direction[res_pp$P_val < 0.05 & res_pp$SMD > 0] <- "Case-enriched"
res_pp$Direction[res_pp$P_val < 0.05 & res_pp$SMD < 0] <- "Control-enriched"

pp_summary <- data.frame(
  N_tested = nrow(res_pp),
  N_positive = sum(res_pp$SMD > 0),
  N_negative = sum(res_pp$SMD < 0),
  N_case_enriched = sum(res_pp$Direction == "Case-enriched"),
  N_control_enriched = sum(res_pp$Direction == "Control-enriched")
)

pp_summary$Pct_positive <- 100 * pp_summary$N_positive / pp_summary$N_tested
pp_summary$Pct_case_enriched <- 100 * pp_summary$N_case_enriched / pp_summary$N_tested


##==== 火山图：只展示通过全局筛选并完成meta的P-P属对 ====
res_pp$Direction <- factor(
  res_pp$Direction,
  levels = c("Control-enriched", "Not significant", "Case-enriched")
)

res_pp$logP <- -log10(pmax(res_pp$P_val, .Machine$double.xmin))

label_df <- res_pp[res_pp$P_val < 0.05, , drop = FALSE]
fdr_df <- res_pp[res_pp$adjP < 0.05, , drop = FALSE]
p_volcano_pp <- ggplot(res_pp, aes(SMD, logP, color = Direction)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
  geom_hline(yintercept = -log10(0.05),
             linetype = 2, color = "grey60") +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_point(data = fdr_df, aes(shape = "BH FDR < 0.05"),
             color = "black", size = 4, stroke = 0.8) +
  scale_shape_manual(values = c("BH FDR < 0.05" = 1), name = NULL) +
  geom_text_repel(
    data = label_df, aes(label = tax_pair),
    size = 3.35, box.padding = 0.35, point.padding = 0.35,
    min.segment.length = 0, max.overlaps = Inf, seed = 123,
    show.legend = FALSE
  ) +
  scale_color_manual(values = c(
    "Control-enriched" = "#2482BC",
    "Not significant" = "#BDBDBD",
    "Case-enriched" = "#E73133"
  )) +
  labs(
    x = "Standardized mean difference (SMD)",
    y = expression(-log[10]("raw P")),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top")
p_volcano_pp

ggsave("./Figure/Figure3/Phylum_raw/Figure2E_PPMetaVolcano.pdf",p_volcano_pp,width = 9,height = 7)


