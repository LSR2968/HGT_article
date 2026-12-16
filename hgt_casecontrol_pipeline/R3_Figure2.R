rm(list=ls())
setwd("/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/meta/case_control/fig/Figure1/HGT_profile/")
library(ggplot2)
library(scales)

##==== 读取完整原始数据 ====
load("/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/meta/case_control/data/meta_with_acc20261013.RData")
load("/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/meta/case_control/data/261025/all_acc_phylum.RData")
load("/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/meta/case_control/data/261025/all_acc_genus_full.RData")

dir.create("/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/meta/case_control/fig/Figure1/HGT_profile/", recursive = TRUE, showWarnings = FALSE)


##==== 绘图metadata ====
meta <- as.data.frame(valid_samples[, c("TargetID", "ProjectID", "Disease")])
meta$TargetID <- as.character(meta$TargetID)
meta$ProjectID <- as.character(meta$ProjectID)
meta$Disease <- as.character(meta$Disease)

meta$ProjectID[meta$ProjectID %in% c("PRJNA531273", "PRJNA397112")] <- "PRJNA531273+PRJNA397112"

meta$Group <- factor(ifelse(meta$Disease == "Control", "Control", "Case"),levels = c("Control", "Case"))

cohort_disease <- unique(meta[meta$Group == "Case", c("ProjectID", "Disease")])
stopifnot(!anyDuplicated(cohort_disease$ProjectID), !anyDuplicated(meta$TargetID))

meta$Disease <- cohort_disease$Disease[match(meta$ProjectID, cohort_disease$ProjectID)]
stopifnot(!anyNA(meta$Disease))
meta$Disease <- factor(meta$Disease, levels = unique(meta$Disease))

all_acc_phylum <- as.data.frame(all_acc_phylum)
all_acc_genus_full <- as.data.frame(all_acc_genus_full)

all_acc_phylum <- all_acc_phylum[all_acc_phylum$TargetID %in% meta$TargetID, , drop = FALSE]
all_acc_genus_full <- all_acc_genus_full[all_acc_genus_full$TargetID %in% meta$TargetID, , drop = FALSE]

stopifnot(setequal(meta$TargetID, all_acc_phylum$TargetID),
          setequal(meta$TargetID, all_acc_genus_full$TargetID))


##==== 原始频率矩阵：行是样本，列是pair ====
phylum_mat <- matrix(0, nrow = nrow(meta),
                     ncol = length(unique(all_acc_phylum$tax_pair)),
                     dimnames = list(meta$TargetID, unique(all_acc_phylum$tax_pair)))

genus_mat <- matrix(0, nrow = nrow(meta),
                    ncol = length(unique(all_acc_genus_full$tax_pair)),
                    dimnames = list(meta$TargetID, unique(all_acc_genus_full$tax_pair)))

stopifnot(!anyDuplicated(all_acc_phylum[, c("TargetID", "tax_pair")]),
          !anyDuplicated(all_acc_genus_full[, c("TargetID", "tax_pair")]))

phylum_mat[cbind(match(all_acc_phylum$TargetID, rownames(phylum_mat)),
                 match(all_acc_phylum$tax_pair, colnames(phylum_mat)))] <-
  all_acc_phylum$freq_by_reads
dim(phylum_mat)
genus_mat[cbind(match(all_acc_genus_full$TargetID, rownames(genus_mat)),
                match(all_acc_genus_full$tax_pair, colnames(genus_mat)))] <-
  all_acc_genus_full$freq_by_reads
dim(genus_mat)

##==== 图一：每个样本检出的不同HGT pair数量 ====
## >0将检出与否转为TRUE/FALSE；rowSums统计每个样本检出的pair数
pair_count <- rbind(
  data.frame(TargetID = rownames(phylum_mat), Level = "Phylum",
             n_pair = rowSums(phylum_mat > 0)),
  data.frame(TargetID = rownames(genus_mat), Level = "Genus",
             n_pair = rowSums(genus_mat > 0))
)

pair_count$Disease <- meta$Disease[match(pair_count$TargetID, meta$TargetID)]
pair_count$Group <- meta$Group[match(pair_count$TargetID, meta$TargetID)]
pair_count$Level <- factor(pair_count$Level, levels = c("Phylum", "Genus"))

library(ggpubr)
##==== 合并Control ====
pair_count$PlotGroup <- factor(ifelse(pair_count$Group == "Control", "Control",as.character(pair_count$Disease)),
                               levels = c("Control",unique(as.character(pair_count$Disease[pair_count$Group == "Case"]))))
comps <- lapply(levels(pair_count$PlotGroup)[-1],function(x) c(x, "Control"))


pair_count1 <- pair_count[pair_count$Level == "Phylum", ]
pair_count2 <- pair_count[pair_count$Level == "Genus", ]

p1 <- ggplot(pair_count1, aes(PlotGroup, log2(n_pair), fill = Group)) +
  geom_point(aes(color = Group),
             position = position_jitter(width = 0.15, seed = 123),
             size = 0.6, alpha = 0.2) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.8) +
  stat_compare_means(comparisons = comps,
                     method = "wilcox.test",
                     label = "p.format",
                     step.increase = 0.1,
                     size = 3.5) +
  facet_wrap(~Level, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c(Control = "#2482BC", Case = "#E73133")) +
  scale_color_manual(values = c(Control = "#2482BC", Case = "#E73133")) +
  labs(x = NULL, y = "log2(Detected HGT pairs per sample)") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),legend.position = "top")

p1
ggsave("../Phylum_num261102.pdf",p1,height = 8,width = 8)


pair_count_list <- split(pair_count,
                         list(pair_count$Level, pair_count$Disease, pair_count$Group),
                         drop = TRUE)

pair_count_summary <- do.call(rbind, lapply(pair_count_list, function(x) {
  data.frame(Level = as.character(x$Level[1]),
             Disease = as.character(x$Disease[1]),
             Group = as.character(x$Group[1]),
             N = nrow(x), Median = median(x$n_pair),
             Q1 = unname(quantile(x$n_pair, 0.25)),
             Q3 = unname(quantile(x$n_pair, 0.75)))
}))
rownames(pair_count_summary) <- NULL


##==== 图二：每种HGT pair的检出率与平均频率 ====
pair_stats <- rbind(
  data.frame(tax_pair = colnames(phylum_mat), Level = "Phylum",
             prevalence = colMeans(phylum_mat > 0),
             mean_freq = colMeans(phylum_mat)),
  data.frame(tax_pair = colnames(genus_mat), Level = "Genus",
             prevalence = colMeans(genus_mat > 0),
             mean_freq = colMeans(genus_mat))
)

pair_stats <- pair_stats[pair_stats$mean_freq > 0, , drop = FALSE]
pair_stats$PP <- pair_stats$Level == "Phylum" &
  pair_stats$tax_pair == "Proteobacteria&Proteobacteria"
pair_stats$Level <- factor(pair_stats$Level, levels = c("Phylum", "Genus"))
rownames(pair_stats) <- NULL

## 检出率top10
label_stats <- do.call(rbind, lapply(
  split(pair_stats, pair_stats$Level),
  function(d) d[head(order(d$prevalence, decreasing = TRUE), 10), , drop = FALSE]
))

p2 <- ggplot(pair_stats, aes(prevalence, mean_freq)) +
  geom_point(color = "#929292", size = 1.5, alpha = 0.5) +
  geom_point(data = label_stats,color = "#E73133", size = 2.2) +
  geom_text_repel(data = label_stats,aes(label = tax_pair),
                  color = "#E73133",size = 3,
                  box.padding = 0.4,point.padding = 0.5,
                  max.overlaps = Inf,min.segment.length = 0,
                  seed = 123,show.legend = FALSE) +
  facet_wrap(~Level, scales = "free_y") +
  scale_x_continuous(labels = label_percent(),expand = expansion(mult = c(0.05, 0.15))) +
  scale_y_log10(labels = label_scientific(),expand = expansion(mult = c(0.05, 0.2))) +
  labs(x = "Prevalence", y = "Mean HGT pair frequency") +
  theme_classic(base_size = 12)
p2

##==== 图三至五：From侧组成；To侧数据保留 ====
all_acc_genus <- readRDS("/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/meta/case_control/data/261025/all_acc_genus.rds")
all_acc_genus <- as.data.frame(all_acc_genus)
all_acc_genus <- all_acc_genus[all_acc_genus$TargetID %in% meta$TargetID, , drop = FALSE]

stopifnot(!anyDuplicated(meta$TargetID),setequal(meta$TargetID, all_acc_genus$TargetID))

side_frequency <- function(data, col_tax) {
  tmp <- data.frame(TargetID = as.character(data$TargetID),
                    Taxon = as.character(data[[col_tax]]),
                    n = data$n_breakpoint_pairs)
  tmp$Taxon[is.na(tmp$Taxon)] <- "Unclassified"
  
  tmp <- aggregate(n ~ TargetID + Taxon, data = tmp, FUN = sum)
  
  full <- expand.grid(TargetID = meta$TargetID, Taxon = unique(tmp$Taxon),
                      stringsAsFactors = FALSE)
  tmp <- merge(full, tmp, by = c("TargetID", "Taxon"), all.x = TRUE, sort = FALSE)
  tmp$n[is.na(tmp$n)] <- 0
  
  tmp$freq <- tmp$n / ave(tmp$n, tmp$TargetID, FUN = sum)
  tmp
}

from_phylum <- side_frequency(all_acc_genus, "from_phylum")
from_phylum$Level <- "Phylum"
from_genus <- side_frequency(all_acc_genus, "from_genus")
from_genus$Level <- "Genus"

from_taxon <- rbind(from_phylum, from_genus)
from_taxon$Disease <- meta$Disease[match(from_taxon$TargetID, meta$TargetID)]
from_taxon$Group <- meta$Group[match(from_taxon$TargetID, meta$TargetID)]

to_phylum <- side_frequency(all_acc_genus, "to_phylum")
to_phylum$Level <- "Phylum"
to_genus <- side_frequency(all_acc_genus, "to_genus")
to_genus$Level <- "Genus"

to_taxon <- rbind(to_phylum, to_genus)
to_taxon$Disease <- meta$Disease[match(to_taxon$TargetID, meta$TargetID)]
to_taxon$Group <- meta$Group[match(to_taxon$TargetID, meta$TargetID)]

from_stats <- aggregate(freq ~ Level + Taxon, data = from_taxon, FUN = mean)
names(from_stats)[3] <- "mean_freq"

to_stats <- aggregate(freq ~ Level + Taxon, data = to_taxon, FUN = mean)
names(to_stats)[3] <- "mean_freq"

to_comp <- aggregate(freq ~ Level + Disease + Group + Taxon, data = to_taxon, FUN = mean)
names(to_comp)[5] <- "mean_freq"

from_taxon$freq[!is.finite(from_taxon$freq)] <- 0

plot_meta <- meta[meta$Group %in% c("Case", "Control"), c("TargetID", "Disease", "Group")]
plot_meta$TargetID <- as.character(plot_meta$TargetID)

disease_levels <- if (is.factor(meta$Disease)) {
  levels(meta$Disease)
} else {
  unique(as.character(meta$Disease))
}

disease_levels <- disease_levels[
  disease_levels %in% as.character(plot_meta$Disease[plot_meta$Group == "Case"])
]

plot_meta$Subgroup <- ifelse(plot_meta$Group == "Control","Control", as.character(plot_meta$Disease))
plot_meta$Subgroup <- factor(plot_meta$Subgroup,levels = c("Control",disease_levels))

proteo_data <- from_taxon[
  from_taxon$Level == "Phylum" &
    from_taxon$Taxon == "Proteobacteria",
  c("TargetID", "freq")
]

plot_meta$Proteo <- proteo_data$freq[match(plot_meta$TargetID, proteo_data$TargetID)]
plot_meta$Proteo[!is.finite(plot_meta$Proteo)] <- 0

plot_meta <- plot_meta[
  order(plot_meta$Subgroup, -plot_meta$Proteo, plot_meta$TargetID),
  , drop = FALSE
]

plot_meta$SampleID <- factor(plot_meta$TargetID,levels = plot_meta$TargetID)

phylum_comp <- from_taxon[
  from_taxon$Level == "Phylum" &
    from_taxon$TargetID %in% plot_meta$TargetID,
  c("TargetID", "Taxon", "freq")
]

phylum_comp$Subgroup <- plot_meta$Subgroup[
  match(phylum_comp$TargetID, plot_meta$TargetID)
]

phylum_top <- aggregate(freq ~ Subgroup + Taxon,data = phylum_comp, FUN = mean)
phylum_top <- phylum_top[
  phylum_top$Taxon != "Unclassified" & phylum_top$freq > 0, ,
  drop = FALSE
]

phylum_top <- do.call(rbind, lapply(
  split(phylum_top, phylum_top$Subgroup, drop = TRUE),
  function(d) head(d[order(-d$freq, d$Taxon), , drop = FALSE], 5)
))

phylum_comp$Taxon <- as.character(phylum_comp$Taxon)
phylum_comp$Taxon[
  !paste(phylum_comp$Subgroup, phylum_comp$Taxon) %in%
    paste(phylum_top$Subgroup, phylum_top$Taxon) &
    phylum_comp$Taxon != "Unclassified"
] <- "Other"

phylum_comp <- aggregate(freq ~ TargetID + Subgroup + Taxon,data = phylum_comp, FUN = sum)
phylum_comp$SampleID <- factor(phylum_comp$TargetID,levels = plot_meta$TargetID)

genus_comp <- from_taxon[
  from_taxon$Level == "Genus" &
    from_taxon$TargetID %in% plot_meta$TargetID,
  c("TargetID", "Taxon", "freq")
]

genus_comp$Subgroup <- plot_meta$Subgroup[match(genus_comp$TargetID, plot_meta$TargetID)]

genus_top <- aggregate(freq ~ Subgroup + Taxon,data = genus_comp, FUN = mean)
genus_top <- genus_top[
  genus_top$Taxon != "Unclassified" & genus_top$freq > 0, ,
  drop = FALSE
]

genus_top <- do.call(rbind, lapply(
  split(genus_top, genus_top$Subgroup, drop = TRUE),
  function(d) head(d[order(-d$freq, d$Taxon), , drop = FALSE], 5)
))

genus_comp$Taxon <- as.character(genus_comp$Taxon)
genus_comp$Taxon[
  !paste(genus_comp$Subgroup, genus_comp$Taxon) %in%
    paste(genus_top$Subgroup, genus_top$Taxon) &
    genus_comp$Taxon != "Unclassified"
] <- "Other"

genus_comp <- aggregate(freq ~ TargetID + Subgroup + Taxon,data = genus_comp, FUN = sum)

ecoli_data <- from_taxon[
  from_taxon$Level == "Genus" & from_taxon$Taxon == "Bacteroides",
  c("TargetID", "freq")
]

plot_meta$Ecoli <- ecoli_data$freq[match(plot_meta$TargetID, ecoli_data$TargetID)]
plot_meta$Ecoli[is.na(plot_meta$Ecoli)] <- 0

plot_meta_genus <- plot_meta[
  order(plot_meta$Subgroup, -plot_meta$Ecoli, plot_meta$TargetID), ]

genus_comp$SampleID <- factor(genus_comp$TargetID, levels = plot_meta_genus$TargetID)

library(scales)
library(grid)

base_cols <- c("#7A3E9D", "#16A6A3", "#6CC36C", "#F0E442", "#4DBBD5", "#00A087","#E64B35", "#8491B4")
other_col <- "#BDBDBD"
uncls_col <- "#E0E0E0"

phylum_names <- unique(as.character(phylum_top$Taxon))
genus_names <- unique(as.character(genus_top$Taxon))

phylum_names <- c("Proteobacteria", setdiff(phylum_names, "Proteobacteria"))
phylum_colors <- setNames(rep(base_cols, length.out = length(phylum_names)), phylum_names)
phylum_colors["Proteobacteria"] <- "#7A3E9D"
phylum_colors <- c(phylum_colors, Other = other_col, Unclassified = uncls_col)

genus_colors <- setNames(rep(base_cols, length.out = length(genus_names)), genus_names)
genus_colors <- c(genus_colors, Other = other_col, Unclassified = uncls_col)

phylum_taxon_levels <- c("Proteobacteria",setdiff(phylum_names, "Proteobacteria"),"Other", "Unclassified")
phylum_comp$Taxon <- factor(phylum_comp$Taxon,levels = rev(phylum_taxon_levels))

genus_taxon_levels <- c("Bacteroides",setdiff(genus_names, "Bacteroides"),"Other", "Unclassified")
genus_comp$Taxon <- factor(genus_comp$Taxon,levels = rev(genus_taxon_levels))


##==== 图四：全局样本From侧门组成 ====
p4 <- ggplot(phylum_comp, aes(SampleID, freq, fill = Taxon)) +
  geom_col(width = 1) +
  facet_grid(~Subgroup, scales = "free_x", space = "free_x") +
  scale_fill_manual(
    values = phylum_colors,
    breaks = rev(phylum_taxon_levels),
    name = "Phylum"
  ) +
  scale_y_continuous(
    labels = label_percent(),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(x = NULL, y = "From-side proportion") +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    panel.spacing.x = unit(0.15, "lines"),
    strip.text.x = element_text(size = 9),
    legend.position = "right"
  )

p4

##==== 图五：全局样本From侧属组成 ====
p5 <- ggplot(genus_comp, aes(SampleID, freq, fill = Taxon)) +
  geom_col(width = 1) +
  facet_grid(~Subgroup, scales = "free_x", space = "free_x") +
  scale_fill_manual(
    values = genus_colors,
    breaks = rev(genus_taxon_levels),
    name = "Genus"
  ) +
  scale_y_continuous(
    labels = label_percent(),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(x = NULL, y = "From-side proportion") +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    panel.spacing.x = unit(0.15, "lines"),
    strip.text.x = element_text(size = 9),
    legend.position = "right"
  )

p5


ggsave("From_Phylum.pdf", p4, width = 24, height = 5)
ggsave("From_Genus2.pdf", p5, width = 24, height = 5)
#p_comp <- (p3 | p4 | p5)
p_HGT <- (p1 / p2)  +
  plot_annotation(tag_levels = "A")

p_HGT

ggsave("../HGT_profile_p12.pdf",p_HGT, width = 12, height = 15)

write.csv(from_stats, "./From_taxon_frequency.csv",row.names = FALSE)
write.csv(to_stats, "./To_taxon_frequency.csv",row.names = FALSE)
write.csv(to_comp, "./To_group_composition.csv",row.names = FALSE)
write.csv(phylum_comp, "./From_phylum_composition_CASE.csv",row.names = FALSE)
write.csv(genus_comp, "./From_genus_composition_CASE.csv",row.names = FALSE)

save(from_taxon, to_taxon, from_stats, to_stats, to_comp, taxon_plot,
     phylum_comp, genus_comp, taxon_top, phylum_top, genus_top,
     phylum_colors, genus_colors,
     file = "./From_To_composition.RData")

##====  单样本记录数及不同pair数 ====
n_records <- tapply(all_acc_phylum$n_breakpoint_pairs,all_acc_phylum$TargetID, sum)

sample_stats <- data.frame(
  TargetID = meta$TargetID,
  Disease = meta$Disease,
  Group = meta$Group,
  n_records = as.numeric(n_records[meta$TargetID]),
  n_phylum_pairs = rowSums(phylum_mat > 0),
  n_genus_pairs = rowSums(genus_mat > 0)
)

profile_summary <- data.frame(
  N_samples = nrow(meta),
  N_case = sum(meta$Group == "Case"),
  N_control = sum(meta$Group == "Control"),
  N_records = sum(sample_stats$n_records),
  N_phylum_pairs = ncol(phylum_mat),
  N_genus_pairs = ncol(genus_mat),
  N_genus_pairs_5pre = sum(
    pair_stats$Level == "Genus" & pair_stats$prevalence >= 0.05)
)

## Q1、Median、Q3分别是第25、50、75百分位数
sample_summary <- data.frame(
  Metric = c("Breakpoint records", "Phylum pairs", "Genus pairs"),
  Q1 = sapply(sample_stats[, 4:6], quantile, probs=0.25),
  Median = sapply(sample_stats[, 4:6], median),
  Q3 = sapply(sample_stats[, 4:6], quantile, probs=0.75),
  row.names=NULL
)

pair_stats_out <- pair_stats[order(pair_stats$Level, -pair_stats$mean_freq), , drop=FALSE]

from_stats_out <- from_stats[order(from_stats$Level, -from_stats$mean_freq), , drop=FALSE]
to_stats_out <- to_stats[order(to_stats$Level, -to_stats$mean_freq), , drop=FALSE]

##==========
## 竖排显示，避免一行太宽
print(t(profile_summary))
print(sample_summary, row.names=FALSE)


## 平均频率最高的5个门对
tmp <- pair_stats_out[pair_stats_out$Level == "Phylum", , drop=FALSE]
print(head(tmp[, c("tax_pair", "prevalence", "mean_freq")], 5), row.names=FALSE, digits=5)

## Top 5门对的合计比例，单位为%
sum(head(tmp$mean_freq, 5)) * 100

## P-P的检出率、平均频率及排名
print(tmp[tmp$tax_pair == "Proteobacteria&Proteobacteria",c("tax_pair", "prevalence", "mean_freq")],
      row.names=FALSE, digits=5)
match("Proteobacteria&Proteobacteria", tmp$tax_pair)


## top5 Phylum/Genus的各自频率
tmp <- taxon_plot[, c("Level", "Taxon", "mean_freq")]
tmp$Percent <- round(tmp$mean_freq * 100, 3)
print(tmp[, c("Level", "Taxon", "Percent")], row.names=FALSE)
## Top5 Phylum/Genus的合计占比
aggregate(
  Percent ~ Level,
  data=tmp[!tmp$Taxon %in% c("Other", "Unclassified"), ],
  FUN=sum
)


## Phylum top5 在不同疾病中的占比
tmp <- phylum_comp[, c("Disease", "Taxon", "mean_freq")]
tmp$Percent <- round(tmp$mean_freq * 100, 3)
print(xtabs(Percent ~ Taxon + Disease, data=tmp))


## Genus top5 在不同疾病中的占比
tmp <- genus_comp[, c("Disease", "Taxon", "mean_freq")]
tmp$Percent <- round(tmp$mean_freq * 100, 3)
print(xtabs(Percent ~ Taxon + Disease, data=tmp))


## 各疾病亚组中case/control样本中检测到的Phylum/Genus数目
print(pair_count_summary[pair_count_summary$Level == "Phylum", ], row.names=FALSE)
print(pair_count_summary[pair_count_summary$Level == "Genus", ], row.names=FALSE)


##========To侧补充=========
##==== 附图：To侧组成；统计方式与From侧一致 ====
## 总体组成包含Case和Control；疾病分组组成仅包含Case
library(patchwork)

to_plot <- list()
to_top <- list()

for (lv in c("Phylum", "Genus")) {
  tmp <- to_stats[to_stats$Level == lv, , drop=FALSE]
  
  ## 按全部样本平均比例选择Top 5，Unclassified不参与排名
  top <- tmp[tmp$Taxon != "Unclassified", , drop=FALSE]
  top <- head(top[order(top$mean_freq, decreasing=TRUE), ], 5)
  to_top[[lv]] <- as.character(top$Taxon)
  
  tmp$Taxon <- as.character(tmp$Taxon)
  tmp$Taxon[!tmp$Taxon %in% c(top$Taxon, "Unclassified")] <- "Other"
  
  tmp <- aggregate(mean_freq ~ Taxon, data=tmp, FUN=sum)
  tmp$Level <- lv
  to_plot[[lv]] <- tmp
}

to_plot <- do.call(rbind, to_plot)
rownames(to_plot) <- NULL
to_plot$Level <- factor(to_plot$Level, levels=c("Phylum", "Genus"))

to_phylum_comp <- to_taxon[to_taxon$Level == "Phylum" & to_taxon$Group == "Case", , drop=FALSE]

to_phylum_top <- aggregate(freq ~ Taxon, data=to_phylum_comp, FUN=mean)
to_phylum_top <- to_phylum_top[to_phylum_top$Taxon != "Unclassified", , drop=FALSE]
to_phylum_top <- as.character(head(to_phylum_top[order(to_phylum_top$freq, decreasing=TRUE), ], 5)$Taxon)

to_phylum_comp$Taxon <- as.character(to_phylum_comp$Taxon)
to_phylum_comp$Taxon[!to_phylum_comp$Taxon %in% c(to_phylum_top, "Unclassified")] <- "Other"

to_phylum_comp <- aggregate(freq ~ TargetID + Disease + Taxon, data=to_phylum_comp, FUN=sum)
to_phylum_comp <- aggregate(freq ~ Disease + Taxon, data=to_phylum_comp, FUN=mean)
names(to_phylum_comp)[3] <- "mean_freq"


to_genus_comp <- to_taxon[to_taxon$Level == "Genus" & to_taxon$Group == "Case", , drop=FALSE]

to_genus_top <- aggregate(freq ~ Taxon, data=to_genus_comp, FUN=mean)
to_genus_top <- to_genus_top[to_genus_top$Taxon != "Unclassified", , drop=FALSE]
to_genus_top <- as.character(head(to_genus_top[order(to_genus_top$freq, decreasing=TRUE), ], 5)$Taxon)

to_genus_comp$Taxon <- as.character(to_genus_comp$Taxon)
to_genus_comp$Taxon[!to_genus_comp$Taxon %in% c(to_genus_top, "Unclassified")] <- "Other"

to_genus_comp <- aggregate(freq ~ TargetID + Disease + Taxon, data=to_genus_comp, FUN=sum)
to_genus_comp <- aggregate(freq ~ Disease + Taxon, data=to_genus_comp, FUN=mean)
names(to_genus_comp)[3] <- "mean_freq"

to_phylum_names <- unique(c(to_top[["Phylum"]], to_phylum_top))
to_genus_names <- unique(c(to_top[["Genus"]], to_genus_top))

to_phylum_colors <- phylum_colors
new_taxa <- setdiff(to_phylum_names, names(to_phylum_colors))
new_colors <- setdiff(taxon_palette, unname(to_phylum_colors))
if (length(new_taxa)) {
  to_phylum_colors <- c(to_phylum_colors,
                        setNames(new_colors[seq_along(new_taxa)], new_taxa))
}

to_genus_colors <- genus_colors
new_taxa <- setdiff(to_genus_names, names(to_genus_colors))
new_colors <- setdiff(taxon_palette, unname(to_genus_colors))
if (length(new_taxa)) {
  to_genus_colors <- c(to_genus_colors,
                       setNames(new_colors[seq_along(new_taxa)], new_taxa))
}

to_phylum_order <- c(to_top[["Phylum"]], "Other", "Unclassified")
to_genus_order <- c(to_top[["Genus"]], "Other", "Unclassified")

to_plot$Key <- factor(
  paste(to_plot$Level, to_plot$Taxon, sep=":"),
  levels=c(paste0("Phylum:", to_phylum_order),
           paste0("Genus:", to_genus_order))
)

to_plot_colors <- c(
  setNames(unname(to_phylum_colors),
           paste0("Phylum:", names(to_phylum_colors))),
  setNames(unname(to_genus_colors),
           paste0("Genus:", names(to_genus_colors)))
)

p_to_main <- ggplot(to_plot, aes(Level, mean_freq, fill=Key)) +
  geom_col(width=0.6) +
  scale_fill_manual(values=to_plot_colors) +
  scale_y_continuous(labels=label_percent(),
                     expand=expansion(mult=c(0, 0.02))) +
  labs(x=NULL, y="Mean To-side proportion") +
  theme_bw() +
  theme(legend.position="none")

tmp <- to_plot[to_plot$Level == "Phylum", , drop=FALSE]
tmp$Taxon <- factor(tmp$Taxon, levels=to_phylum_order)

p_to_phylum_legend <- ggplot(tmp, aes(Level, mean_freq, fill=Taxon)) +
  geom_col() +
  scale_fill_manual(values=to_phylum_colors, name="Phylum") +
  theme_void(base_size=12) +
  theme(legend.position="right",
        legend.key.height=grid::unit(0.5, "cm"))

tmp <- to_plot[to_plot$Level == "Genus", , drop=FALSE]
tmp$Taxon <- factor(tmp$Taxon, levels=to_genus_order)

p_to_genus_legend <- ggplot(tmp, aes(Level, mean_freq, fill=Taxon)) +
  geom_col() +
  scale_fill_manual(values=to_genus_colors, name="Genus") +
  theme_void(base_size=12) +
  theme(legend.position="right",
        legend.key.height=grid::unit(0.5, "cm"))

to_legend <- cowplot::plot_grid(
  cowplot::get_legend(p_to_phylum_legend),
  cowplot::get_legend(p_to_genus_legend), ncol=1
)

p_to1 <- cowplot::plot_grid(
  p_to_main, to_legend, nrow=1, rel_widths=c(1.3, 1)
)

to_phylum_comp$Disease <- factor(to_phylum_comp$Disease, levels=levels(meta$Disease))
to_phylum_comp$Taxon <- factor(to_phylum_comp$Taxon,levels=c(to_phylum_top, "Other", "Unclassified"))

p_to2 <- ggplot(to_phylum_comp, aes(Disease, mean_freq, fill=Taxon)) +
  geom_col(width=0.7) +
  scale_fill_manual(values=to_phylum_colors, name="Phylum") +
  scale_y_continuous(labels=label_percent(),
                     expand=expansion(mult=c(0, 0.02))) +
  labs(x=NULL, y="Mean To-side proportion") +
  theme_bw() +
  theme(axis.text.x=element_text(angle=35, hjust=1),
        legend.position="right")

to_genus_comp$Disease <- factor(to_genus_comp$Disease, levels=levels(meta$Disease))
to_genus_comp$Taxon <- factor(to_genus_comp$Taxon, levels=c(to_genus_top, "Other", "Unclassified"))

p_to3 <- ggplot(to_genus_comp, aes(Disease, mean_freq, fill=Taxon)) +
  geom_col(width=0.7) +
  scale_fill_manual(values=to_genus_colors, name="Genus") +
  scale_y_continuous(labels=label_percent(),
                     expand=expansion(mult=c(0, 0.02))) +
  labs(x=NULL, y="Mean To-side proportion") +
  theme_bw() +
  theme(axis.text.x=element_text(angle=35, hjust=1),
        legend.position="right")

p_to <- (patchwork::wrap_elements(full=p_to1) | p_to2 | p_to3) +
  plot_annotation(tag_levels="A")

p_to

ggsave("../../Figure1/HGTprofile_To_taxon_composition_SUPP.pdf",p_to, width=15, height=6)

write.csv(to_plot, "./To_overall_composition.csv", row.names=FALSE)
write.csv(to_phylum_comp,"./To_phylum_composition_CASE.csv",row.names=FALSE)
write.csv(to_genus_comp,"./To_genus_composition_CASE.csv",row.names=FALSE)











