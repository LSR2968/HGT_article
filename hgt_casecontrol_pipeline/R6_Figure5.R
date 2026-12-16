library(tidyverse)
library(ggpubr)

setwd("/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/function_ana/")
summarize_single_sample <- function(file_path, sample_id) {
  
  df <- tryCatch(
    read_tsv(file_path, show_col_types = FALSE),
    error = function(e) return(NULL)
  )
  
  if(is.null(df) || nrow(df) == 0) return(NULL)
  
 
  sample_summary <- df %>%
    group_by(Side) %>% 
    dplyr::summarise(
      Sample_Name = sample_id,
      Total_Genes = n(),
      
      Total_Windows = n_distinct(Event_ID), 
      
      
      Avg_Genes_per_10kb = Total_Genes / Total_Windows,
      
      
      Rate_COG  = sum(COG_category != "-" & !is.na(COG_category)) / Total_Genes,
      Rate_CAZy = sum(`Recommend Results` != "-" & !is.na(`Recommend Results`)) / Total_Genes,
      Rate_PFAM = sum(PFAMs != "-" & !is.na(PFAMs)) / Total_Genes,
      Rate_KO   = sum(KEGG_ko != "-" & !is.na(KEGG_ko)) / Total_Genes,
      
      .groups = "drop" 
    )
  
  return(sample_summary)
}


anno_dir <- "/eaas/default/groups/ProHuShiX/home/share/lsr/function_ana/input/annotated_results/"
file_list <- list.files(anno_dir, pattern = "^annotated_.*\\.tsv$", full.names = TRUE)

sample_names <- str_replace(basename(file_list), "^annotated_(.*)\\.acc.tsv$", "\\1")

master_metrics <- map2_dfr(file_list, sample_names, summarize_single_sample)
save(master_metrics,file="./figA/master_metrics.RData")

###====Figure5A: 四种数据库注释比例======
library(data.table)
library(vegan)
library(ggplot2)
library(RColorBrewer)
library(grid)
library(ggpubr)
library(ggrepel)
library(dplyr)
library(forcats)
library(tidyr)
library(ggbreak)

load("D:/Desktop/HGT/function/figA/master_metrics.RData")
load("D:/Desktop/HGT/data/meta_with_acc20261013.RData")
meta_clean <- valid_samples 
sum(meta_clean$RunID%in%master_metrics$Sample_Name)

meta_clean$Group <- factor(ifelse(meta_clean$Disease=="Control","Control","Case"),levels = c("Control","Case"))
table(meta_clean$Group)

##==== 合并From和To，得到每样本总体注释率 ====
master_metrics_f <- master_metrics %>%
  group_by(Sample_Name) %>%
  dplyr::summarise(
    Rate_COG=weighted.mean(Rate_COG, Total_Genes),
    Rate_CAZy=weighted.mean(Rate_CAZy, Total_Genes),
    Rate_PFAM=weighted.mean(Rate_PFAM, Total_Genes),
    Rate_KO=weighted.mean(Rate_KO, Total_Genes),
    Total_Genes=sum(Total_Genes),
    .groups="drop"
  ) %>%
  inner_join(meta_clean, by=c("Sample_Name"="RunID"))

master_metrics_f2 <- master_metrics_f %>%
  pivot_longer(
    cols=c(Rate_COG, Rate_CAZy, Rate_PFAM, Rate_KO),
    names_to="anno",
    values_to="rate"
  ) %>%
  mutate(
    anno=factor(
      anno,
      levels=c("Rate_COG", "Rate_CAZy", "Rate_PFAM", "Rate_KO"),
      labels=c("COG", "CAZy", "PFAM", "KEGG")
    )
  )

master_metrics_f2$Group <- factor(master_metrics_f2$Group,levels=c("Control", "Case"))
master_metrics_f2$anno <- factor(master_metrics_f2$anno,levels=c("COG", "CAZy", "PFAM", "KEGG"))

group_colors <- c("Control"="#4C78A8","Case"="#D77A91")
p <- ggplot(master_metrics_f2,aes(x=Group, y=rate, fill=Group)) +
  geom_violin(width=0.75,trim=TRUE,alpha=0.35,color=NA) +
  geom_boxplot(width=0.22,outlier.shape=NA,alpha=0.85,linewidth=0.6) +
  stat_compare_means(comparisons=list(c("Control", "Case")),
                     method="t.test",label="p.format",
                     size=5.5,tip.length=0.02,step.increase=0.05) +
  facet_wrap(~anno,scales="free_y",ncol=2) +
  scale_fill_manual(values=group_colors) +
  scale_y_continuous(labels=scales::percent_format(accuracy=1),expand=expansion(mult=c(0.08,0.20))) +
  labs(x=NULL,y="Gene annotation rate") +
  theme_classic(base_size=15) +
  theme(axis.text.x=element_text(size=16,face="bold",color="black"),
        axis.text.y=element_text(size=14,color="black"),
        axis.title.y=element_text(size=16,face="bold",margin=margin(r=10)),
        strip.background=element_rect(fill="grey95",color=NA),
        strip.text=element_text(size=17,face="bold",color="black"),
        panel.spacing=unit(0.7,"cm"),
        axis.line=element_line(linewidth=0.6),
        axis.ticks=element_line(linewidth=0.5),
        legend.position="none",plot.margin=margin(10,10,10,10))

print(p)
ggsave("D:/Desktop/HGT/function/figA/FigA_annotation_rate_Case_Control.pdf",p,width=9,height=9)


##====Figure5B=====
##==== Read data ====
## Run from the function_ana project directory.
figc <- "figC/pp_vs_nonpp_pipeline_20261101/code"
matrix_dir <- "figB/layer_cross_species_figB"
out_dir <- "figB/prevalence_recheck"
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

meta <- fread("figC/valid_samples.txt", select=c("sample", "disease"))
setnames(meta, "disease", "Disease")
group_size <- meta[, .(n_samples=.N), by=Disease]
disease_order <- c("Control", sort(setdiff(meta$Disease, "Control")))
disease_labels <- c("Control"="CTL", "Breast Neoplasms"="BRCA", "CRC"="CRC",
                    "NKTCL"="NKTCL", "Neuroblastoma"="NB", "PDAC"="PDAC")

top_n <- 10

##==== Calculate group statistics and draw one heatmap per database ====
for (db in c( "KO","Pfam")) {
  mat <- fread(file.path(matrix_dir, paste0("matrix_", tolower(db), ".long.tsv")))
  mat <- merge(mat[value > 0], meta, by="sample")
  
  ## Overall prevalence counts the union of samples detected in either pool.
  pp_dir <- if (db == "KO") "layer_b1_ko" else "layer_b1_pfam"
  nonpp_dir <- if (db == "KO") "layer_nonpp_ko" else "layer_nonpp_pfam"
  pp <- fread(file.path(figc, pp_dir, paste0("matrix_", tolower(db), ".long.tsv")))
  nonpp <- fread(file.path(figc, nonpp_dir, paste0("matrix_", tolower(db), ".long.tsv")))
  pp <- unique(pp[value > 0 & sample %chin% meta$sample, .(sample, feature)])
  nonpp <- unique(nonpp[value > 0 & sample %chin% meta$sample, .(sample, feature)])
  prev_pp <- pp[, .(prev_pp=.N/nrow(meta)), by=feature]
  prev_nonpp <- nonpp[, .(prev_nonpp=.N/nrow(meta)), by=feature]
  prev_any <- unique(rbind(pp, nonpp))[, .(prev_any=.N/nrow(meta)), by=feature]
  prev <- merge(prev_any, prev_pp, by="feature", all.x=TRUE)
  prev <- merge(prev, prev_nonpp, by="feature", all.x=TRUE)
  prev[is.na(prev_pp), prev_pp := 0]
  prev[is.na(prev_nonpp), prev_nonpp := 0]
  keep <- prev[pmax(prev_pp, prev_nonpp) >= 0.02 & prev_pp >= 0.01 & prev_nonpp >= 0.01, feature]
  if (length(keep) < top_n) stop(db, ": fewer than 10 features after filtering")
  missing_features <- setdiff(keep, mat$feature)
  if (length(missing_features)) stop(db, ": candidates missing from pooled matrix")
  fwrite(data.table(feature=sort(keep)),
         file.path(out_dir, paste0(db, "_candidates.tsv")), sep="\t")
  message(db, ": ", length(keep), " features after prevalence filtering")
  stats <- mat[feature %chin% keep,
               .(total=sum(value), detected=.N), by=.(Disease, feature)]
  grid <- CJ(Disease=disease_order, feature=keep)
  stats <- merge(grid, stats, by=c("Disease", "feature"), all.x=TRUE)
  stats[is.na(total), total := 0]
  stats[is.na(detected), detected := 0L]
  stats <- merge(stats, group_size, by="Disease")
  stats <- stats[, .(Disease, feature, Mean=total/n_samples,
                     Prevalence=detected/n_samples)]
  
  ##==== Select the Top 10 in each disease group ====
  setorder(stats, Disease, -Prevalence, -Mean, feature)
  top <- stats[, head(.SD, top_n), by=Disease]
  selected <- unique(top$feature)
  plot_df <- stats[feature %chin% selected]
  
  fwrite(stats, file.path(out_dir, paste0(db, "_statistics_by_group.tsv")), sep="\t")
  fwrite(top, file.path(out_dir, paste0(db, "_Top10_by_group.tsv")), sep="\t")
  
  feature_order <- plot_df[, .(MaxMean=max(Mean)), by=feature][order(MaxMean), feature]
  plot_df[, feature := factor(feature, levels=feature_order)]
  plot_df[, Disease := factor(Disease, levels=disease_order)]
  top[, feature := factor(feature, levels=feature_order)]
  top[, Disease := factor(Disease, levels=disease_order)]
  plot_df[, Mean_pct := Mean * 100]
  
  ##==== Draw heatmap ====
  p <- ggplot(plot_df, aes(x=Disease, y=feature)) +
    geom_tile(aes(fill=Mean_pct), color="grey85", linewidth=0.3) +
    geom_point(data=top, shape=21, fill="white", color="grey40", size=2, stroke=0.3) +
    scale_fill_viridis_c(option="D", name="Mean proportion (%)") +
    scale_x_discrete(position="bottom", labels=disease_labels) +
    labs(x=NULL, y=NULL) +
    theme_classic(base_family="Arial") +
    theme(axis.text.x=element_text(angle=0, hjust=0.5, size=11),
          axis.text.y=element_text(size=13, family="Arial"),
          axis.ticks=element_blank(), axis.line=element_blank())
  
  print(p)
  ggsave(file.path(out_dir, paste0(db, "_Top10_heatmap.pdf")), p,
         device=grDevices::cairo_pdf, width=8, height=max(6, length(selected)*0.28+2))
}


###====Figure5C====
##==== Parameters ====
result_dir <- "D:/Desktop/HGT/function/figC/pp_vs_nonpp_pipeline_20261101/code/ko_pp_vs_nonpp3/"
padj_cut <- 0.05

##==== Read results ====
C <- read.delim(file.path(result_dir, "pp_vs_nonpp_categories.tsv"),check.names=FALSE)

EN <- c(
  "MGE-移动元件" = "Mobile genetic elements",
  "防御系统" = "Defence systems",
  "ARG-抗生素抗性" = "Antibiotic resistance",
  "定植-黏附" = "Colonization/adhesion",
  "毒力-毒素分泌" = "Virulence/toxin secretion",
  "DNA动态-复制重组修复" = "DNA dynamics/replication/repair",
  "获取-转运" = "Transport",
  "调控-信号" = "Signal transduction",
  "翻译-核糖体" = "Translation / ribosome",
  "运动-孢子" = "Motility / sporulation",
  "代谢酶" = "Metabolic enzymes",
  "其他-未表征" = "Other / uncharacterised"
)

C$label <- unname(EN[C$category])
stopifnot(!anyNA(C$label), !anyDuplicated(C$label),
          all(is.finite(C$log2fc_cat)), all(is.finite(C$padj_main)))
C <- C[order(C$log2fc_cat), ]
C$label <- factor(C$label, levels=C$label)

##==== Direction from the plotted effect and stars from MW FDR ====
C$group <- ifelse(C$padj_main >= 0.05, "Not significant",
                  ifelse(C$log2fc_cat > 0, "P-P", "non-P-P"))
C$stars <- ifelse(C$padj_main < 0.001, "***",
                  ifelse(C$padj_main < 0.01, "**",
                         ifelse(C$padj_main < 0.05, "*", "")))
sig <- subset(C, stars != "")
offset <- diff(range(c(0, C$log2fc_cat))) * 0.025
sig$star_x <- sig$log2fc_cat + ifelse(sig$log2fc_cat >= 0, offset, -offset)
sig$star_hjust <- ifelse(sig$log2fc_cat >= 0, 0, 1)

##==== Horizontal bar plot ====
p <- ggplot(C, aes(x=log2fc_cat, y=label)) +
  geom_vline(xintercept=0, linewidth=0.4, colour="grey35") +
  geom_col(aes(fill=group), width=0.63, orientation="y") +
  geom_text(
    data=sig,
    aes(x=star_x, label=stars, hjust=star_hjust),
    size=8, vjust=0.35
  ) +
  scale_fill_manual(
    values=c("non-P-P"="#246489", "P-P"="#AB462A", "Not significant"="#AAB3BD"),
    breaks=c("non-P-P", "P-P", "Not significant"),
    labels=c("Higher in non-P-P", "Higher in P-P", "Not significant")
  ) +
  scale_x_continuous(expand=expansion(mult=0.13)) +
  scale_y_discrete(expand=expansion(add=0.55)) +
  labs(
    x=expression("Aggregate " * log[2] * " fold change (P-P / non-P-P)"),
    y="",
    fill=NULL
  ) +
  theme_bw(base_size=13) +
  theme(
    axis.line=element_line(colour="black", linewidth=0.5),
    axis.ticks=element_line(colour="black", linewidth=0.45),
    axis.text=element_text(colour="black"),
    axis.title=element_text(face="bold"),
    legend.position="bottom",
    plot.caption=element_text(hjust=0)
  )

print(p)
ggsave("D:/Desktop/HGT/function/figC/FigC_aggregate_log2FC_MWstars_v261123.pdf", p,
       width=9, height=9, device=grDevices::cairo_pdf)


###====Figure5D====
result_dir <- "/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/function_ana/figD/交接包_26到29_2026-11-09/05_output/"

top_pairs <- 20                # Top菌对数量，额外保留pair_concordant
node_size <- 4                 # 节点大小
edge_width <- c(0.5, 3.2)     # 连线粗细范围
edge_color <- "grey55"        # 连线颜色
label_size <- 5               # 菌名字体大小
fig_w <- 12                   # 图片宽度
fig_h <- 8                    # 图片高度

E <- read.delim(file.path(result_dir,"FigD_fim_network_edges_all.tsv"),check.names=FALSE)
EV <- read.delim(file.path(result_dir,"26_fim_from_events.tsv"),check.names=FALSE)

grades <- c("pair_concordant","weak_partial","presence_only","not_in_screened_records")

phylum_cols <- c(
  "Proteobacteria"="#619CFF","Bacteroidota"="#00BA38",
  "Actinobacteriota"="#F8766D","Firmicutes"="#B082CC",
  "Firmicutes_A"="#B082CC","Firmicutes_B"="#B082CC",
  "Desulfobacterota"="#48A9A6","Unclassified"="#BDBDBD"
)

##==== Species节点分类 ====
SN <- dplyr::bind_rows(
  dplyr::transmute(E,ko,species=species_A,phylum=phylum_A,n_events),
  dplyr::transmute(E,ko,species=species_B,phylum=phylum_B,n_events)
) |>
  dplyr::group_by(ko,species,phylum) |>
  dplyr::summarise(n_events=sum(n_events),.groups="drop") |>
  dplyr::arrange(ko,species,dplyr::desc(n_events)) |>
  dplyr::distinct(ko,species,.keep_all=TRUE)

##==== Family网络数据 ====
EV2 <- EV |>
  dplyr::mutate(
    from_family=ifelse(is.na(from_family)|from_family=="","Unclassified",from_family),
    to_family=ifelse(is.na(to_family)|to_family=="","Unclassified",to_family),
    species_A=pmin(from_species,to_species),
    species_B=pmax(from_species,to_species)
  ) |>
  dplyr::left_join(
    dplyr::select(E,ko,species_A,species_B,WAAFLE_grade),
    by=c("ko","species_A","species_B")
  )

EV2$WAAFLE_grade[is.na(EV2$WAAFLE_grade) |
                   !EV2$WAAFLE_grade %in% grades] <- "not_in_screened_records"

F <- EV2 |>
  dplyr::mutate(species_A=pmin(from_family,to_family),
                species_B=pmax(from_family,to_family)) |>
  dplyr::group_by(ko,species_A,species_B) |>
  dplyr::summarise(
    n_events=dplyr::n(),
    n_samples=dplyr::n_distinct(sample),
    n_cohorts=dplyr::n_distinct(cohort),
    WAAFLE_grade=grades[min(match(WAAFLE_grade,grades))],
    .groups="drop"
  ) |>
  dplyr::group_by(ko) |>
  dplyr::mutate(pct_of_ko=100*n_events/sum(n_events)) |>
  dplyr::ungroup()

NF <- dplyr::bind_rows(
  dplyr::transmute(EV2,ko,species=from_family,phylum=from_phylum),
  dplyr::transmute(EV2,ko,species=to_family,phylum=to_phylum)
) |>
  dplyr::count(ko,species,phylum,name="n") |>
  dplyr::arrange(ko,species,dplyr::desc(n)) |>
  dplyr::distinct(ko,species,.keep_all=TRUE)

write.table(F,file.path(result_dir,"FigD_fim_family_network_edges_all.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)

plot_ko <- function(ko,label,level="species",top=top_pairs) {
  
  if(!level %in% c("species","family")) stop("Invalid level")
  
  raw <- if(level=="species") E else F
  nt <- if(level=="species") SN else NF
  
  d <- raw[raw$ko==ko,]
  d <- d[order(-d$n_events,-d$n_samples),]
  d <- d[seq_len(nrow(d))<=top | d$WAAFLE_grade=="pair_concordant",]
  if(nrow(d)==0) stop(paste("No edges:",ko,level))
  
  nd0 <- nt[nt$ko==ko,]
  nd <- data.frame(species=unique(c(d$species_A,d$species_B)))
  nd$phylum <- nd0$phylum[match(nd$species,nd0$species)]
  nd$phylum[is.na(nd$phylum)|nd$phylum==""] <- "Unclassified"
  nd$node_label <- nd$species
  
  if(level=="family") {
    nd$node_label <- ifelse(nd$species=="Unclassified","Unclassified",
                            paste0("f__",sub("^f__","",nd$species)))
  }
  
  ##==== igraph布局：保持原图不变 ====
  d_line <- d[d$species_A!=d$species_B,]
  g <- graph_from_data_frame(d_line[,c("species_A","species_B")],
                             directed=FALSE,vertices=data.frame(name=nd$species))
  
  set.seed(2026)
  xy <- if(vcount(g)>1 && ecount(g)>0) layout_with_fr(g,niter=1200) else layout_in_circle(g)
  
  pos <- data.frame(species=V(g)$name,x=xy[,1],y=xy[,2]) |>
    dplyr::left_join(nd,by="species")
  
  d$x <- pos$x[match(d$species_A,pos$species)]
  d$y <- pos$y[match(d$species_A,pos$species)]
  d$xend <- pos$x[match(d$species_B,pos$species)]
  d$yend <- pos$y[match(d$species_B,pos$species)]
  d_line <- d[d$species_A!=d$species_B,]
  
  ##==== 门水平配色 ====
  plot_cols <- phylum_cols
  extra <- setdiff(unique(pos$phylum),names(plot_cols))
  if(length(extra)>0) {
    plot_cols <- c(plot_cols,
                   setNames(grDevices::hcl.colors(length(extra),"Dark 3"),extra))
  }
  
  ##==== 连线legend ====
  width_max <- max(10,max(raw$pct_of_ko,na.rm=TRUE))
  width_breaks <- c(1,5,10)       # 固定显示1%、5%、10%
  
  ##==== 绘图 ====
  p <- ggplot() +
    geom_segment(
      data=d_line,
      aes(x=x,y=y,xend=xend,yend=yend,linewidth=pct_of_ko),
      colour=edge_color,linetype="solid",lineend="round"
    ) +
    geom_point(
      data=pos,aes(x=x,y=y,fill=phylum),
      shape=21,size=node_size,colour="grey35",stroke=0.35
    ) +
    geom_text_repel(
      data=pos,aes(x=x,y=y,label=node_label),
      size=label_size,
      fontface=if(level=="species") "italic" else "plain",
      colour="black",max.overlaps=Inf,
      box.padding=0.35,point.padding=0.35,
      force=1.5,seed=2026,min.segment.length=0,
      segment.colour="grey75"
    ) +
    scale_linewidth_continuous(
      name="% of KO events",
      limits=c(0,width_max*1.02),
      breaks=width_breaks,
      labels=function(x) paste0(x,"%"),
      range=edge_width
    ) +
    scale_fill_manual(name="Phylum",values=plot_cols,drop=TRUE) +
    guides(
      linewidth=guide_legend(order=1,override.aes=list(colour=edge_color)),
      fill=guide_legend(order=2,override.aes=list(size=node_size))
    ) +
    labs(
      title=paste0(label," (",ko,")"),
      subtitle=paste0("Interspecies HGT; undirected ",level," pairs")
    ) +
    coord_equal(clip="off") +
    theme_void(base_size=12) +
    theme(
      plot.title=element_text(size=16,face="bold",hjust=0.5),
      plot.subtitle=element_text(size=10,hjust=0.5,colour="grey35"),
      legend.position="right",
      legend.title=element_text(size=12,face="bold"),
      legend.text=element_text(size=12,colour="black"),
      legend.key.width=grid::unit(0.7,"cm"),
      legend.key.height=grid::unit(0.35,"cm"),
      legend.spacing.y=grid::unit(0.1,"cm"),
      legend.box.spacing=grid::unit(0.3,"cm"),
      plot.margin=margin(10,10,10,10)
    )
  
  print(p)
  ggsave(file.path(result_dir,paste0("FigD_",label,"_",level,"_network.pdf")),
         p,width=fig_w,height=fig_h)
  
  message(label," / ",level,": ",nrow(pos)," nodes, ",nrow(d)," edges")
}

plot_ko("K07345","fimA","species")
plot_ko("K07347","fimD_related","species")

plot_ko("K07345","fimA","family")
plot_ko("K07347","fimD_related","family")


###====Figure5E Part1====
ROOT <- "/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/function_ana/figE/WAAFLE_validation"
BASE <- file.path(ROOT, "06_文章绘图contig图示")
UHGG <- "/eaas/default/groups/ProHuShiX/home/share/metagenomics_pipeline/Database/UHGG_v2.0.2"

GENE_TABLE <- file.path(ROOT, "02_43KO模块验证/out/gene_table_k141_112253.tsv")
PAF <- file.path(BASE, "out/k141_112253vsref.paf")

GFF_DONOR <- file.path(UHGG, "all_genomes_rep_gff/MGYG000002494.gff")
GFF_RECIP <- file.path(UHGG, "all_genomes_rep_gff/MGYG000002506.gff")

OUT <- file.path(BASE, "out/FigE_three_tracks")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

##==== 基因组信息 ====
SP_DONOR <- "Citrobacter koseri"
SP_RECIP <- "Escherichia coli"

DONOR_SEQID <- "MGYG000002494_50"
DONOR_FIMA_ID <- "MGYG000002494_04361"
DONOR_FIMD_ID <- "MGYG000002494_04359"

RECIP_SEQID <- "MGYG000002506_1"
POST_SEQID <- "k141_112253"

PRE_STATE_CONFIRMED <- FALSE

##==== 扩展范围 ====
DONOR_LEFT_EXT <- 2500
DONOR_RIGHT_EXT <- 9000

PRE_LEFT_EXT <- 9000
PRE_RIGHT_EXT <- 1500

##==== 读取GFF ====
get_attr <- function(x, key) {
  m <- regexec(paste0("(?:^|;)", key, "=([^;]*)"), x, perl=TRUE)
  z <- regmatches(x, m)
  vapply(z, function(t) if(length(t)>1) utils::URLdecode(t[2]) else NA_character_, "")
}

read_gff <- function(path) {
  if(!file.exists(path)) stop("Missing GFF: ", path)
  
  x <- readLines(path, warn=FALSE)
  
  fasta_start <- which(grepl("^##FASTA", x))
  if(length(fasta_start)>0) {x <- x[seq_len(fasta_start[1]-1)]}
  
  x <- x[!grepl("^#", x) & nzchar(x)]
  
  d <- read.delim(text=x, header=FALSE, sep="\t",quote="", comment.char="", fill=TRUE,stringsAsFactors=FALSE)
  
  if(ncol(d)<9) stop("Invalid GFF: ", path)
  
  names(d)[1:9] <- c("seqid","source","type","start","end","score","strand","phase","attributes")
  
  d <- d[d$type=="CDS",]
  d$start <- as.integer(d$start)
  d$end <- as.integer(d$end)
  
  d$id <- get_attr(d$attributes, "ID")
  d$label <- get_attr(d$attributes, "gene")
  
  z <- is.na(d$label) | d$label==""
  d$label[z] <- get_attr(d$attributes[z], "Name")
  
  z <- is.na(d$label) | d$label==""
  d$label[z] <- get_attr(d$attributes[z], "product")
  
  z <- is.na(d$label) | d$label==""
  d$label[z] <- d$id[z]
  
  d[,c("seqid","start","end","strand","id","label")]
}

##====  Recipient after：WAAFLE contig ====
gt <- read.delim(GENE_TABLE,stringsAsFactors=FALSE,check.names=FALSE,na.strings=c("","NA"))

gt$KO <- as.character(gt$KO)
gt$KO[is.na(gt$KO)] <- ""

post <- data.frame(
  track="Recipient_after",
  id=paste0("locus_",gt$idx),
  label=gt$uniref90,
  start=as.integer(gt$start),
  end=as.integer(gt$end),
  strand=gt$strand,
  KO=gt$KO,
  clade=gt$clade,
  stringsAsFactors=FALSE
)

post$label[post$KO=="K07345"] <- "fimA"
post$label[post$KO=="K07347"] <- "K07347-related"
post$label[post$KO=="K00941"] <- "thiD"

post$role <- ifelse(post$KO %in% c("K07345","K07347"),"fim",ifelse(post$clade=="A","candidate_cargo","backbone"))

post$xmin <- post$start
post$xmax <- post$end
post$forward <- post$strand=="+"

##==== PAF比对信息 ====
p <- read.delim(PAF,header=FALSE,sep="\t",quote="",fill=TRUE,stringsAsFactors=FALSE)

p <- p[p$V1==POST_SEQID &p$V6==RECIP_SEQID &p$V5=="-",]

if(nrow(p)==0) stop("No recipient PAF alignment")

p <- p[order(-as.numeric(p$V10)),][1,]

q0 <- as.integer(p$V3)+1
q1 <- as.integer(p$V4)
t0 <- as.integer(p$V8)+1
t1 <- as.integer(p$V9)

##==== Recipient reference ====
r <- read_gff(GFF_RECIP)
r <- r[r$seqid==RECIP_SEQID,]

if(nrow(r)==0) stop("Recipient reference contig not found")

## PAF为负向，图形左侧对应参考较大的基因组坐标
pre_start <- t0-PRE_RIGHT_EXT
pre_end <- t1+PRE_LEFT_EXT

r <- r[r$end>=pre_start &r$start<=pre_end,]

if(nrow(r)==0) stop("No recipient genes in selected window")

pre <- data.frame(
  track="Recipient_before",
  id=r$id,
  label=r$label,
  start=r$start,
  end=r$end,
  strand=r$strand,
  KO="",
  clade="",
  role="recipient_reference",
  stringsAsFactors=FALSE
)

pre$xmin <- q0+(t1-pre$end)
pre$xmax <- q0+(t1-pre$start)

## 参考基因组翻转后，基因方向也需翻转
pre$forward <- pre$strand=="-"

##==== Donor reference ====
d <- read_gff(GFF_DONOR)
d <- d[d$seqid==DONOR_SEQID,]

if(nrow(d)==0) stop("Donor reference contig not found")

fima <- d[d$id==DONOR_FIMA_ID,]
fimd <- d[d$id==DONOR_FIMD_ID,]


donor_min <- min(fima$start,fimd$start)
donor_max <- max(fima$end,fimd$end)

donor_start <- donor_min-DONOR_LEFT_EXT
donor_end <- donor_max+DONOR_RIGHT_EXT

d <- d[d$end>=donor_start &d$start<=donor_end,]

donor <- data.frame(
  track="Donor",
  id=d$id,
  label=d$label,
  start=d$start,
  end=d$end,
  strand=d$strand,
  KO="",
  clade="",
  role="donor_other",
  stringsAsFactors=FALSE)

donor$KO[donor$id==DONOR_FIMA_ID] <- "K07345"
donor$KO[donor$id==DONOR_FIMD_ID] <- "K07347"

donor$label[donor$id==DONOR_FIMA_ID] <- "fimA"
donor$label[donor$id==DONOR_FIMD_ID] <- "fimD"
donor$role[donor$KO!=""] <- "fim"

##==== 供体显示坐标 ====
## 以供体fimA中心对齐WAAFLE contig中的fimA中心
post_fima <- post[post$KO=="K07345",]

if(nrow(post_fima)!=1) {stop("WAAFLE fimA was not uniquely found")}

anchor_d <- mean(c(fima$start,fima$end))
anchor_p <- mean(c(post_fima$start,post_fima$end))

donor$xmin <- donor$start-anchor_d+anchor_p
donor$xmax <- donor$end-anchor_d+anchor_p

donor$forward <- donor$strand=="+"
##==== 合并三条轨道 ====
all <- rbind(donor,pre,post)

all$xmin <- as.numeric(all$xmin)
all$xmax <- as.numeric(all$xmax)

all <- all[order(match(all$track,c("Donor","Recipient_after","Recipient_before")),all$xmin),]

stopifnot(all(all$xmin<=all$xmax))
stopifnot(!anyNA(all$xmin),!anyNA(all$xmax))

write.table(all,file.path(OUT,"FigE_genes_three_tracks.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="")

##==== 输出PAF对应信息 ====
aln <- data.frame(
  query=POST_SEQID,
  reference=RECIP_SEQID,
  q_start=q0,
  q_end=q1,
  t_start=t0,
  t_end=t1,
  strand=as.character(p$V5),
  identity=as.numeric(p$V10)/as.numeric(p$V11),
  recipient_pre_verified=PRE_STATE_CONFIRMED,
  donor_seqid=DONOR_SEQID,
  donor_fima_id=DONOR_FIMA_ID,
  donor_fimd_id=DONOR_FIMD_ID,
  stringsAsFactors=FALSE
)

write.table(aln,file.path(OUT,"FigE_alignment.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

donor_right <- donor[donor$start>donor_max,c("id","label","start","end","strand","xmin","xmax")]

write.table(donor_right,file.path(OUT,"FigE_donor_right_genes.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

recipient_left <- pre[pre$start>t1,c("id","label","start","end","strand","xmin","xmax")]

write.table(recipient_left,file.path(OUT,"FigE_recipient_left_genes.tsv"),sep="\t",row.names=FALSE,quote=FALSE)


###====Figure5E Part2====
ROOT <- "/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/function_ana/figE/WAAFLE_validation"
OUT <- file.path(ROOT, "06_文章绘图contig图示/out/FigE_three_tracks")

g <- read.delim(file.path(OUT, "FigE_genes_three_tracks.tsv"), stringsAsFactors=FALSE, check.names=FALSE)
a <- read.delim(file.path(OUT, "FigE_alignment.tsv"), stringsAsFactors=FALSE)

SP_DONOR <- "Citrobacter koseri"
SP_RECIP <- "Escherichia coli"

FIG_W <- 13.5
FIG_H <- 5.6
FLANK_GAP <- 120

INSIDE_SIZE <- 3.4
OUTSIDE_SIZE <- 3.5

COL <- c(
  "fimA"="#D9534F",
  "fimD-related"="#E49A58",
  "Other clade A"="#E9B0AA",
  "Donor flanking genes"="#B5BEC8",
  "Recipient reference"="#FAF4E9",
  "Recipient backbone"="#95AFC2"
)

##==== 数据整理 ====
g$KO <- as.character(g$KO)
g$KO[is.na(g$KO)] <- ""
g$label[is.na(g$label)] <- ""
g$forward <- as.character(g$forward) %in% c("TRUE","T","1")
g$xmin <- as.numeric(g$xmin)
g$xmax <- as.numeric(g$xmax)

stopifnot(all(c("Donor","Recipient_before","Recipient_after") %in% g$track))
stopifnot(all(g$xmin<=g$xmax))

q0 <- as.numeric(a$q_start[1])
q1 <- as.numeric(a$q_end[1])

post_original <- g[g$track=="Recipient_after",]
pre_original <- g[g$track=="Recipient_before",]

post_start <- min(post_original$xmin)
post_end <- max(post_original$xmax)

##==== 补齐中间左侧参考基因 ====
pre_left <- pre_original[pre_original$xmax<q0,]

shift <- max(pre_left$xmax)-(post_start-FLANK_GAP)

pre_left$xmin <- pre_left$xmin-shift
pre_left$xmax <- pre_left$xmax-shift
pre_left$track <- "Recipient_after"
pre_left$id <- paste0("extended_",pre_left$id)
pre_left$role <- "backbone"
pre_left$KO <- ""
pre_left$clade <- "B"

g$source <- "original"
pre_left$source <- "reference_extension"
g <- rbind(g,pre_left)

##==== 三条轨道 ====
g$y <- c(Donor=3,Recipient_after=2,Recipient_before=1)[g$track]

pre_confirmed <- isTRUE(as.logical(a$recipient_pre_verified[1]))

track_labs <- c(
  Donor=paste0("Donor reference\n",SP_DONOR),
  Recipient_after=paste0("Recipient HGT locus\n",SP_RECIP),
  Recipient_before=if(pre_confirmed) {
    paste0("Recipient before\n",SP_RECIP)
  } else {
    paste0("Recipient reference\n",SP_RECIP)
  }
)

##==== 基因配色 ====
g$fill_group <- "Recipient backbone"

g$fill_group[g$track=="Donor"] <- "Donor flanking genes"
g$fill_group[g$track=="Recipient_before"] <- "Recipient reference"

g$fill_group[g$track=="Recipient_after" &g$role=="candidate_cargo"] <- "Other clade A"

g$fill_group[g$KO=="K07345"] <- "fimA"
g$fill_group[g$KO=="K07347"] <- "fimD-related"

g$fill_group <- factor(g$fill_group,levels=names(COL))

##==== 基因名称 ====
g$gene_label <- sub("^UniRef90_","",g$label)

g$gene_label[g$KO=="K07345"] <- "fimA"
g$gene_label[g$KO=="K07347"] <- "fimD"

g$gene_label[g$track=="Donor" &grepl("^yadV",g$label)] <- "yadV"

g$gene_label[g$track=="Recipient_after" &g$label=="UniRef90_A8AP79"] <- "hypothetical protein"

unknown <- !nzchar(g$gene_label) |
  grepl("^MGYG[0-9]+_[0-9]+$|^ORF_[A-Za-z0-9_]+$",
        g$gene_label) |
  grepl("^hypothetical|^uncharacterized",
        g$gene_label,ignore.case=TRUE)

g$gene_label[unknown] <- "hypothetical protein"

##==== 选择需要标注的基因 ====
g$show_label <- g$track %in% c("Donor","Recipient_before") |
  (g$track=="Recipient_after" &g$source=="original" &g$role %in% c("fim","candidate_cargo"))

g$show_label[tolower(g$gene_label) %in% c("yvoa","kdgk_1")] <- FALSE

g$middle <- (g$xmin+g$xmax)/2

lab <- g[g$show_label & nzchar(g$gene_label),]

##==== 构建灰色同源基因连接带 ====
shades <- list()

## 左侧复制基因与其原始reference基因一一对应
for(i in seq_len(nrow(pre_left))) {
  
  ref_id <- sub("^extended_","",pre_left$id[i])
  j <- match(ref_id,pre_original$id)
  
  if(is.na(j)) next
  
  shades[[length(shades)+1]] <- data.frame(
    group=paste0("left_",i),
    x=c(
      pre_left$xmin[i],
      pre_left$xmax[i],
      pre_original$xmax[j],
      pre_original$xmin[j]
    ),
    y=c(1.86,1.86,1.14,1.14)
  )
}

## 右侧原始HGT contig与reference的PAF匹配区域
post_paf <- post_original[post_original$xmax>=q0 &post_original$xmin<=q1,]

pre_paf <- pre_original[pre_original$xmax>=q0 &pre_original$xmin<=q1,]

if(nrow(pre_paf)>0) {
  
  for(i in seq_len(nrow(post_paf))) {
    
    x0 <- pmax(q0,post_paf$xmin[i],pre_paf$xmin)
    x1 <- pmin(q1,post_paf$xmax[i],pre_paf$xmax)
    overlap <- pmax(0,x1-x0)
    
    j <- which.max(overlap)
    
    if(length(j)==0 || overlap[j]<100) next
    
    ## 只连接实际PAF支持且有足够坐标重叠的区域
    shades[[length(shades)+1]] <- data.frame(
      group=paste0("paf_",i),
      x=c(x0[j],x1[j],x1[j],x0[j]),
      y=c(1.86,1.86,1.14,1.14)
    )
  }
}

shade <- do.call(rbind,shades)

##==== 标签放置位置判断 ====
x_min <- min(g$xmin)-180
x_max <- max(g$xmax)+180

BP_PER_MM <- (x_max-x_min)/(FIG_W*25.4*0.73)

lab$gene_width <- lab$xmax-lab$xmin
lab$text_width <- nchar(lab$gene_label) *INSIDE_SIZE*0.60*BP_PER_MM

lab$inside <- lab$gene_width>=lab$text_width*1.20

lab_in <- lab[lab$inside,]
lab_out <- lab[!lab$inside,]

##==== 长基因：内部标签 ====
lab_in$text_col <- ifelse(lab_in$fill_group=="fimA","white","grey15")

lab_in$text_face <- ifelse(lab_in$gene_label %in% c("fimA","fimD"),"bold.italic","plain")

##==== 短基因：外部标签 ====
lab_out$label_x <- lab_out$middle
lab_out$row <- 0L

lab_out$half_width <- pmax(100,nchar(lab_out$gene_label)*OUTSIDE_SIZE*0.30*BP_PER_MM)

for(tr in c("Donor","Recipient_after","Recipient_before")) {
  
  idx <- which(lab_out$track==tr)
  idx <- idx[order(lab_out$middle[idx])]
  
  row_end <- rep(-Inf,5)
  
  for(j in idx) {
    
    left <- lab_out$middle[j]-lab_out$half_width[j]
    available <- which(left>row_end+100)
    
    if(length(available)>0) {
      k <- available[1]
    } else {
      k <- which.min(row_end)
      lab_out$label_x[j] <- row_end[k]+100+lab_out$half_width[j]
    }
    
    lab_out$row[j] <- k-1L
    row_end[k] <- lab_out$label_x[j]+lab_out$half_width[j]
  }
}

lab_out$label_y <- ifelse(
  lab_out$track=="Recipient_before",
  lab_out$y-0.23-lab_out$row*0.13,
  lab_out$y+0.23+lab_out$row*0.13)

lab_out$text_col <- ifelse(lab_out$gene_label %in% c("fimA","fimD"),"#B8433B","grey25")

lab_out$text_face <- ifelse(lab_out$gene_label %in% c("fimA","fimD"),"bold.italic","plain")

if(nrow(lab_out)>0) {
  x_min <- min(x_min,lab_out$label_x-lab_out$half_width)-80
  x_max <- max(x_max,lab_out$label_x+lab_out$half_width)+80
}

cargo <- data.frame(xmin=1,xmax=2324,ymin=1.88,ymax=2.12)

middle_line <- data.frame(xmin=min(g$xmin[g$track=="Recipient_after"]),xmax=post_end,y=2)

##==== 绘图 ====
p <- ggplot() +
  
  ## 灰色同源连接带
  geom_polygon(
    data=shade,
    aes(x=x,y=y,group=group),
    fill="#A8A8A8",
    alpha=0.32,
    colour=NA
  ) +
  
  ## 候选Clade A区域
  geom_rect(
    data=cargo,
    aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),
    fill="#F4DDDA",
    alpha=0.55,
    colour=NA
  ) +
  
  geom_segment(
    data=middle_line,
    aes(x=xmin,xend=xmax,y=y,yend=y),
    colour="grey65",
    linewidth=0.55
  ) +
  
  geom_gene_arrow(
    data=g,
    aes(
      xmin=xmin,
      xmax=xmax,
      y=y,
      forward=forward,
      fill=fill_group
    ),
    arrowhead_height=grid::unit(5.6,"mm"),
    arrow_body_height=grid::unit(4.7,"mm"),
    arrowhead_width=grid::unit(1.35,"mm"),
    colour="grey40",
    linewidth=0.35
  ) +
  
  ## 长基因标签放内部
  geom_text(
    data=lab_in,
    aes(
      x=middle,
      y=y,
      label=gene_label,
      colour=text_col,
      fontface=text_face
    ),
    size=INSIDE_SIZE,
    show.legend=FALSE
  ) +
  
  ## 外部标签引导线
  geom_segment(
    data=lab_out[
      abs(lab_out$label_x-lab_out$middle)>100,
    ],
    aes(
      x=middle,
      xend=label_x,
      y=y+0.12,
      yend=label_y-0.05
    ),
    colour="grey60",
    linewidth=0.25
  ) +
  
  ## 短基因标签放外部
  geom_text(
    data=lab_out,
    aes(
      x=label_x,
      y=label_y,
      label=gene_label,
      colour=text_col,
      fontface=text_face
    ),
    size=OUTSIDE_SIZE,
    show.legend=FALSE
  ) +
  
  scale_fill_manual(values=COL,drop=FALSE,name=NULL) +
  scale_colour_identity() +
  
  scale_y_continuous(
    breaks=c(3,2,1),
    labels=unname(track_labs[c(
      "Donor","Recipient_after","Recipient_before"
    )]),
    expand=c(0,0)
  ) +
  
  scale_x_continuous(
    breaks=NULL,
    labels=NULL,
    expand=c(0,0)
  ) +
  
  coord_cartesian(
    xlim=c(x_min,x_max),
    ylim=c(0.12,4.10),
    clip="off"
  ) +
  
  labs(
    x=NULL,
    y=NULL,
    title="Genomic context of the fimA-associated HGT locus",
    caption=paste0(
      "Donor: MGYG000002494; recipient: MGYG000002506. ",
      "Grey ribbons indicate reference-derived flank correspondence ",
      "or PAF-aligned genomic intervals. ",
      "The left flank of the middle locus is schematic; ",
      "pink shading highlights the WAAFLE Clade A region (1–2324 bp)."
    )
  ) +
  
  guides(
    fill=guide_legend(
      nrow=2,
      byrow=TRUE,
      keywidth=grid::unit(5.2,"mm"),
      keyheight=grid::unit(3.1,"mm")
    )
  ) +
  
  theme_classic(base_size=14) +
  
  theme(
    plot.title=element_text(
      size=16,face="bold",hjust=0.5,
      margin=margin(b=6)
    ),
    plot.caption=element_text(
      size=9,colour="grey40",hjust=0,
      margin=margin(t=6)
    ),
    axis.text.y=element_text(
      size=11,face="bold",colour="grey20",
      lineheight=0.95,margin=margin(r=8)
    ),
    axis.title=element_blank(),
    axis.text.x=element_blank(),
    axis.ticks=element_blank(),
    axis.line=element_blank(),
    legend.position="top",
    legend.text=element_text(size=10.8),
    legend.key.size=grid::unit(3.5,"mm"),
    legend.spacing.x=grid::unit(2.2,"mm"),
    legend.spacing.y=grid::unit(1,"mm"),
    panel.grid=element_blank(),
    plot.margin=margin(6,8,6,6)
  )

print(p)
ggsave(file.path(OUT, "FigE_fimAD_three_tracks_final.pdf"), p, width=FIG_W, height=FIG_H, bg="white")




