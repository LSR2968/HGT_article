rm(list=ls())
setwd("/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/meta/case_control/")

library(data.table)
library(readr)
library(stringr)
library(dplyr)
library(tidyr)


load("./data/meta_with_acc20261013.RData")


anno_file <- '/eaas/default/groups/ProHuShiX/home/share/metagenomics_pipeline/Database/UHGG_v2.0.2/genomes-all_metadata_v2.0.2.tsv'
link_file <- '/eaas/default/groups/ProHuShiX/home/share/lsr/UHGGv2_to_MPA4.tsv'


anno <- fread(anno_file)
link <- read_tsv(link_file, comment = '#', col_names = FALSE, show_col_types = FALSE)
stopifnot(!anyDuplicated(anno$Genome))
lineage_dict <- setNames(as.character(anno$Lineage), anno$Genome)

clean_tax <- function(lineage_str, lvl) {
  x <- vapply(strsplit(as.character(lineage_str), ';', fixed = TRUE),
              function(z) if (length(z) >= lvl) z[lvl] else NA_character_, character(1))
  x <- trimws(sub('^[a-z]__', '', trimws(x)))
  x[is.na(x) | x == '' | tolower(x) %in% c('unclassified', 'unknown', 'na')] <- NA_character_
  x
}

ncbi_df <- link %>% 
  transmute(Bin = trimws(as.character(X1)),
            NCBI_Phylum = str_match(X2, '(?:^|[|:])p__([^|:]+)')[, 2],
            NCBI_Genus = str_match(X2, '(?:^|[|:])g__([^|:]+)')[, 2]) %>% 
  distinct()
if (anyDuplicated(ncbi_df$Bin)) stop('同一个Bin有多条目标映射，请先按原始距离确定唯一候选。')

mapping_df <- tibble(Bin = names(lineage_dict), 
                     UHGG_Phylum = clean_tax(lineage_dict, 2),
                     UHGG_Genus = clean_tax(lineage_dict, 6)) %>% 
  left_join(ncbi_df, by = 'Bin')


for (nm in c('NCBI_Phylum', 'NCBI_Genus')) {
  mapping_df[[nm]] <- trimws(mapping_df[[nm]])
  mapping_df[[nm]][is.na(mapping_df[[nm]]) | tolower(mapping_df[[nm]]) %in% c('', 'unclassified', 'unknown', 'na')] <- NA_character_
}
stopifnot('Proteobacteria' %in% mapping_df$UHGG_Phylum)

##==== 提取HGT pair ====
file_path <- "/eaas/default/groups/public_cluster/home/share/PublicData/MGSdata/PanCancerData/PRJCA010329/localHGT/CRR527328/CRR527328.acc.csv"
extract_acc <- function(file_path, ref_dict) {
  if (is.na(file_path) || !file.exists(file_path)) stop('文件不存在')
  acc_data <- read_csv(file_path, comment = '#', col_types = cols(.default = 'c'), show_col_types = FALSE, progress = FALSE)
  
  if (nrow(problems(acc_data)) > 0) stop('CSV解析异常')
  acc_data <- acc_data %>% 
    dplyr::mutate(cross_split_reads = suppressWarnings(as.numeric(cross_split_reads)),
                  from_gen = sub('_[^_]+$', '', from_ref), 
                  to_gen = sub('_[^_]+$', '', to_ref)) %>%
    dplyr::filter(is.finite(cross_split_reads), cross_split_reads >= 2, from_gen != to_gen)
  
  if (!nrow(acc_data)) return(NULL)
  total_bkp <- nrow(acc_data)
  fi <- match(acc_data$from_gen, mapping_df$Bin)
  ti <- match(acc_data$to_gen, mapping_df$Bin)
  
  res <- tibble(from_phylum = clean_tax(ref_dict[acc_data$from_gen], 2),
                to_phylum = clean_tax(ref_dict[acc_data$to_gen], 2),
                from_genus = clean_tax(ref_dict[acc_data$from_gen], 6),
                to_genus = clean_tax(ref_dict[acc_data$to_gen], 6),
                ncbi_from_phylum = mapping_df$NCBI_Phylum[fi], 
                ncbi_to_phylum = mapping_df$NCBI_Phylum[ti],
                ncbi_from_genus = mapping_df$NCBI_Genus[fi], 
                ncbi_to_genus = mapping_df$NCBI_Genus[ti],
                split_reads = acc_data$cross_split_reads) %>%
    dplyr::mutate(is_intra_proteo = from_phylum %in% 'Proteobacteria' & 
                    to_phylum %in% 'Proteobacteria') %>%
    dplyr::group_by(across(-split_reads)) %>%
    dplyr::summarise(cross_split_reads_count = sum(split_reads), 
                     n_breakpoint_pairs = n(), .groups = 'drop') %>%
    dplyr::mutate(freq_by_reads = n_breakpoint_pairs / total_bkp)
  
  list(data = res, bins = unique(c(acc_data$from_gen, acc_data$to_gen)))
}


##==== 批量提取 ====
valid_samples$TargetID <- as.character(valid_samples$TargetID)
stopifnot(!anyNA(valid_samples$TargetID), !anyDuplicated(valid_samples$TargetID))

all_res <- list(); used_bins <- list()
for (i in seq_len(nrow(valid_samples))) {
  sid <- valid_samples$TargetID[i]
  tmp <- extract_acc(valid_samples$primary_path[i], lineage_dict)
  if (is.null(tmp)) {
    cat("跳过样本:",sid,"\n")
    next
  }
  all_res[[sid]] <- tmp$data %>% mutate(TargetID = sid)
  used_bins[[sid]] <- tmp$bins
  if (i %% 50 == 0 || i == nrow(valid_samples)) cat(sprintf('已处理%d/%d\n', i, nrow(valid_samples)))
}

all_acc_genus <- bind_rows(all_res)
valid_ids <- valid_samples$TargetID

dir.create('./data/261025/', recursive = TRUE, showWarnings = FALSE)
save(all_acc_genus, used_bins, valid_ids, file = './data/261025/all_acc_genus.RData')
saveRDS(all_acc_genus, file = './data/261025/all_acc_genus.rds')

##==== pair汇总及转宽矩阵：pmin/pmax无向排序，A&B与B&A合并 ==== 
sum_pair <- function(data, col_A, col_B, raw = FALSE) {
  a <- data[[col_A]]; b <- data[[col_B]]
  if (raw) { a[is.na(a)] <- 'Unclassified'; b[is.na(b)] <- 'Unclassified' }
  
  tibble(TargetID = data$TargetID, tax_A = pmin(a, b), tax_B = pmax(a, b), # 无向拼接
         cross_split_reads_count = data$cross_split_reads_count, 
         n_breakpoint_pairs = data$n_breakpoint_pairs,
         freq_by_reads = data$freq_by_reads) %>%
    filter(!is.na(tax_A), !is.na(tax_B)) %>% 
    dplyr::group_by(TargetID, tax_A, tax_B) %>% 
    dplyr::summarise(cross_split_reads_count = sum(cross_split_reads_count), 
                     n_breakpoint_pairs = sum(n_breakpoint_pairs),
                     freq_by_reads = sum(freq_by_reads), .groups = 'drop') %>% 
    mutate(tax_pair = paste(tax_A, tax_B, sep = '&'))
}

make_matrix <- function(data, ids, value = 'freq_by_reads') {
  base <- tibble(TargetID = ids)
  if (!nrow(data)) return(base)
  
  wide <- data %>% dplyr::select(TargetID, tax_pair, all_of(value)) %>%
    pivot_wider(names_from = tax_pair, values_from = all_of(value), values_fill = 0)
  
  left_join(base, wide, by = 'TargetID') %>% mutate(across(-TargetID, ~ replace_na(.x, 0)))
}

all_acc_phylum <- sum_pair(all_acc_genus, 'from_phylum', 'to_phylum', raw = TRUE)
all_acc_genus_full <- sum_pair(all_acc_genus, 'from_genus', 'to_genus', raw = TRUE)
proteo_acc_genus <- sum_pair(filter(all_acc_genus, is_intra_proteo), 'from_genus', 'to_genus', raw = TRUE)

save(all_acc_phylum,file = "./data/261025/all_acc_phylum.RData")
save(all_acc_genus_full,file="./data/261025/all_acc_genus_full.RData")
save(proteo_acc_genus,file="./data/261025/proteo_acc_genus.RData")

phylum_freq_matrix <- make_matrix(all_acc_phylum, valid_ids)
genus_freq_matrix <- make_matrix(all_acc_genus_full, valid_ids)
proteo_freq_matrix <- make_matrix(proteo_acc_genus, valid_ids)

write_csv(phylum_freq_matrix, file.path("./data/261025/", '1_Phylum_freq_raw.csv')) ## raw phylum matrix
write_csv(genus_freq_matrix, file.path("./data/261025/", '2_Genus_freq_raw.csv')) ## raw genus matrix
write_csv(proteo_freq_matrix, file.path("./data/261025/", '3_PP_Genus_freq_raw.csv'))  ## raw P-P genus matrix


########################
####===== 丰度矫正 =====
########################

out_dir <- './data/261025/'

## 未筛检出率的两个mpa矩阵
mpa_genus_file <- './Model/ModelData/mpa/genus/mpa_genus_matrix_raw261014.csv'
mpa_phylum_file <- './Model/ModelData/mpa/phylum/mpa_phylum_matrix_raw261014.csv'
mpa_id_col <- 'TargetID'      # valid_samples中，与MetaPhlAn文件RunID对应的列
min_abun <- 1e-6           # 已知MPA菌名但缺丰度列，以及数值小于该值时，暂用此下限
genus_cutoff <- 0.1        # 原始属对先筛检出率，再映射、校正、归一化


##==== 1. 读取MPA属丰度矩阵；不筛检出率版 ====
mpa_mat <- read.csv(mpa_genus_file, row.names = 'RunID', check.names = FALSE)
mpa_mat[] <- lapply(mpa_mat, as.numeric)
mpa_mat <- mpa_mat[match(valid_samples$TargetID,rownames(mpa_mat)), , drop = FALSE]

all(rownames(mpa_mat)==valid_samples$TargetID)


##==== 2. genus pair矩阵先筛>=5%检出率；矩阵3不筛 ====
genus_freq_matrix <- read.csv("./data/261025/2_Genus_freq_raw.csv",row.names = 'TargetID', check.names = FALSE)
genus_freq_matrix_05pre <- genus_freq_matrix[,colSums(genus_freq_matrix != 0)>0.05*nrow(genus_freq_matrix)]
genus_freq_matrix_10pre <- genus_freq_matrix[,colSums(genus_freq_matrix != 0)>0.1*nrow(genus_freq_matrix)]

## 0.05pre genus matrix UHGG 
write_csv(tibble::rownames_to_column(genus_freq_matrix_05pre, "TargetID"),file.path(out_dir, '4_Genus_freq_05pre_UHGG.csv'))
## 0.1pre genus matrix UHGG 
write_csv(tibble::rownames_to_column(genus_freq_matrix_10pre, "TargetID"),file.path(out_dir, '4_Genus_freq_10pre_UHGG.csv'))

# 给原始长表补上UHGG属对名称，和矩阵2中的pair名对应
all_acc_genus <- readRDS("./data/261025/all_acc_genus.rds")
all_acc_genus <- all_acc_genus[all_acc_genus$TargetID%in%valid_samples$TargetID,]

genus_data <- all_acc_genus
genus_data$from_genus[is.na(genus_data$from_genus)] <- 'Unclassified'
genus_data$to_genus[is.na(genus_data$to_genus)] <- 'Unclassified'
genus_data$uhgg_pair <- paste(pmin(genus_data$from_genus, genus_data$to_genus),
                              pmax(genus_data$from_genus, genus_data$to_genus), sep = '&')


### 0.05pre genus pair
genus_data_05filtered <- genus_data[genus_data$uhgg_pair %in% colnames(genus_freq_matrix_05pre), ,drop=F] 
length(unique(genus_data_05filtered$uhgg_pair)) # 973
### 0.1pre genus pair
genus_data_10filtered <- genus_data[genus_data$uhgg_pair %in% colnames(genus_freq_matrix_10pre), ,drop=F]
length(unique(genus_data_10filtered$uhgg_pair)) # 438
### all P-P genus pair
proteo_data <- genus_data[genus_data$is_intra_proteo, ] 
length(unique(proteo_data$uhgg_pair)) 


##==== 3. 按MPA菌名汇总；不知道MPA菌名的记录单独保存 ====
unmapped_genus <- genus_data_filtered %>%
  filter(is.na(ncbi_from_genus) | is.na(ncbi_to_genus))
unmapped_proteo <- proteo_data %>%
  filter(is.na(ncbi_from_genus) | is.na(ncbi_to_genus))

# write_csv(unmapped_genus, file.path(out_dir, 'Genus_unmapped_records.csv'))
# write_csv(unmapped_proteo, file.path(out_dir, 'PP_unmapped_records.csv'))

# 排除未知MPA菌名，按无向MPA属对合并频率
genus_05mapped <- sum_pair(genus_data_05filtered, 'ncbi_from_genus', 'ncbi_to_genus')
genus_10mapped <- sum_pair(genus_data_10filtered, 'ncbi_from_genus', 'ncbi_to_genus')
pp_mapped <- sum_pair(proteo_data, 'ncbi_from_genus', 'ncbi_to_genus')

##==== 4. 已知MPA菌名但丰度矩阵缺列：暂用1e-6 ====
genus_mapped <- genus_10mapped 

missing_taxa <- setdiff(unique(c(genus_mapped$tax_A, genus_mapped$tax_B,
                                 pp_mapped$tax_A, pp_mapped$tax_B)), colnames(mpa_mat)) 

# write_csv(data.frame(MPA_Genus = missing_taxa),file.path(out_dir, 'MPA_missing_columns.csv'))

for (tax in missing_taxa) mpa_mat[[tax]] <- min_abun
mpa_mat <- as.matrix(mpa_mat)


##==== 5. 全局属对：匹配两端丰度，计算校正分数 ====
genus_adj <- as.data.frame(genus_mapped)

genus_adj$abunA <- mpa_mat[cbind(match(genus_adj$TargetID, rownames(mpa_mat)),
                                 match(genus_adj$tax_A, colnames(mpa_mat)))]
genus_adj$abunB <- mpa_mat[cbind(match(genus_adj$TargetID, rownames(mpa_mat)),
                                 match(genus_adj$tax_B, colnames(mpa_mat)))]
all(genus_adj$TargetID%in%rownames(mpa_mat))

if (anyNA(genus_adj$abunA) || anyNA(genus_adj$abunB)) stop('属对丰度匹配出现NA。')

genus_adj$adj_score <- genus_adj$freq_by_reads /
  sqrt(pmax(genus_adj$abunA, min_abun) * pmax(genus_adj$abunB, min_abun))

# 保留尚未归一化的整个矩阵，便于核对
genus_adj_score <- make_matrix(genus_adj, valid_samples$TargetID, 'adj_score')


##==== 6. 全局属对：最后按样本归一化，得到矩阵4 ====
total_score <- rowSums(as.matrix(genus_adj_score[, -1])) 

which(total_score==0);which(is.na(total_score))
# 筛选或映射后全零的样本无法归一化为和为1，单独记录
zero_genus_ids <- valid_samples$TargetID[total_score == 0 | is.na(total_score)] ## "SRR6915098" "HC320" 
# write_csv(data.frame(TargetID = zero_genus_ids),file.path(out_dir, 'Genus_zero_after_filter_mapping.csv'))

final_adj_genus_matrix <- as.data.frame(genus_adj_score[!is.na(total_score), ])
final_adj_genus_matrix[, -1] <- sweep(as.matrix(final_adj_genus_matrix[, -1, drop = FALSE]),1, total_score[!is.na(total_score)], '/')

write_csv(final_adj_genus_matrix,file.path(out_dir, '5_Genus_adj_freq_10pre_NCBI.csv')) ## 丰度矫正后的genus freq

##==== 7. P-P属对：直接校正，不筛检出率、不归一化 ====
proteo_adj <- as.data.frame(pp_mapped)

proteo_adj$abunA <- mpa_mat[cbind(match(proteo_adj$TargetID, rownames(mpa_mat)),
                                  match(proteo_adj$tax_A, colnames(mpa_mat)))]
proteo_adj$abunB <- mpa_mat[cbind(match(proteo_adj$TargetID, rownames(mpa_mat)),
                                  match(proteo_adj$tax_B, colnames(mpa_mat)))]

if (anyNA(proteo_adj$abunA) || anyNA(proteo_adj$abunB)) stop('P-P属对丰度匹配出现NA。')

proteo_adj$adj_score <- proteo_adj$freq_by_reads /
  sqrt(pmax(proteo_adj$abunA, min_abun) * pmax(proteo_adj$abunB, min_abun))

# 指原来有P-P记录，但映射到MPA后连一条P-P记录都没剩下的样本
unmapped_pp_ids <- setdiff(unique(proteo_data$TargetID), unique(pp_mapped$TargetID))
pp_ids <- valid_samples$TargetID[!valid_samples$TargetID %in% unmapped_pp_ids] 

# write_csv(data.frame(TargetID = unmapped_pp_ids),file.path(out_dir, 'PP_all_records_unmapped.csv'))

# 原本没有P-P记录的样本仍然保留，整行为0
final_adj_pp_matrix <- make_matrix(proteo_adj, pp_ids, 'adj_score')

write_csv(final_adj_pp_matrix,file.path(out_dir, '6_PP_Genus_adj_NCBI.csv')) ##### P-P丰度矫正后的freq


##==== 8. 门水平：不筛检出率，丰度校正后按样本归一化 ====
mpa_phylum <- read.csv(mpa_phylum_file, row.names = 'RunID', check.names = FALSE)
mpa_phylum[] <- lapply(mpa_phylum, as.numeric)
mpa_phylum <- mpa_phylum[match(valid_samples$TargetID,rownames(mpa_phylum)), , drop = FALSE]

all(rownames(mpa_phylum)==valid_samples$TargetID)

# 从完整原始长表出发，按MPA门名汇总无向pair，不筛检出率
phylum_mapped <- sum_pair(all_acc_genus, 'ncbi_from_phylum', 'ncbi_to_phylum')

# 未知MPA门名的记录单独保存；sum_pair默认不保留这些记录
unmapped_phylum <- all_acc_genus %>% filter(is.na(ncbi_from_phylum) | is.na(ncbi_to_phylum))
# write_csv(unmapped_phylum, file.path(out_dir, 'Phylum_unmapped_records.csv'))

# 已知MPA门名但丰度表缺列：与属水平采用同样的1e-6处理
missing_phylum <- setdiff(unique(c(phylum_mapped$tax_A, phylum_mapped$tax_B)),colnames(mpa_phylum))
# write_csv(data.frame(MPA_Phylum = missing_phylum), file.path(out_dir, 'MPA_missing_phylum_columns.csv'))

for (tax in missing_phylum) mpa_phylum[[tax]] <- min_abun
mpa_phylum <- as.matrix(mpa_phylum)

# 匹配同一样本中两端门的丰度
phylum_adj <- as.data.frame(phylum_mapped)
phylum_adj$abunA <- mpa_phylum[cbind(match(phylum_adj$TargetID, rownames(mpa_phylum)),
                                     match(phylum_adj$tax_A, colnames(mpa_phylum)))]
phylum_adj$abunB <- mpa_phylum[cbind(match(phylum_adj$TargetID, rownames(mpa_phylum)),
                                     match(phylum_adj$tax_B, colnames(mpa_phylum)))]

if (anyNA(phylum_adj$abunA) || anyNA(phylum_adj$abunB)) stop('门水平丰度匹配出现NA。')

# 原始HGT频率除以两端门丰度的几何均值
phylum_adj$adj_score <- phylum_adj$freq_by_reads /
  sqrt(pmax(phylum_adj$abunA, min_abun) * pmax(phylum_adj$abunB, min_abun))

# 保留校正后、尚未归一化的整体矩阵
phylum_adj_score <- make_matrix(phylum_adj, valid_samples$TargetID, 'adj_score')
phylum_total_score <- rowSums(as.matrix(phylum_adj_score[, -1]))

# 全部无法映射的样本不能归一化为1，记录后排除
zero_phylum_ids <- valid_samples$TargetID[phylum_total_score == 0] ## 无
# write_csv(data.frame(TargetID = zero_phylum_ids),file.path(out_dir, 'Phylum_zero_after_mapping.csv'))

# 按样本归一化，得到门水平校正频率矩阵
final_adj_phylum_matrix <- as.data.frame(phylum_adj_score[phylum_total_score > 0, ])
final_adj_phylum_matrix[, -1] <- sweep( as.matrix(final_adj_phylum_matrix[, -1, drop = FALSE]),1, phylum_total_score[phylum_total_score > 0], '/')

write_csv(final_adj_phylum_matrix, file.path(out_dir, '7_Phylum_adj_freq_NCBI.csv'))






