#!/usr/bin/env Rscript
# =============================================================================
# 05_export_tables.R -- supplementary-table style exports
# =============================================================================
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
repo <- normalizePath(file.path(script_dir, ".."))
for (f in list.files(file.path(repo, "R"), pattern = "\\.R$", full.names = TRUE)) source(f)
setwd(repo)

suppressPackageStartupMessages(library(optparse))
opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", default = "config/config.yml"),
  make_option("--outdir", default = NULL))))
cfg <- load_config(opt$config)
if (!is.null(opt$outdir)) cfg$project$outdir <- opt$outdir

outdir <- file.path(cfg$project$outdir, "05_tables")
ensure_dir(outdir)
init_log(file.path(cfg$project$outdir, "logs", "05_export_tables.log"))

meta_path <- file.path(cfg$project$outdir, "04_meta", "meta_genus.csv")
if (!file.exists(meta_path)) meta_path <- file.path(cfg$project$outdir, "04_meta", "meta_phylum.csv")
if (!file.exists(meta_path)) die("no meta result found in ", file.path(cfg$project$outdir, "04_meta"))

res <- readr::read_csv(meta_path, show_col_types = FALSE)
res <- res[res$k >= cfg_get(cfg, "analysis", "min_k", default = 2), , drop = FALSE]
res <- res[order(res$P_val), ]

if (isTRUE(cfg_get(cfg, "export", "flip_sign_for_table", default = FALSE))) {
  log_info("export.flip_sign_for_table = true -> SMD sign flipped (positive = higher in non-responders)")
  tmp <- res$SMD; res$SMD <- -tmp
  lo <- res$CI_lower; hi <- res$CI_upper
  res$CI_lower <- -hi; res$CI_upper <- -lo
}

tab <- res[, c("pair", "k", "SMD", "CI_lower", "CI_upper", "P_val", "I2", "P_het",
               "Method", "FDR", "Het_Cohort", "I2_without")]
write_csv_safe(tab, file.path(outdir, "TableS8_ICI_genus_meta.csv"))
log_info(sprintf("TableS8: %d pairs, %d with P < 0.05, %d with FDR < 0.05",
                 nrow(tab), sum(tab$P_val < 0.05), sum(tab$FDR < 0.05)))

cc_path <- cfg_get(cfg, "inputs", "cc_pair_meta")
if (!is.null(cc_path) && file.exists(cc_path)) {
  cc <- read_table_any(cc_path)
  names(cc)[names(cc) == "tax_pair"] <- "pair"
  assert_cols(cc, c("pair", "CC_SMD", "CC_P"), "cc_pair_meta")
  shared <- merge(cc[, c("pair", "CC_SMD", "CC_P")],
                  res[, c("pair", "SMD", "P_val")], by = "pair")
  names(shared)[names(shared) == "SMD"] <- "ICI_SMD"
  write_csv_safe(shared, file.path(outdir, "TableS8_Fig4C_subset.csv"))
  log_info(sprintf("Fig4C subset: %d pairs shared with the case-control table", nrow(shared)))
} else {
  log_info("inputs.cc_pair_meta not provided -> Fig 4C subset table skipped")
}
