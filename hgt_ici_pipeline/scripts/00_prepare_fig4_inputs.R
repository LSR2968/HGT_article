#!/usr/bin/env Rscript
# =============================================================================
# 00_prepare_fig4_inputs.R -- convert study exports into canonical inputs
#
#   Writes to <outdir>/inputs/:
#     phylum_long.csv           sample_id, from, to, n_pairs          (Fig 4B/4D/4E)
#     cc_pair_meta.csv          pair, CC_SMD, CC_P[, ICI_SMD]         (Fig 4C)
#     longitudinal_delta.csv    pair, mean_delta_R, mean_delta_NR, P_val (Fig 4F)
#
#   Usage:
#     Rscript scripts/00_prepare_fig4_inputs.R \
#        --therapy  $HGT_THERAPY \
#        --xlsx     SupplementaryTables.xlsx \
#        --routeb   ts3_CC_vs_ICI_genus_shared_newCC_routeB.csv \
#        --outdir   results_fig4
# =============================================================================
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
repo <- normalizePath(file.path(script_dir, ".."))
for (f in list.files(file.path(repo, "R"), pattern = "\\.R$", full.names = TRUE)) source(f)
setwd(repo)

suppressPackageStartupMessages(library(optparse))
opt <- parse_args(OptionParser(option_list = list(
  make_option("--therapy", default = Sys.getenv("HGT_THERAPY")),
  make_option("--xlsx",    default = ""),
  make_option("--routeb",  default = ""),
  make_option("--longi",   default = Sys.getenv("HGT_LONGI")),
  make_option("--traj-project", default = "PRJNA505228"),
  make_option("--outdir",  default = "results_fig4"))))
cfg <- list(project = list(outdir = opt$outdir))
indir <- file.path(opt$outdir, "inputs")
ensure_dir(indir)
init_log(file.path(opt$outdir, "logs", "00_prepare_fig4_inputs.log"))

## ---- 1. phylum-level pair counts (long table) -------------------------------
f_phy <- file.path(opt$therapy, "data", "all_acc_PhylumV2.rds")
if (file.exists(f_phy)) {
  d <- readRDS(f_phy)
  assert_cols(d, c("TargetID", "tax_pair", "number"), "all_acc_PhylumV2.rds")
  ab <- strsplit(as.character(d$tax_pair), "_to_", fixed = TRUE)
  long <- data.frame(sample_id = as.character(d$TargetID),
                     from = vapply(ab, `[`, character(1), 1),
                     to   = vapply(ab, `[`, character(1), 2),
                     n_pairs = as.numeric(d$number),
                     stringsAsFactors = FALSE)
  write_csv_safe(long, file.path(indir, "phylum_long.csv"))
  log_info(sprintf("phylum_long.csv: %d rows, %d samples, %d pairs",
                   nrow(long), length(unique(long$sample_id)),
                   length(unique(paste(long$from, long$to)))))
} else {
  log_warn("phylum rds not found: ", f_phy)
}

## ---- 2. case-control pair meta (Table S5) + optional route B ICI meta ------
if (nzchar(opt$xlsx) && file.exists(opt$xlsx)) {
  cc <- as.data.frame(readxl::read_excel(opt$xlsx, sheet = "TableS5_Case_genus_meta"))
  cc$pair <- gsub("&", "_to_", cc$tax_pair, fixed = TRUE)
  out <- data.frame(pair = cc$pair, CC_SMD = cc$SMD, CC_P = cc$P_val, stringsAsFactors = FALSE)
  if (nzchar(opt$routeb) && file.exists(opt$routeb)) {
    rb <- read_table_any(opt$routeb)
    out <- merge(out, rb[, c("tax_pair", "ICI_SMD")], by.x = "pair", by.y = "tax_pair", all.x = TRUE)
  }
  write_csv_safe(out, file.path(indir, "cc_pair_meta.csv"))
  log_info(sprintf("cc_pair_meta.csv: %d pairs (%d with ICI_SMD)",
                   nrow(out), sum(!is.na(out$ICI_SMD))))
}

## ---- 3. longitudinal deltas (Table S9) ---------------------------------------
if (nzchar(opt$xlsx) && file.exists(opt$xlsx)) {
  sheets <- readxl::excel_sheets(opt$xlsx)
  sh <- intersect(c("TableS9_ICI_genus_pair_delta", "TableS10_ICI_genus_pair_delta"), sheets)
  if (length(sh)) {
    ld <- as.data.frame(readxl::read_excel(opt$xlsx, sheet = sh[1]))
    out <- data.frame(pair = gsub("&", "_to_", ld$tax_pair, fixed = TRUE),
                      mean_delta_R = ld$mean_delta_R, mean_delta_NR = ld$mean_delta_NR,
                      P_val = ld$P_val, stringsAsFactors = FALSE)
    write_csv_safe(out, file.path(indir, "longitudinal_delta.csv"))
    log_info(sprintf("longitudinal_delta.csv: %d pairs", nrow(out)))
  } else log_warn("no TableS9 sheet found in ", opt$xlsx)
}

## ---- 4. longitudinal per-sample pair detail (Fig 4G) ------------------------
if (nzchar(opt$longi)) {
  f_lp <- file.path(opt$longi, "genus_pair_detail.csv")
  f_map <- file.path(opt$longi, "data_longi", "genus_phylum_map.tsv")
  if (file.exists(f_lp) && file.exists(f_map)) {
    pd <- readr::read_csv(f_lp, show_col_types = FALSE)
    mp <- readr::read_tsv(f_map, show_col_types = FALSE)
    prot <- mp$genus[mp$phylum == "Proteobacteria"]
    d <- pd[pd$donor %in% prot & pd$recipient %in% prot, , drop = FALSE]
    d <- d[d$ProjectID == opt$`traj-project`, , drop = FALSE]
    agg <- stats::aggregate(proportion ~ RunID + Patient_ID + nominal_days + Response, data = d, FUN = sum)
    ## paired patients only: at least 2 distinct time points
    ntp <- tapply(agg$nominal_days, agg$Patient_ID, function(x) length(unique(x)))
    agg <- agg[agg$Patient_ID %in% names(ntp)[ntp >= 2], , drop = FALSE]
    out <- data.frame(patient = agg$Patient_ID, days = agg$nominal_days,
                      group = agg$Response, pair = "Proteobacteria_to_Proteobacteria",
                      value = agg$proportion, stringsAsFactors = FALSE)
    write_csv_safe(out, file.path(indir, "trajectory_long.csv"))
    log_info(sprintf("trajectory_long.csv: %d samples, %d paired patients (%s)",
                     nrow(out), length(unique(out$patient)), opt$`traj-project`))
  } else log_warn("Fig 4G inputs not found under ", opt$longi)
}
log_info("done -> ", indir)
