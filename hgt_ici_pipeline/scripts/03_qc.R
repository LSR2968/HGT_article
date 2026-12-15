#!/usr/bin/env Rscript
# =============================================================================
# 03_qc.R -- sample depth QC, pair detection filter, sample flow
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

outdir <- file.path(cfg$project$outdir, "03_qc")
ensure_dir(outdir)
init_log(file.path(cfg$project$outdir, "logs", "03_qc.log"))

meta <- readRDS(file.path(cfg$project$outdir, "02_preprocess", "sample_meta.rds"))
min_total <- cfg_get(cfg, "analysis", "min_total_counts", default = 10)
levels <- sub("^pair_counts_(.*)\\.rds$", "\\1",
              list.files(file.path(cfg$project$outdir, "02_preprocess"), pattern = "^pair_counts_"))

flows <- list()
for (level in levels) {
  counts <- readRDS(file.path(cfg$project$outdir, "02_preprocess", paste0("pair_counts_", level, ".rds")))
  sq <- sample_qc(counts, meta, cfg)
  write_csv_safe(sq, file.path(outdir, paste0("sample_qc_", level, ".csv")))

  keep_s <- sq$sample_id[sq$pass_depth]
  if (!length(keep_s)) die("no sample passes min_total_counts = ", min_total)

  counts_f <- counts[keep_s, , drop = FALSE]
  fp <- filter_pairs(counts_f, cfg)
  write_csv_safe(fp$pair_qc, file.path(outdir, paste0("pair_qc_", level, ".csv")))

  prop_f <- fp$prop
  meta_f <- meta[match(rownames(prop_f), meta$sample_id), , drop = FALSE]
  saveRDS(prop_f, file.path(outdir, paste0("pair_prop_filt_", level, ".rds")))
  saveRDS(meta_f, file.path(outdir, "sample_meta_filt.rds"))

  flows[[level]] <- data.frame(level = level, qc_flow(meta, counts, cfg), stringsAsFactors = FALSE)

  log_info(sprintf("%s: %d/%d samples pass depth; %d/%d pairs pass detection; final matrix %d x %d",
                   level, length(keep_s), nrow(counts), sum(fp$pair_qc$keep), ncol(counts),
                   nrow(prop_f), ncol(prop_f)))
}
flow <- do.call(rbind, flows)
write_csv_safe(flow, file.path(outdir, "flow.csv"))
print(flow[flow$level == flow$level[1], c("step", "n")])
log_info("QC finished -> ", outdir)
