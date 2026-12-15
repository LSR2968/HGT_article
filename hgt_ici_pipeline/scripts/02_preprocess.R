#!/usr/bin/env Rscript
# =============================================================================
# 02_preprocess.R -- calls -> count matrix -> proportions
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

outdir <- file.path(cfg$project$outdir, "02_preprocess")
ensure_dir(outdir)
init_log(file.path(cfg$project$outdir, "logs", "02_preprocess.log"))

meta  <- readRDS(file.path(cfg$project$outdir, "01_validation", "metadata.rds"))
calls <- readRDS(file.path(cfg$project$outdir, "01_validation", "calls.rds"))
samples <- meta$sample_id

for (level in names(calls)) {
  long <- calls[[level]]
  if (is.null(long) || !nrow(long)) {
    log_warn("no calls for level '", level, "', skipped")
    next
  }
  counts <- counts_matrix(long, samples)
  prop <- proportion_matrix(counts)

  if (isTRUE(cfg_get(cfg, "analysis", "abundance_adjust", default = FALSE))) {
    mpa_path <- cfg_get(cfg, "inputs", "metaphlan")
    if (!is.null(mpa_path) && file.exists(mpa_path)) {
      log_info("abundance adjustment enabled")
      mpa <- read_table_any(mpa_path)
      mpa <- as.matrix(data.frame(mpa, row.names = 1, check.names = FALSE))
      prop <- adjust_abundance(prop, mpa, cfg_get(cfg, "analysis", "min_abundance", default = 1e-6))
    } else {
      log_warn("abundance_adjust = true but inputs.metaphlan is missing; using raw proportions")
    }
  }

  saveRDS(counts, file.path(outdir, paste0("pair_counts_", level, ".rds")))
  saveRDS(prop,   file.path(outdir, paste0("pair_prop_", level, ".rds")))
  log_info(sprintf("%s: %d samples x %d pairs; %.1f%% of cells are zero",
                   level, nrow(counts), ncol(counts), 100 * mean(counts == 0)))
}
saveRDS(meta, file.path(outdir, "sample_meta.rds"))
log_info("preprocess finished -> ", outdir)
