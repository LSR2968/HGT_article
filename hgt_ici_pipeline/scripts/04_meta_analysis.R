#!/usr/bin/env Rscript
# =============================================================================
# 04_meta_analysis.R -- per-cohort Hedges' g + random effects meta-analysis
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

outdir <- file.path(cfg$project$outdir, "04_meta")
ensure_dir(outdir)
init_log(file.path(cfg$project$outdir, "logs", "04_meta_analysis.log"))

meta <- readRDS(file.path(cfg$project$outdir, "03_qc", "sample_meta_filt.rds"))
want <- cfg_get(cfg, "analysis", "level", default = "phylum")
if (identical(want, "both")) want <- c("phylum", "genus")
avail <- sub("^pair_counts_(.*)\\.rds$", "\\1",
             list.files(file.path(cfg$project$outdir, "02_preprocess"), pattern = "^pair_counts_"))
want <- intersect(want, avail)
if (!length(want)) die("analysis.level = '", paste(cfg_get(cfg, "analysis", "level", default = "phylum"), collapse = ","),
                       "' but available levels are: ", paste(avail, collapse = ", "))

for (level in want) {
  prop <- readRDS(file.path(cfg$project$outdir, "03_qc", paste0("pair_prop_filt_", level, ".rds")))
  max_pairs <- cfg_get(cfg, "analysis", "max_pairs", default = NULL)
  if (!is.null(max_pairs) && ncol(prop) > max_pairs) {
    log_warn(sprintf("%s: max_pairs=%d -> using the first %d pairs only", level, max_pairs, max_pairs))
    prop <- prop[, seq_len(max_pairs), drop = FALSE]
  }
  wl <- cfg_get(cfg, "inputs", "pairs_whitelist")
  if (!is.null(wl) && nzchar(wl) && file.exists(wl)) {
    keep_p <- intersect(colnames(prop), read_pair_whitelist(wl))
    if (!length(keep_p)) die("none of the whitelisted pairs is present in the matrix")
    log_info(sprintf("%s: restricting to %d whitelisted pairs (of %d)", level, length(keep_p), ncol(prop)))
    prop <- prop[, keep_p, drop = FALSE]
  }
  log_info(sprintf("%s: running meta-analysis on %d pairs x %d samples (units: %d)",
                   level, ncol(prop), nrow(prop), length(unique(meta$unit))))

  res <- run_meta_analysis(prop, meta, cfg)
  write_csv_safe(res, file.path(outdir, paste0("meta_", level, ".csv")))
  saveRDS(res, file.path(outdir, paste0("meta_", level, ".rds")))

  log_info(sprintf("%s: %d pairs analysed; %d with P < 0.05; %d with FDR < 0.05",
                   level, nrow(res), sum(res$P_val < 0.05, na.rm = TRUE),
                   sum(res$FDR < 0.05, na.rm = TRUE)))
  print(utils::head(res[, c("pair", "k", "SMD", "P_val", "FDR")], 5))
}
log_info("meta-analysis finished -> ", outdir)
