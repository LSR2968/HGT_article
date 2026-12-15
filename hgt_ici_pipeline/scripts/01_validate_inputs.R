#!/usr/bin/env Rscript
# =============================================================================
# 01_validate_inputs.R -- read + validate metadata and HGT calls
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

outdir <- file.path(cfg$project$outdir, "01_validation")
ensure_dir(outdir)
init_log(file.path(cfg$project$outdir, "logs", "01_validate_inputs.log"))
log_info("config: ", opt$config)

meta <- tryCatch(read_metadata(cfg), error = function(e) die(conditionMessage(e)))

tax <- NULL
if (dir.exists(cfg_get(cfg, "inputs", "hgt_calls", default = ""))) {
  tax <- tryCatch(read_genome_taxonomy(cfg), error = function(e) die(conditionMessage(e)))
  log_info(sprintf("taxonomy: %d genomes, %d genera, %d phyla",
                   nrow(tax), length(unique(na.omit(tax$genus))), length(unique(na.omit(tax$phylum)))))
}
calls <- tryCatch(load_hgt_calls(cfg, tax), error = function(e) die(conditionMessage(e)))

## ---- checks -----------------------------------------------------------------
gen <- calls[["genus"]]; if (is.null(gen)) gen <- calls[[1]]
in_meta  <- meta$sample_id
in_calls <- unique(gen$sample_id)
has_calls <- in_meta[in_meta %in% in_calls]
no_calls  <- setdiff(in_meta, in_calls)
orphan    <- setdiff(in_calls, in_meta)

if (length(no_calls)) log_warn(sprintf("%d metadata samples have no HGT calls", length(no_calls)))
if (length(orphan))   log_warn(sprintf("%d samples in HGT calls are not in metadata (ignored)", length(orphan)))

report <- data.frame(
  item = c("metadata_samples", "cohorts", "units", "R", "NR",
           "samples_with_calls", "samples_without_calls", "calls_not_in_metadata",
           "genus_pairs", "phylum_pairs", "genus_pair_rows", "phylum_pair_rows"),
  value = c(nrow(meta), length(unique(meta$project_id)), length(unique(meta$unit)),
            sum(meta$group == "R"), sum(meta$group == "NR"),
            length(has_calls), length(no_calls), length(orphan),
            length(unique(paste(gen$from, gen$to))),
            if (is.null(calls$phylum)) 0L else length(unique(paste(calls$phylum$from, calls$phylum$to))),
            nrow(gen), if (is.null(calls$phylum)) 0L else nrow(calls$phylum)),
  stringsAsFactors = FALSE)
write_csv_safe(report, file.path(outdir, "validation_report.csv"))

issues <- data.frame(sample_id = c(no_calls, orphan),
                     issue = c(rep("metadata_sample_without_hgt_calls", length(no_calls)),
                               rep("hgt_calls_not_in_metadata", length(orphan))),
                     stringsAsFactors = FALSE)
write_csv_safe(issues, file.path(outdir, "issues.csv"))

saveRDS(meta, file.path(outdir, "metadata.rds"))
saveRDS(calls, file.path(outdir, "calls.rds"))
print(report)
log_info("validation finished -> ", outdir)
