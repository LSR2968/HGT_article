#!/usr/bin/env Rscript
# =============================================================================
# 00_check_env.R -- report R / package / system-tool versions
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

outdir <- cfg$project$outdir
ensure_dir(file.path(outdir, "logs"))
init_log(file.path(outdir, "logs", "00_check_env.log"))

pkgs <- c("ggplot2", "dplyr", "tidyr", "readr", "tibble", "stringr", "data.table",
          "yaml", "optparse", "meta", "svglite", "scales", "patchwork", "ggrepel")
vers <- vapply(pkgs, function(p) tryCatch(as.character(utils::packageVersion(p)),
                                          error = function(e) "MISSING"), character(1))
rsvg <- .find_rsvg()
py <- Sys.which("python3")

lines <- c(
  paste("date:", format(Sys.time())),
  paste("R:", R.version.string),
  paste("platform:", R.version$platform),
  "",
  "packages:",
  sprintf("  %-12s %s", pkgs, vers),
  "",
  paste("rsvg-convert:", if (nzchar(rsvg)) rsvg else "NOT FOUND (cairo fallback will be used)"),
  paste("python3:", if (nzchar(py)) unname(py) else "NOT FOUND (needed only for A4 assembly)")
)
cat(lines, sep = "\n")
cat(lines, sep = "\n", file = file.path(outdir, "logs", "env_report.txt"))
capture.output(utils::sessionInfo(), file = file.path(outdir, "logs", "session_info.txt"))

if (any(vers == "MISSING")) {
  log_error("missing R packages: ", paste(pkgs[vers == "MISSING"], collapse = ", "))
  quit(status = 1)
}
log_info("environment OK")
