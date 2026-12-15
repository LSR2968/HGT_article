#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# FMT_run_all.R -- reproduce Fig. 6 (v92): validate -> panels A-D -> widen/label
#                  -> assemble A4 -> verify
#   Rscript scripts/FMT_run_all.R [config/config.yml]
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = FALSE)
fa <- grep("^--file=", args, value = TRUE)
root <- Sys.getenv("FMT_PROJECT_ROOT", "")
if (!nzchar(root)) root <- normalizePath(file.path(dirname(sub("^--file=", "", fa[1])), ".."))

suppressPackageStartupMessages({ library(yaml); library(readxl) })
for (f in sort(list.files(file.path(root, "R"), pattern = "^FMT_.*\\.R$", full.names = TRUE))) source(f)

cli <- commandArgs(trailingOnly = TRUE)
cfg <- yaml::read_yaml(if (length(cli)) cli[1] else file.path(root, "config", "config.yml"))
out_dir <- resolve_path(cfg$paths$out_dir, root)
dir.create(file.path(out_dir, "panels"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "logs"), recursive = TRUE, showWarnings = FALSE)

log_open(file.path(root, "logs", sprintf("run_%s.log", format(Sys.time(), "%Y%m%d_%H%M%S"))))
on.exit(log_close(), add = TRUE)
log_msg("INFO", "pipeline ", cfg$project$name, " v", cfg$project$version)

# environment inherited by every child process
env <- c(paste0("FMT_PROJECT_ROOT=", root),
         paste0("FMT_METADATA=", resolve_path(cfg$paths$metadata, root)),
         paste0("FMT_DONOR_SHARE=", resolve_path(cfg$paths$donor_share, root)),
         paste0("FMT_MODULE_MATRIX=", resolve_path(cfg$paths$module_matrix, root)),
         paste0("FMT_COHORT_XLSX=", resolve_path(cfg$paths$cohort_table, root)),
         paste0("FMT_OUT_DIR=", out_dir))

run_step <- function(cmd, a, tag, extra_env = character()) {
  log_msg("INFO", ">> ", tag)
  lf <- file.path(root, "logs", paste0("step_", tag, ".log"))
  st <- system2(cmd, a, stdout = lf, stderr = lf, env = c(env, extra_env))
  if (st != 0) die("step failed (", tag, "), see ", lf)
  log_msg("INFO", "<< done ", tag)
}

rscript <- file.path(R.home("bin"), "Rscript")
py <- Sys.getenv("FMT_PYTHON", "python3")

if (!validate_inputs(cfg, root)) die("input validation failed")

run_step(rscript, file.path(root, "scripts/panels/Fig6a_cohort_overview_v39.R"), "fig6a_v39")
run_step(rscript, file.path(root, "scripts/panels/Fig6b_first_post_pooled_v49.R"), "fig6b_v49")
run_step(rscript, file.path(root, "scripts/panels/Fig6c_response_pooled_v51.R"), "fig6c_v51")
d <- cfg$fig6d
run_step(rscript, file.path(root, "scripts/panels/Fig6d_PFAM_modules_baselineP_v116.R"), "fig6d_v121",
         c(paste0("FIG6D_WIDE=", d$wide), paste0("FIG6D_BASE=", d$base), paste0("FIG6D_ELEM=", d$elem),
           paste0("FIG6D_SPACER=", d$spacer), paste0("FIG6D_TAG=", d$tag)))
run_step(py, file.path(root, "scripts/panels/make_Fig6a_wider_v40.py"), "widen_a_v40")
run_step(py, file.path(root, "scripts/panels/make_Fig6d_wider_v125.py"), "widen_d_v125")
run_step(py, file.path(root, "scripts/panels/make_Fig6d_v126_labels.py"), "label_d_v126")
run_step(py, file.path(root, "scripts/panels/make_Fig6_A4_v92.py"), "assemble_A4_v92")

final <- file.path(out_dir, "panels", cfg$panels$out)
if (!file.exists(final)) die("final figure not produced: ", final)
log_msg("INFO", "final: ", final, " (", round(file.info(final)$size / 1024), " KB)")
log_msg("INFO", "pipeline finished OK")
