#!/usr/bin/env Rscript
# =============================================================================
# tests/test_smoke.R -- end-to-end check on the synthetic demo data
#   Runs scripts 00-06 with config/config.demo.yml and asserts key outputs.
# =============================================================================
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
repo <- normalizePath(file.path(script_dir, ".."))
for (f in list.files(file.path(repo, "R"), pattern = "\\.R$", full.names = TRUE)) source(f)
setwd(repo)

rscript <- file.path(R.home("bin"), "Rscript")
cfg <- "config/config.demo.yml"
outdir <- "results_demo"

if (dir.exists(outdir)) unlink(outdir, recursive = TRUE)   # regenerate from scratch

run <- function(script) {
  log_info(">>> ", script)
  st <- system2(rscript, c(script, "--config", cfg), stdout = TRUE, stderr = TRUE)
  status <- attr(st, "status")
  if (!is.null(status) && status != 0) {
    cat(paste(tail(st, 30), collapse = "\n"), "\n")
    stop("script failed: ", script, " (exit ", status, ")")
  }
  invisible(TRUE)
}

run("scripts/00_make_demo_data.R")
for (s in c("01_validate_inputs.R", "02_preprocess.R", "03_qc.R",
            "04_meta_analysis.R", "05_export_tables.R", "06_make_figures.R")) run(file.path("scripts", s))

## ---- assertions -------------------------------------------------------------
n_pass <- 0L; n_fail <- 0L
check <- function(cond, label) {
  if (isTRUE(cond)) { n_pass <<- n_pass + 1L; cat(sprintf("  PASS  %s\n", label)) }
  else { n_fail <<- n_fail + 1L; cat(sprintf("  FAIL  %s\n", label)) }
}
f_exists <- function(...) file.exists(file.path(outdir, ...))

cat("\n== file checks ==\n")
check(f_exists("01_validation", "validation_report.csv"), "validation report written")
check(f_exists("02_preprocess", "pair_prop_genus.rds"), "genus proportion matrix written")
check(f_exists("03_qc", "flow.csv"), "QC flow table written")
check(f_exists("04_meta", "meta_genus.csv"), "genus meta table written")
check(f_exists("05_tables", "TableS8_ICI_genus_meta.csv"), "supplementary table written")
check(f_exists("06_figures", "Fig4D_forest.pdf"), "forest figure written")
check(f_exists("06_figures", "Fig4C_consistency.pdf"), "consistency figure written")
check(f_exists("06_figures", "Fig4F_dumbbell.pdf"), "dumbbell figure written")
check(f_exists("logs", "04_meta_analysis.log"), "meta log written")
check(file.info(file.path(outdir, "logs", "04_meta_analysis.log"))$size > 0, "meta log is not empty")

cat("\n== content checks ==\n")
res <- readr::read_csv(file.path(outdir, "04_meta", "meta_genus.csv"), show_col_types = FALSE)
check(nrow(res) > 100, "genus meta table has > 100 pairs")
check(any(res$P_val < 0.05), "at least one pair with P < 0.05")
check(all(c("k", "SMD", "CI_lower", "CI_upper", "P_val", "FDR") %in% names(res)), "meta table has required columns")
check(all(res$k >= 2), "all reported pairs have k >= 2")
check(all(res$CI_lower <= res$SMD & res$SMD <= res$CI_upper), "SMD within CI")

## planted effects: G03_to_G04 higher in responders (SMD > 0), G01_to_G02 higher in NR (SMD < 0)
g_good <- res[res$pair == "G03_to_G04", ]
g_nr   <- res[res$pair == "G01_to_G02", ]
check(nrow(g_good) == 1 && g_good$SMD > 0, "planted responders-higher pair has SMD > 0")
check(nrow(g_nr) == 1 && g_nr$SMD < 0, "planted non-responder-higher pair has SMD < 0")

flow <- readr::read_csv(file.path(outdir, "03_qc", "flow.csv"), show_col_types = FALSE)
check(all(flow$n[flow$level == "genus"] > 0), "QC flow counts are positive")

cat(sprintf("\n%d passed, %d failed\n", n_pass, n_fail))
if (n_fail > 0) quit(status = 1)
log_info("smoke test PASSED")
