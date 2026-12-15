#!/usr/bin/env Rscript
# =============================================================================
# 06_make_figures.R -- forest, volcano, consistency bars, dumbbell, QC flow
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

outdir <- file.path(cfg$project$outdir, "06_figures")
ensure_dir(outdir)
init_log(file.path(cfg$project$outdir, "logs", "06_make_figures.log"))

meta_dir <- file.path(cfg$project$outdir, "04_meta")
meta_files <- list.files(meta_dir, pattern = "^meta_.*\\.csv$")
if (!length(meta_files)) die("no meta result in ", meta_dir, " -- run 04_meta_analysis.R first")

pick <- function(pref) {
  f <- meta_files[grepl(paste0("^meta_", pref), meta_files)]
  if (length(f)) readr::read_csv(file.path(meta_dir, f[1]), show_col_types = FALSE) else NULL
}
res_phylum <- pick("phylum")
res_genus  <- pick("genus")

## ---- Fig 4D style forest ------------------------------------------------
res_f <- if (!is.null(res_phylum)) res_phylum else res_genus
lvl   <- if (!is.null(res_phylum)) "phylum" else "genus"
prop  <- readRDS(file.path(cfg$project$outdir, "03_qc", paste0("pair_prop_filt_", lvl, ".rds")))
meta_f <- readRDS(file.path(cfg$project$outdir, "03_qc", "sample_meta_filt.rds"))

top <- res_f[order(res_f$P_val), ][1, ]
log_info(sprintf("forest: %s (k = %d, SMD = %.3f, P = %s, FDR = %.3f)",
                 top$pair, top$k, top$SMD, fmt_p(top$P_val), top$FDR))

## the meta-analysis may exclude some cohorts (analysis.exclude_projects); the
## forest must use the same subset of samples
excl <- cfg_get(cfg, "analysis", "exclude_projects", default = character())
keep_f <- if (length(excl)) !meta_f$project_id %in% excl else rep(TRUE, nrow(meta_f))
prop_d <- prop[keep_f, , drop = FALSE]; meta_d <- meta_f[keep_f, , drop = FALSE]

p_forest <- tryCatch(plot_forest(prop_d, meta_d, top$pair, cfg, fdr = top$FDR),
                     error = function(e) { log_warn("forest plot failed: ", conditionMessage(e)); NULL })
if (!is.null(p_forest)) {
  save_figure(p_forest, "Fig4D_forest", cfg, outdir,
              width_mm = 90, height_mm = max(60, 14 + 5.5 * top$k))
}

## ---- Fig 4A cohort composition -------------------------------------------
meta_all <- readRDS(file.path(cfg$project$outdir, "01_validation", "metadata.rds"))
p_a <- tryCatch(plot_cohort_composition(meta_all, cfg),
                error = function(e) { log_warn("cohort composition skipped: ", conditionMessage(e)); NULL })
if (!is.null(p_a)) save_figure(p_a, "Fig4A_cohorts", cfg, outdir, width_mm = 100, height_mm = 70)

## ---- Fig 4B Bray-Curtis PCoA + PERMANOVA --------------------------------
p_b <- tryCatch(plot_pcoa(prop, meta_f, cfg),
                error = function(e) { log_warn("PCoA skipped: ", conditionMessage(e)); NULL })
if (!is.null(p_b)) save_figure(p_b, "Fig4B_pcoa", cfg, outdir, width_mm = 90, height_mm = 80)

## ---- Fig 4E baseline frequency of one phylum pair ------------------------
pair_e <- cfg_get(cfg, "figures", "baseline_pair", default = "Proteobacteria_to_Proteobacteria")
p_e <- tryCatch(plot_baseline_pair(prop, meta_f, pair_e, cfg),
                error = function(e) { log_warn("baseline pair panel skipped: ", conditionMessage(e)); NULL })
if (!is.null(p_e)) save_figure(p_e, "Fig4E_baseline", cfg, outdir, width_mm = 55, height_mm = 80)

## ---- volcano ------------------------------------------------------------
p_vol <- tryCatch(plot_volcano(res_f, cfg), error = function(e) NULL)
if (!is.null(p_vol)) save_figure(p_vol, "FigS_volcano", cfg, outdir, width_mm = 90, height_mm = 90)

## ---- Fig 4C style consistency bars ---------------------------------------
cc_path <- cfg_get(cfg, "inputs", "cc_pair_meta")
if (!is.null(cc_path) && file.exists(cc_path)) {
  cc <- read_table_any(cc_path); names(cc)[names(cc) == "tax_pair"] <- "pair"
  shared <- NULL
  if (!is.null(res_genus)) {
    shared <- merge(cc[, intersect(c("pair", "CC_SMD", "CC_P", "ICI_SMD"), names(cc))],
                    res_genus[, c("pair", "SMD", "higher_in")], by = "pair")
    shared$ICI_SMD <- shared$SMD
  } else if (all(c("CC_SMD", "CC_P", "ICI_SMD") %in% names(cc))) {
    log_info("Fig 4C: using the ICI_SMD column provided in inputs.cc_pair_meta (no genus meta run)")
    shared <- cc[, c("pair", "CC_SMD", "CC_P", "ICI_SMD")]
  }
  if (!is.null(shared)) {
    p_c <- tryCatch(plot_consistency(shared, cfg),
                    error = function(e) { log_warn("consistency plot skipped: ", conditionMessage(e)); NULL })
    if (!is.null(p_c)) save_figure(p_c, "Fig4C_consistency", cfg, outdir, width_mm = 55, height_mm = 100)
  } else {
    log_info("Fig 4C skipped (needs a genus-level meta result or ICI_SMD in cc_pair_meta)")
  }
} else {
  log_info("Fig 4C skipped (inputs.cc_pair_meta not provided)")
}

## ---- Fig 4F style dumbbell ----------------------------------------------
dl_path <- cfg_get(cfg, "inputs", "longitudinal_delta")
if (!is.null(dl_path) && file.exists(dl_path)) {
  dl <- read_table_any(dl_path); names(dl)[names(dl) == "tax_pair"] <- "pair"
  p_d <- tryCatch(plot_dumbbell(dl, cfg), error = function(e) { log_warn("dumbbell skipped: ", conditionMessage(e)); NULL })
  if (!is.null(p_d)) save_figure(p_d, "Fig4F_dumbbell", cfg, outdir, width_mm = 95, height_mm = 110)
} else {
  log_info("Fig 4F skipped (inputs.longitudinal_delta not provided)")
}

## ---- Fig 4G trajectory (needs inputs.longitudinal_pairs) -----------------
lp_path <- cfg_get(cfg, "inputs", "longitudinal_pairs")
if (!is.null(lp_path) && file.exists(lp_path)) {
  cl <- cfg_get(cfg, "columns", "longitudinal_pairs")
  lp <- read_table_any(lp_path)
  pd <- data.frame(patient = as.character(lp[[cl$patient]]),
                   days = as.numeric(lp[[cl$days]]),
                   group = as.character(lp[[cl$group]]),
                   pair = as.character(lp[[cl$pair]]),
                   value = as.numeric(lp[[cl$value]]),
                   stringsAsFactors = FALSE)
  pair_g <- cfg_get(cfg, "figures", "trajectory_pair", default = "Proteobacteria_to_Proteobacteria")
  p_g <- tryCatch(plot_trajectory(pd, cfg, pair_g),
                  error = function(e) { log_warn("trajectory skipped: ", conditionMessage(e)); NULL })
  if (!is.null(p_g)) save_figure(p_g, "Fig4G_trajectory", cfg, outdir, width_mm = 80, height_mm = 66)
} else {
  log_info("Fig 4G skipped (inputs.longitudinal_pairs not provided)")
}

## ---- QC flow ------------------------------------------------------------
flow_path <- file.path(cfg$project$outdir, "03_qc", "flow.csv")
if (file.exists(flow_path)) {
  flow <- readr::read_csv(flow_path, show_col_types = FALSE)
  flow <- flow[flow$level == flow$level[1], ]
  p_q <- tryCatch(plot_qc_flow(flow, cfg), error = function(e) NULL)
  if (!is.null(p_q)) save_figure(p_q, "QC_flow", cfg, outdir, width_mm = 90, height_mm = 50)
}
log_info("figures finished -> ", outdir)
