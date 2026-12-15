#!/usr/bin/env Rscript
# =============================================================================
# 00_make_demo_data.R -- write a small synthetic dataset to examples/demo/
#
#   3 cohorts x 40 samples, 40 genera / 4 phyla, 200 genus pairs.
#   Pair G01->G02 is planted higher in NR, pair G03->G04 higher in R.
# =============================================================================
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
repo <- normalizePath(file.path(script_dir, ".."))
setwd(repo)

set.seed(20261130)
out <- file.path("examples", "demo")
acc_dir <- file.path(out, "acc")
dir.create(acc_dir, recursive = TRUE, showWarnings = FALSE)

n_per_cohort <- 40
cohorts <- c("PRJ_DEMO_A", "PRJ_DEMO_B", "PRJ_DEMO_C")
diseases <- c("Melanoma", "HCC", "NSCLC")

genus <- sprintf("G%02d", 1:40)
phylum <- rep(sprintf("P%02d", 1:4), each = 10)
genome <- sprintf("MGYG%09d", 1:40)
lineage <- sprintf("d__Bacteria;p__%s;c__C1;o__O1;f__F1;g__%s;s__%s_sp",
                   phylum, genus, genus)

tax <- data.frame(Genome = genome, Lineage = lineage)
readr::write_tsv(tax, file.path(out, "uhgg_genomes.tsv"))

## ---- sample sheet -----------------------------------------------------------
samples <- expand.grid(i = seq_len(n_per_cohort), cohort = cohorts, stringsAsFactors = FALSE)
samples$sample_id <- sprintf("%s_S%02d", samples$cohort, samples$i)
samples$project_id <- samples$cohort
samples$disease <- diseases[match(samples$cohort, cohorts)]
samples$response <- ifelse(runif(nrow(samples)) < 0.55, "R", "NR")
meta <- samples[, c("sample_id", "project_id", "disease", "response")]
readr::write_csv(meta, file.path(out, "metadata.csv"))

## ---- 200 pairs --------------------------------------------------------------
pairs <- unique(t(apply(matrix(sample(1:40, 800, replace = TRUE), ncol = 2), 1, sort)))
pairs <- pairs[pairs[, 1] != pairs[, 2], , drop = FALSE]
pairs <- pairs[!duplicated(paste(pairs[, 1], pairs[, 2])), , drop = FALSE]
pairs <- rbind(c(1, 2), c(3, 4), pairs)[1:200, , drop = FALSE]
pairs <- as.data.frame(pairs); names(pairs) <- c("i", "j")
pairs$pair <- paste0(genus[pairs$i], "_to_", genus[pairs$j])

gen_counts <- matrix(rpois(nrow(samples) * nrow(pairs), lambda = 0.25), nrow(samples), nrow(pairs))
rownames(gen_counts) <- samples$sample_id; colnames(gen_counts) <- pairs$pair

is_nr <- samples$response == "NR"
gen_counts[is_nr, "G01_to_G02"] <- gen_counts[is_nr, "G01_to_G02"] + rpois(sum(is_nr), 1.2)
gen_counts[!is_nr, "G01_to_G02"] <- gen_counts[!is_nr, "G01_to_G02"] + rpois(sum(!is_nr), 0.2)
gen_counts[!is_nr, "G03_to_G04"] <- gen_counts[!is_nr, "G03_to_G04"] + rpois(sum(!is_nr), 1.2)
gen_counts[is_nr, "G03_to_G04"] <- gen_counts[is_nr, "G03_to_G04"] + rpois(sum(is_nr), 0.2)

## ---- write per-sample acc tables ---------------------------------------------
for (k in seq_len(nrow(samples))) {
  ids <- rep(seq_len(nrow(pairs)), times = gen_counts[k, ])
  if (!length(ids)) {
    ids <- 1   # at least one row so the file is not empty
    rep_n <- 0
  } else rep_n <- gen_counts[k, ids]
  d <- data.frame(
    from_ref = paste0(genome[pairs$i[ids]], "_", sample(1:5, length(ids), TRUE)),
    to_ref   = paste0(genome[pairs$j[ids]], "_", sample(1:5, length(ids), TRUE)),
    cross_split_reads = pmax(1, rpois(length(ids), 5)),
    stringsAsFactors = FALSE)
  readr::write_tsv(d, file.path(acc_dir, paste0(samples$sample_id[k], ".acc.csv")))
}

## ---- optional inputs for the Fig 4C / Fig 4F style panels ---------------------
cc <- data.frame(pair = pairs$pair,
                 CC_SMD = rnorm(nrow(pairs), 0, 0.15),
                 CC_P   = NA_real_)
cc$CC_SMD[cc$pair == "G01_to_G02"] <- 0.25
cc$CC_SMD[cc$pair == "G03_to_G04"] <- -0.22
cc$CC_P <- ifelse(cc$pair %in% c("G01_to_G02", "G03_to_G04"), 0.001,
                  runif(nrow(cc), 0.001, 0.6))
readr::write_csv(cc, file.path(out, "cc_pair_meta.csv"))

long <- data.frame(pair = pairs$pair[1:60],
                   mean_delta_R  = rnorm(60, 0, 0.002),
                   mean_delta_NR = rnorm(60, 0, 0.002),
                   P_val = runif(60, 0.05, 0.9))
long$mean_delta_NR[1] <- 0.014
readr::write_csv(long, file.path(out, "longitudinal_delta.csv"))

cat(sprintf("demo data written to %s: %d samples, %d pairs\n", out, nrow(samples), nrow(pairs)))
