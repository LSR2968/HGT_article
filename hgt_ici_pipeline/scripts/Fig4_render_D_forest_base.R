## ============================================================================
##  03therapy_meta_Vqi_ggplot.R
##  Meta-analysis and ggplot2 forest plots for Figure 4.
##  Statistical settings match 03therapy_meta_Vqi.R; only plotting differs.
##  Run with: LC_ALL=en_US.UTF-8 Rscript scripts/Fig4_render_D_forest.R
##  Outputs: ggplot_*/ForestPlots_Phylum, ForestPlots_Genus and meta-result RData.
##
rm(list = ls())
.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()

## Therapy directory is supplied via THERAPY_DIR (no machine-specific default).
BASE <- Sys.getenv("THERAPY_DIR", ".")
if (!file.exists(file.path(BASE, "data", "meta_with_acc_therapy.RData"))) {
  stop("Set THERAPY_DIR to the therapy directory containing data/meta_with_acc_therapy.RData",
       call. = FALSE)
}
setwd(BASE)

suppressPackageStartupMessages({
  library(tidyverse); library(meta); library(ggplot2); library(scales)
})

load("./data/splitreads_threshold_therapy.RData")   # final_acc_meta
load("./data/meta_with_acc_therapy.RData")          # valid_samples

## ---------------------------------------------------------------------------
## Direction switch (must be defined before use).
##   Original: Experimental = R, Control = NR -> SMD = (R - NR)/SD.
##   TRUE  ：Experimental = NR，Control = R  → SMD = (NR − R)/SD
##   This negates the original SMD; |SMD|, CI width and P are unchanged.
## ---------------------------------------------------------------------------
SWAP_CASE_CONTROL <- TRUE

DIR_CAPTION <- if (SWAP_CASE_CONTROL) {
  "Case = NR (experimental), Control = R. SMD > 0 = enriched in Case (NR); SMD < 0 = enriched in Control (R)"
} else {
  "Case = R (experimental), Control = NR. SMD > 0 = enriched in Case (R); SMD < 0 = enriched in Control (NR)"
}

## ---- Optional environment variables (empty defaults preserve the original behaviour) ----
## EXCLUDE_PRJ: comma-separated cohort IDs to exclude (for example "PRJNA505228").
## PAIR_ONLY: compute and plot only the specified pair (for example "Proteobacteria_to_Proteobacteria").
## OUT_SUFFIX: suffix for the output directory to avoid overwriting results.
EXCLUDE_PRJ <- Filter(nzchar, strsplit(Sys.getenv("EXCLUDE_PRJ", ""), ",")[[1]])
PAIR_ONLY   <- Sys.getenv("PAIR_ONLY", "")
OUT_SUFFIX  <- Sys.getenv("OUT_SUFFIX", "")
## Layout follows the reference figure: y labels show ProjectID, sorted by cancer type.
LABEL_MODE       <- Sys.getenv("LABEL_PLAIN", "0")   # "0"/"1"/"dup"
LABEL_PLAIN      <- LABEL_MODE == "1"
SORT_BY_DISEASE  <- Sys.getenv("SORT_BY_DISEASE", "0") == "1"
if (length(EXCLUDE_PRJ)) cat("[Excluded cohorts]", paste(EXCLUDE_PRJ, collapse = ", "), "\n")
if (nzchar(PAIR_ONLY))   cat("[Pair only]", PAIR_ONLY, "\n")

## Separate output directories by direction to avoid mixing results.
OUT <- file.path(BASE, paste0(if (SWAP_CASE_CONTROL) "ggplot_CaseNR" else "ggplot_CaseR",
                              OUT_SUFFIX))
dir.create(file.path(OUT, "ForestPlots_Phylum"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "ForestPlots_Genus"),  recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 1. Build clean data (same logic as lines 26-54 of 03therapy_meta_Vqi.R).
## ---------------------------------------------------------------------------
build_clean <- function(acc_rds, meta_info) {
  acc <- readRDS(acc_rds)
  colnames(acc)[3] <- "RunID"
  acc$number <- as.numeric(acc$number)

  merged <- merge(acc, meta_info[, c("RunID", "Disease", "Age", "Gender", "BMI", "Country")],
                  by = "RunID")
  totals <- merged %>% group_by(RunID) %>% summarise(total_hgt = sum(number), .groups = "drop")

  merged %>%
    select(RunID, tax_pair, number) %>%
    complete(RunID = unique(merged$RunID), tax_pair = unique(merged$tax_pair),
             fill = list(number = 0)) %>%
    left_join(totals, by = "RunID") %>%
    mutate(total_hgt = ifelse(is.na(total_hgt), 0, total_hgt),
           proportion = ifelse(total_hgt > 0, number / total_hgt, 0)) %>%
    left_join(meta_info %>% select(ProjectID, RunID, Disease, Response,
                                   Age, Gender, BMI, Country), by = "RunID") %>%
    mutate(Group2 = ifelse(is.na(Response), NA_character_,
                           ifelse(Response == "R", "R", "NR"))) %>%
    filter(!is.na(Group2))
}

cohort_summary <- function(clean) {
  clean %>%
    group_by(tax_pair, ProjectID, Disease, Group2) %>%
    summarise(n_studies = n(), mean_prop = mean(proportion, na.rm = TRUE),
              sd_prop = sd(proportion, na.rm = TRUE), .groups = "drop") %>%
    split(.$tax_pair) %>%
    lapply(function(x) x %>% pivot_wider(names_from = Group2,
                                         values_from = c(n_studies, mean_prop, sd_prop)))
}

## ---------------------------------------------------------------------------
## 2. Meta-analysis for one pair (same settings as the original; groups swapped when SWAP_CASE_CONTROL is TRUE).
## ---------------------------------------------------------------------------
## Create y-axis labels outside mutate so ave() is not interpreted as a within-group index.
.make_label <- function(pid, dis) {
  pid <- as.character(pid); dis <- as.character(dis)
  ## LABEL_PLAIN = "dup": append cancer type only when a ProjectID appears more than once.
  if (identical(LABEL_MODE, "dup")) {
    n_dup <- ave(seq_along(pid), pid, FUN = length)
    return(ifelse(n_dup > 1, paste0(pid, " (", dis, ")"), pid))
  }
  if (!LABEL_PLAIN) return(paste0(pid, " (", dis, ")"))
  n_dup <- ave(seq_along(pid), pid, FUN = length)
  i_dup <- ave(seq_along(pid), pid, FUN = seq_along)
  ifelse(n_dup > 1, paste0(pid, letters[i_dup]), pid)
}

run_meta <- function(df) {
  ## Safeguard 1.
  if (!"n_studies_R" %in% colnames(df) || !"n_studies_NR" %in% colnames(df)) return(NULL)
  ## Optional: exclude cohorts before computing SMD; this changes the pooled effect and I2.
  if (length(EXCLUDE_PRJ)) df <- df %>% filter(!ProjectID %in% EXCLUDE_PRJ)

  ## Safeguard 2.
  df <- df %>%
    filter(!is.na(n_studies_R) & !is.na(n_studies_NR) &
             n_studies_R >= 2 & n_studies_NR >= 2 &
             !is.na(sd_prop_R) & !is.na(sd_prop_NR) &
             (sd_prop_R > 0 | sd_prop_NR > 0)) %>%
    ## Cancer-type abbreviations matching panel A (Melanoma -> MEL).
    mutate(Disease = {
      .a <- c(Melanoma = "MEL", GC = "GC", GYN = "GYN", NEN = "NEN",
              NSCLC = "NSCLC", UGB = "UGB", HCC = "HCC")
      .d <- as.character(Disease)
      ifelse(.d %in% names(.a), unname(.a[.d]), .d)
    }) %>%
    mutate(StudyLabel = .make_label(ProjectID, Disease)) %>%
    ## Use unique() for factor levels: with LABEL_PLAIN=1, repeated ProjectIDs receive a/b/c suffixes.
    mutate(StudyLabel = factor(StudyLabel,
                               levels = unique(StudyLabel[order(Disease, ProjectID)])))

  ## Safeguard 3.
  if (nrow(df) < 2) return(NULL)

  ## Select the experimental group according to the direction switch.
  if (SWAP_CASE_CONTROL) {
    args <- list(n.e = df$n_studies_NR, mean.e = df$mean_prop_NR, sd.e = df$sd_prop_NR,
                 n.c = df$n_studies_R,  mean.c = df$mean_prop_R,  sd.c = df$sd_prop_R)
  } else {
    args <- list(n.e = df$n_studies_R,  mean.e = df$mean_prop_R,  sd.e = df$sd_prop_R,
                 n.c = df$n_studies_NR, mean.c = df$mean_prop_NR, sd.c = df$sd_prop_NR)
  }

  do_fit <- function(tau) {
    do.call(metacont, c(args, list(
      data = df, sm = "SMD", method.smd = "Hedges",
      common = FALSE, random = TRUE,
      method.tau = tau, method.random.ci = "HK",
      studlab = df$StudyLabel, subgroup = df$Disease, title = "pair")))
  }
  tryCatch(do_fit("REML"), error = function(e1) tryCatch(do_fit("DL"), error = function(e2) NULL))
}

## ---------------------------------------------------------------------------
## 3. ggplot forest plot (target style).
## ---------------------------------------------------------------------------
## Legend key: three dashed segments (the default pattern is truncated at the key width and leaves a dot).
two_dash_key <- function(data, params, size) {
  grid::segmentsGrob(
    x0 = c(0.06, 0.54), x1 = c(0.40, 0.88),
    y0 = 0.5, y1 = 0.5,
    gp = grid::gpar(col = "grey35", lwd = 1.1)
  )
}

PAL <- c("Breast Neoplasms" = "#5DCAA5", "CRC" = "#D85A30", "HCC" = "#7F77DD",
         "NKTCL" = "#D4537E", "Neuroblastoma" = "#97C459", "PDAC" = "#EF9F27",
         "GC" = "#1D9E75", "GYN" = "#378ADD", "NEN" = "#BA7517",
         "NSCLC" = "#A32D2D", "UGB" = "#888780", "Melanoma" = "#185FA5",
         "MEL" = "#185FA5")

forest_gg <- function(fit, pair_title, adjp = NA_real_, show_subgroup_note = TRUE) {
  d <- tibble(
    study  = as.character(fit$studlab),
    SMD    = as.numeric(fit$TE),
    lo     = as.numeric(fit$lower),
    hi     = as.numeric(fit$upper),
    weight = as.numeric(fit$w.random),
    group  = as.character(fit$subgroup)
  ) %>% filter(is.finite(SMD), is.finite(lo), is.finite(hi))

  ## Sort by decreasing SMD; with SORT_BY_DISEASE=1, group by cancer type and sort by SMD within groups.
  if (SORT_BY_DISEASE) {
    d <- d %>% arrange(group, desc(SMD))
  } else {
    d <- d %>% arrange(desc(SMD))
  }
  ## Use an independent .yid for each row: with LABEL_PLAIN=1, PRJEB49516 can appear multiple times;
  ## factor(study) would collapse them into one row.
  d <- d %>% mutate(.yid = factor(make.unique(as.character(study)),
                                  levels = rev(make.unique(as.character(study)))))

  pooled <- c(est = as.numeric(fit$TE.random),
              lo  = as.numeric(fit$lower.random),
              hi  = as.numeric(fit$upper.random),
              p   = as.numeric(fit$pval.random))

  ## Position arrows with equal space on both sides of zero (instead of centred spaces).
  .xr <- range(c(d$lo, d$hi, 0), na.rm = TRUE)
  .xL <- .xr[1] / 2
  .xR <- .xr[2] / 2

  sub <- sprintf("P = %s%s",
                 format.pval(pooled["p"], digits = 2, eps = 1e-16),
                 if (is.finite(adjp))
                   sprintf(", FDR = %s", format.pval(adjp, digits = 2, eps = 1e-16)) else "")

  ## Colours: use the preset palette and grey for missing diseases.
  grps <- unique(d$group)
  cols <- PAL[grps]; cols[is.na(cols)] <- "#B4B2A9"; names(cols) <- grps

  ggplot(d, aes(x = SMD, y = .yid)) +
    ## Solid red line = 0 (null line). The pooled-effect line is omitted;
    ## the pooled effect is given in the subtitle (overall SMD / 95% CI / P).
    ## Solid red line = 0 (null line), excluded from the legend.
    geom_vline(xintercept = 0, colour = "#C0392B", linewidth = 0.7) +
    ## Grey dashed line = pooled effect, drawn at the pooled estimate; the legend uses an invisible hline,
    ## giving a horizontal three-segment dashed key that is easier to read than a vertical line.
    geom_vline(xintercept = pooled["est"], colour = "grey35",
               linewidth = 0.4, linetype = "22") +
    geom_hline(aes(yintercept = NA_real_, linetype = "Pooled"),
               colour = "grey35", linewidth = 0.4, key_glyph = two_dash_key) +
    scale_linetype_manual(name = NULL, values = c("Pooled" = "22"),
                          guide = guide_legend(order = 3,
                                               keywidth = unit(14, "pt"),
                                               override.aes = list(linewidth = 0.5))) +
    geom_errorbarh(aes(xmin = lo, xmax = hi, colour = group), height = 0, linewidth = 0.5) +
    geom_point(aes(size = weight, colour = group)) +
    scale_colour_manual(values = cols, name = "Cancer Type",
                        guide = guide_legend(order = 1)) +
    scale_size_continuous(range = c(1.5, 6), name = "Meta Weight",
                          breaks = pretty_breaks(3),
                          guide = guide_legend(order = 2)) +
    scale_x_continuous(name = NULL,
                       expand = expansion(mult = c(0.02, 0.02))) +
    ## Direction arrows at the bottom are omitted.
    ## Centre the SMD axis at the zero tick, close to the arrow row.
    annotate("text", x = 0, y = -Inf, vjust = 3.6, hjust = 0.5, size = 9 / .pt,
             colour = "black", label = "SMD") +
    coord_cartesian(clip = "off") +
    labs(title = gsub("_to_", "-", pair_title), subtitle = sub) +
    scale_y_discrete(labels = function(x) sub("\\.[0-9]+$", "", x)) +
    theme_minimal(base_size = 9) +
    theme(plot.margin = margin(4, 2, 34, 2),
          legend.box.margin = margin(0, 0, 0, 0),
          legend.spacing.y = unit(2, "pt"),
          legend.key.height = unit(10, "pt"),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 8.5, hjust = 0.5),
          plot.subtitle = element_text(size = 7, hjust = 0.5, colour = "grey25"),
          axis.title.y = element_blank(),
          axis.text.y = element_text(size = 7, colour = "black"),

          legend.position = "right",
          legend.title = element_text(size = 7),
          legend.text = element_text(size = 7))
}

## Add arrows below the plot using a two-line x-axis title.
forest_gg_arrows <- function(p) {
  lab <- if (SWAP_CASE_CONTROL) {
    "Standardized Mean Difference (SMD)\n\u2190Enriched in R                Enriched in NR\u2192"
  } else {
    "Standardized Mean Difference (SMD)\n\u2190Enriched in NR                Enriched in R\u2192"
  }
  p + labs(x = lab)
}

## ---------------------------------------------------------------------------
## 4. Main loop.
## ---------------------------------------------------------------------------
run_level <- function(acc_rds, level_name, out_subdir, res_file,
                      plot_adjP = 0.05, plot_top = 20, max_plots = 60) {
  cat(sprintf("\n================ %s ================\n", level_name))
  clean <- build_clean(acc_rds, valid_samples)
  smd_list <- cohort_summary(clean)
  pairs <- names(smd_list)
  if (nzchar(PAIR_ONLY)) pairs <- intersect(pairs, PAIR_ONLY)
  cat("Pairs to analyse:", length(pairs), "\n")

  ## --- First pass: compute statistics only (plotting all 21,425 genus pairs is infeasible) ---
  out_list <- list()
  fits <- list()
  for (pair in pairs) {
    fit <- run_meta(smd_list[[pair]])
    if (is.null(fit)) next
    fits[[pair]] <- fit
    out_list[[pair]] <- tibble(
      tax_pair = pair, k = fit$k,
      SMD = fit$TE.random, CI_lower = fit$lower.random, CI_upper = fit$upper.random,
      P_val = fit$pval.random, I2 = fit$I2, P_het = fit$pval.Q)
  }
  res <- bind_rows(out_list) %>% arrange(P_val) %>% mutate(adjP = p.adjust(P_val, method = "BH"))
  save(res, file = file.path(OUT, paste0(sub("\\.RData$", "", res_file), OUT_SUFFIX, ".RData")))
  cat("Meta complete:", nrow(res), "pairs\n")

  ## --- Second pass: plot only the selected pairs ---
  sel <- res %>% filter(adjP < plot_adjP | row_number() <= plot_top) %>%
    arrange(P_val) %>% slice_head(n = max_plots)
  cat("Pairs to plot:", nrow(sel), "(FDR <", plot_adjP, "or top", plot_top, "by P; limit", max_plots, ")\n")

  for (i in seq_len(nrow(sel))) {
    pair <- sel$tax_pair[i]
    fit <- fits[[pair]]
    p <- forest_gg(fit, pair, adjp = sel$adjP[i])
    h <- max(3.2, 1.4 + 0.24 * fit$k) * (79.9 / 88)   # Scale proportionally to the assembly width.
    fn <- gsub("/", "_", pair)
    ## Convert SVG to PDF with rsvg-convert to avoid cairo glyph-advance quantisation.
    svg_f <- file.path(OUT, out_subdir, paste0(fn, ".svg"))
    pdf_f <- file.path(OUT, out_subdir, paste0(fn, ".pdf"))
    svg_ok <- tryCatch({ ggsave(svg_f, p, width = 79.9/25.4, height = h,
                                device = svglite::svglite); TRUE },
                       error = function(e) FALSE)
    conv <- FALSE
    if (svg_ok && nzchar(Sys.which("rsvg-convert")))
      conv <- tryCatch(system2(Sys.which("rsvg-convert"),
                               c("-f", "pdf", "-o", shQuote(pdf_f), shQuote(svg_f)),
                               stdout = FALSE, stderr = FALSE) == 0,
                       error = function(e) FALSE)
    if (!conv)
      ggsave(pdf_f, p, width = 79.9/25.4, height = h, device = cairo_pdf)
    ggsave(file.path(OUT, out_subdir, paste0(fn, ".png")), p,
           width = 79.9/25.4, height = h, dpi = 300)
  }
  ## Normalise spacing after rendering, as for the other panels (rsvg redistributes svglite textLength).
  nrm <- file.path(.this_dir, "..", "tools", "Fig4_normalize_spacing.py")
  if (file.exists(nrm) && nzchar(Sys.which("python3"))) {
    pdfs <- list.files(file.path(OUT, out_subdir), pattern = "\\.pdf$", full.names = TRUE)
    if (length(pdfs))
      system2(Sys.which("python3"), c(nrm, shQuote(pdfs)), stdout = FALSE, stderr = FALSE)
  }
  cat("Plots written:", nrow(sel), "\n")
  invisible(res)
}

## Select the level to run ("phylum" / "genus"). There are 21,425 genus pairs;
## Running metacont for all genus pairs is slow and may time out; run levels separately as needed.
RUN_LEVELS <- c("phylum")

if ("phylum" %in% RUN_LEVELS)
  res_phylum <- run_level("./data/all_acc_Phylum.rds", "Phylum",
                          "ForestPlots_Phylum", "phylum_MetaRes_therapy_ggplot.RData")

if ("genus" %in% RUN_LEVELS)
  res_genus <- run_level("./data/all_acc_Genus.rds", "Genus",
                         "ForestPlots_Genus", "genus_MetaRes_therapy_ggplot.RData",
                         plot_adjP = 0.05, plot_top = 20, max_plots = 40)

if (exists("res_phylum")) {
  cat("\n=== Phylum-level results (first 10) ===\n")
  print(as.data.frame(head(res_phylum, 10)), digits = 4, row.names = FALSE)
}
cat("\nOutput directory:", OUT, "\n")
