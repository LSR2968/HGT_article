.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "..", "R", "Fig4_common_shared.R"))

## =============================================================================
## Data and plotting follow the original 10_fig_L8b_only.R script.
##   Inputs: data_longi/{genus_phylum_map.tsv, all_acc_Genus_longi.rds,
##                    all_results_clean_Phylum_longi.rds}
##   Complete zero values with expand_grid + replace_na; the denominator is the total pair count per sample.
##   Delta = last post-treatment value - baseline (per patient and pair).
##   Select the top 16 pairs by decreasing diff(mean_delta_NR - mean_delta_R), as in the original figure;
##   this places all NR points to the right of R points, as noted in the original caption.
## =============================================================================
DATDIR_F <- file.path(WORKDIR, "longi_ici_20260917/data_longi")

build_F_data <- function() {
  gmap <- readr::read_tsv(file.path(DATDIR_F, "genus_phylum_map.tsv"),
                          show_col_types = FALSE)
  PROT <- gmap$genus[gmap$phylum == "Proteobacteria"]
  samp <- readRDS(file.path(DATDIR_F, "all_results_clean_Phylum_longi.rds")) %>%
    distinct(RunID, ProjectID, Patient_ID, Sampling_time_point,
             nominal_days, is_baseline, Group2)
  acc <- readRDS(file.path(DATDIR_F, "all_acc_Genus_longi.rds")) %>%
    rename(RunID = TargetID) %>% mutate(number = as.numeric(number))
  tot <- acc %>% group_by(RunID) %>% summarise(total = sum(number), .groups = "drop")

  prot_pairs <- acc %>%
    mutate(donor     = sub("_to_.*$", "", tax_pair),
           recipient = sub("^.*_to_", "", tax_pair)) %>%
    filter(donor %in% PROT, recipient %in% PROT) %>%
    pull(tax_pair) %>% unique()

  long_pair <- tidyr::expand_grid(RunID = unique(samp$RunID),
                                  tax_pair = prot_pairs) %>%
    left_join(acc %>% select(RunID, tax_pair, number), by = c("RunID","tax_pair")) %>%
    mutate(number = replace_na(number, 0)) %>%
    left_join(tot, by = "RunID") %>%
    mutate(proportion = if_else(total > 0, number / total, 0)) %>%
    left_join(samp, by = "RunID")

  delta_pair <- long_pair %>%
    group_by(tax_pair, ProjectID, Patient_ID) %>%
    filter(any(is_baseline) & any(!is_baseline)) %>% ungroup() %>%
    group_by(tax_pair, ProjectID, Patient_ID, Group2) %>%
    arrange(nominal_days, .by_group = TRUE) %>%
    reframe(base = proportion[is_baseline][1],
            last = proportion[!is_baseline][which.max(nominal_days[!is_baseline])]) %>%
    filter(!is.na(base), !is.na(last)) %>%
    mutate(delta = last - base)

  stats_pair <- delta_pair %>% group_by(tax_pair) %>%
    summarise(n_R = sum(Group2 == "R"), n_NR = sum(Group2 == "NR"),
              mean_delta_R  = if (any(Group2 == "R"))  mean(delta[Group2 == "R"])  else NA_real_,
              mean_delta_NR = if (any(Group2 == "NR")) mean(delta[Group2 == "NR"]) else NA_real_,
              .groups = "drop") %>%
    mutate(p_interaction = mapply(function(g) {
      d <- delta_pair[delta_pair$tax_pair == g, ]
      if (sum(d$Group2 == "R") < 3 || sum(d$Group2 == "NR") < 3) return(NA_real_)
      if (length(unique(d$delta)) < 2) return(NA_real_)
      suppressWarnings(wilcox.test(delta ~ Group2, data = d)$p.value)
    }, tax_pair)) %>%
    mutate(p_BH = p.adjust(p_interaction, "BH")) %>%
    arrange(p_interaction)
  list(delta = delta_pair, stats = stats_pair)
}

## ---- Colours match Fig 5d (NR blue #0072B2 / R orange #E69F00) ----
COL_F <- c(NR = "#0072B2", R = "#E69F00")

plot_panel_F <- function(stats_pair) {
  testable <- stats_pair %>% filter(!is.na(p_interaction))
  top_pair <- testable %>%
    filter(n_R + n_NR > 0) %>%
    mutate(diff = mean_delta_NR - mean_delta_R) %>%
    arrange(desc(diff)) %>%
    slice_head(n = 16) %>%
    mutate(lab = forcats::fct_reorder(gsub("_to_", " \u2192 ", tax_pair), diff))

  ## Inset: R/NR delta distributions for all evaluable pairs, with sign test / paired Wilcoxon test.
  box <- testable %>% select(pair = tax_pair, R = mean_delta_R, NR = mean_delta_NR) %>%
    pivot_longer(c(R, NR), names_to = "Response", values_to = "md") %>%
    mutate(Response = factor(Response, levels = c("R", "NR")))
  k <- sum(box$md[box$Response == "NR"] > box$md[box$Response == "R"])
  n_t <- nrow(testable)
  p_sign <- binom.test(k, n_t, 0.5)$p.value
  w_pair <- suppressWarnings(wilcox.test(
    testable$mean_delta_R, testable$mean_delta_NR, paired = TRUE)$p.value)
  lab <- sprintf("Paired Wilcoxon\nP = %s", format.pval(w_pair, digits = 2, eps = 1e-3))

  p_box <- ggplot(box, aes(Response, md, fill = Response, colour = Response)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey65", linetype = "22") +
    geom_boxplot(width = 0.45, outlier.shape = NA, linewidth = 0.4, alpha = 0.3) +
    geom_jitter(width = 0.10, size = 0.7, alpha = 0.55, stroke = 0) +
    annotate("text", x = 1.5, y = Inf, hjust = 0.5, vjust = 1.3, label = lab,
             size = tsize(BASE_SIZE - 0.6), colour = "grey15", lineheight = 1.0) +
    scale_fill_manual(values = COL_F, guide = "none") +
    scale_colour_manual(values = COL_F, guide = "none") +
    scale_y_continuous(breaks = c(0, 0.01, 0.02), labels = c("0", "0.01", "0.02")) +
    labs(x = NULL, y = "Mean \u0394 HGT frequency",
         title = sprintf("All testable pairs (n = %d)", n_t)) +
    theme_minimal(base_size = BASE_SIZE - 0.6) +
    theme(panel.background = element_rect(fill = "white", colour = "grey75",
                                          linewidth = 0.3),
          plot.background  = element_rect(fill = "white", colour = NA),
          panel.grid = element_blank(),
          axis.text  = element_text(size = BASE_SIZE - 1.2, colour = "grey15"),
          axis.title.x = element_blank(),
          axis.title.y = element_text(size = BASE_SIZE - 1.2, colour = "grey15"),
          plot.title = element_text(size = BASE_SIZE - 0.6, hjust = 0.5,
                                    colour = "grey15"),
          plot.margin = margin(2, 4, 2, 4))

  ## ---- Main panel: dumbbell plot (top 16 by decreasing diff, all NR on the right) ----
  p_dumb <- ggplot(top_pair, aes(y = lab)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey65", linetype = "22") +
    geom_segment(aes(x = mean_delta_R, xend = mean_delta_NR, yend = lab),
                 colour = "grey80", linewidth = 0.7) +
    geom_point(aes(x = mean_delta_R, colour = "R"), size = 2.4) +
    geom_point(aes(x = mean_delta_NR, colour = "NR"), size = 2.4) +
    scale_colour_manual(values = COL_F, name = "Response") +
    scale_x_continuous(name = "Mean \u0394 HGT frequency of that genus pair (last post \u2212 baseline)",
                       labels = label_number(accuracy = 0.005),
                       expand = expansion(mult = c(0.08, 0.12))) +
    labs(y = NULL) +
    THEME + theme(axis.text.y = element_text(size = BASE_SIZE - 1))

  ## ---- Inset: boxplots in the lower-right empty area ----
  p_dumb + patchwork::inset_element(
      p_box, left = 0.40, bottom = 0.10, right = 0.99, top = 0.72)
}

render_panel_F <- function(save = TRUE) {
  res <- tryCatch(build_F_data(), error = function(e) { warning(e); NULL })
  if (is.null(res)) return(invisible(NULL))
  if (save) write.csv(res$stats, file.path(OUT_DIR, "Fig4_F_pair_delta.csv"),
                      row.names = FALSE)
  p <- tryCatch({
    plot_panel_F(res$stats) +
      patchwork::plot_annotation(
        title = "Per genus-pair change in HGT frequency\nwithin Proteobacteria") &
        theme(plot.title = element_text(size = BASE_SIZE + 0.5, face = "bold",
                                        hjust = 0, lineheight = 0.95),
              legend.position = "bottom",
              legend.title = element_text(size = BASE_SIZE - 0.6),
              legend.text  = element_text(size = BASE_SIZE - 0.6))
  }, error = function(e) { warning(e); NULL })
  if (!is.null(p) && save) save_panel(p, "Fig4_F_dumbbell", 100 * MM_IN, 78 * MM_IN)
  invisible(p)
}

## Render only when this file is run directly; sourcing it only defines functions.
if (sys.nframe() == 0) render_panel_F()
