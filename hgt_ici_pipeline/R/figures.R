# =============================================================================
# R/figures.R -- publication-style figures
# =============================================================================

theme_pub <- function(base_size = 7) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = base_size + 1, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = base_size - 0.5, colour = "grey20"),
      axis.text = ggplot2::element_text(size = base_size - 0.5, colour = "grey10"),
      axis.title = ggplot2::element_text(size = base_size, colour = "grey10"),
      legend.text = ggplot2::element_text(size = base_size - 0.5),
      legend.key.size = ggplot2::unit(6, "pt"),
      plot.margin = ggplot2::margin(3, 4, 3, 3)
    )
}

.find_rsvg <- function() {
  p <- Sys.which("rsvg-convert")
  if (nzchar(p)) return(unname(p))
  for (cand in c("/opt/homebrew/bin/rsvg-convert", "/usr/local/bin/rsvg-convert",
                 "/usr/bin/rsvg-convert")) if (file.exists(cand)) return(cand)
  ""
}

#' Save a ggplot as svg + pdf (svglite -> rsvg-convert, cairo fallback)
save_figure <- function(p, name, cfg, outdir, width_mm = NULL, height_mm = NULL) {
  ensure_dir(outdir)
  w <- (width_mm %||% cfg_get(cfg, "figures", "width_mm", default = 79.9)) / 25.4
  h <- (height_mm %||% cfg_get(cfg, "figures", "height_mm", default = 120)) / 25.4
  svg <- file.path(outdir, paste0(name, ".svg"))
  pdf <- file.path(outdir, paste0(name, ".pdf"))

  ok <- tryCatch({
    ggplot2::ggsave(svg, p, width = w, height = h, units = "in", device = svglite::svglite)
    TRUE
  }, error = function(e) { log_warn("SVG failed: ", conditionMessage(e)); FALSE })

  rsvg <- .find_rsvg()
  converted <- FALSE
  if (ok && nzchar(rsvg)) {
    converted <- tryCatch(
      system2(rsvg, c("-f", "pdf", "-o", shQuote(pdf), shQuote(svg)),
              stdout = FALSE, stderr = FALSE) == 0,
      error = function(e) FALSE)
  }
  if (!converted) {
    log_warn("rsvg-convert not available; using cairo_pdf (glyph spacing may differ)")
    ggplot2::ggsave(pdf, p, width = w, height = h, units = "in", device = grDevices::cairo_pdf)
  }
  log_info("figure written: ", pdf)
  invisible(pdf)
}

#' Forest plot of the cohort units of one pair with the pooled estimate
plot_forest <- function(P, meta, pair, cfg, title = NULL, fdr = NA_real_) {
  pf <- pair_fit(P, meta, pair, cfg)
  f  <- pf$fit
  d <- data.frame(study = as.character(f$studlab),
                  smd = as.numeric(f$TE), lo = as.numeric(f$lower), hi = as.numeric(f$upper),
                  type = "Cohort", stringsAsFactors = FALSE)
  if (!nrow(d) || !is.finite(as.numeric(f$TE.random))) stop("pair could not be fitted: ", pair)
  d <- d[order(d$smd), ]
  d <- rbind(d, data.frame(study = "Pooled (random)", smd = as.numeric(f$TE.random),
                           lo = as.numeric(f$lower.random), hi = as.numeric(f$upper.random),
                           type = "Pooled"))
  d$study <- factor(d$study, levels = rev(d$study))

  fdr_txt <- if (is.finite(fdr)) sprintf("; FDR = %.3f", fdr) else ""
  sub <- sprintf("SMD = %.3f (95%% CI %.3f to %.3f)\nP = %s%s; I2 = %.1f%%",
                 as.numeric(f$TE.random), as.numeric(f$lower.random),
                 as.numeric(f$upper.random), fmt_p(f$pval.random), fdr_txt, as.numeric(f$I2))

  ggplot2::ggplot(d, ggplot2::aes(x = smd, y = study, colour = type)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey50") +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.35) +
    ggplot2::geom_point(size = 1.6, shape = 15) +
    ggplot2::scale_colour_manual(values = c(Cohort = "#2C3E50", Pooled = "#C0392B")) +
    ggplot2::labs(x = "SMD (Hedges' g)", y = NULL, title = title %||% pair, subtitle = sub) +
    theme_pub() + ggplot2::theme(legend.position = "none")
}

#' Volcano plot of all tested pairs
plot_volcano <- function(res, cfg) {
  d <- res
  d$neglog10p <- -log10(pmax(d$P_val, 1e-300))
  d$dir <- ifelse(d$SMD > 0, "Higher in responders", "Higher in non-responders")
  top <- d[order(d$P_val), ][seq_len(min(cfg_get(cfg, "figures", "top_n", default = 20), nrow(d))), ]

  ggplot2::ggplot(d, ggplot2::aes(x = SMD, y = neglog10p)) +
    ggplot2::geom_point(ggplot2::aes(colour = dir), size = 0.8, alpha = 0.6) +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.3, colour = "grey50") +
    ggplot2::geom_vline(xintercept = 0, linetype = 1, linewidth = 0.3, colour = "grey70") +
    ggrepel::geom_text_repel(data = top, ggplot2::aes(label = pair), size = 2,
                             max.overlaps = 20, segment.size = 0.2) +
    ggplot2::scale_colour_manual(values = c("Higher in responders" = "#C0392B",
                                            "Higher in non-responders" = "#2980B9")) +
    ggplot2::labs(x = "SMD (Hedges' g)", y = expression(-log[10]~italic(P)), colour = NULL) +
    theme_pub()
}

#' 100% stacked bars of ICI direction among CC-enriched pairs (Fig 4C style)
plot_consistency <- function(shared, cfg) {
  s <- shared[is.finite(shared$CC_SMD) & is.finite(shared$ICI_SMD) & shared$CC_P < 0.05, , drop = FALSE]
  if (nrow(s) < 4) stop("too few pairs with CC_P < 0.05 for the consistency plot")
  s$group <- ifelse(s$CC_SMD > 0, "cases", "controls")
  s$ici   <- if ("higher_in" %in% names(s)) as.character(s$higher_in) else ifelse(s$ICI_SMD < 0, "NR", "R")

  tab <- as.data.frame(table(s$group, s$ici), stringsAsFactors = FALSE)
  names(tab) <- c("group", "ici", "n")
  tab <- tab[tab$n > 0, ]
  tab$grp_n <- ave(tab$n, tab$group, FUN = sum)
  tab$pct <- 100 * tab$n / tab$grp_n
  lab <- data.frame(group = c("cases", "controls"),
                    lab = c(sprintf("Enriched in\nCASE\n(n = %d)", sum(tab$n[tab$group == "cases"])),
                            sprintf("Enriched in\nCTRL\n(n = %d)", sum(tab$n[tab$group == "controls"]))),
                    stringsAsFactors = FALSE)

  ct <- table(factor(s$group, levels = c("cases", "controls")),
              factor(s$ici, levels = c("NR", "R")))
  p_chi <- suppressWarnings(stats::chisq.test(ct, correct = TRUE)$p.value)

  ggplot2::ggplot(tab, ggplot2::aes(x = group, y = pct, fill = ici)) +
    ggplot2::geom_col(width = 0.68, colour = NA, alpha = 0.85) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", pct)),
                       position = ggplot2::position_stack(vjust = 0.5), size = 2) +
    ggplot2::scale_fill_manual(values = c(NR = "#0072B2", R = "#E69F00"),
                               breaks = c("NR", "R"),
                               labels = c("Enriched in NR", "Enriched in R"),
                               name = NULL) +
    ggplot2::scale_x_discrete(labels = stats::setNames(lab$lab, lab$group)) +
    ggplot2::scale_y_continuous(limits = c(0, 108), breaks = c(0, 25, 50, 75, 100),
                                expand = c(0, 0)) +
    ggplot2::annotate("text", x = 1.5, y = 103, label = sprintf("Chi-square P = %s", fmt_p(p_chi)),
                      size = 2.2, vjust = 0) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = NULL, y = "Percentage of pairs (%)") +
    theme_pub() + ggplot2::theme(legend.position = "top",
                                 plot.margin = ggplot2::margin(10, 4, 3, 3))
}

#' Dumbbell plot of the top-N pairs by within-patient change (Fig 4F style)
plot_dumbbell <- function(delta, cfg) {
  d <- delta
  d$change <- d$mean_delta_NR - d$mean_delta_R
  n <- min(cfg_get(cfg, "figures", "top_n", default = 20), nrow(d))
  d <- d[order(-d$change), ][seq_len(n), ]
  d$pair <- factor(d$pair, levels = rev(d$pair))

  ggplot2::ggplot(d, ggplot2::aes(y = pair)) +
    ggplot2::geom_segment(ggplot2::aes(x = mean_delta_R, xend = mean_delta_NR, yend = pair),
                          colour = "grey70", linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(x = mean_delta_R, colour = "Responders"), size = 1.4) +
    ggplot2::geom_point(ggplot2::aes(x = mean_delta_NR, colour = "Non-responders"), size = 1.4) +
    ggplot2::scale_colour_manual(values = c(Responders = "#E69F00", "Non-responders" = "#0072B2")) +
    ggplot2::labs(x = "Mean within-patient change (last post-treatment - baseline)",
                  y = NULL, colour = NULL) +
    theme_pub() + ggplot2::theme(legend.position = "top")
}

#' Simple bar chart of the QC flow counts
plot_qc_flow <- function(flow, cfg) {
  flow$step <- factor(flow$step, levels = rev(flow$step))
  ggplot2::ggplot(flow, ggplot2::aes(x = n, y = step)) +
    ggplot2::geom_col(width = 0.6, fill = "#7F8C8D") +
    ggplot2::geom_text(ggplot2::aes(label = n), hjust = -0.1, size = 2.2) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(x = "Samples / pairs", y = NULL) +
    theme_pub()
}


#' Fig 4A style: cohort composition by cancer type and response group
plot_cohort_composition <- function(meta, cfg) {
  d <- as.data.frame(table(meta$disease, meta$group), stringsAsFactors = FALSE)
  names(d) <- c("disease", "group", "n")
  d <- d[d$n > 0, ]
  tot <- stats::aggregate(n ~ disease, d, sum)
  d$pct <- 100 * d$n / tot$n[match(d$disease, tot$disease)]
  lab <- stats::setNames(sprintf("%s\n(n = %d)", tot$disease, tot$n), tot$disease)

  ggplot2::ggplot(d, ggplot2::aes(x = disease, y = pct, fill = group)) +
    ggplot2::geom_col(width = 0.7, colour = NA, alpha = 0.85) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.0f", pct)),
                       position = ggplot2::position_stack(vjust = 0.5), size = 2) +
    ggplot2::scale_fill_manual(values = c(R = "#E69F00", NR = "#0072B2"), name = NULL) +
    ggplot2::scale_x_discrete(labels = lab) +
    ggplot2::scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = "Percentage of samples (%)") +
    theme_pub() + ggplot2::theme(legend.position = "top")
}

#' Fig 4B style: Bray-Curtis PCoA + PERMANOVA
plot_pcoa <- function(prop, meta, cfg) {
  if (!requireNamespace("vegan", quietly = TRUE)) stop("package 'vegan' is required for the PCoA panel")
  axes <- cfg_get(cfg, "figures", "pcoa_axes", default = c(1, 3))
  d <- vegan::vegdist(prop, method = "bray")
  pc <- stats::cmdscale(d, k = max(axes), eig = TRUE)
  eigs <- pc$eig
  pct <- 100 * eigs / sum(eigs[eigs > 0])
  df <- data.frame(PC1 = pc$points[, axes[1]], PC2 = pc$points[, axes[2]], group = meta$group)
  perm <- vegan::adonis2(d ~ group, data = meta,
                         permutations = cfg_get(cfg, "figures", "permanova_perms", default = 999))
  sub <- sprintf("PERMANOVA: R2 = %.4f, P = %s", perm$R2[1], fmt_p(perm$`Pr(>F)`[1]))

  ggplot2::ggplot(df, ggplot2::aes(x = PC1, y = PC2, colour = group)) +
    ggplot2::stat_ellipse(linewidth = 0.3) +
    ggplot2::geom_point(size = 0.8, alpha = 0.7) +
    ggplot2::scale_colour_manual(values = c(R = "#E69F00", NR = "#0072B2"), name = NULL) +
    ggplot2::labs(x = sprintf("PCoA%d (%.2f%%)", axes[1], pct[axes[1]]),
                  y = sprintf("PCoA%d (%.2f%%)", axes[2], pct[axes[2]]), subtitle = sub) +
    theme_pub()
}

#' Fig 4E style: baseline frequency of one phylum pair by response group
plot_baseline_pair <- function(prop, meta, pair, cfg) {
  if (!pair %in% colnames(prop)) stop("pair not found in matrix: ", pair)
  d <- data.frame(value = prop[, pair], group = meta$group)
  d <- d[d$value > 0, , drop = FALSE]
  if (nrow(d) < 4) stop("too few samples with a non-zero value for ", pair)
  p <- suppressWarnings(stats::wilcox.test(value ~ group, data = d)$p.value)

  ggplot2::ggplot(d, ggplot2::aes(x = group, y = value, fill = group)) +
    ggplot2::geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.7, linewidth = 0.3) +
    ggplot2::geom_jitter(width = 0.12, size = 0.3, alpha = 0.35) +
    ggplot2::scale_y_log10() +
    ggplot2::scale_fill_manual(values = c(R = "#E69F00", NR = "#0072B2"), name = NULL) +
    ggplot2::annotate("text", x = 1.5, y = max(d$value) * 1.4,
                      label = sprintf("Wilcoxon P = %s", fmt_p(p)), size = 2.2) +
    ggplot2::labs(x = NULL, y = sprintf("%s frequency", gsub("_to_", "-", pair)),
                  title = "All cohorts pooled") +
    theme_pub() + ggplot2::theme(legend.position = "none")
}


#' Fig 4G style: longitudinal trajectory for one pair
plot_trajectory <- function(pd, cfg, pair = NULL) {
  d <- pd
  if (!is.null(pair) && nzchar(pair)) d <- d[d$pair == pair, , drop = FALSE]
  max_days <- cfg_get(cfg, "figures", "trajectory_max_days", default = 90)
  if (is.finite(max_days)) d <- d[d$days <= max_days, , drop = FALSE]
  if (nrow(d) < 2) stop("no longitudinal rows for pair: ", pair)
  d$group <- factor(as.character(d$group), levels = c("NR", "R"))
  ggplot2::ggplot(d, ggplot2::aes(x = days, y = value, group = patient, colour = group)) +
    ggplot2::geom_line(alpha = 0.5, linewidth = 0.3) +
    ggplot2::geom_point(size = 0.6, alpha = 0.7) +
    ggplot2::scale_colour_manual(values = c(NR = "#0072B2", R = "#E69F00"), name = NULL) +
    ggplot2::labs(x = "Days from treatment start", y = "Pair frequency") +
    theme_pub()
}
