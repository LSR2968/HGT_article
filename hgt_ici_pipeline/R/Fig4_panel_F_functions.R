## =============================================================================
## Panel F dumbbell plot.
##   Based on the original render_panel_F layout (no main title, 16 rows,
##   "Detected pairs (n = 83)", point size 1.45, and P = 0.031).
##   Changes:
##     1) Add a y-axis title to the inset boxplot.
##     2) Restrict the y range to -0.003 to 0.005 (ticks 0/0.0025/0.005),
##        improving readability; the single point above the limit (Escherichia-Escherichia)
##        is marked with a top triangle and "0.013"; the datum is retained in all statistics.
##     3) Replace brackets with a P label at the upper left and a truncation marker at the upper right,
##        because brackets cannot be drawn above the highest point after truncating the axis.
##   Output: Fig4_F_dumbbell.pdf/.svg (94.8 x 85.2 mm, assembly slot).
## =============================================================================
.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "..", "R", "Fig4_panel_F_data.R"))   ## build_F_data / COL_F / THEME / save_panel

render_panel_F <- function(save = TRUE) {
  res <- tryCatch(build_F_data(), error = function(e) { warning(e); NULL })
  if (is.null(res)) return(invisible(NULL))
  if (save) write.csv(res$stats, file.path(OUT_DIR, "Fig4_F_pair_delta.csv"),
                      row.names = FALSE)
  stats_pair <- res$stats
  testable <- stats_pair %>% filter(!is.na(p_interaction))
  top_pair <- testable %>%
    filter(n_R + n_NR > 0) %>%
    mutate(diff = mean_delta_NR - mean_delta_R) %>%
    arrange(desc(diff)) %>%
    slice_head(n = 20) %>%
    mutate(lab = forcats::fct_reorder(gsub("_to_", "-", tax_pair), diff))

  box <- testable %>% select(pair = tax_pair, R = mean_delta_R, NR = mean_delta_NR) %>%
    pivot_longer(c(R, NR), names_to = "Response", values_to = "md") %>%
    mutate(Response = factor(Response, levels = c("NR", "R")))
  n_t <- nrow(testable)
  w_pair <- suppressWarnings(wilcox.test(
    testable$mean_delta_R, testable$mean_delta_NR, paired = TRUE)$p.value)

  ## Y axis: main range -0.003 to 0.005; only E. coli-E. coli (0.0134) exceeds the limit.
  y_hi   <- 0.005
  y_lo   <- -0.003
  y_mark <- y_hi * 0.96            # Triangle marker height, just inside the upper limit.
  y_lab  <- y_hi * 0.955           # Height of the "0.013" label.
  y_ptxt <- y_hi * 0.845           # P-label height, clear of the top marker.

  ## Five-number summary (whiskers do not cross the box).
  bx5 <- box %>% group_by(Response) %>% group_modify(~{
    box5(.x$md)
  }) %>% ungroup() %>% mutate(xn = as.numeric(Response))

  p_box <- ggplot(box, aes(as.numeric(Response), md, fill = Response, colour = Response)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey65", linetype = "22") +
    geom_linerange(data = bx5, aes(x = as.numeric(Response), ymin = lo, ymax = q1, colour = Response),
                   inherit.aes = FALSE, linewidth = 0.35) +
    geom_linerange(data = bx5, aes(x = as.numeric(Response), ymin = q3, ymax = hi, colour = Response),
                   inherit.aes = FALSE, linewidth = 0.35) +
    geom_errorbar(data = bx5, aes(x = as.numeric(Response), ymin = lo, ymax = lo, colour = Response),
                  width = 0.17, inherit.aes = FALSE, linewidth = 0.35) +
    geom_errorbar(data = bx5, aes(x = as.numeric(Response), ymin = hi, ymax = hi, colour = Response),
                  width = 0.17, inherit.aes = FALSE, linewidth = 0.35) +
    geom_boxplot(width = 0.33, outlier.shape = NA, linewidth = 0.35,
                 alpha = FILL_ALPHA, colour = NA) +
    stat_summary(aes(colour = Response), fun = median, fun.min = median, fun.max = median,
                 geom = "errorbar", width = 0.33, linewidth = 0.45,
                 show.legend = FALSE) +
    scale_x_continuous(limits = c(0.25, 2.75), breaks = c(1, 2),
                       labels = c("NR", "R"), expand = c(0, 0)) +
    scale_fill_manual(values = COL_F, guide = "none") +
    scale_colour_manual(values = c(NR = COL_NR_DK, R = COL_R_DK), guide = "none") +
    scale_y_continuous(breaks = c(0, 0.0025, 0.005),
                       labels = c("0", "0.0025", "0.005")) +
    coord_cartesian(ylim = c(y_lo, y_hi), expand = FALSE, clip = "off") +
    ## P value: upper left inside the panel.
    ## Value above the limit: top triangle plus numeric label.
    annotate("point", x = 1, y = 0.00432, shape = 17, size = 0.75,
             colour = "grey45") +
    annotate("text", x = 1.10, y = 0.00426, label = "0.013", hjust = 0,
             size = tsize(BASE_SIZE - 2.6), colour = "grey45") +
    ## Axis break: erase a short segment of the left spine with a white line, then draw two slashes.
    ## The inset viewport clips elements outside the panel, so the slashes must be drawn inside.
    annotate("segment", x = 0.25, xend = 0.25, y = 0.00416, yend = 0.00496,
             colour = "white", linewidth = 0.9) +
    annotate("segment", x = 0.25, xend = 0.405, y = 0.00424, yend = 0.00450,
             colour = "grey15", linewidth = 0.4) +
    annotate("segment", x = 0.25, xend = 0.405, y = 0.00460, yend = 0.00486,
             colour = "grey15", linewidth = 0.4) +
    labs(x = NULL, y = "Mean \u0394 genus-level\nProt-Prot HGT frequency\n(clipped at 0.005)",
         title = sprintf("All evaluable pairs (n = %d)\nP = %s", n_t,
                         format.pval(w_pair, digits = 2, eps = 1e-3))) +
    theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
    theme(panel.background = element_rect(fill = "white", colour = "grey75",
                                          linewidth = 0.3),
          plot.background  = element_blank(),   # Transparent: do not cover dumbbell points.
          panel.grid = element_blank(),
          axis.text  = element_text(size = BASE_SIZE - 1.9, colour = "grey15"),
          axis.title.x = element_blank(),
          axis.title.y = element_text(size = BASE_SIZE - 2.0, colour = "grey15",
                                      margin = margin(r = 1)),
          plot.title = element_text(size = BASE_SIZE - 1.4, hjust = 0.5, face = "plain",
                                    family = BASE_FAMILY, colour = "grey15",
                                    lineheight = 1.0),
          plot.title.position = "panel",
          plot.margin = margin(2, 4, 2, 4))

  p_dumb <- ggplot(top_pair, aes(y = lab)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey65", linetype = "22") +
    geom_segment(aes(x = mean_delta_R, xend = mean_delta_NR, yend = lab),
                 colour = "grey72", linewidth = 0.85) +
    geom_point(aes(x = mean_delta_R, fill = "R"), shape = 21, size = 1.15,
               stroke = 0.35, colour = "white") +
    geom_point(aes(x = mean_delta_NR, fill = "NR"), shape = 21, size = 1.15,
               stroke = 0.35, colour = "white") +
    scale_fill_manual(values = COL_F, name = "Response") +
    scale_x_continuous(
      name = "Mean \u0394 HGT frequency (last post-treatment \u2212 baseline)",
      labels = label_number(accuracy = 0.005),
      expand = expansion(mult = c(0.08, 0.12))) +
    labs(y = NULL) +
    THEME + theme(axis.text.y = element_text(size = BASE_SIZE),
                  axis.title.x = element_text(size = BASE_SIZE - 0.5),
                  plot.margin = margin(2, 4, 2, 4))

  ## Widen the inset left boundary from 0.30 to 0.265 to make room for the y-axis title.
  p <- p_dumb + patchwork::inset_element(
      p_box, left = 0.33, bottom = 0.16, right = 0.995, top = 0.66)
  p <- p & theme(legend.position = "top", legend.direction = "horizontal",
                 legend.justification = "right",
                 legend.title = element_text(size = BASE_SIZE),
                 legend.text  = element_text(size = BASE_SIZE),
                 legend.margin = margin(0, 0, 1, 0))
  ## Upper-left text: same size as the inset y-axis title (BASE_SIZE - 2), just above the inset left edge,
  ## aligned with the top legend (the legend is right-aligned, leaving space on the left).
  p <- cowplot::ggdraw(patchwork::patchworkGrob(p)) +
    cowplot::draw_label("Top 20 evaluable pairs", x = 0.084, y = 0.972, hjust = 0,
                        size = BASE_SIZE, fontfamily = BASE_FAMILY,
                        colour = "grey15")
  if (!is.null(p) && save) save_panel(p, "Fig4_F_dumbbell", 94.8 * MM_IN, 85.2 * MM_IN)
  invisible(p)
}

if (sys.nframe() == 0) render_panel_F()
