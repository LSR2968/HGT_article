.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "..", "R", "Fig4_common_shared.R"))

# =============================================================================
# Section 5 - Panel B: PCoA (Bray-Curtis)
# =============================================================================
build_pca_B <- function(md) {
  if (!file.exists(PHY_RDS)) die("Phylum-level RDS not found: ", PHY_RDS)
  acc <- readRDS(PHY_RDS) %>% as_tibble()
  colnames(acc)[3] <- "RunID"
  acc <- acc %>% select(RunID, tax_pair, number) %>% mutate(RunID = as.character(RunID))

  tot <- acc %>% group_by(RunID) %>% summarise(tot = sum(number), .groups = "drop")
  wide <- acc %>%
    complete(RunID, tax_pair, fill = list(number = 0)) %>%
    left_join(tot, by = "RunID") %>%
    mutate(prop = ifelse(tot > 0, number / tot, 0)) %>%
    select(RunID, tax_pair, prop) %>%
    pivot_wider(names_from = tax_pair, values_from = prop) %>%
    column_to_rownames("RunID") %>% as.matrix()
  wide <- wide[, apply(wide, 2, var) > 0, drop = FALSE]
  msg(sprintf("Panel B: %d samples x %d phylum pairs (%s)", nrow(wide), ncol(wide), basename(PHY_RDS)))

  ## Use the same Bray-Curtis, PCoA and PERMANOVA computation as the original pipeline.
  ## AXES selects the displayed axes (default 1 and 3); set AXES <- c(1, 2) to display axes 1 and 2.
  AXES <- c(1, 3)
  dd_all <- vegan::vegdist(wide, method = "bray")
  pco <- stats::cmdscale(dd_all, k = max(AXES), eig = TRUE)
  eig <- pco$eig
  pos <- eig[eig > 0]                      # Normalize PCoA variance by positive eigenvalues only.
  ve <- 100 * eig[AXES] / sum(pos)
  pts <- pco$points[, AXES, drop = FALSE]
  colnames(pts) <- c("PC1", "PC2")         # Keep PC1/PC2 names so plotting code is unchanged.
  sc <- as_tibble(pts, rownames = ".id") %>%
    inner_join(md %>% select(.id, .R), by = ".id") %>% filter(!is.na(.R))

  pm <- list(R2 = NA, p = NA)
  if (requireNamespace("vegan", quietly = TRUE)) {
    set.seed(1)
    dd <- vegan::vegdist(wide[sc$.id, , drop = FALSE], method = "bray")
    a  <- tryCatch(vegan::adonis2(dd ~ factor(sc$.R), permutations = N_PERM_ADONIS), error = function(e) NULL)
    if (!is.null(a)) { tb <- as.data.frame(a); pm <- list(R2 = tb$R2[1], p = tb$`Pr(>F)`[1]) }
  }
  list(sc = sc, ve = ve, pm = pm, axlab = sprintf("PCoA%d", AXES))
}

plot_panel_B <- function(b) {
  sc <- b$sc; ve <- b$ve; pm <- b$pm
  if (nrow(sc) < 10) die("Panel B: too few valid samples (", nrow(sc), ")")
  cen <- sc %>% group_by(.R) %>% summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

  ## Wilcoxon P values for PC1 / PC2 between groups, shown in the marginal boxplots.
  p1 <- tryCatch(wilcox.test(PC1 ~ .R, data = sc)$p.value, error = function(e) NA)
  p2 <- tryCatch(wilcox.test(PC2 ~ .R, data = sc)$p.value, error = function(e) NA)
  fmtp <- function(p) if (is.na(p)) "P = n.a." else
    if (p < 1e-4) sprintf("P = %.1e", p) else sprintf("P = %.3f", p)

  ## Axis ranges include the ellipses and padding; annotations are anchored at the lower left.
  pad_x <- diff(range(sc$PC1)) * 0.06; pad_y <- diff(range(sc$PC2)) * 0.08
  xlim  <- range(sc$PC1) + c(-pad_x, pad_x)
  ylim  <- range(sc$PC2) + c(-pad_y, pad_y)

  ## Place the PERMANOVA label at the lower left with a white background.
  ann <- sprintf("PERMANOVA: P = %s, R\u00b2 = %.4f",
                 ifelse(is.na(pm$p), "n.a.", format(pm$p, digits = 2)), pm$R2)

  ## The main plot and right boxplot must share the same PC2 range so their scales align.
  ylimB <- range(sc$PC2); ylimB <- ylimB + c(-1, 1) * diff(ylimB) * 0.05
  xr2 <- range(sc$PC1); yl2 <- ylimB

  ## Add black borders to all three panels and remove individual axis lines.
  BORDER <- theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
    axis.line    = element_blank())

  ## ---- Main plot ----
  main <- ggplot(sc, aes(PC1, PC2, colour = .R)) +
    geom_hline(yintercept = 0, linewidth = 0.22, colour = "grey85") +
    geom_vline(xintercept = 0, linewidth = 0.22, colour = "grey85") +
    stat_ellipse(aes(group = .R), type = "norm", level = 0.68,
                 linetype = "dashed", linewidth = 0.55, show.legend = FALSE) +
    geom_point(size = 0.7, alpha = FILL_ALPHA, stroke = 0) +
    geom_point(data = cen, shape = 4, size = 4.2, stroke = 1.25) +   # shape=4 uses colour and is coloured by group.
    ## Place the PERMANOVA label inside the upper-right corner, as in the reference figure.
    ## Use a label with an adaptive white background that covers only the text.
    annotate("label", x = Inf, y = -Inf, hjust = 1.03, vjust = -0.55, label = ann,
             size = tsize(BASE_SIZE), lineheight = 1.0, colour = "grey15",
             fill = alpha("white", 0.88), label.size = NA,
             label.padding = unit(1.1, "pt")) +
    scale_y_continuous(limits = ylimB, expand = c(0, 0)) +
    scale_colour_manual(values = PAL_RESP, name = NULL,
                        guide = guide_legend(override.aes = list(size = 1.8, alpha = 1, shape = 16))) +
    labs(x = sprintf("%s (%.2f%%)", b$axlab[1], ve[1]),
         y = sprintf("%s (%.2f%%)", b$axlab[2], ve[2])) +
    THEME + BORDER + theme(
      legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
      legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
      legend.key = element_blank(),
      legend.text = element_text(size = BASE_SIZE - 0.5),
      legend.spacing.y = unit(0, "pt"), legend.key.size = unit(7, "pt"),
      plot.margin = margin(0, 0, 0, 0))

  ## Five-number summary (whiskers do not cross the box).
  bx_top <- sc %>% group_by(.R) %>% group_modify(~{
    box5(.x$PC1)
  }) %>% ungroup() %>% mutate(.R = factor(.R, levels = c("R", "NR")))
  bx_right <- sc %>% group_by(.R) %>% group_modify(~{
    box5(.x$PC2)
  }) %>% ungroup() %>% mutate(.R = factor(.R, levels = c("NR", "R")))

  ## ---- Top boxplot (PC1): border, group labels on the left, P above the border ----
  top <- ggplot(sc, aes(PC1, .R, fill = .R, colour = .R)) +
    geom_linerange(data = bx_top, aes(y = .R, xmin = lo, xmax = q1, colour = .R),
                   orientation = "y", linewidth = 0.4, inherit.aes = FALSE) +
    geom_linerange(data = bx_top, aes(y = .R, xmin = q3, xmax = hi, colour = .R),
                   orientation = "y", linewidth = 0.4, inherit.aes = FALSE) +
    geom_errorbarh(data = bx_top, aes(y = .R, xmin = lo, xmax = lo, colour = .R),
                   height = 0.30, linewidth = 0.4, inherit.aes = FALSE) +
    geom_errorbarh(data = bx_top, aes(y = .R, xmin = hi, xmax = hi, colour = .R),
                   height = 0.30, linewidth = 0.4, inherit.aes = FALSE) +
    geom_boxplot(width = 0.58, outlier.shape = NA, linewidth = 0.35,
                 alpha = FILL_ALPHA, colour = NA) +
    stat_summary(aes(colour = .R), fun = median, fun.min = median, fun.max = median,
                 geom = "errorbar", width = 0.58, linewidth = 0.55,
                 show.legend = FALSE) +
    scale_fill_manual(values = PAL_RESP, guide = "none") +
    ## Y axis from top to bottom is NR, R, consistent with the other panels.
    scale_y_discrete(limits = c("R", "NR")) +
    scale_colour_manual(values = PAL_RESP, guide = "none") +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = NULL) +
    THEME + BORDER + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                           axis.title.x = element_blank(),
                           axis.text.y = element_text(size = BASE_SIZE, colour = "black"),
                           axis.ticks.y = element_blank(),
                           plot.margin = margin(0, 0, 0, 0))

  ## ---- Right boxplot (PC2): border, vertical group labels at the bottom, P above the border ----
  right <- ggplot(sc, aes(.R, PC2, fill = .R, colour = .R)) +
    geom_linerange(data = bx_right, aes(x = .R, ymin = lo, ymax = q1, colour = .R),
                   linewidth = 0.4, inherit.aes = FALSE) +
    geom_linerange(data = bx_right, aes(x = .R, ymin = q3, ymax = hi, colour = .R),
                   linewidth = 0.4, inherit.aes = FALSE) +
    geom_errorbar(data = bx_right, aes(x = .R, ymin = lo, ymax = lo, colour = .R),
                  width = 0.20, linewidth = 0.4, inherit.aes = FALSE) +
    geom_errorbar(data = bx_right, aes(x = .R, ymin = hi, ymax = hi, colour = .R),
                  width = 0.20, linewidth = 0.4, inherit.aes = FALSE) +
    geom_boxplot(width = 0.42, outlier.shape = NA, linewidth = 0.35,
                 alpha = FILL_ALPHA, colour = NA) +
    stat_summary(aes(colour = .R), fun = median, fun.min = median, fun.max = median,
                 geom = "errorbar", width = 0.42, linewidth = 0.55,
                 show.legend = FALSE) +
    annotate("text", x = 1.5, y = Inf, vjust = -0.55, label = fmtp(p2),
             size = tsize(BASE_SIZE)) +
    scale_fill_manual(values = PAL_RESP, guide = "none") +
    scale_x_discrete(limits = c("NR", "R")) +
    scale_colour_manual(values = PAL_RESP, guide = "none") +
    coord_cartesian(ylim = ylimB, clip = "off") +
    labs(x = NULL, y = NULL) +
    THEME + BORDER + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                           axis.title.x = element_blank(),
                           axis.text.x = element_text(size = BASE_SIZE, angle = 0,
                                                      hjust = 0.5, vjust = 1, colour = "black"),
                           axis.ticks.x = element_blank(),
                           plot.margin = margin(11, 4, 4, 0))

  ## P value for the top boxplot: vertical text in the upper-right empty area, aligned with the main plot right edge.
  ## Top P value: vertical bold text outside the top boxplot on the right, matching the reference style.
  ptxt <- ggplot() +
    annotate("text", x = 0.0, y = 0.5, label = fmtp(p1), angle = -90,
             hjust = 0.5, vjust = 0.5,
             size = tsize(BASE_SIZE), colour = "grey15") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    theme_void() + theme(plot.margin = margin(4, 2, 0, 2))

  (top + ptxt + main + right) +
    ## Apply margins to the whole patchwork with `&`; per-panel plot.margin is ineffective.
    plot_layout(widths = c(1, 0.30), heights = c(0.22, 1), guides = "keep") &
    theme(plot.margin = margin(1, 1, 1, 1))
}


render_panel_B <- function(md = read_meta(), save = TRUE) {
  b <- tryCatch(build_pca_B(md), error = function(e) { warning(e); NULL })
  p <- if (!is.null(b)) tryCatch(plot_panel_B(b), error = function(e) { warning(e); NULL }) else NULL
  if (!is.null(p) && save) save_panel(p, "Fig4_B_PCA", 100 * MM_IN, 86 * MM_IN)
  invisible(p)
}

## Render only when this file is run directly; sourcing it only defines functions.
if (sys.nframe() == 0) render_panel_B()
