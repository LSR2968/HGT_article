.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "..", "R", "Fig4_common_shared.R"))

# =============================================================================
# Section 7 - Panel E: baseline P-P frequency (genus level)
# =============================================================================
## Select per-sample values for panel E according to E_SCOPE.
pp_for_scope <- function(mat_pp, md, scope = E_SCOPE) {
  if (scope == "all_baseline" || !file.exists(PERSAMPLE_G)) {
    if (scope != "all_baseline") message("!! Per-sample file missing; falling back to all_baseline.")
    return(pp_burden(mat_pp, md))
  }
  ps <- read.csv(PERSAMPLE_G, stringsAsFactors = FALSE) %>% as_tibble()
  paired <- ps %>% group_by(ProjectID, Patient_ID) %>%
    filter(any(is_baseline) & any(!is_baseline)) %>% ungroup()
  sel <- switch(scope,
    longi_baseline  = ps %>% filter(is_baseline),
    paired_baseline = paired %>% filter(is_baseline),
    paired_all      = paired,
    stop("Unknown E_SCOPE: ", scope))
  msg(sprintf("Panel E scope = %s -> %d samples", scope, nrow(sel)))
  sel %>% transmute(.id = as.character(RunID), .prj = ProjectID, .dis = Disease,
                    .R = recode(toupper(trimws(Group2)), "R" = "R", "NR" = "NR",
                                .default = NA_character_),
                    pp = as.numeric(proportion))
}

pp_burden <- function(mat_pp, md) {
  tibble(.id = rownames(mat_pp), pp = as.numeric(rowSums(mat_pp))) %>% inner_join(md, by = ".id")
}

plot_panel_E <- function(pp) {
  d <- pp %>% filter(!is.na(.R))
  if (nrow(d) < 10) die("Panel E: too few samples (", nrow(d), ")")
  ## Use NR before R.
  d$.R <- factor(d$.R, levels = c("NR", "R"))
  s  <- hedges_g(d$pp[d$.R == "R"], d$pp[d$.R == "NR"])
  pt <- tryCatch(wilcox.test(pp ~ .R, data = d)$p.value, error = function(e) NA)
  ## Show only P and the effect size g; put n and the direction convention in the caption.
  ## Compute g and P on the linear scale (the Wilcoxon rank test is invariant to monotone transforms).
  lab <- sprintf("P = %s",
                 ifelse(is.na(pt), "n.a.", format.pval(pt, digits = 2, eps = 1e-3)))

  ## Use log10(pp + 1e-4) on the y axis because 24.3% of samples are exactly zero;
  ## the 1e-4 offset is below the smallest non-zero value (1.85e-4), so zero and non-zero values do not overlap.
  OFFSET <- 1e-4
  d$y <- log10(d$pp + OFFSET)
  ## Option A: remove the artificial zero tick and keep only true log ticks;
  ## zero values remain at -4 (the bottom row of points) and are explained in the caption.
  ybrk <- c(-3, -2, -1)
  ylab <- c("0.001", "0.01", "0.1")

  ## Five-number summary: draw whiskers from the cap to the box edge so the line does not cross the box.
  bx <- d %>% group_by(.R) %>% group_modify(~{
    box5(.x$y)
  }) %>% ungroup()

  ggplot(d, aes(.R, y, fill = .R, colour = .R)) +
    ## Draw whiskers in two parts: a zero-width body plus separate caps, so the line does not cross the box.
    geom_linerange(data = bx, aes(x = .R, ymin = lo, ymax = q1, colour = .R),
                   linewidth = 0.4, inherit.aes = FALSE) +
    geom_linerange(data = bx, aes(x = .R, ymin = q3, ymax = hi, colour = .R),
                   linewidth = 0.4, inherit.aes = FALSE) +
    geom_errorbar(data = bx, aes(x = .R, ymin = lo, ymax = lo, colour = .R),
                  width = 0.26, linewidth = 0.4, inherit.aes = FALSE) +
    geom_errorbar(data = bx, aes(x = .R, ymin = hi, ymax = hi, colour = .R),
                  width = 0.26, linewidth = 0.4, inherit.aes = FALSE) +
    geom_boxplot(width = 0.52, outlier.shape = NA, linewidth = 0.35,
                 alpha = FILL_ALPHA, colour = NA) +
    stat_summary(aes(colour = .R), fun = median, fun.min = median, fun.max = median,
                 geom = "errorbar", width = 0.52, linewidth = 0.5,
                 show.legend = FALSE) +
    ## Individual points are omitted: the groups contain 353 / 314 samples, including 162 zeros (24.3%),
    ## which are already reflected in the lower box and whisker (the R-group Q1 is exactly zero).
    ## Place the annotation inside the upper-right corner (no data there) instead of using a subtitle outside the panel.
    annotate("text", x = 1.5, y = Inf, hjust = 0.5, vjust = 1.6, label = lab,
             size = tsize(BASE_SIZE), colour = "grey15") +
    scale_fill_manual(values = PAL_RESP, guide = "none") +
    scale_colour_manual(values = PAL_RESP_DK, guide = "none") +
    scale_y_continuous(breaks = ybrk, labels = ylab) +
    labs(x = NULL,
         y = "Baseline genus-level\nProt-Prot HGT frequency",
         title = sprintf("All cohorts pooled\n(n = %d)", nrow(d))) +
    THEME + theme(plot.title = element_text(size = BASE_SIZE + 0.5, face = "bold",
                                            hjust = 0.5))
}

# =============================================================================

render_panel_E <- function(md = read_meta(), save = TRUE) {
  mat_pp <- read_pair_matrix(MAT_E)
  pp <- tryCatch(pp_for_scope(mat_pp, md), error = function(e) { warning(e); NULL })
  if (is.null(pp)) return(invisible(NULL))
  if (save) write.csv(pp %>% select(.id, .prj, .dis, .R, pp),
                      file.path(OUT_DIR, "Fig4_E_baseline_PP.csv"), row.names = FALSE)
  p <- tryCatch(plot_panel_E(pp), error = function(e) { warning(e); NULL })
  if (!is.null(p) && save) save_panel(p, "Fig4_E_baseline_PP", 46 * MM_IN, 54 * MM_IN)
  invisible(p)
}

## Render only when this file is run directly; sourcing it only defines functions.
if (sys.nframe() == 0) render_panel_E()
