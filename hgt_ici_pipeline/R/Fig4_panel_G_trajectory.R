.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "..", "R", "Fig4_common_shared.R"))

# =============================================================================
# Section 9 - Panel G: longitudinal trajectory for one cohort
# =============================================================================
spec_pp <- function(pd) pd %>% group_by(.id) %>%
  summarise(.prj = .prj[1], .pat = .pat[1], .R = .R[1], .day = .day[1],
            pp = sum(proportion, na.rm = TRUE), .groups = "drop")

## Cohort to cancer-type abbreviation (used in the title).
DIS_OF_PRJ <- c(PRJNA505228 = "HCC", PRJNA397906 = "MEL", PRJNA541981 = "MEL",
                PRJNA762360 = "MEL", PRJEB49516 = "UGB", PRJEB22893 = "MEL")

plot_panel_G <- function(pd, prj = TRAJ_PRJ) {
  ## Follow the original 14_longi_fit_all_cohorts.R workflow:
  ##   Data: PRJNA505228, paired patients with baseline and post-treatment samples, time points where both R and NR are present.
  ##   y = sum of proportions for all Prot-to-Prot pairs in the sample.
  ##   Small points = individual samples; large points = time-point means; lines and bands = linear fits with 95% CI.
  d <- pd %>% filter(.prj == prj, !is.na(.R), is.finite(.day))
  smp <- d %>% group_by(.id, .pat, .day, .R) %>%
    summarise(pp = sum(proportion), .groups = "drop")
  smp <- smp %>% group_by(.pat) %>%
    filter(any(.day == 0), any(.day > 0)) %>% ungroup()          ## Paired patients.
  both <- smp %>% count(.day, .R) %>% count(.day) %>%
    filter(n == 2) %>% pull(.day)                                ## Time points with both R and NR.
  d2 <- smp %>% filter(.day %in% both)
  msg(sprintf("Panel G: %s | paired patients %d | time points %s | samples %d",
              prj, n_distinct(d2$.pat),
              paste(sort(both), collapse = "/"), nrow(d2)))

  pts <- d2 %>% group_by(.day, .R) %>% summarise(pp = mean(pp), .groups = "drop")

  ## LMM interaction P value (same model as the original pipeline).
  P <- NA
  if (requireNamespace("lmerTest", quietly = TRUE)) {
    fit <- tryCatch(lmerTest::lmer(pp ~ .day * .R + (1 | .pat), data = d2),
                    error = function(e) NULL)
    if (!is.null(fit)) {
      co <- summary(fit)$coefficients
      rn <- grep(":", rownames(co), value = TRUE)
      if (length(rn)) P <- co[rn[1], ncol(co)]
    }
  }
  if (is.na(P)) {
    fit <- tryCatch(lm(pp ~ .day * .R, data = d2), error = function(e) NULL)
    if (!is.null(fit)) { co <- summary(fit)$coefficients
      rn <- grep(":", rownames(co), value = TRUE)
      if (length(rn)) P <- co[rn[1], ncol(co)] }
  }
  lab <- sprintf("P = %s", format.pval(P, digits = 2, eps = 1e-3))

  ## Treat time as a discrete factor: with only 2-5 samples per point, equal spacing is clearer.
  d2 <- d2 %>% mutate(day_f = factor(.day, levels = sort(unique(.day))),
                      .R = factor(.R, levels = c("NR", "R")))
  ## Boxplot statistics (whiskers at the most extreme values within 1.5 IQR, matching geom_boxplot).
  bx <- d2 %>% group_by(day_f, .R) %>% group_modify(~{
    box5(.x$pp)
  }) %>% ungroup()
  set.seed(1)

  ggplot(d2, aes(day_f, pp)) +
    ## Boxplot: no border; whiskers are drawn separately from precomputed statistics (dark colour).
    ## Whiskers in two parts (zero-width body plus separate caps), not crossing the box.
    geom_linerange(data = bx, aes(x = day_f, ymin = lo, ymax = q1, colour = .R),
                   linewidth = 0.4, inherit.aes = FALSE,
                   position = position_dodge(width = 0.68)) +
    geom_linerange(data = bx, aes(x = day_f, ymin = q3, ymax = hi, colour = .R),
                   linewidth = 0.4, inherit.aes = FALSE,
                   position = position_dodge(width = 0.68)) +
    geom_errorbar(data = bx, aes(x = day_f, ymin = lo, ymax = lo, colour = .R),
                  width = 0.34, linewidth = 0.4, inherit.aes = FALSE,
                  position = position_dodge(width = 0.68)) +
    geom_errorbar(data = bx, aes(x = day_f, ymin = hi, ymax = hi, colour = .R),
                  width = 0.34, linewidth = 0.4, inherit.aes = FALSE,
                  position = position_dodge(width = 0.68)) +
    geom_boxplot(aes(fill = .R), width = 0.62, outlier.shape = NA,
                 linewidth = 0.35, alpha = FILL_ALPHA, colour = NA,
                 position = position_dodge(width = 0.68)) +
    ## Add the median line separately (dark, no legend) because it disappears with the border.
    stat_summary(aes(colour = .R, group = .R), fun = median,
                 fun.min = median, fun.max = median, geom = "errorbar",
                 width = 0.62, linewidth = 0.5, show.legend = FALSE,
                 position = position_dodge(width = 0.68)) +
    ## Overlay individual samples (small points, limited overlap with boxes).
    geom_point(aes(colour = .R), size = 0.85, alpha = 0.55, stroke = 0,
               position = position_jitterdodge(jitter.width = 0.14,
                                               dodge.width = 0.68, seed = 1)) +
    ## Centre the P value above the panel.
    annotate("text", x = (nlevels(d2$day_f) + 1) / 2, y = Inf, hjust = 0.5,
             vjust = 1.4, label = lab, size = tsize(BASE_SIZE), colour = "grey15") +
    scale_colour_manual(values = PAL_RESP_DK, guide = "none") +
    ## Use fill colours in the legend, matching the boxes and panels A / C.
    scale_fill_manual(values = PAL_RESP, name = "Response",
                      guide = guide_legend(override.aes = list(alpha = FILL_ALPHA,
                                                               colour = NA))) +
    scale_x_discrete(labels = function(x) x) +
    labs(x = "Days after treatment start",
         y = "Prot-Prot HGT frequency",
         title = sprintf("%s (%s) \u2014 Paired patients only", prj,
                         ifelse(prj %in% names(DIS_OF_PRJ), DIS_OF_PRJ[[prj]], ""))) +
    THEME + theme(panel.grid = element_blank(),
                  plot.title = element_text(size = BASE_SIZE + 0.5, face = "bold",
                                            hjust = 0, lineheight = 0.95),
                  legend.position = "right",
                  legend.title = element_text(size = BASE_SIZE),
                  legend.text  = element_text(size = BASE_SIZE))
}


render_panel_G <- function(save = TRUE) {
  pd <- tryCatch(read_pair_detail(), error = function(e) { message("Pair-detail read failed: ", e$message); NULL })
  if (is.null(pd)) return(invisible(NULL))
  p <- tryCatch(plot_panel_G(pd), error = function(e) { warning(e); NULL })
  if (!is.null(p) && save) save_panel(p, "Fig4_G_trajectory", 80 * MM_IN, 66 * MM_IN)
  invisible(p)
}

## Render only when this file is run directly; sourcing it only defines functions.
if (sys.nframe() == 0) render_panel_G()
