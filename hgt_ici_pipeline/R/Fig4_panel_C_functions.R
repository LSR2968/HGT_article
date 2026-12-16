.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "..", "R", "Fig4_common_shared.R"))

# =============================================================================
# Section 5b - Panel C: cross-cohort direction consistency
# =============================================================================
## Use CC_P < 0.05 pairs, split by case-control direction,
## then classify their ICI direction as NR (ICI_SMD < 0) or R (ICI_SMD > 0).
build_panel_C <- function() {
  if (!file.exists(C_SHARED)) die("Panel C data not found: ", C_SHARED)
  d <- read.csv(C_SHARED, stringsAsFactors = FALSE) %>% as_tibble()
  need <- c("tax_pair", "CC_SMD", "CC_P", "ICI_SMD")
  miss <- setdiff(need, colnames(d)); if (length(miss)) die("Panel C data missing columns: ", paste(miss, collapse = ", "))

  s <- d %>% filter(CC_P < C_P_CUT, is.finite(CC_SMD), is.finite(ICI_SMD))
  grp <- s %>% mutate(group = ifelse(CC_SMD > 0, "cases", "controls"),
                      ici   = ifelse(ICI_SMD < 0, "NR", "R"))
  tab <- grp %>% count(group, ici) %>%
    group_by(group) %>% mutate(N = sum(n), pct = 100 * n / N) %>% ungroup()

  ## 2x2 test (Yates chi-square and Fisher exact test).
  m <- grp %>% count(group, ici) %>% tidyr::pivot_wider(names_from = ici, values_from = n,
                                                        values_fill = 0)
  a <- m$NR[m$group == "cases"];  b <- m$R[m$group == "cases"]
  cc<- m$NR[m$group == "controls"]; dd<- m$R[m$group == "controls"]
  ct <- matrix(c(a, b, cc, dd), nrow = 2, byrow = TRUE)
  p_chisq <- tryCatch(suppressWarnings(chisq.test(ct, correct = TRUE)$p.value), error = function(e) NA)
  p_fish  <- tryCatch(fisher.test(ct)$p.value, error = function(e) NA)
  or_fish <- tryCatch(unname(fisher.test(ct)$estimate), error = function(e) NA)

  msg(sprintf("Panel C: CC_P < %.2f, %d pairs | cases %d (NR %d / R %d) | controls %d (NR %d / R %d)",
              C_P_CUT, nrow(s), a + b, a, b, cc + dd, cc, dd))
  msg(sprintf("        chi2(Yates) P = %s | Fisher P = %s | OR = %.2f",
              format.pval(p_chisq, digits = 2, eps = 1e-16),
              format.pval(p_fish, digits = 2, eps = 1e-16), or_fish))
  list(tab = tab, p_chisq = p_chisq, p_fish = p_fish, or = or_fish,
       n_sig = nrow(s), n_all = nrow(d))
}

plot_panel_C <- function(cd) {
  ## build_panel_C already computed the group totals; use them directly.
  tab <- cd$tab %>%
    mutate(group = factor(group, levels = c("cases", "controls")),
           ici   = factor(ici, levels = c("NR", "R")),
           lab   = ifelse(group == "cases",
                          sprintf("Enriched in\nCASE\n(n = %d)", N),
                          sprintf("Enriched in\nCTRL\n(n = %d)", N))) %>%
    arrange(group, ici)
  lab <- tab %>% distinct(group, lab)
  labmap <- setNames(lab$lab, as.character(lab$group))

  ## Place statistics at the bottom because the bars fill 100% of the panel.
  cap <- sprintf("Chi-square P = %s",
                 format.pval(cd$p_chisq, digits = 2, eps = 1e-16))

  ggplot(tab, aes(group, pct, fill = ici)) +
    geom_col(width = 0.68, colour = NA, alpha = FILL_ALPHA) +
    geom_text(aes(label = sprintf("%.1f%%", pct)),
              position = position_stack(vjust = 0.5),
              size = tsize(BASE_SIZE), colour = "grey10") +
    ## Use the same colours as panel A (NR blue #0072B2, R orange #E69F00).
    scale_fill_manual(values = PAL_A_LEGACY,
                      breaks = c("NR", "R"),
                      labels = c("Enriched in NR", "Enriched in R"),
                      name = NULL) +
    scale_x_discrete(labels = labmap) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0)),
                       breaks = c(0, 25, 50, 75, 100)) +
    ## Place statistics below the legend and above the panel (clip = "off" allows drawing outside).
    annotate("text", x = 1.5, y = 100, vjust = -0.35, label = cap,
             size = tsize(BASE_SIZE), colour = "grey15") +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = "Percentage of pairs (%)") +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    THEME + theme(legend.position = "top",
                  legend.box.spacing = unit(13, "pt"),
                  legend.text = element_text(size = BASE_SIZE),
                  legend.key.size = unit(7, "pt"),
                  axis.text.x = element_text(size = BASE_SIZE, lineheight = 1.0),
                  axis.text.y = element_text(size = BASE_SIZE, lineheight = 1.0),
                  axis.title  = element_text(size = BASE_SIZE + 0.5),
                  plot.margin = margin(2, 6, 2, 2))
}


render_panel_C <- function(save = TRUE) {
  cd <- tryCatch(build_panel_C(), error = function(e) { warning(e); NULL })
  p <- if (!is.null(cd)) tryCatch(plot_panel_C(cd), error = function(e) { warning(e); NULL }) else NULL
  if (!is.null(p) && save) save_panel(p, "Fig4_C_consistency", 52.2 * MM_IN, 98.7 * MM_IN)
  invisible(p)
}

## Render only when this file is run directly; sourcing it only defines functions.
if (sys.nframe() == 0) render_panel_C()
