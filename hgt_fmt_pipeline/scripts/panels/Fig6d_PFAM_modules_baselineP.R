# ==============================================================================
# Fig6d_PFAM_modules_baselineP.R -- v9 of the main script (2026-11-16, README item 35):
#   Adds role-specific font sizes (TICK_PT/TITLE_PT/LEG_PT/NS_MM/CNT_MM; override with FIG6D_*),
#   ELEM controls graphical elements only; run: FIG6D_WIDE=1 FIG6D_BASE=16 FIG6D_ELEM=1.6 FIG6D_TAG=_v9
#   Rscript scripts/Fig6d_PFAM_modules_baselineP.R; writes _v9 without overwriting v8.
# ==============================================================================
# ==============================================================================
# Fig6d_PFAM_modules_baselineP.R
# Post-FMT trajectories for two Pfam modules (Translation and Colonization / adhesion),
# with the baseline two-group Mann-Whitney P annotated at Pre.
#
# Plotting parameters follow the CLEAN version of module_trajectory_20261111/module_trajectory_box.R:
#   Low #E69F00 / High #0072B2, a break between Pre and post-FMT, boxes = patient means, points = patients,
#   Low/High sample counts at the bottom, and a log10 y-axis when the range is large.
# Adds a single line at Pre: "Pre: P = 0.xxx".
#
# Output (new filenames; does not overwrite Fig6d_dynamics or other existing files):
#   figs_real/Fig6_assembled/Fig6d_PFAM_modules_baselineP.png / .pdf
#   figs_real/Fig6_assembled/Fig6d_PFAM_modules_baselineP_stats.csv
# ==============================================================================
suppressMessages({
  library(readxl); library(ggplot2); library(dplyr); library(tidyr)
  library(scales); library(patchwork)
})

# Runtime parameters: WIDE selects landscape/portrait, BASE_SIZE controls fonts, TAG appends to filenames
WIDE <- Sys.getenv("FIG6D_WIDE", "0") == "1"
BASE_SIZE <- as.numeric(Sys.getenv("FIG6D_BASE", "11"))
TAG <- Sys.getenv("FIG6D_TAG", "")
ELEM <- as.numeric(Sys.getenv("FIG6D_ELEM", "1"))
# v116: in WIDE mode, insert a gap between the two subplots; SPACER is the gap as a fraction of one panel width
SPACER <- as.numeric(Sys.getenv("FIG6D_SPACER", "0.10"))
# v9: role-specific text sizes (theme uses pt, annotate/geom_text use mm),
# decoupled from ELEM, which controls boxes, points and median lines only.
# Values follow the figure font hierarchy (rendered at 8.6/9.5/9.0/8.6/8.0pt, README item 35).
TICK_PT  <- as.numeric(Sys.getenv("FIG6D_TICK_PT",  "13.60"))
TITLE_PT <- as.numeric(Sys.getenv("FIG6D_TITLE_PT", "15.00"))
LEG_PT   <- as.numeric(Sys.getenv("FIG6D_LEG_PT",   "13.60"))
NS_MM    <- as.numeric(Sys.getenv("FIG6D_NS_MM",    "4.45"))
CNT_MM   <- as.numeric(Sys.getenv("FIG6D_CNT_MM",   "4.00"))

ROOT <- Sys.getenv("FMT_PROJECT_ROOT", ".")
setwd(ROOT)
OUT <- file.path(Sys.getenv("FMT_OUT_DIR", file.path(ROOT, "outputs")), "panels")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

LAYER <- "PFAM"
MODULES <- c("Translation", "Colonization / adhesion")
POST <- c("1M", "2M", "3M", "6M", ">6M")
BIN_LEVELS <- c("Pre", POST)
COHORT_LABEL <- c(PRJNA672867 = "Davar", PRJCA044560 = "Suzhou", PRJNA1289847 = "LUMINate")

mat <- read.delim(Sys.getenv("FMT_MODULE_MATRIX", file.path(ROOT, "data/example/PFAM_module_matrix.tsv")), check.names = FALSE, row.names = 1)
meta <- as.data.frame(read_excel(Sys.getenv("FMT_METADATA", file.path(ROOT, "data/example/FMT_fig_input_filled.xlsx"))))
meta$PP_share <- suppressWarnings(as.numeric(meta$PP_share))
meta$days <- suppressWarnings(as.numeric(meta$days_after_FMT))
meta$Patient_ID <- as.character(meta$Patient_ID)
meta$donor_id <- as.character(meta$donor_id)

don <- read.csv(Sys.getenv("FMT_DONOR_SHARE", file.path(ROOT, "data/example/donor_pp_share.csv")), stringsAsFactors = FALSE)
don$Patient_ID <- as.character(don$Patient_ID)
dl <- aggregate(PP_share ~ ProjectID + Patient_ID, data = don, FUN = mean)

bin_of <- function(tp, d) {
  if (is.na(tp)) return(NA_character_)
  if (tp == "Before_FMT") return("Pre")
  if (is.na(d)) return(NA_character_)
  if (d <= 45) "1M" else if (d <= 75) "2M" else if (d <= 120) "3M" else if (d <= 270) "6M" else ">6M"
}
meta$bin <- mapply(bin_of, meta$TP_harmonized, meta$days)

d0 <- meta[, c("RunID", "ProjectID", "Patient_ID", "donor_id", "Donor_or_Recipient", "bin")]
d0 <- d0[d0$Donor_or_Recipient == "Recipient" & !is.na(d0$bin) &
         !is.na(d0$donor_id) & d0$donor_id != "", ]
# As in B/C: pool donors from the three cohorts and split at the global median into Low / High
used_all <- unique(d0$donor_id)
s_all <- dl[dl$Patient_ID %in% used_all, ]
s_all <- s_all[!duplicated(s_all$Patient_ID), ]
gmed_all <- median(s_all$PP_share)
g_all <- setNames(ifelse(s_all$PP_share > gmed_all, "High", "Low"), s_all$Patient_ID)
d0$grp <- g_all[d0$donor_id]
cat(sprintf("Global donor split: median PP_share=%.6f  Low=%d  High=%d\n",
            gmed_all, sum(g_all == "Low"), sum(g_all == "High")))
d0 <- d0[!is.na(d0$grp), ]

make_panel <- function(MODULE, show_y = TRUE) {
  d <- d0
  ci_fun <- function(x) {
    m <- mean(x); s <- stats::sd(x) / sqrt(length(x))
    data.frame(y = m, ymin = m - 1.96 * s, ymax = m + 1.96 * s)
  }
  d$share <- mat[[MODULE]][match(d$RunID, rownames(mat))]
  d <- d[!is.na(d$share), ]
  cell <- d %>%
    group_by(ProjectID, Patient_ID, grp, bin) %>%
    summarise(share = mean(share, na.rm = TRUE), .groups = "drop") %>%
    mutate(bin = factor(bin, levels = BIN_LEVELS), grp = factor(grp, levels = c("Low", "High")))
  cell <- cell %>% dplyr::group_by(bin, grp) %>% dplyr::mutate(n_grp = dplyr::n()) %>% dplyr::ungroup()
  cell_post <- cell %>% filter(bin != "Pre") %>% mutate(bin = factor(bin, levels = POST))

  per_bin <- cell %>%
    group_by(bin) %>%
    summarise(n_Low = sum(grp == "Low"), n_High = sum(grp == "High"),
              med_Low = median(share[grp == "Low"]),
              med_High = median(share[grp == "High"]),
              q1_L = quantile(share[grp == "Low"], 0.25, na.rm = TRUE),
              q3_L = quantile(share[grp == "Low"], 0.75, na.rm = TRUE),
              wl_L = boxplot.stats(share[grp == "Low"])$stats[1],
              wh_L = boxplot.stats(share[grp == "Low"])$stats[5],
              q1_H = quantile(share[grp == "High"], 0.25, na.rm = TRUE),
              q3_H = quantile(share[grp == "High"], 0.75, na.rm = TRUE),
              wl_H = boxplot.stats(share[grp == "High"])$stats[1],
              wh_H = boxplot.stats(share[grp == "High"])$stats[5],
              p = tryCatch(wilcox.test(share[grp == "High"], share[grp == "Low"])$p.value,
                           error = function(e) NA_real_),
              .groups = "drop")
  per_bin <- per_bin %>% mutate(
    across(c(q1_L, q3_L, wl_L, wh_L), ~ if_else(n_Low >= 3, ., NA_real_)),
    across(c(q1_H, q3_H, wl_H, wh_H), ~ if_else(n_High >= 3, ., NA_real_)))
  p_pre <- per_bin$p[per_bin$bin == "Pre"]
  # As in B/C: pool all samples from the five post-FMT windows (1M/2M/3M/6M/>6M)
  post_all <- cell %>% dplyr::filter(bin != "Pre")
  p_post <- suppressWarnings(wilcox.test(share ~ grp, data = post_all))$p.value
  cat(sprintf("[%s] points Low=%d High=%d  wilcoxP=%.4f\n", MODULE,
              sum(post_all$grp == "Low"), sum(post_all$grp == "High"), p_post))

  lab_bin <- per_bin %>%
    mutate(label_L = sprintf("%d", n_Low),
           label_H = sprintf("%d", n_High),
           label = sprintf("%d/%d", n_Low, n_High),
           y = -Inf)

  use_log <- (min(cell_post$share, na.rm = TRUE) > 0) &&
    (max(cell_post$share, na.rm = TRUE) / max(min(cell_post$share, na.rm = TRUE), 1e-9) > 20)
  # Bracket for the two-group comparison at Pre
  y_pre_max <- max(cell$share[cell$bin == "Pre"], na.rm = TRUE)
  h_bar <- diff(range(cell$share, na.rm = TRUE)) * 0.12
  y_bar <- y_pre_max + h_bar * 1.5

  p <- ggplot(cell, aes(x = bin, y = share, fill = grp, colour = grp)) +
    geom_vline(xintercept = 1.5, linetype = 3, colour = "grey75", linewidth = 0.4 * ELEM) +
    geom_boxplot(data = dplyr::filter(cell, n_grp >= 3),
                 aes(group = interaction(bin, grp)), width = 0.62,
                 outlier.shape = NA, colour = "transparent", linewidth = 0.45 * ELEM, fatten = 0,
                 position = position_dodge(width = 0.75)) +
    geom_errorbar(data = per_bin, aes(x = as.numeric(bin) - 0.19, ymin = q3_L, ymax = wh_L),
                  inherit.aes = FALSE, width = 0, colour = "#0072B2", linewidth = 0.4 * ELEM) +
    geom_errorbar(data = per_bin, aes(x = as.numeric(bin) - 0.19, ymin = wl_L, ymax = q1_L),
                  inherit.aes = FALSE, width = 0, colour = "#0072B2", linewidth = 0.4 * ELEM) +
    geom_errorbar(data = per_bin, aes(x = as.numeric(bin) + 0.19, ymin = q3_H, ymax = wh_H),
                  inherit.aes = FALSE, width = 0, colour = "#E69F00", linewidth = 0.4 * ELEM) +
    geom_errorbar(data = per_bin, aes(x = as.numeric(bin) + 0.19, ymin = wl_H, ymax = q1_H),
                  inherit.aes = FALSE, width = 0, colour = "#E69F00", linewidth = 0.4 * ELEM) +
    stat_summary(data = dplyr::filter(cell, n_grp >= 3, grp == "Low"),
                 aes(x = as.numeric(bin) - 0.19), fun = median, geom = "crossbar",
                 width = 0.31, colour = "black", linewidth = 0.20 * ELEM) +
    stat_summary(data = dplyr::filter(cell, n_grp >= 3, grp == "High"),
                 aes(x = as.numeric(bin) + 0.19), fun = median, geom = "crossbar",
                 width = 0.31, colour = "black", linewidth = 0.20 * ELEM) +
    stat_summary(data = dplyr::filter(cell, n_grp < 3),
                 aes(group = interaction(bin, grp)), fun.data = ci_fun,
                 geom = "errorbar", width = 0.26, linewidth = 0.4 * ELEM,
                 position = position_dodge(width = 0.75)) +
    geom_point(aes(group = interaction(bin, grp), colour = grp), show.legend = FALSE,
               size = 0.9 * ELEM, alpha = 0.7,
               position = position_jitterdodge(jitter.width = 0.16, dodge.width = 0.75, seed = 7)) +
    stat_summary(data = cell_post, aes(group = grp), fun = median, geom = "line",
                 linewidth = 0.85 * ELEM, position = position_dodge(width = 0.75)) +

    scale_colour_manual(values = c(Low = "#00507F", High = "#B36B00"), guide = "none") +
    scale_fill_manual(values = c(Low = "#0072B28C", High = "#E69F008C"), breaks = c("Low", "High"), labels = c("Recipients of low\nProt-Prot HGT donors", "Recipients of high\nProt-Prot HGT donors"), guide = "none") +
    geom_text(data = lab_bin, aes(x = as.numeric(bin) - 0.05, y = y, label = label_L),
              inherit.aes = FALSE, size = CNT_MM, colour = "#00507F", hjust = 1, vjust = -1.1) +
    geom_text(data = lab_bin, aes(x = as.numeric(bin), y = y, label = "/"),
              inherit.aes = FALSE, size = CNT_MM, colour = "grey40", hjust = 0.5, vjust = -1.1) +
    geom_text(data = lab_bin, aes(x = as.numeric(bin) + 0.05, y = y, label = label_H),
              inherit.aes = FALSE, size = CNT_MM, colour = "#B36B00", hjust = 0, vjust = -1.1) +
    labs(x = NULL,
         y = if (show_y) sprintf("HGT-related %s\nmodule abundance", MODULE) else NULL,
         fill = NULL, colour = NULL) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = BASE_SIZE) +
    theme(legend.position = "none", legend.key = element_blank(), legend.background = element_blank(), plot.title = element_text(size = BASE_SIZE),
          axis.text = element_text(size = TICK_PT),
          axis.title = element_text(size = TITLE_PT),
          legend.title = element_text(size = TITLE_PT),
          legend.text = element_text(size = LEG_PT))

  if (use_log) p <- p + scale_y_log10(labels = label_number(accuracy = 0.001), expand = expansion(mult = c(0.10, 0.05))) else p <- p + scale_y_continuous(expand = expansion(mult = c(0.10, 0.05)))

  # Use the actual Pre box centres from the built plot so the bracket arms align with the box midlines
  gb <- ggplot_build(p)
  bl <- NULL
  for (i in seq_along(gb$data)) {
    if (all(c("xmin", "xmax", "middle") %in% names(gb$data[[i]]))) { bl <- gb$data[[i]]; break }
  }
  xs <- sort(unique(bl$x[bl$x > 0.5 & bl$x < 1.5]))
  x_l <- xs[1]; x_r <- xs[length(xs)]
  xs2 <- sort(unique(bl$x[bl$x > 1.5 & bl$x < 2.5]))

  p <- p +
    annotate("path", x = c(x_l, x_l, x_r, x_r),
             y = c(y_bar - h_bar, y_bar, y_bar, y_bar - h_bar),
             colour = "black", linewidth = 0.45 * ELEM,
             lineend = "square", linejoin = "mitre") +
    annotate("text", x = (x_l + x_r) / 2, y = y_bar + h_bar * 0.45,
             label = sprintf("P = %.3f", p_pre),
             size = NS_MM, colour = "black")

  list(p = p, pre = p_pre, post = p_post, tab = per_bin %>% mutate(layer = LAYER, module = MODULE, .before = 1))
}

r1 <- make_panel(MODULES[1], show_y = TRUE)
r2 <- make_panel(MODULES[2], show_y = TRUE)
cat(sprintf("Post P: %s = %.3f | %s = %.3f\n", MODULES[1], r1$post, MODULES[2], r2$post))

# With WIDE=1 the two modules are placed side by side and saved with a _wide suffix for the A4 assembly
fig <- (if (WIDE) (r1$p | plot_spacer() | r2$p) else (r1$p / r2$p))
fig <- fig +
  plot_layout(guides = "collect", widths = if (WIDE) c(1, SPACER, 1) else NULL) &
  theme(legend.position = "none", legend.key = element_blank(), legend.background = element_blank())

stub <- file.path(OUT, paste0("Fig6d_PFAM_modules_baselineP",
                              if (WIDE) "_wide" else "", TAG))
w <- if (WIDE) 13.0 * (2 + SPACER) / 2 else 7.6
h <- if (WIDE) 5.4 else 8.2
ggsave(paste0(stub, ".png"), fig, width = w, height = h, dpi = 600)
ggsave(paste0(stub, ".pdf"), fig, width = w, height = h)

st <- bind_rows(r1$tab, r2$tab)
write.csv(st, paste0(stub, "_stats.csv"), row.names = FALSE)

cat("Pre baseline P:\n")
cat(sprintf("  %-26s %.4f\n", MODULES[1], r1$pre))
cat(sprintf("  %-26s %.4f\n", MODULES[2], r2$pre))
cat("\nOutput:", stub, ".{png,pdf} + _stats.csv\n")
