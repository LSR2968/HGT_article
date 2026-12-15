#!/usr/bin/env Rscript
# =============================================================================
# Fig4_render_A.R
# -----------------------------------------------------------------------------
# Re-render panels B, E and F with unified styling:
#   B - use one colour for points, ellipses and centroids; add a legend.
#   E - remove "(log10 scale)" from the y-axis title.
#   F - use hyphens in pair names and set the inset title to "All evaluable pairs (n = 83)";
#       mark values above the limit in grey, add an axis break, and move the legend to the top.
#
# Boxplots with at least 20 samples per group are drawn without individual points;
# panel G keeps individual points because each time point has only 2-6 samples.
#   E: 353 / 314 samples; 162 zero values (24.3%) are reflected in the lower box and whisker.
#   The F inset summarizes 83 pairs.
#
# Output files:
#   Fig4_E_baseline.pdf   52.20 x 98.70 mm
#   Fig4_F_dumbbell.pdf     93.25 x 85.15 mm
# =============================================================================
.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "Fig4_common_shared.R"))

for (f in c("Fig4_panel_A_cohorts.R", "Fig4_panel_B_pcoa.R", "Fig4_panel_E_baseline.R",
            "Fig4_panel_G_trajectory.R", "Fig4_panel_F_functions.R"))
  source(file.path(.this_dir, f))

SLOTS <- list(
  A = c(w = 94.75, h = 85.15),
  B = c(w = 89.55, h = 85.15),
  E = c(w = 52.20, h = 98.70),
  F = c(w = 93.25, h = 85.15),
  G = c(w = 91.05, h = 85.15)
)
RENDER <- list(
  A = function() render_panel_A(save = FALSE),
  B = function() render_panel_B(save = FALSE),
  E = function() render_panel_E(save = FALSE),
  F = function() render_panel_F(save = FALSE),
  G = function() render_panel_G(save = FALSE)
)
OUTNAME <- c(A = "Fig4_A_cohorts", B = "Fig4_B_PCoA", E = "Fig4_E_baseline",
             F = "Fig4_F_dumbbell", G = "Fig4_G_trajectory")

for (k in names(SLOTS)) {
  t0 <- Sys.time()
  p <- tryCatch(RENDER[[k]](), error = function(e) { warning(conditionMessage(e)); NULL })
  if (is.null(p)) { msg(sprintf("Panel %s rendering failed", k)); next }
  pdf_f <- file.path(OUT_DIR, paste0(OUTNAME[[k]], ".pdf"))
  svg_f <- file.path(OUT_DIR, paste0(OUTNAME[[k]], ".svg"))
  ggsave(svg_f, p, width = SLOTS[[k]]["w"], height = SLOTS[[k]]["h"],
         units = "mm", device = svglite::svglite)
  rsvg <- Sys.which("rsvg-convert")
  conv <- FALSE
  if (nzchar(rsvg))
    conv <- tryCatch(system2(rsvg, c("-f", "pdf", "-o", shQuote(pdf_f), shQuote(svg_f)),
                             stdout = FALSE, stderr = FALSE) == 0,
                     error = function(e) FALSE)
  if (!conv)
    ggsave(pdf_f, p, width = SLOTS[[k]]["w"], height = SLOTS[[k]]["h"],
           units = "mm", device = grDevices::cairo_pdf)
  msg(sprintf("  -> %s.pdf  %.2f x %.2f mm  elapsed %.1f s", OUTNAME[[k]],
              SLOTS[[k]]["w"], SLOTS[[k]]["h"],
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

script <- file.path(.this_dir, "tools", "Fig4_normalize_spacing.py")
py <- Sys.which("python3")
if (file.exists(script) && nzchar(py)) {
  pdfs <- file.path(.this_dir, paste0(unlist(OUTNAME), ".pdf"))
  system2(py, c(script, shQuote(pdfs[file.exists(pdfs)])), stdout = TRUE, stderr = TRUE)
}
msg("Done: panel F (title, axis, axis break and outlier annotation).")
