#!/usr/bin/env Rscript
# =============================================================================
# Fig4_render_V13_wholetest.R
# -----------------------------------------------------------------------------
# V10 重渲染 B、E、F 三个面板：
#   B —— 去掉面板内三档明度（点/椭圆/centroid 同色号，点 alpha = FILL_ALPHA）、补图例
#   E —— 纵轴标题去掉 "(log10 scale)"
#   F —— 属对名用连字符、内嵌图标题改 "All evaluable pairs (n = 83)"、
#        超上限点改灰色 + 轴断符号、纵轴标题注明 genus pairs、图例移到顶部
#
# 统一规则（写进图注）：每格样本量 ≥ 20 的箱线只画箱体；
#   每格 2–6 例的 G 仍保留散点（箱线在个位数样本下无法独立成立）。
#   E：353 / 314 例；162 例零值（24.3%）已由箱体下沿与下须体现。
#   F 小图：83 对，属摘要性小图。
#
# 输出（版本号递进，不覆盖 V5 / v19）：
#   Fig4_E_baseline_PP_V6.pdf   52.20 × 98.70 mm
#   Fig4_F_dumbbell_v20.pdf     93.25 × 85.15 mm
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
  F = function() render_panel_F_v4b(save = FALSE),
  G = function() render_panel_G(save = FALSE)
)
OUTNAME <- c(A = "Fig4_A_cohorts_V6", B = "Fig4_B_PCA_V7", E = "Fig4_E_baseline_PP_V8",
             F = "Fig4_F_dumbbell_v25", G = "Fig4_G_trajectory_V6")

for (k in names(SLOTS)) {
  t0 <- Sys.time()
  p <- tryCatch(RENDER[[k]](), error = function(e) { warning(conditionMessage(e)); NULL })
  if (is.null(p)) { msg(sprintf("面板 %s 渲染失败", k)); next }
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
  msg(sprintf("  -> %s.pdf  %.2f × %.2f mm  用时 %.1f 秒", OUTNAME[[k]],
              SLOTS[[k]]["w"], SLOTS[[k]]["h"],
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

script <- file.path(.this_dir, "tools", "Fig4_normalize_spacing.py")
py <- Sys.which("python3")
if (file.exists(script) && nzchar(py)) {
  pdfs <- file.path(.this_dir, paste0(unlist(OUTNAME), ".pdf"))
  system2(py, c(script, shQuote(pdfs[file.exists(pdfs)])), stdout = TRUE, stderr = TRUE)
}
msg("V11 完成：F 面板（标题/纵轴/断轴/离群点标注）。")
