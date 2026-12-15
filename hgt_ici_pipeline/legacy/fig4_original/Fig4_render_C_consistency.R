#!/usr/bin/env Rscript
# =============================================================================
# Fig4_render_C_consistency.R -- 用已发表的 CC-ICI 共享属对表重画 C 面板
#
#   输入表由 tools/Fig4_build_ICI_suffixC.R 生成；通过 FIG4_C_SHARED 指定路径。
#   绘图函数与主题沿用 Fig4_panel_C_functions.R。
# =============================================================================
.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()

if (!nzchar(Sys.getenv("FIG4_C_SHARED"))) {
  stop("Set FIG4_C_SHARED to the published CC-ICI shared pair table", call. = FALSE)
}
Sys.setenv(FIG4_WD  = dirname(.this_dir),
           FIG4_OUT = .this_dir)

source(file.path(.this_dir, "Fig4_common_shared.R"))
source(file.path(.this_dir, "Fig4_panel_C_functions.R"))

cd <- build_panel_C()
p  <- plot_panel_C(cd)
save_panel(p, "Fig4_C_consistency_published", 52.2 * MM_IN, 98.7 * MM_IN)
msg(sprintf("完成：C 面板（已发表共享表）| 显著对 %d", cd$n_sig))
