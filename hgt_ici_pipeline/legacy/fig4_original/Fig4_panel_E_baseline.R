.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "Fig4_common_shared.R"))

# =============================================================================
# §7  面板 E —— 基线 P-P（genus 水平）
# =============================================================================
## 按 E_SCOPE 取面板 E 的逐样本值
pp_for_scope <- function(mat_pp, md, scope = E_SCOPE) {
  if (scope == "all_baseline" || !file.exists(PERSAMPLE_G)) {
    if (scope != "all_baseline") message("!! 缺 persample 文件，回退到 all_baseline")
    return(pp_burden(mat_pp, md))
  }
  ps <- read.csv(PERSAMPLE_G, stringsAsFactors = FALSE) %>% as_tibble()
  paired <- ps %>% group_by(ProjectID, Patient_ID) %>%
    filter(any(is_baseline) & any(!is_baseline)) %>% ungroup()
  sel <- switch(scope,
    longi_baseline  = ps %>% filter(is_baseline),
    paired_baseline = paired %>% filter(is_baseline),
    paired_all      = paired,
    stop("未知 E_SCOPE: ", scope))
  msg(sprintf("面板 E 口径 = %s -> %d 样本", scope, nrow(sel)))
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
  if (nrow(d) < 10) die("面板 E：样本不足 (", nrow(d), ")")
  ## 组顺序统一为「先 NR 再 R」
  d$.R <- factor(d$.R, levels = c("NR", "R"))
  s  <- hedges_g(d$pp[d$.R == "R"], d$pp[d$.R == "NR"])
  pt <- tryCatch(wilcox.test(pp ~ .R, data = d)$p.value, error = function(e) NA)
  ## 标注只保留 P 与效应量 g；n 与方向约定 (R vs NR) 放图注，不占图面
  ## g 与 P 都在线性尺度上计算（Wilcoxon 为秩检验，对单调变换不变）
  lab <- sprintf("P = %s",
                 ifelse(is.na(pt), "n.a.", format.pval(pt, digits = 2, eps = 1e-3)))

  ## y 轴用 log10(pp + 1e-4)：24.3% 样本为精确 0，必须加 offset；
  ## 1e-4 < 最小非零值 1.85e-4，故非零值不会与零值行重叠
  OFFSET <- 1e-4
  d$y <- log10(d$pp + OFFSET)
  ## 方案 A：去掉伪 0 刻度，只保留真正的 log 刻度；
  ## 零值样本仍显示在 -4 处（面板最底部点带），由图注说明
  ybrk <- c(-3, -2, -1)
  ylab <- c("0.001", "0.01", "0.1")

  ## 五数概括：须线只画「须端 → 箱体边缘」两段，避免竖线穿过箱体
  bx <- d %>% group_by(.R) %>% group_modify(~{
    box5(.x$y)
  }) %>% ungroup()

  ggplot(d, aes(.R, y, fill = .R, colour = .R)) +
    ## 须线分两段：body 宽 0（无端帽）+ 两端单独画帽，保证竖线不穿箱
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
    ## 逐样本散点已取消：该面板每组 353 / 314 例，且 162 例零值（24.3%）
    ## 已体现在箱体下沿 / 下须（R 组 Q1 恰好落在零值处），无需再叠加散点
    ## 标注放进面板内部右上角（该区域无数据点），不再用 subtitle 串出图外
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

## 直接运行本文件时才出图；被 Fig4_assembly.R source 时只定义函数
if (sys.nframe() == 0) render_panel_E()
