.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "Fig4_common_shared.R"))

# =============================================================================
# §9  面板 G —— 单队列纵向轨迹
# =============================================================================
spec_pp <- function(pd) pd %>% group_by(.id) %>%
  summarise(.prj = .prj[1], .pat = .pat[1], .R = .R[1], .day = .day[1],
            pp = sum(proportion, na.rm = TRUE), .groups = "drop")

## 队列 → 癌种缩写（用于标题）
DIS_OF_PRJ <- c(PRJNA505228 = "HCC", PRJNA397906 = "MEL", PRJNA541981 = "MEL",
                PRJNA762360 = "MEL", PRJEB49516 = "UGB", PRJEB22893 = "MEL")

plot_panel_G <- function(pd, prj = TRAJ_PRJ) {
  ## 与原始 14_longi_fit_all_cohorts.R 同口径：
  ##   数据 = PRJNA505228 / 配对患者（基线+治疗后都有）/ 时间点截取到 R、NR 都有为止
  ##   y    = 该样本全部 Prot→Prot 属对 proportion 之和
  ##   小点 = 个体样本；大点 = 每时间点均值；线+带 = 每组线性拟合与 95% CI
  d <- pd %>% filter(.prj == prj, !is.na(.R), is.finite(.day))
  smp <- d %>% group_by(.id, .pat, .day, .R) %>%
    summarise(pp = sum(proportion), .groups = "drop")
  smp <- smp %>% group_by(.pat) %>%
    filter(any(.day == 0), any(.day > 0)) %>% ungroup()          ## 配对患者
  both <- smp %>% count(.day, .R) %>% count(.day) %>%
    filter(n == 2) %>% pull(.day)                                ## R、NR 都有的时间点
  d2 <- smp %>% filter(.day %in% both)
  msg(sprintf("面板 G：%s | 配对患者 %d | 时间点 %s | 样本 %d",
              prj, n_distinct(d2$.pat),
              paste(sort(both), collapse = "/"), nrow(d2)))

  pts <- d2 %>% group_by(.day, .R) %>% summarise(pp = mean(pp), .groups = "drop")

  ## LMM 交互项 P（与原管线同一模型）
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

  ## 时间点改为离散因子：样本量小（每格 2–5 例），等距摆放更清晰
  d2 <- d2 %>% mutate(day_f = factor(.day, levels = sort(unique(.day))),
                      .R = factor(.R, levels = c("NR", "R")))
  ## 箱线统计量（须 = 1.5 IQR 内的极值，与 geom_boxplot 默认一致）
  bx <- d2 %>% group_by(day_f, .R) %>% group_modify(~{
    box5(.x$pp)
  }) %>% ungroup()
  set.seed(1)

  ggplot(d2, aes(day_f, pp)) +
    ## 箱线图：无边框，须线用预计算统计量单独画（深色）
    ## 须线分两段（body 宽 0 + 独立端帽），不穿过箱体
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
    ## 去掉边框后中位线随之消失，单独补一条（深色，无图例）
    stat_summary(aes(colour = .R, group = .R), fun = median,
                 fun.min = median, fun.max = median, geom = "errorbar",
                 width = 0.62, linewidth = 0.5, show.legend = FALSE,
                 position = position_dodge(width = 0.68)) +
    ## 个体样本叠加（小点，避免与箱体重叠过多）
    geom_point(aes(colour = .R), size = 0.85, alpha = 0.55, stroke = 0,
               position = position_jitterdodge(jitter.width = 0.14,
                                               dodge.width = 0.68, seed = 1)) +
    ## P 值置于图正上方居中
    annotate("text", x = (nlevels(d2$day_f) + 1) / 2, y = Inf, hjust = 0.5,
             vjust = 1.4, label = lab, size = tsize(BASE_SIZE), colour = "grey15") +
    scale_colour_manual(values = PAL_RESP_DK, guide = "none") +
    ## 图例改用填充色（与箱体同深浅），与 A / C 的图例一致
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
  pd <- tryCatch(read_pair_detail(), error = function(e) { message("属对明细读取失败: ", e$message); NULL })
  if (is.null(pd)) return(invisible(NULL))
  p <- tryCatch(plot_panel_G(pd), error = function(e) { warning(e); NULL })
  if (!is.null(p) && save) save_panel(p, "Fig4_G_trajectory", 80 * MM_IN, 66 * MM_IN)
  invisible(p)
}

## 直接运行本文件时才出图；被 Fig4_assembly.R source 时只定义函数
if (sys.nframe() == 0) render_panel_G()
