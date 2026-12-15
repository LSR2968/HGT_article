## =============================================================================
## Fig4_F_dumbbell_v4.R —— 基于 Fig4_F_dumbbell_V4layout.pdf 这一版的修改版
##   · 基底：Fig4_render_V6.R 里的 render_panel_F_v4（无大标题、16 行、
##     "Detected pairs (n = 83)"、点 size 1.45、括号 + P = 0.031）
##   · 本次改动：
##       1) 子箱线图补纵轴标题（原 y = NULL）
##       2) 纵轴范围由 0–0.0202 收到 -0.003–0.005（刻度 0/0.0025/0.005），
##          提升主体可读性；超上限的 1 个点（Escherichia→Escherichia）
##          用顶部三角 + "0.013" 标注，数据与统计不剔除
##       3) 括号改为「面板内左上 P 文本 + 右上截断点标记」——
##          轴截断后括号无法画在数据最高点之上，P 值信息保留
##   · 输出：Fig4_F_dumbbell_v4.pdf/.svg（94.8 × 85.2 mm，拼版槽位）
## =============================================================================
.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "Fig4_panel_F_data.R"))   ## build_F_data / COL_F / THEME / save_panel

render_panel_F_v4b <- function(save = TRUE) {
  res <- tryCatch(build_F_data(), error = function(e) { warning(e); NULL })
  if (is.null(res)) return(invisible(NULL))
  if (save) write.csv(res$stats, file.path(OUT_DIR, "Fig4_F_pair_delta_v18.csv"),
                      row.names = FALSE)
  stats_pair <- res$stats
  testable <- stats_pair %>% filter(!is.na(p_interaction))
  top_pair <- testable %>%
    filter(n_R + n_NR > 0) %>%
    mutate(diff = mean_delta_NR - mean_delta_R) %>%
    arrange(desc(diff)) %>%
    slice_head(n = 20) %>%
    mutate(lab = forcats::fct_reorder(gsub("_to_", "-", tax_pair), diff))

  box <- testable %>% select(pair = tax_pair, R = mean_delta_R, NR = mean_delta_NR) %>%
    pivot_longer(c(R, NR), names_to = "Response", values_to = "md") %>%
    mutate(Response = factor(Response, levels = c("NR", "R")))
  n_t <- nrow(testable)
  w_pair <- suppressWarnings(wilcox.test(
    testable$mean_delta_R, testable$mean_delta_NR, paired = TRUE)$p.value)

  ## 纵轴：主体范围 -0.003 ~ 0.005；仅 E. coli→E. coli（0.0134）超上限
  y_hi   <- 0.005
  y_lo   <- -0.003
  y_mark <- y_hi * 0.96            # 三角标记高度（紧贴上限内侧）
  y_lab  <- y_hi * 0.955           # "0.013" 文本高度
  y_ptxt <- y_hi * 0.845           # P 文本高度（避开顶部标记）

  ## 五数概括（须线不穿箱）
  bx5 <- box %>% group_by(Response) %>% group_modify(~{
    box5(.x$md)
  }) %>% ungroup() %>% mutate(xn = as.numeric(Response))

  p_box <- ggplot(box, aes(as.numeric(Response), md, fill = Response, colour = Response)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey65", linetype = "22") +
    geom_linerange(data = bx5, aes(x = as.numeric(Response), ymin = lo, ymax = q1, colour = Response),
                   inherit.aes = FALSE, linewidth = 0.35) +
    geom_linerange(data = bx5, aes(x = as.numeric(Response), ymin = q3, ymax = hi, colour = Response),
                   inherit.aes = FALSE, linewidth = 0.35) +
    geom_errorbar(data = bx5, aes(x = as.numeric(Response), ymin = lo, ymax = lo, colour = Response),
                  width = 0.17, inherit.aes = FALSE, linewidth = 0.35) +
    geom_errorbar(data = bx5, aes(x = as.numeric(Response), ymin = hi, ymax = hi, colour = Response),
                  width = 0.17, inherit.aes = FALSE, linewidth = 0.35) +
    geom_boxplot(width = 0.33, outlier.shape = NA, linewidth = 0.35,
                 alpha = FILL_ALPHA, colour = NA) +
    stat_summary(aes(colour = Response), fun = median, fun.min = median, fun.max = median,
                 geom = "errorbar", width = 0.33, linewidth = 0.45,
                 show.legend = FALSE) +
    scale_x_continuous(limits = c(0.25, 2.75), breaks = c(1, 2),
                       labels = c("NR", "R"), expand = c(0, 0)) +
    scale_fill_manual(values = COL_F, guide = "none") +
    scale_colour_manual(values = c(NR = COL_NR_DK, R = COL_R_DK), guide = "none") +
    scale_y_continuous(breaks = c(0, 0.0025, 0.005),
                       labels = c("0", "0.0025", "0.005")) +
    coord_cartesian(ylim = c(y_lo, y_hi), expand = FALSE, clip = "off") +
    ## P 值：面板内左上
    ## 超上限的数据点：顶部三角 + 数值
    annotate("point", x = 1, y = 0.00432, shape = 17, size = 0.75,
             colour = "grey45") +
    annotate("text", x = 1.10, y = 0.00426, label = "0.013", hjust = 0,
             size = tsize(BASE_SIZE - 2.6), colour = "grey45") +
    ## 纵轴截断：先用白线抹掉一小段左轴脊，再在缺口处画两道斜杠。
    ## （inset 的 viewport 会裁剪面板外的元素，斜杠只能画在面板内侧）
    annotate("segment", x = 0.25, xend = 0.25, y = 0.00416, yend = 0.00496,
             colour = "white", linewidth = 0.9) +
    annotate("segment", x = 0.25, xend = 0.405, y = 0.00424, yend = 0.00450,
             colour = "grey15", linewidth = 0.4) +
    annotate("segment", x = 0.25, xend = 0.405, y = 0.00460, yend = 0.00486,
             colour = "grey15", linewidth = 0.4) +
    labs(x = NULL, y = "Mean \u0394 genus-level\nProt-Prot HGT frequency\n(clipped at 0.005)",
         title = sprintf("All evaluable pairs (n = %d)\nP = %s", n_t,
                         format.pval(w_pair, digits = 2, eps = 1e-3))) +
    theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
    theme(panel.background = element_rect(fill = "white", colour = "grey75",
                                          linewidth = 0.3),
          plot.background  = element_blank(),   # 透明：不再遮挡哑铃图上的点
          panel.grid = element_blank(),
          axis.text  = element_text(size = BASE_SIZE - 1.9, colour = "grey15"),
          axis.title.x = element_blank(),
          axis.title.y = element_text(size = BASE_SIZE - 2.0, colour = "grey15",
                                      margin = margin(r = 1)),
          plot.title = element_text(size = BASE_SIZE - 1.4, hjust = 0.5, face = "plain",
                                    family = BASE_FAMILY, colour = "grey15",
                                    lineheight = 1.0),
          plot.title.position = "panel",
          plot.margin = margin(2, 4, 2, 4))

  p_dumb <- ggplot(top_pair, aes(y = lab)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey65", linetype = "22") +
    geom_segment(aes(x = mean_delta_R, xend = mean_delta_NR, yend = lab),
                 colour = "grey72", linewidth = 0.85) +
    geom_point(aes(x = mean_delta_R, fill = "R"), shape = 21, size = 1.15,
               stroke = 0.35, colour = "white") +
    geom_point(aes(x = mean_delta_NR, fill = "NR"), shape = 21, size = 1.15,
               stroke = 0.35, colour = "white") +
    scale_fill_manual(values = COL_F, name = "Response") +
    scale_x_continuous(
      name = "Mean \u0394 HGT frequency (last post-treatment \u2212 baseline)",
      labels = label_number(accuracy = 0.005),
      expand = expansion(mult = c(0.08, 0.12))) +
    labs(y = NULL) +
    THEME + theme(axis.text.y = element_text(size = BASE_SIZE),
                  axis.title.x = element_text(size = BASE_SIZE - 0.5),
                  plot.margin = margin(2, 4, 2, 4))

  ## 小图左边界由 0.30 放宽到 0.265，给纵轴标题让位
  p <- p_dumb + patchwork::inset_element(
      p_box, left = 0.33, bottom = 0.16, right = 0.995, top = 0.66)
  p <- p & theme(legend.position = "top", legend.direction = "horizontal",
                 legend.justification = "right",
                 legend.title = element_text(size = BASE_SIZE),
                 legend.text  = element_text(size = BASE_SIZE),
                 legend.margin = margin(0, 0, 1, 0))
  ## 左上文字：字号与内嵌图纵轴标题一致（BASE_SIZE - 2），位置在内嵌图左缘正上方、
  ## 与顶部图例同高（图例已靠右，左侧留出空位）
  p <- cowplot::ggdraw(patchwork::patchworkGrob(p)) +
    cowplot::draw_label("Top 20 evaluable pairs", x = 0.084, y = 0.972, hjust = 0,
                        size = BASE_SIZE, fontfamily = BASE_FAMILY,
                        colour = "grey15")
  if (!is.null(p) && save) save_panel(p, "Fig4_F_dumbbell_v27", 94.8 * MM_IN, 85.2 * MM_IN)
  invisible(p)
}

if (sys.nframe() == 0) render_panel_F_v4b()
