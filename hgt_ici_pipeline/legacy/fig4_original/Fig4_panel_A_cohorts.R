.arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.this_dir <- if (length(.arg)) dirname(normalizePath(sub("^--file=", "", .arg[1]))) else getwd()
if (!nzchar(Sys.getenv("FIG4_WD")))  Sys.setenv(FIG4_WD  = dirname(.this_dir))
if (!nzchar(Sys.getenv("FIG4_OUT"))) Sys.setenv(FIG4_OUT = .this_dir)
source(file.path(.this_dir, "Fig4_common_shared.R"))
suppressPackageStartupMessages(library(ggtext))

# =============================================================================
# §4  面板 A —— 队列构成
# =============================================================================
# §4  面板 A —— 队列构成
#   STYLE_A = "legacy"  复刻原图（R 钢蓝在上 / NR 橙红在下、白描边、N= 标签、MEL 缩写）
#   STYLE_A = "unified" 与 B–G 统一（NR 砖红 / R 墨绿）
# =============================================================================
## 癌种缩写（英文原图用的就是这套）
DIS_ABBR <- c(Melanoma = "MEL", GC = "GC", UGB = "UGB", GYN = "GYN",
              NEN = "NEN", NSCLC = "NSCLC", HCC = "HCC",
              others = "others")
## 中文标签（早期中文版 Figure 3A 用的措辞，取自「治疗队列合并汇总表.xlsx」的 `疾病类型` 列）
DIS_ABBR_ZH <- c(Melanoma = "黑色素瘤", GC = "胃癌",
                 UGB = "尿路上皮及胆道肿瘤", GYN = "女性生殖系统肿瘤",
                 NEN = "神经内分泌肿瘤", NSCLC = "非小细胞肺癌",
                 HCC = "肝细胞癌")

plot_panel_A <- function(md, style = STYLE_A) {
  d <- md %>% filter(!is.na(.R)) %>%
    group_by(.dis, .R) %>% summarise(n = n(), .groups = "drop") %>%
    group_by(.dis) %>% mutate(N = sum(n)) %>% ungroup() %>%
    mutate(dis_lab = {
      map <- if (style == "legacy_zh") DIS_ABBR_ZH else DIS_ABBR
      out <- as.character(.dis)
      hit <- out %in% names(map); out[hit] <- unname(map[out[hit]])
      out
    })

  ## 顺序：按总样本量降序（原图 MEL→GC→UGB→GYN→NEN→NSCLC→HCC）
  ord <- d %>% distinct(dis_lab, N) %>% arrange(desc(N)) %>% pull(dis_lab)
  d$dis_lab <- factor(d$dis_lab, levels = ord)

  lab <- d %>% distinct(dis_lab, N) %>% arrange(dis_lab)
  ## 组顺序统一为「先 NR 再 R」（图例与堆叠都按这个顺序）
  d$.R <- factor(d$.R, levels = c("NR", "R"))

  if (style %in% c("legacy", "legacy_zh")) {
    pal <- PAL_A_LEGACY
    p <- ggplot(d, aes(dis_lab, n, fill = .R)) +
      geom_col(width = 0.68, position = "fill", alpha = FILL_ALPHA,
               colour = if (A_SEG_LW > 0) "white" else NA,
               linewidth = if (A_SEG_LW > 0) A_SEG_LW else 0) +
      geom_text(aes(label = n), position = position_fill(vjust = 0.5),
                colour = "grey10", size = tsize(BASE_SIZE)) +
      ## 用 ggtext 的 markdown 斜体，避免 plotmath 把 "=" 落到 Symbol 字体
      geom_richtext(data = lab, aes(x = dis_lab, y = 1.00,
                                    label = sprintf("*n* = %d", N)),
                    inherit.aes = FALSE, vjust = 0, nudge_y = 0.008,
                    size = tsize(BASE_SIZE), colour = "grey10",
                    fill = NA, label.size = 0) +
      scale_fill_manual(values = pal, name = "Group", breaks = c("NR", "R")) +
      scale_y_continuous(breaks = seq(0, 1, by = 0.2),
                         labels = function(x) as.character(round(x * 100)),
                         expand = expansion(mult = c(0, 0.065))) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = "Percentage (%)") +
      THEME + theme(
        legend.position = "top", legend.justification = "centre",
        legend.box.spacing = unit(4, "pt"),
        legend.title = element_text(size = BASE_SIZE),
        legend.text  = element_text(size = BASE_SIZE),
        legend.key.size = unit(7, "pt"),
        axis.text.x = if (style == "legacy_zh")
          element_text(size = BASE_SIZE, colour = "grey10", angle = 32, hjust = 1,
                       vjust = 1, lineheight = 0.9)
        else element_text(size = BASE_SIZE, colour = "grey10",
                          margin = margin(t = 3)),
        axis.text.y = element_text(size = BASE_SIZE),
        axis.title  = element_text(size = BASE_SIZE + 0.5),
        plot.margin = margin(2, 8, 6, 8))
  } else {
    p <- ggplot(d, aes(dis_lab, n, fill = .R)) +
      geom_col(width = 0.7, position = "fill", alpha = FILL_ALPHA) +
      geom_text(aes(label = n), position = position_fill(vjust = 0.5),
                colour = "grey10", size = tsize(BASE_SIZE)) +
      geom_text(data = lab, aes(x = dis_lab, y = 1,
                                label = sprintf("italic(n)==%d", N)),
                inherit.aes = FALSE, vjust = -0.40, size = tsize(BASE_SIZE),
                parse = TRUE) +
      scale_fill_manual(values = c(NR = COL_NR, R = COL_R), name = NULL) +
      scale_y_continuous(labels = label_percent(accuracy = 1),
                         expand = expansion(mult = c(0, 0.065))) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = "Percentage (%)") +
      THEME + theme(legend.position = "top",
                    axis.text.x = element_text(size = BASE_SIZE,
                                               margin = margin(t = 3)),
                    plot.margin = margin(2, 8, 6, 8))
  }
  p
}


render_panel_A <- function(md = read_meta(), save = TRUE) {
  p <- tryCatch(plot_panel_A(md), error = function(e) { warning(e); NULL })
  if (!is.null(p) && save)
    save_panel(p, "Fig4_A_cohorts",
               (if (STYLE_A == "legacy_zh") 105 else 88) * MM_IN, 58 * MM_IN)
  invisible(p)
}

## 直接运行本文件时才出图；被 Fig4_assembly.R source 时只定义函数
if (sys.nframe() == 0) render_panel_A()
