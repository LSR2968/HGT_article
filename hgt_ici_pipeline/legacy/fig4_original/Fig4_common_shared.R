#!/usr/bin/env Rscript
# =============================================================================
# Fig. 3 (ICI therapy) —— Nature 级矢量图全套
# v2（2026-11-03）：按老师六条意见 + 四张参考图重排
# -----------------------------------------------------------------------------
# 面板方案
#   A  队列构成（癌种 × R/NR 堆叠条）
#   B  PCA：淡化点 + 虚线置信椭圆 + 大 × 质心 + 顶部/右侧两个箱线图 + PERMANOVA
#   C  跨队列 R/NR 判据（不重画，见 README §4：ICU 队列未统一 RECIST）
#   D  12 单元 meta 森林图（image4 版式：点按权重、色按病种、0 处红线）
#   E  基线样本 genus 水平 P-P HGT 频率
#   F  治疗过程动态变化（pre → post，R vs NR）
#   G  单队列纵向轨迹（PRJNA505228）
#   H  原 F：pooled 箱线图（右下角）
# -----------------------------------------------------------------------------
# 数据分两套，务必分清：
#   横向面板 A/B/D/E → data/261013/（2026-10-13 重跑，n=667 基线；仅基线）
#   纵向面板 F/G/H   → ../timeseries/ts_ICI_sample_features.csv（4 队列 226 样本，含 pre/post）
#                       ⚠️ 该表来自更早一次提取，不是 261013。若要统一口径，
#                       需用同一个 01therapy_ExtractPair_Final.R 把治疗后样本也提一遍。
# -----------------------------------------------------------------------------
# 用法：
#   Rscript plot/Fig4_therapy_nature.R inspect   # 自检，不出图
#   Rscript plot/Fig4_therapy_nature.R plot      # 出全套 PDF + SVG
# =============================================================================

# =============================================================================
# §0  CONFIG
# =============================================================================
WORKDIR    <- Sys.getenv("FIG4_WD",   ".")
DATA_DIR   <- Sys.getenv("FIG4_DATA", file.path(WORKDIR, "data/261013"))
META_RDATA <- Sys.getenv("FIG4_RDATA", file.path(WORKDIR, "data/meta_with_acc_therapy.RData"))
LONGI_FILE <- Sys.getenv("FIG4_LONGI", file.path(WORKDIR, "../timeseries/ts_ICI_sample_features.csv"))
META_CSV   <- Sys.getenv("FIG4_META_CSV",
              file.path(WORKDIR, "../../治疗队列合并汇总表v3_enriched_withHGMT.csv"))
## 面板 E 的口径（★ 影响很大，见 README §十一）
##   all_baseline   = 全部 667 个基线样本（默认，统计效力最高）
##   longi_baseline = 纵向队列的全部基线（73）
##   paired_baseline= 配对患者的基线（23，纯基线但样本极少）
##   paired_all     = 配对患者的全部时点（83 = 23 基线 + 63 治疗后）★ 这是原图口径，混了时点
E_SCOPE  <- Sys.getenv("FIG4_E_SCOPE", "all_baseline")
## 面板 C：CC vs ICI 方向一致性
C_SHARED <- Sys.getenv("FIG4_C_SHARED",
             file.path(WORKDIR, "timeseries3/data/ts3_CC_vs_ICI_genus_shared.csv"))
C_P_CUT  <- as.numeric(Sys.getenv("FIG4_C_PCUT", "0.05"))   # 用未校正 CC_P 筛显著集
## 面板 B 的 PCA 输入（与原文 04therapy_PCA_hellinger.R 完全一致）
PHY_RDS    <- Sys.getenv("FIG4_PHY_RDS", file.path(WORKDIR, "data/all_acc_PhylumV2.rds"))
## 逐样本属对频率（面板 E 的口径切换用）
PERSAMPLE_G <- Sys.getenv("FIG4_PERSAMPLE",
              file.path(WORKDIR, "longi_ici_20260917/out_longi/persample_genus_inProt.csv"))
## 逐样本逐属对的纵向明细（面板 F 哑铃图、G 轨迹）
PAIR_DETAIL <- Sys.getenv("FIG4_PAIRDETAIL",
              file.path(WORKDIR, "longi_ici_20260917/genus_pair_detail.csv"))
TOP_N_PAIRS <- 20L
OUT_DIR    <- Sys.getenv("FIG4_OUT",  file.path(WORKDIR, "plot/out"))

## ---- Nature 版式 ----
MM_IN    <- 1/25.4
W_1COL   <-  89 * MM_IN      # Nature 单栏
W_2COL   <- 183 * MM_IN      # Nature 双栏
BASE_SIZE   <- as.numeric(Sys.getenv("FIG4_BASE_SIZE", "7"))
BASE_FAMILY <- "Arial"

## ---- 配色（2026-11-23 起与 Fig 5d 统一：NR = 蓝，R = 橙，Okabe–Ito）----
## Fig 5d 的实际取色：填充 #0072B2 / #E69F00，描边 #00507F / #B36B00
COL_NR   <- "#0072B2"; COL_R  <- "#E69F00"; COL_GREY <- "#9A9A9A"
COL_NR_DK <- "#00507F"; COL_R_DK <- "#B36B00"
## 图例与坐标轴的组顺序统一为「先 NR 再 R」
PAL_RESP <- c(NR = COL_NR, R = COL_R)
PAL_RESP_DK <- c(NR = COL_NR_DK, R = COL_R_DK)   # 叠在浅色箱体上的散点/线条用
FILL_ALPHA  <- 0.55                              # 全图统一的填充透明度（同 Fig 5d）
## 面板 A（legacy 风格）与面板 C 共用同一套组配色
PAL_A_LEGACY <- c(NR = COL_NR, R = COL_R)
PAL_DIS  <- c(GC = "#4C72B0", GYN = "#DD8452", Melanoma = "#55A868",
              NEN = "#C44E52", NSCLC = "#8172B3", UGB = "#937860", HCC = "#DAA520")

## ---- 关键开关 ----
STYLE_FOREST <- Sys.getenv("STYLE_FOREST", "image4")   # image4 | single
STYLE_A      <- Sys.getenv("STYLE_A", "legacy")      # legacy | legacy_zh | unified
## 若指定，则用外部森林图（03therapy_meta_Vqi_ggplot.R 的产出）作为 D 面板，
## 本脚本自绘的那张改存为 Fig4_D_forest_native.*
D_EXTERNAL   <- Sys.getenv("FIG4_D_PNG", "")
## 面板 A 色块之间的白色分隔线粗细（pt）。0 = 不要分隔线，两色直接相接（当前设定）。
## 若想恢复原图那种极细白线，设成 0.2。
A_SEG_LW     <- as.numeric(Sys.getenv("A_SEG_LW", "0"))
SHOW_P_POOL  <- Sys.getenv("SHOW_P_POOL", "perm")      # perm | raw | none
N_PERM       <- as.integer(Sys.getenv("N_PERM", "9999"))
N_PERM_ADONIS<- as.integer(Sys.getenv("N_PERM_ADONIS", "9999"))
MAT_D        <- Sys.getenv("FIG4_MAT_D", "1_Phylum_freq_raw.csv")   # D 用门水平 raw
MAT_E        <- Sys.getenv("FIG4_MAT_E", "3_PP_Genus_freq_raw.csv") # E/H 用 P-P 属级 raw
MIN_UNIT_N   <- 10L
TRAJ_PRJ     <- "PRJNA505228"
EXPORT_TIFF  <- Sys.getenv("EXPORT_TIFF", "0") == "1"

# =============================================================================
# §1  基础
# =============================================================================
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(tibble)
  library(stringr); library(ggplot2); library(patchwork); library(scales)
})
options(stringsAsFactors = FALSE, dplyr.summarise.inform = FALSE)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
die <- function(...) { cat("!! ", ..., "\n", sep = ""); quit(status = 1) }

PT_MM <- 72.27 / 25.4
tsize <- function(pt) pt / PT_MM       # geom_text/annotate 的 size 单位是 mm

msg("工作目录: ", normalizePath(WORKDIR))

# ---- 1.1 读 pair 矩阵 ----
read_pair_matrix <- function(fname, dirn = DATA_DIR, sep = "&") {
  f <- if (file.exists(fname)) fname else file.path(dirn, fname)
  if (!file.exists(f)) die("缺文件: ", f)
  m <- read.csv(f, row.names = 1, check.names = FALSE)
  m[] <- lapply(m, as.numeric)
  keep <- grepl(sep, colnames(m), fixed = TRUE)
  if (!sum(keep)) die(fname, " 无 '&' 分隔的 pair 列；前 5 列名: ",
                      paste(head(colnames(m), 5), collapse = " | "))
  m <- as.matrix(m[, keep, drop = FALSE]); m[is.na(m)] <- 0
  msg(sprintf("%-34s %4d 样本 x %5d pair", basename(f), nrow(m), ncol(m)))
  m
}

pretty_pair <- function(x, sep = "&") {
  vapply(strsplit(x, sep, fixed = TRUE),
         function(z) if (length(z) == 2) paste(z[1], "\u2192", z[2]) else paste(z, collapse = "\u2192"),
         character(1))
}

# ---- 1.2 元数据：直接从 RData 拿 valid_samples ----
read_meta <- function() {
  if (!file.exists(META_RDATA)) die("缺元数据: ", META_RDATA)
  e <- new.env(); load(META_RDATA, envir = e)
  v <- e$valid_samples
  if (is.null(v)) die(META_RDATA, " 里没有 valid_samples 对象")
  md <- as_tibble(v)
  if (!"Sampling_time_point" %in% colnames(md)) md$Sampling_time_point <- NA_character_
  r <- toupper(trimws(as.character(md$Response)))
  md$.R <- case_when(r %in% c("R","RESPONDER","YES","1") ~ "R",
                     r %in% c("NR","NONRESPONDER","NO","0") ~ "NR", TRUE ~ NA_character_)
  md$.id  <- as.character(md$TargetID)
  md$.prj <- as.character(md$ProjectID)
  md$.dis <- as.character(md$Disease)
  msg(sprintf("元数据 %d 样本 | R=%d NR=%d | 队列 %d | 癌种 %d",
              nrow(md), sum(md$.R == "R", na.rm = TRUE), sum(md$.R == "NR", na.rm = TRUE),
              n_distinct(md$.prj), n_distinct(md$.dis)))
  md
}

# ---- 1.3 纵向特征表（面板 F/G/H）----
read_longi <- function() {
  if (!file.exists(LONGI_FILE)) { message("!! 缺纵向表: ", LONGI_FILE); return(NULL) }
  lg <- read.csv(LONGI_FILE, stringsAsFactors = FALSE) %>% as_tibble()
  need <- c("ProjectID", "RunID", "Response", "phase", "PP_burden", "Sampling_time_point")
  miss <- setdiff(need, colnames(lg))
  if (length(miss)) { message("!! 纵向表缺列: ", paste(miss, collapse = ", ")); return(NULL) }
  dmap <- c(Before_ICI = 0, ICI_1W = 7, ICI_1M = 30, ICI_3M = 90,
            ICI_6M = 180, ICI_1Y = 365, ICI_10Y = 730)
  lg <- lg %>% mutate(
    .prj = ProjectID, .id = RunID,
    .R   = recode(toupper(trimws(Response)), "R" = "R", "NR" = "NR", .default = NA_character_),
    .day = unname(dmap[as.character(Sampling_time_point)]),
    .is_base = phase == "pre")

  ## 关联富集元数据：拿 Patient_ID 与真实天数（配对分析的必需品）
  if (file.exists(META_CSV)) {
    em <- read.csv(META_CSV, check.names = FALSE, colClasses = "character")
    pid <- if ("Patient_ID" %in% colnames(em)) trimws(em$Patient_ID) else rep(NA_character_, nrow(em))
    pid[!is.na(pid) & pid == ""] <- NA_character_
    nd  <- suppressWarnings(as.numeric(if ("nominal_days" %in% colnames(em)) em$nominal_days else NA))
    lut <- tibble(.id = em$RunID, .pat = pid, .rday = nd) %>% distinct(.id, .keep_all = TRUE)
    lg <- lg %>% left_join(lut, by = ".id") %>%
      mutate(.day = ifelse(is.finite(.rday), .rday, .day),
             .pat = ifelse(is.na(.pat) | .pat == "",
                           paste(.prj, .id, sep = "|"), .pat)) %>%
      select(-.rday)
    msg(sprintf("已关联患者 ID：%d/%d 有 Patient_ID，%d 有真实天数",
                sum(!is.na(lut$.pat[match(lg$.id, lut$.id)])),
                nrow(lg), sum(is.finite(lg$.day))))
  } else {
    message("!! 未找到富集元数据（无 Patient_ID / 真实天数）: ", META_CSV)
    lg$.pat <- paste(lg$.prj, lg$.id, sep = "|")
  }
  msg(sprintf("纵向表 %d 样本 | pre=%d post=%d | 队列 %d",
              nrow(lg), sum(lg$.is_base), sum(!lg$.is_base), n_distinct(lg$.prj)))
  lg
}

# ---- 1.4 属对明细（面板 F / G）----
## 与 geom_boxplot 完全一致的五数概括（boxplot.stats 用 fivenum，n 小时与 ggplot 的分位数不一致，
## 会导致须帽错位、须线长度算成 0）。分位数用 type = 7，须端取 1.5 IQR 内的最极端观测。
box5 <- function(x) {
  q <- stats::quantile(x, c(0.25, 0.75), names = FALSE, type = 7)
  iqr <- diff(q)
  lo_lim <- q[1] - 1.5 * iqr
  hi_lim <- q[2] + 1.5 * iqr
  tibble::tibble(lo = min(x[x >= lo_lim]), q1 = q[1], med = stats::median(x),
                 q3 = q[2], hi = max(x[x <= hi_lim]))
}

read_pair_detail <- function() {
  if (!file.exists(PAIR_DETAIL)) { message("!! 缺属对明细: ", PAIR_DETAIL); return(NULL) }
  d <- read.csv(PAIR_DETAIL, stringsAsFactors = FALSE) %>% as_tibble()
  need <- c("RunID","tax_pair","proportion","ProjectID","Patient_ID",
            "timepoint_label","nominal_days","Response")
  miss <- setdiff(need, colnames(d))
  if (length(miss)) { message("!! 属对明细缺列: ", paste(miss, collapse = ", ")); return(NULL) }
  d <- d %>% mutate(
    .id = as.character(RunID), .prj = as.character(ProjectID),
    .pat = as.character(Patient_ID), .pair = as.character(tax_pair),
    .day = suppressWarnings(as.numeric(nominal_days)),
    .R   = recode(toupper(trimws(Response)), "R" = "R", "NR" = "NR", .default = NA_character_))
  msg(sprintf("属对明细 %d 行 | %d 样本 | %d 属对 | 队列 %d",
              nrow(d), n_distinct(d$.id), n_distinct(d$.pair), n_distinct(d$.prj)))
  d
}

# =============================================================================
# §2  主题
# =============================================================================
theme_nature <- function(base_size = BASE_SIZE, base_family = BASE_FAMILY) {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line   = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks  = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks.length = unit(1.2, "pt"),
      axis.text   = element_text(size = base_size, colour = "black"),
      axis.title  = element_text(size = base_size + 0.5, colour = "black"),
      plot.title  = element_text(size = base_size + 1, face = "bold", hjust = 0,
                                 margin = margin(b = 2)),
      plot.subtitle = element_text(size = base_size - 0.3, colour = "grey25",
                                   hjust = 0, margin = margin(b = 3)),
      plot.caption = element_text(size = base_size - 1.2, colour = "grey40", hjust = 0),
      strip.background = element_blank(),
      strip.text  = element_text(size = base_size, face = "bold"),
      legend.title = element_text(size = base_size - 0.3),
      legend.text  = element_text(size = base_size - 0.6),
      legend.key.size = unit(6, "pt"),
      legend.background = element_blank(),
      legend.margin = margin(0, 0, 0, 0),
      panel.grid  = element_blank(),
      plot.margin = margin(4, 6, 4, 4)
    )
}
THEME <- theme_nature()

## 叠放用的小面板主题：白底细灰边、无轴文字（数据自明）
THEME_MINI <- THEME + theme(
    panel.background = element_rect(fill = "white", colour = "grey75", linewidth = 0.3),
    plot.background  = element_rect(fill = "white", colour = NA),
    axis.text = element_blank(), axis.title = element_blank(),
    axis.ticks = element_blank(), panel.grid = element_blank())

## ★ geom_text / geom_label / annotate 不继承 theme 的 base_family，
##   不显式设置会回落到设备默认字体（cairo 下是 Helvetica），
##   与主题的 Arial 混排 -> 字母间距忽紧忽松。这里统一改掉。
update_geom_defaults("text",  list(family = BASE_FAMILY))
update_geom_defaults("label", list(family = BASE_FAMILY))

legend_in <- function(pos, just = c(0, 0)) {
  if (utils::packageVersion("ggplot2") >= "3.5.0")
    theme(legend.position = "inside", legend.position.inside = pos,
          legend.justification.inside = just)
  else theme(legend.position = pos, legend.justification = just)
}

## PDF 一律由 SVG 经 rsvg-convert 生成：cairo_pdf 会把每个文本串的字形推进量
## 量化成不同步长（实测 0.556/0.571/0.615/0.625 并存），导致同一图内字距不均。
## 先用 svglite 按真实字体度量排版，再转 PDF，推进量恒为 Arial 的 0.556 em。
save_panel <- function(p, name, w, h) {
  pdf_path <- file.path(OUT_DIR, paste0(name, ".pdf"))
  svg_path <- file.path(OUT_DIR, paste0(name, ".svg"))
  ok <- tryCatch({ ggsave(svg_path, p, width = w, height = h,
                          units = "in", device = svglite::svglite); TRUE },
                 error = function(e) { message("  SVG 跳过: ", e$message); FALSE })
  rsvg <- Sys.which("rsvg-convert")
  converted <- FALSE
  if (ok && nzchar(rsvg)) {
    converted <- tryCatch(
      system2(rsvg, c("-f", "pdf", "-o", shQuote(pdf_path), shQuote(svg_path)),
              stdout = FALSE, stderr = FALSE) == 0,
      error = function(e) FALSE)
  }
  if (!converted) {
    ggsave(pdf_path, p, width = w, height = h, units = "in",
           device = grDevices::cairo_pdf)
  }
  if (EXPORT_TIFF)
    ggsave(file.path(OUT_DIR, paste0(name, ".tiff")), p, width = w, height = h,
           units = "in", dpi = 600, compression = "lzw")
  msg(sprintf("  -> %-24s %.0f x %.0f mm%s", name, w/MM_IN, h/MM_IN, ifelse(ok, "", " (svg失败)")))
}

# =============================================================================
# §3  统计
# =============================================================================
hedges_g <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  n1 <- length(x); n2 <- length(y)
  if (n1 < 2 || n2 < 2) return(c(g = NA, se = NA, n1 = n1, n2 = n2))
  sp <- sqrt(((n1-1)*var(x) + (n2-1)*var(y)) / (n1+n2-2))
  if (!is.finite(sp) || sp == 0) return(c(g = NA, se = NA, n1 = n1, n2 = n2))
  J <- 1 - 3/(4*(n1+n2) - 9)
  g <- J * (mean(x) - mean(y)) / sp
  c(g = g, se = sqrt((n1+n2)/(n1*n2) + g^2/(2*(n1+n2))), n1 = n1, n2 = n2)
}

re_pool <- function(g, se) {
  ok <- is.finite(g) & is.finite(se) & se > 0
  g <- g[ok]; se <- se[ok]; k <- length(g)
  if (k < 2) return(list(k = k, g = NA, lo = NA, hi = NA, tau2 = NA, I2 = NA, Q = NA, p = NA))
  w <- 1/se^2; gF <- sum(w*g)/sum(w); Q <- sum(w*(g-gF)^2)
  Cq <- sum(w) - sum(w^2)/sum(w)
  tau2 <- max(0, (Q - (k-1))/Cq)
  ws <- 1/(se^2 + tau2); gR <- sum(ws*g)/sum(ws); seR <- sqrt(1/sum(ws))
  I2 <- if (Q > 0) max(0, (Q-(k-1))/Q)*100 else 0
  list(k = k, g = gR, lo = gR-1.96*seR, hi = gR+1.96*seR, tau2 = tau2, I2 = I2,
       Q = Q, p = 2*pnorm(-abs(gR/seR)))
}

## PERMANOVA（优先 vegan::adonis2）
permanova <- function(X, grp) {
  keep <- !is.na(grp)
  X <- X[keep, , drop = FALSE]; grp <- factor(grp[keep])
  if (nlevels(grp) < 2 || nrow(X) < 4) return(list(R2 = NA, p = NA, F = NA))
  if (requireNamespace("vegan", quietly = TRUE)) {
    set.seed(1)
    dd <- vegan::vegdist(X, method = "bray")
    a  <- tryCatch(vegan::adonis2(dd ~ grp, permutations = 999), error = function(e) NULL)
    if (!is.null(a)) {
      tb <- as.data.frame(a)
      return(list(R2 = tb$R2[1], p = tb$`Pr(>F)`[1], F = tb$F[1]))
    }
  }
  list(R2 = NA, p = NA, F = NA)
}

## 患者层面置换检验
perm_test_by_patient <- function(dat, vcol, rcol, idcol, B = N_PERM) {
  dat <- dat[is.finite(dat[[vcol]]) & !is.na(dat[[rcol]]), ]
  obs <- hedges_g(dat[[vcol]][dat[[rcol]] == "R"], dat[[vcol]][dat[[rcol]] == "NR"])[["g"]]
  if (!is.finite(obs)) return(list(g = NA, p_perm = NA, B = B))
  pat <- unique(dat[, c(idcol, rcol)])
  hit <- 0L
  for (b in seq_len(B)) {
    pp <- pat; pp[[rcol]] <- sample(pp[[rcol]])
    d2 <- merge(dat[, setdiff(colnames(dat), rcol)], pp, by = idcol)
    gb <- hedges_g(d2[[vcol]][d2[[rcol]] == "R"], d2[[vcol]][d2[[rcol]] == "NR"])[["g"]]
    if (is.finite(gb) && abs(gb) >= abs(obs)) hit <- hit + 1L
  }
  list(g = obs, p_perm = (hit+1)/(B+1), B = B)
}

