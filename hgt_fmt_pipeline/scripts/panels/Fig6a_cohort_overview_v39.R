# ==============================================================================
# Fig6a_cohort_overview_v32.R —— v7 的排版修复版（2026-11-16，README 三十五）：
#   CEXM 1.30 -> 1.36，最小三档字号（0.37/0.38/0.40）再单独提升到 0.42/0.44/0.45，
#   使时间轴数字与 ICI 标签不再明显小于其他子图；版面坐标未动，渲染后已核对碰撞。
# ==============================================================================
# ==============================================================================
# FMT_29_fig5a_v9.R — Fig. 4a v9：第三行 Pre 组右移，消除与纵轴重叠：消除左侧空档、人形重绘、天平重绘、第二行收紧
# ==============================================================================
suppressMessages({library(readxl); library(png)})
ARGS <- commandArgs(trailingOnly = TRUE)
ROOT <- Sys.getenv("FMT_PROJECT_ROOT", ".")
CAND <- c(if (length(ARGS) >= 1) ARGS[1], Sys.getenv("FMT_COHORT_XLSX", ""))
XLSX <- CAND[file.exists(CAND)][1]
OUTDIR <- file.path(Sys.getenv("FMT_OUT_DIR", file.path(ROOT, "outputs")), "panels")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
OUT  <- file.path(OUTDIR, "Fig6a_cohort_overview_v39")

d <- as.data.frame(read_excel(XLSX, sheet="Sheet1"))
d <- d[d$Donor_or_Recipient=="Recipient", ]
d$days <- suppressWarnings(as.numeric(d$days_after_FMT)); d <- d[!is.na(d$days), ]

C0 <- data.frame(
  pj=c("PRJNA672867","PRJCA044560","PRJNA1289847"),
  nm=c("Davar","Suzhou","LUMINate"),
  ca=c("Melanoma","NSCLC","NSCLC + Melanoma"),
  rg=c("NCT03341143","MR3622010054","NCT04951583"),
  fx=c("FMT (colonoscopy)","FMT (capsules)","FMT (capsules)"),
  ici=c("pembrolizumab q3w","PD-1 rechallenge + chemo","anti-PD-1 \u00b1 anti-CTLA-4"),
  stringsAsFactors=FALSE)

GREY="#4D4D4D"; LG="#C8C8C8"; ACC="#B03A2E"; BLUE="#2E5C8A"; ORA="#E69F00"
HI="#1B5E9E"; LO="#8A5A0B"
XL=c(0,100); YL=c(0,100)
TX0 <- 16.5; TX1 <- 47
MM <- c(0, 1, 2, 3, 6, 12, 18); DD <- MM*30.4   # v39：第 7 格收 >12 个月的点
mapT <- function(x) {
  idx <- approx(DD, 0:6, xout = pmin(pmax(x, 0), 548), rule = 2)$y
  TX0 + 4.0 + (idx/6)*(TX1-TX0-2.6)
}

# ---------- 真实人形图标（从本子 PDF 提取，透明背景）----------
ICON <- list(
  high_m = readPNG(file.path(ROOT, "assets/icons/male_high.png")),
  high_f = readPNG(file.path(ROOT, "assets/icons/female_high.png")),
  low_m  = readPNG(file.path(ROOT, "assets/icons/male_low.png")),
  low_f  = readPNG(file.path(ROOT, "assets/icons/female_low.png")))

icon <- function(cx, ybot, ytop, img) {
  h  <- ytop - ybot
  ar <- dim(img)[2] / dim(img)[1]          # 宽/高（像素比）
  dx <- h * 0.533 * ar                     # 0.533 = (96mm/100) / (180mm/100)
  rasterImage(img, cx - dx/2, ybot, cx + dx/2, ytop, interpolate = TRUE)
}

schem <- function(x, w, lo, med, hi, wlo, whi, fill) {
  segments(x, wlo, x, lo, lwd=0.6, lty=2, col=GREY)
  segments(x, hi, x, whi, lwd=0.6, lty=2, col=GREY)
  segments(x-w*0.28, wlo, x+w*0.28, wlo, lwd=0.6)
  segments(x-w*0.28, whi, x+w*0.28, whi, lwd=0.6)
  rect(x-w/2, lo, x+w/2, hi, col=fill, border=NA, lwd=0.6)
  segments(x-w/2, med, x+w/2, med, lwd=1.0, col='#333333')
}

CEXM <- 1.36   # 全局字号/元素放大系数（v8：1.30 -> 1.36，README 三十五）

draw <- function() {
  par(mar=c(0.2,0.2,0.2,0.2), family="sans")
  plot.new(); plot.window(xlim=XL, ylim=YL)

  ## ---------------- 左：队列 + 时间线（时间线左移，消除空档）----------------
  for (i in 1:3) {
    y <- 85 - (i-1)*31
    s <- d[d$ProjectID==C0$pj[i], ]
    text(0.5, y+11.0, C0$pj[i], adj=c(0,0), cex=CEXM*0.56, font=2)
    text(0.5, y+5.5, C0$ca[i], adj=c(0,0), cex=CEXM*0.50, col=GREY)
    text(0.5, y+1.0, C0$rg[i], adj=c(0,0), cex=CEXM*0.49, col=BLUE)
    text(0.5, y-3.8, sprintf("%d patients\n%d samples", length(unique(s$Patient_ID)), nrow(s)),
         adj=c(0,0.5), cex=CEXM*0.45, col=GREY)

    rect(mapT(0)-2.6, y-2.4, mapT(0), y+2.4, col="#F2F2F2", border=NA)
    segments(mapT(0)-2.6, y, mapT(18*30.4), y, lwd=0.7, col=GREY)
    pre <- s$Sampling_time_point=="Before_FMT"; pre[is.na(pre)] <- FALSE
    set.seed(7+i); yj <- y + runif(nrow(s), -1.4, 1.4)
    points(mapT(s$days[!pre]), yj[!pre], pch=16, cex=CEXM*0.20, col=adjustcolor("#111111",0.26))
    points(mapT(0)-1.3 + runif(sum(pre),-0.55,0.55), yj[pre], pch=16, cex=CEXM*0.24,
           col=adjustcolor(ORA,0.60))
    arrows(mapT(0), y+5.0, mapT(0), y+0.7, length=0.026, lwd=1.0, col=ACC)
    text(mapT(0)+0.5, y+5.8, C0$fx[i], adj=c(0,0.5), cex=CEXM*0.45, col=ACC)
    text(mapT(0)-1.3, y+8.2, "Pre", cex=CEXM*0.44, col=GREY)
    for (mm in c(0,1,2,3,6,12,18)) {
      dd <- mm * 30.4
      segments(mapT(dd), y, mapT(dd), y-1.0, lwd=0.5, col=GREY)
      lab <- if (mm == 18) ">12" else as.character(mm)
      text(mapT(dd) - ifelse(mm==18, 1.0, ifelse(mm==12, 0.6, 0)), y-3.1, lab, cex=CEXM*0.36, col=GREY)
      if (dd == 0) text((mapT(0)+TX1)/2, y-11.5, "months after FMT", cex=CEXM*0.40, col=GREY)
    }
    # 固定右端，避免 strwidth 在 pdf / png 设备间度量不一致
    bx0 <- mapT(0); bx1 <- 48
    rect(bx0, y-8.2, bx1, y-5.5, col="#D6E4F0", border=NA)
    text((bx0+bx1)/2, y-6.85, C0$ici[i], cex=CEXM*0.42, col="#26456B")
  }

  # 图例
  LCEX <- CEXM*0.48; LY <- 4.5
  it <- list(list(k="pts",lab="Pre / Post stool sample",w=2.4),
             list(k="line",lab="FMT",w=1.0),
             list(k="band",lab="ICI course",w=1.6))
  wds <- sapply(it, function(o) switch(o$k, pts=o$w+0.8, line=o$w+0.7, band=o$w+0.7) + strwidth(o$lab, cex=LCEX))
  x <- 2.0
  for (o in it) {
    if (o$k=="pts") {
      points(x+0.45, LY, pch=16, cex=CEXM*0.5, col=adjustcolor(ORA,0.75))
      points(x+1.25, LY, pch=16, cex=CEXM*0.5, col=adjustcolor("#111111",0.55))
      tx <- x+o$w+0.5
    }
    if (o$k=="line") { segments(x, LY, x+o$w, LY, col=ACC, lwd=1.4); tx <- x+o$w+0.7 }
    if (o$k=="band") { rect(x, LY-0.6, x+o$w, LY+0.6, col="#D6E4F0", border=NA); tx <- x+o$w+0.7 }
    text(tx, LY, o$lab, adj=c(0,0.5), cex=LCEX, col="#333333")
    x <- x + wds[which(sapply(it, function(z) identical(z,o)))[1]] + 4.0
  }
  segments(49.2, 4, 49.2, 97, col="#EAEAEA", lwd=0.8)

  ## ---------------- 右上 1：人形 + 天平 ----------------
  text(50.8, 98.2, "Donors differ in Prot-Prot HGT frequency", adj=c(0,0.5), cex=CEXM*0.56, font=2)
  hx <- c(56.5, 59.9, 63.3); lx <- c(83.6, 87.0, 90.4)
  for (j in 1:3) {
    icon(hx[j], 86.2, 95.2, if (j==2) ICON$low_f else ICON$low_m)
    icon(lx[j], 86.2, 95.2, if (j==2) ICON$high_f else ICON$high_m)
  }
  text(59.7, 84.0, "Low", cex=CEXM*0.52, col=BLUE)
  text(87.2, 84.0, "High", cex=CEXM*0.52, col=ORA)
  # 天平：立柱 + 微倾横梁 + 吊线 + 碗形托盘
  fx <- 73.4; fyc <- 76.2
  segments(fx, fyc-1.2, fx, fyc+3.6, lwd=0.9, col=GREY)                       # 立柱
  polygon(fx+c(-1.5,1.5,0), c(fyc-1.2, fyc-1.2, fyc-2.6), col=LG, border=GREY, lwd=0.4)
  segments(59.7, fyc+2.2, 87.2, fyc+4.8, lwd=1.1, col=GREY)                   # 横梁，左低右高
  segments(59.7, fyc+2.2, 59.7, fyc-0.8, lwd=0.7, col=GREY)
  segments(87.2, fyc+4.8, 87.2, fyc+1.8, lwd=0.7, col=GREY)
  tray <- function(cx, cy, w, fill) {
    xs <- seq(-w/2, w/2, length.out = 40)
    ys <- cy - 1.15 * sqrt(pmax(0, 1 - (xs/(w/2))^2))
    polygon(c(cx - w/2, cx + xs, cx + w/2), c(cy, ys, cy),
            col = fill, border = GREY, lwd = 0.5)
    segments(cx - w/2, cy, cx + w/2, cy, lwd = 0.5, col = GREY)
  }
  tray(59.7, fyc-0.8, 4.4, adjustcolor(BLUE, 0.30))
  tray(87.2, fyc+1.8, 4.4, adjustcolor(ORA, 0.55))

  ## ---------------- 右中 2：Pre → Post ----------------
  text(50.8, 66.2, "Recipient Prot-Prot shifts after FMT", adj=c(0,0.5), cex=CEXM*0.56, font=2)
  schem2 <- function(x, w, lo, med, hi) {
    segments(x, med-3.2, x, lo, lwd=0.6, lty=1, col=GREY)
    segments(x, hi, x, med+3.2, lwd=0.6, lty=1, col=GREY)
    segments(x-w*0.30, med-3.2, x+w*0.30, med-3.2, lwd=0.6)
    segments(x-w*0.30, med+3.2, x+w*0.30, med+3.2, lwd=0.6)
    rect(x-w/2, lo, x+w/2, hi, col=NA, border=NA, lwd=0.6)
  }
  set.seed(11)
  for (k in 1:8) { a <- 53.4+runif(1,0,4); b <- a-runif(1,3,6); segments(58.0,a,63.2,b, col=adjustcolor("#777777",0.55), lwd=0.3) }
  for (k in 1:8) { a <- 48.4+runif(1,0,4); b <- a+runif(1,3,6); segments(76.0,a,81.2,b, col=adjustcolor("#777777",0.55), lwd=0.3) }
  schem2(58.0, 3.6, 53.9, 55.9, 57.9); rect(56.2, 53.9, 59.8, 57.9, col=adjustcolor(BLUE,0.55), border=NA)
  schem2(58.0, 3.6, 53.9, 55.9, 57.9)
  schem2(63.2, 3.6, 47.9, 49.9, 51.9); rect(61.4, 47.9, 65.0, 51.9, col=adjustcolor(BLUE,0.55), border=NA)
  schem2(63.2, 3.6, 47.9, 49.9, 51.9)

  schem2(76.0, 3.6, 47.9, 49.9, 51.9); rect(74.2, 47.9, 77.8, 51.9, col=adjustcolor(ORA,0.55), border=NA)
  schem2(76.0, 3.6, 47.9, 49.9, 51.9)
  schem2(81.2, 3.6, 52.4, 54.4, 56.4); rect(79.4, 52.4, 83.0, 56.4, col=adjustcolor(ORA,0.55), border=NA)
  schem2(81.2, 3.6, 52.4, 54.4, 56.4)

  # 纵轴（左侧）
  segments(53.2, 44.5, 53.2, 61.1, lwd=0.7, col=GREY)
  text(52.0, 52.8, "HGT frequency", srt=90, cex=CEXM*0.45, col=GREY)
  # 横轴 + 刻度 + 轴标题
  segments(53.2, 44.5, 84.4, 44.5, lwd=0.7, col=GREY)
  text(58.0, 41.7, "Pre", cex=CEXM*0.42, col=GREY); text(63.2, 41.7, "Post", cex=CEXM*0.42, col=GREY)
  text(76.0, 41.7, "Pre", cex=CEXM*0.42, col=GREY); text(81.2, 41.7, "Post", cex=CEXM*0.42, col=GREY)

  ## ---------------- 右下 3：动态 ----------------
  text(50.8, 33.6, "Prot-Prot dynamics after FMT", adj=c(0,0.5), cex=CEXM*0.56, font=2)
  ylo <- 6.3; yhi <- 30.8
  segments(52.5, ylo, 91.5, ylo, lwd=0.7, col=GREY)
  segments(52.5, ylo, 52.5, yhi, lwd=0.7, col=GREY)
  segments(59.6, ylo, 59.6, yhi, lwd=0.5, lty=3, col="#CCCCCC")
  text(51.2, (ylo+yhi)/2, "HGT frequency", srt=90, cex=CEXM*0.45, col=GREY)
  bx2 <- function(x, med, fill, w=2.0) {
    lo<-med-1.4; hi<-med+1.4; wlo<-med-2.8; whi<-med+2.8
    segments(x,wlo,x,lo,lwd=0.5,lty=1,col=GREY); segments(x,hi,x,whi,lwd=0.5,lty=1,col=GREY)
    segments(x-w*0.3,wlo,x+w*0.3,wlo,lwd=0.5); segments(x-w*0.3,whi,x+w*0.3,whi,lwd=0.5)
    rect(x-w/2,lo,x+w/2,hi,col=fill,border=NA,lwd=0.6)
    med
  }
  bx2(56.2-1.1, 13.8, adjustcolor(BLUE,0.55)); bx2(56.2+1.1, 18.8, adjustcolor(ORA,0.55))
  text(56.2, ylo-1.6, "Pre", cex=CEXM*0.45, col=GREY)
  xb <- c(64, 71.8, 79.6, 87.4)
  medH <- c(19.8, 20.8, 21.8, 22.8); medL <- c(11.8, 11.0, 10.6, 10.0)
  lab <- c("1","2","3","4")
  for (j in 1:4) { bx2(xb[j]-1.2, medL[j], adjustcolor(BLUE,0.55)); bx2(xb[j]+1.2, medH[j], adjustcolor(ORA,0.55))
                   text(xb[j], ylo-1.6, lab[j], cex=CEXM*0.44, col=GREY) }
  lines(xb-1.2, medL, col=BLUE, lwd=1.3); lines(xb+1.2, medH, col=ORA, lwd=1.3)
}
pdf(paste0(OUT,".pdf"), width=7.50, height=3.60); draw(); dev.off()
png(paste0(OUT,".png"), width=7.50, height=3.60, units="in", res=600); draw(); dev.off()
cat("done\n")
