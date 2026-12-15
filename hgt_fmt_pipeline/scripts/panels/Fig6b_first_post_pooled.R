# ==============================================================================
# Fig6b_first_post_pooled.R -- layout fix based on v3 (2026-11-16, README item 35)
# 2026-11-10: pooled three-cohort version (Davar + Suzhou + LUMINate in one panel)
# Same source and conventions as Fig6c_first_post.R; keeps the final combination for single-column layout.
# Fixes: 1) unified and enlarged tick/annotation/title fonts; 2) restored pdf() with Type1 Helvetica as in A/C/D
#       (ASCII "-" renders as a minus glyph; consistent spacing and glyph shape);
#       3) arrows drawn with arrows(); 4) consistent spacing in (n = 40) / p = 0.005.
# Does not overwrite the original: writes Fig6b_first_post_pooled_v49.{png,pdf} and _stats.csv.
# ------------------------------------------------------------------------------
# Conventions are identical to FMT_13e_subset_final_figs.R:
#   recipients need both Pre and first post-FMT P-P values; donors split by within-cohort median into High/Low;
#   Pre->Post uses paired Wilcoxon (Low: decrease; High: increase).
# ==============================================================================
rm(list = ls())
ROOT <- Sys.getenv("FMT_PROJECT_ROOT", ".")
setwd(ROOT)
suppressMessages({library(readxl)})
pick <- function(cand) { hit <- cand[file.exists(cand)]; if (length(hit)) hit[1] else NA_character_ }
FIG_IN    <- Sys.getenv("FMT_METADATA", file.path(ROOT, "data/example/FMT_fig_input_filled.xlsx"))
DONOR_CSV <- Sys.getenv("FMT_DONOR_SHARE", file.path(ROOT, "data/example/donor_pp_share.csv"))
OUT_DIR <- file.path(Sys.getenv("FMT_OUT_DIR", file.path(ROOT, "outputs")), "panels")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

POST_TPS <- c("FMT_1W","FMT_1M","FMT_2M","FMT_3M","FMT_6M","FMT_1Y")
COHORT_LABEL <- c(PRJNA672867="Davar", PRJCA044560="Suzhou", PRJNA1289847="LUMINate")
COL <- c(Lpre="#0072B2", Lpost="#0072B2", Ldon="#9E9E9E",
         Hpre="#E69F00", Hpost="#E69F00", Hdon="#9E9E9E")

## ---------------- Data ----------------
meta <- if (grepl("\\.xlsx$", FIG_IN)) as.data.frame(read_excel(FIG_IN)) else read.csv(FIG_IN, check.names = FALSE)
meta$RunID <- as.character(meta$RunID); meta$TP <- as.character(meta$TP_harmonized)
meta$PP_share <- suppressWarnings(as.numeric(meta$PP_share))
meta$days <- suppressWarnings(as.numeric(meta$days_after_FMT))
meta$Patient_ID <- as.character(meta$Patient_ID); meta$donor_id <- as.character(meta$donor_id)

rec <- meta[meta$Donor_or_Recipient=="Recipient" & !is.na(meta$PP_share) &
            !is.na(meta$donor_id) & meta$donor_id!="", ]
pre <- aggregate(PP_share ~ ProjectID + Patient_ID, data=rec[rec$TP=="Before_FMT",], FUN=mean)
names(pre)[3] <- "PP_pre"
po <- rec[rec$TP %in% POST_TPS, ]
po <- po[order(po$ProjectID, po$Patient_ID, po$days, po$TP), ]
pof <- po[!duplicated(paste(po$ProjectID,po$Patient_ID)), c("ProjectID","Patient_ID","PP_share")]
names(pof)[3] <- "PP_first"
pat <- merge(pre, pof, by=c("ProjectID","Patient_ID"))
pat <- pat[!(pat$Patient_ID %in% c("FMT-101-022","FMT-102-013")), ]
pat$donor_id <- rec$donor_id[match(paste(pat$ProjectID,pat$Patient_ID), paste(rec$ProjectID,rec$Patient_ID))]

don <- read.csv(DONOR_CSV, stringsAsFactors=FALSE); don$Patient_ID <- as.character(don$Patient_ID)
don_lvl <- aggregate(PP_share ~ ProjectID + Patient_ID, data=don, FUN=mean)
don_lvl$group <- NA_character_
pat$donor_group <- NA_character_
used <- unique(pat$donor_id)
idx <- don_lvl$Patient_ID %in% used
med <- median(don_lvl$PP_share[idx])
don_lvl$group[idx] <- ifelse(don_lvl$PP_share[idx] > med, "High", "Low")
pat$donor_group <- don_lvl$group[match(pat$donor_id, don_lvl$Patient_ID)]
pat <- pat[!is.na(pat$donor_group), ]

cohorts <- names(COHORT_LABEL)[names(COHORT_LABEL) %in% unique(pat$ProjectID)]
stopifnot(length(cohorts) == 3)

f <- function(x) log10(x)
f_lab <- c("1e-4","1e-3","1e-2","1e-1"); f_at <- f(c(1e-4,1e-3,1e-2,1e-1))
YG <- max(c(pat$PP_pre, pat$PP_first, don_lvl$PP_share), na.rm=TRUE)
YLIM <- c(f(1e-4)-0.06, f(YG)*1.07 + 0.72)
fmt <- function(p) if (is.na(p)) "NA" else if (p<0.001) "<0.001" else sprintf("%.3f", p)

## ---------------- Single-panel drawing ----------------
CEXM <- 1.10   # global font scaling factor

draw_pooled <- function() {
  s <- pat
  d <- don_lvl[don_lvl$Patient_ID %in% s$donor_id, ]
  lo <- s[s$donor_group=="Low", ]; hi <- s[s$donor_group=="High", ]
  pw <- function(a,b,alt) if (length(a)>=3 && length(b)>=3)
    suppressWarnings(wilcox.test(a,b,paired=TRUE,alternative=alt)$p.value) else NA
  p1 <- pw(lo$PP_first, lo$PP_pre, "less")
  p2 <- pw(hi$PP_first, hi$PP_pre, "greater")
  pbase <- suppressWarnings(wilcox.test(lo$PP_pre, hi$PP_pre)$p.value)
  dl <- d$PP_share[d$group=="Low"]; dh <- d$PP_share[d$group=="High"]
  vals <- list(lo$PP_pre, lo$PP_first, dl, hi$PP_pre, hi$PP_first, dh)
  pos <- c(1, 1.45, 1.90, 2.75, 3.20, 3.65)
  colv <- unname(COL)

  plot(NA, xlim=c(0.68,3.92), ylim=YLIM, xaxt="n", yaxt="n", xlab="", ylab="Prot-Prot HGT frequency", bty="l", cex.lab=CEXM*0.88)
  ## Manual y-axis: axis() drops crowded labels with large fonts and short panels (1e-4 disappeared),
  ## so ticks and labels are drawn explicitly, matching las=1 (outward ticks, right-aligned labels).
  ytk <- data.frame(at = f_at, lab = f_lab)
  ytk <- ytk[ytk$at >= par("usr")[3] & ytk$at <= par("usr")[4], ]
  upix <- (par("usr")[2] - par("usr")[1]) / par("pin")[1]
  tklen <- 0.35 * par("cin")[2] * upix
  for (i in seq_len(nrow(ytk))) {
    segments(par("usr")[1], ytk$at[i], par("usr")[1] - tklen, ytk$at[i],
             xpd = NA, lwd = 0.7)
    text(par("usr")[1] - tklen - 0.06 * upix, ytk$at[i], ytk$lab[i],
         adj = c(1, 0.5), cex = CEXM * 0.81, xpd = NA)
  }
  axis(1, at=pos, labels=rep(c("Pre","Post","Donor"),2), cex.axis=CEXM*0.81, mgp=c(2,1.0,0))
  abline(v=2.325, col="grey88", lty=3)
## Baseline comparison (Low Pre vs High Pre, two-sided Wilcoxon P = 0.98 -> ns)
segments(1, 0.05, 2.75, 0.05, col = "grey25", lwd = 1.10)
segments(1, 0.05, 1, -0.02, col = "grey25", lwd = 1.10)
segments(2.75, 0.05, 2.75, -0.02, col = "grey25", lwd = 1.10)
text(1.875, 0.21, sprintf("P = %s", fmt(pbase)), cex = CEXM*0.80, col = "grey25")
## Within-group Pre->Post comparison lines (matching the bottom text)
segments(1, 0.23, 1.45, 0.23, col = "grey25", lwd = 1.10)
segments(1, 0.23, 1, 0.15, col = "grey25", lwd = 1.10)
segments(1.45, 0.23, 1.45, 0.15, col = "grey25", lwd = 1.10)
text(1.225, 0.39, sprintf("P = %s", fmt(p1)), cex = CEXM*0.80, col = "grey25")
segments(2.75, 0.23, 3.20, 0.23, col = "grey25", lwd = 1.10)
segments(2.75, 0.23, 2.75, 0.15, col = "grey25", lwd = 1.10)
segments(3.20, 0.23, 3.20, 0.15, col = "grey25", lwd = 1.10)
text(2.975, 0.39, sprintf("P = %s", fmt(p2)), cex = CEXM*0.80, col = "grey25")

  set.seed(7)
  for (i in 1:6) {
    v <- vals[[i]]
    v <- v[!is.na(v) & v > 0]   # log10 requires positive values (zero-value donors cannot be shown)
    if (length(v) >= 2) bxp(boxplot(f(v), plot=FALSE), at=pos[i], add=TRUE,
                            boxfill=adjustcolor(colv[i],0.55), boxcol="transparent", whiskcol=colv[i], staplecol=colv[i], whisklty=1, staplelty=1, medcol="black", boxwex=0.42,
                            staplewex=0.28, medlwd=1.2, outpch=NA, axes=FALSE)
    if (length(v)) points(pos[i]+runif(length(v),-0.05,0.05), f(v), pch=16, cex=CEXM*0.38,
                          col=adjustcolor(colv[i],0.65))
  }
  for (g in c("Low","High")) {
    sub <- s[s$donor_group==g, ]; idx <- if (g=="Low") c(1,2) else c(4,5)
    for (i in seq_len(nrow(sub))) lines(pos[idx], f(c(sub$PP_pre[i], sub$PP_first[i])),
                                        col=adjustcolor("grey25",0.32), lwd=0.55)
  }

  pw <- function(a,b,alt) if (length(a)>=3 && length(b)>=3)
    suppressWarnings(wilcox.test(a,b,paired=TRUE,alternative=alt)$p.value) else NA
  p1 <- pw(lo$PP_first, lo$PP_pre, "less")
  pbase <- suppressWarnings(wilcox.test(lo$PP_pre, hi$PP_pre)$p.value)
  cat("P1_DEBUG:", sprintf("%.4f", p1), " n_lo:", nrow(lo), "
")
  cat("P1_DEBUG:", sprintf("%.4f", p1), " n_lo:", nrow(lo), "
")
  p2 <- pw(hi$PP_first, hi$PP_pre, "greater")
  cat("P2_DEBUG:", sprintf("%.4f", p2), " n_hi:", nrow(hi), "
")
  cat("P2_DEBUG:", sprintf("%.4f", p2), " n_hi:", nrow(hi), "
")
  ## Two-line annotation: group name + "Pre -> Post p = ...". Arrows use arrows() (base-14 Helvetica
  ## has no arrow glyph); one space is left on each side; font 0.52 -> 0.755 (5.5pt -> 8.0pt).
  upi <- (par("usr")[4] - par("usr")[3]) / par("pin")[2]
  y1 <- par("usr")[3] - 3.15 * par("cin")[2] * upi
  y2 <- par("usr")[3] - 4.45 * par("cin")[2] * upi
  ann <- function(xc, col, n, pv, grp) {
    cexa <- CEXM * 0.78
    text(xc, y1, sprintf("%s (n = %d)", grp, n), cex = cexa, col = col, xpd = NA)

  }
  ann(1.45, "#1B5E9E", nrow(lo), fmt(p1), "Recipients of low\nProt-Prot HGT donors")
  ann(3.20, "#8A5A0B", nrow(hi), fmt(p2), "Recipients of high\nProt-Prot HGT donors")
  title(main=paste(cohorts, collapse="+"), cex.main=CEXM*0.95, line=0.8, font.main=2)
  invisible(list(lo=lo, hi=hi, dl=dl, dh=dh, p1=p1, p2=p2))
}

out <- file.path(OUT_DIR, "Fig6b_first_post_pooled_v49")
png(paste0(out, ".png"), width=5.60, height=5.10, units="in", res=600)
par(mar=c(5.8,5.2,2.8,0.8), mgp=c(3.0,0.7,0))  # v4: move ylab outward after enlarging ticks
res <- draw_pooled(); dev.off()

pdf(paste0(out,".pdf"), width=5.60, height=5.10)  # v4: same Type1 Helvetica as A/C/D ("-" renders as a minus glyph)
par(mar=c(5.8,5.2,2.8,0.8), mgp=c(3.0,0.7,0))  # v4: move ylab outward after enlarging ticks
draw_pooled(); dev.off()
cat("Output:", paste0(out, ".{png,pdf}"), "\n")

## ---------------- Statistics table ----------------
sm <- function(x) if (length(x)) median(x) else NA_real_
st <- data.frame(
  group      = c("Low","High"),
  n          = c(nrow(res$lo), nrow(res$hi)),
  median_pre = c(sm(res$lo$PP_pre), sm(res$hi$PP_pre)),
  median_post= c(sm(res$lo$PP_first), sm(res$hi$PP_first)),
  median_donor = c(sm(res$dl), sm(res$dh)),
  n_up       = c(sum(res$lo$PP_first > res$lo$PP_pre), sum(res$hi$PP_first > res$hi$PP_pre)),
  n_down     = c(sum(res$lo$PP_first < res$lo$PP_pre), sum(res$hi$PP_first < res$hi$PP_pre)),
  p_paired   = c(res$p1, res$p2),
  cohorts    = paste(sort(unique(pat$ProjectID)), collapse=";")
)
st$direction <- c("one-sided: Post < Pre", "one-sided: Post > Pre")
write.csv(st, file.path(OUT_DIR, "Fig6b_first_post_pooled_v49_stats.csv"), row.names=FALSE)

comp <- as.data.frame(table(pat$donor_group, COHORT_LABEL[pat$ProjectID]))
names(comp) <- c("group","cohort","n")
write.csv(comp, file.path(OUT_DIR, "Fig6b_first_post_pooled_v49_composition.csv"), row.names=FALSE)

cat(sprintf("Combined n = %d (Low %d / High %d); p_Low=%.3g, p_High=%.3g\n",
            nrow(pat), nrow(res$lo), nrow(res$hi), res$p1, res$p2))
print(st)
