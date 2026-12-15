# ==============================================================================
# Fig6c_response_pooled.R -- layout fix based on v5 (2026-11-16, README item 35):
#   Two font-size changes: ns 6.9 -> 8.6pt and panel title 8.6 -> 9.5pt (unified hierarchy),
#   otherwise identical to v5; writes a new file without overwriting v5.
# ==============================================================================
# ==============================================================================
# Current name: Fig6c_response_pooled.R; previously published under a different number; output is panel 4c.
# FMT_34_fig5c_response_pooled.R
# 2026-11-10: panel letters shifted; assembly name changed to Fig6b (formerly Fig6c).
# Right-hand bar chart of Fig. 4b as a standalone panel: pooled cohorts, Low / High bars only.
# Grouping: donors split by within-cohort P-P median (consistent with the main analysis).
# ==============================================================================
suppressMessages(library(readxl))

ROOT <- Sys.getenv("FMT_PROJECT_ROOT", ".")
OUTDIR <- file.path(Sys.getenv("FMT_OUT_DIR", file.path(ROOT, "outputs")), "panels")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
OUT <- file.path(OUTDIR, "Fig6c_response_pooled_v51")
fm <- as.data.frame(read_excel(Sys.getenv("FMT_METADATA", file.path(ROOT, "data/example/FMT_fig_input_filled.xlsx"))))
fm[] <- lapply(fm, as.character)
fm$PP   <- suppressWarnings(as.numeric(fm$PP_share))
fm$days <- suppressWarnings(as.numeric(fm$days_after_FMT))

## ---- Same patient set as FMT_11: Pre and first post-FMT P-P values available ----
rec <- fm[fm$Donor_or_Recipient == "Recipient" & !is.na(fm$PP), ]
pre <- aggregate(PP ~ ProjectID + Patient_ID, data = rec[rec$TP_harmonized == "Before_FMT", ], FUN = mean)
names(pre)[3] <- "pre"
POST <- c("FMT_1W","FMT_1M","FMT_2M","FMT_3M","FMT_6M","FMT_1Y")
po <- rec[rec$TP_harmonized %in% POST, ]
po <- po[order(po$ProjectID, po$Patient_ID, po$days), ]
po <- po[!duplicated(paste(po$ProjectID, po$Patient_ID)),
         c("ProjectID","Patient_ID","donor_id","Response_group")]
pat <- merge(pre, po, by = c("ProjectID","Patient_ID"))
## Include L03: Table S1 labels this patient non-responder, but no RECIST grade is available
k03 <- which(pat$ProjectID == "PRJCA044560" & pat$Patient_ID == "L03")
pat <- pat[pat$Response_group %in% c("R","NR") | seq_len(nrow(pat)) %in% k03, ]
pat$Response_group[pat$ProjectID == "PRJCA044560" & pat$Patient_ID == "L03"] <- "NR"

## ---- Within-cohort median grouping ----
don <- read.csv(Sys.getenv("FMT_DONOR_SHARE", file.path(ROOT, "data/example/donor_pp_share.csv")), stringsAsFactors = FALSE)
don$Patient_ID <- as.character(don$Patient_ID)
dl <- aggregate(PP_share ~ ProjectID + Patient_ID, don, FUN = mean)
## ---- v7: use the global median across the three pooled cohorts ----
used <- dl[paste(dl$ProjectID, dl$Patient_ID) %in% paste(pat$ProjectID, pat$donor_id), ]
gmed <- median(used$PP_share)
mp <- setNames(ifelse(used$PP_share > gmed, "High", "Low"),
               paste(used$ProjectID, used$Patient_ID))
pat$grp <- unname(mp[paste(pat$ProjectID, pat$donor_id)])
pat <- pat[!is.na(pat$grp), ]

## ---- Summary ----
stat <- do.call(rbind, lapply(c("Low","High"), function(g) {
  s <- pat[pat$grp == g, ]
  k <- sum(s$Response_group == "R"); n <- nrow(s)
  data.frame(grp = g, k = k, n = n, pct = 100 * k / n)
}))
wilson <- function(k, n, z = 1.96) {
  p <- k/n; d <- 1 + z^2/n
  c <- (p + z^2/(2*n)) / d
  h <- z * sqrt(p*(1-p)/n + z^2/(4*n^2)) / d
  c(max(0, c-h)*100, min(1, c+h)*100)
}
ci <- t(mapply(wilson, stat$k, stat$n))

tab  <- matrix(c(stat$k[1], stat$n[1]-stat$k[1], stat$k[2], stat$n[2]-stat$k[2]), 2, 2)
p_f  <- fisher.test(tab)$p.value
t3   <- table(factor(pat$grp, levels = c("Low","High")),
              factor(pat$Response_group, levels = c("NR","R")), pat$ProjectID)
p_cmh <- tryCatch(mantelhaen.test(t3, correct = FALSE)$p.value, error = function(e) NA)

COLS <- c(Low = "#0072B2", High = "#E69F00")
BORDER <- c(Low = "#00507F", High = "#B36B00")
CEXM <- 1.12   # global font/element scaling factor

draw <- function() {
  par(mar = c(3.4, 3.4, 2.6, 0.6), mgp = c(2.0, 0.5, 0), family = "sans")
  plot(NA, xlim = c(0.56, 2.44), ylim = c(0, 106), xaxt = "n", yaxt = "n",
       xlab = "", ylab = "Objective response rate (%)", bty = "l", cex.lab=CEXM*0.85)
  axis(2, at = c(0,25,50,75,100), cex.axis=CEXM*0.72, las = 1, lwd = 0.7, tcl = -0.25)
  axis(1, at = 1:2, labels = FALSE, lwd = 0)
  mtext(sprintf("Recipients of low\nProt-Prot HGT donors\n(n = %d)", stat$n[1]), side = 1, at = 1.00,
        line = 1.45, cex=CEXM*0.52)
  mtext(sprintf("Recipients of high\nProt-Prot HGT donors\n(n = %d)", stat$n[2]), side = 1, at = 2.00,
        line = 1.45, cex=CEXM*0.52)
  for (i in 1:2) {
    rect(i - 0.22, 0, i + 0.22, stat$pct[i], col = adjustcolor(COLS[stat$grp[i]], 0.55), border = NA, lwd = 0.9)
    segments(i, ci[i,1], i, ci[i,2], lwd = 0.9, col = "#333333")
    segments(i - 0.09, ci[i,1], i + 0.09, ci[i,1], lwd = 0.9, col = "#333333")
    segments(i - 0.09, ci[i,2], i + 0.09, ci[i,2], lwd = 0.9, col = "#333333")
    text(i, 7, sprintf("%.1f%%", stat$pct[i]), cex=CEXM*0.70, font = 1, col = "#222222")
  }
  # ns bracket above the two bars: rectangular gate shape, three straight segments
  yb0 <- 85; yb1 <- 94
  segments(1, yb0, 1, yb1, lwd = 0.80, col = "black")
  segments(1, yb1, 2, yb1, lwd = 0.80, col = "black")
  segments(2, yb1, 2, yb0, lwd = 0.80, col = "black")
  text(1.5, yb1 + 4.2, sprintf("P = %.3f", p_f), cex = CEXM*0.67)
}
pdf(paste0(OUT, ".pdf"), width = 3.0, height = 4.2); draw(); dev.off()
png(paste0(OUT, ".png"), width = 3.0, height = 4.2, units = "in", res = 600); draw(); dev.off()
write.csv(cbind(stat, ci_low = ci[,1], ci_high = ci[,2], p_fisher = p_f, p_cmh = p_cmh),
          file.path(OUTDIR, "Fig6c_response_pooled_v51.csv"), row.names = FALSE)
cat("Low", stat$k[1], "/", stat$n[1], " High", stat$k[2], "/", stat$n[2],
    " Fisher", signif(p_f,3), " CMH", signif(p_cmh,3), "\n")
