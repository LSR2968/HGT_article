#!/usr/bin/env Rscript
# =============================================================================
# Shared configuration and helpers for the Figure 4 panel scripts.
#
# Panels:
#   A - cohort composition (cancer type x response).
#   B - PCoA with confidence ellipses, centroids, marginal boxplots and PERMANOVA.
#   C - cross-cohort direction consistency.
#   D - meta-analysis forest plot.
#   E - baseline genus-level P-P HGT frequency.
#   F - within-patient change from baseline to post-treatment.
#   G - longitudinal trajectory for one cohort.
#
# Two data sources are used and must not be mixed:
#   Panels A/B/D/E: data/261013/ (667 baseline samples).
#   Panels F/G: ../timeseries/ts_ICI_sample_features.csv (longitudinal samples).
#
# Usage:
#   Rscript <panel_render_script>.R
#
WORKDIR    <- Sys.getenv("FIG4_WD",   ".")
DATA_DIR   <- Sys.getenv("FIG4_DATA", file.path(WORKDIR, "data/261013"))
META_RDATA <- Sys.getenv("FIG4_RDATA", file.path(WORKDIR, "data/meta_with_acc_therapy.RData"))
LONGI_FILE <- Sys.getenv("FIG4_LONGI", file.path(WORKDIR, "../timeseries/ts_ICI_sample_features.csv"))
META_CSV   <- Sys.getenv("FIG4_META_CSV",
              file.path(WORKDIR, "../../metadata_enriched_withHGMT.csv"))
## Panel E scope (important; see the README).
##   all_baseline    = all 667 baseline samples (default, highest power).
##   longi_baseline  = all baseline samples from longitudinal cohorts (73).
##   paired_baseline = baseline samples from paired patients (23, small sample size).
##   paired_all      = all time points from paired patients (83 = 23 baseline + 63 post-treatment).
E_SCOPE  <- Sys.getenv("FIG4_E_SCOPE", "all_baseline")
## Panel C: case-control vs ICI direction consistency.
C_SHARED <- Sys.getenv("FIG4_C_SHARED",
             file.path(WORKDIR, "timeseries3/data/ts3_CC_vs_ICI_genus_shared.csv"))
C_P_CUT  <- as.numeric(Sys.getenv("FIG4_C_PCUT", "0.05"))   # Select pairs by unadjusted CC_P.
## Panel B input (same as the original 04therapy_PCA_hellinger.R).
PHY_RDS    <- Sys.getenv("FIG4_PHY_RDS", file.path(WORKDIR, "data/all_acc_Phylum.rds"))
## Per-sample pair frequencies (for switching panel E scope).
PERSAMPLE_G <- Sys.getenv("FIG4_PERSAMPLE",
              file.path(WORKDIR, "longi_ici_20260917/out_longi/persample_genus_inProt.csv"))
## Longitudinal per-sample pair detail (panel F dumbbell and panel G trajectory).
PAIR_DETAIL <- Sys.getenv("FIG4_PAIRDETAIL",
              file.path(WORKDIR, "longi_ici_20260917/genus_pair_detail.csv"))
TOP_N_PAIRS <- 20L
OUT_DIR    <- Sys.getenv("FIG4_OUT",  file.path(WORKDIR, "plot/out"))

## ---- Nature layout ----
MM_IN    <- 1/25.4
W_1COL   <-  89 * MM_IN      # Nature single column.
W_2COL   <- 183 * MM_IN      # Nature double column.
BASE_SIZE   <- as.numeric(Sys.getenv("FIG4_BASE_SIZE", "7"))
BASE_FAMILY <- "Arial"

## ---- Colours match Fig 5d (NR blue, R orange, Okabe-Ito) ----
## Fig 5d colours: fill #0072B2 / #E69F00, border #00507F / #B36B00.
COL_NR   <- "#0072B2"; COL_R  <- "#E69F00"; COL_GREY <- "#9A9A9A"
COL_NR_DK <- "#00507F"; COL_R_DK <- "#B36B00"
## Use NR before R in legends and axes.
PAL_RESP <- c(NR = COL_NR, R = COL_R)
PAL_RESP_DK <- c(NR = COL_NR_DK, R = COL_R_DK)   # Points and lines over light boxplots.
FILL_ALPHA  <- 0.55                              # Uniform fill alpha (same as Fig 5d).
## Panels A (legacy style) and C share the same group colours.
PAL_A_LEGACY <- c(NR = COL_NR, R = COL_R)
PAL_DIS  <- c(GC = "#4C72B0", GYN = "#DD8452", Melanoma = "#55A868",
              NEN = "#C44E52", NSCLC = "#8172B3", UGB = "#937860", HCC = "#DAA520")

## ---- Key switches ----
STYLE_FOREST <- Sys.getenv("STYLE_FOREST", "image4")   # image4 | single
STYLE_A      <- Sys.getenv("STYLE_A", "legacy")      # legacy | legacy_zh | unified
## If set, use an external forest plot as panel D;
## the internally drawn version is saved as Fig4_D_forest_native.*.
D_EXTERNAL   <- Sys.getenv("FIG4_D_PNG", "")
## White separator width between panel A bars (pt). 0 means no separator (current setting).
## Set to 0.2 to restore the very thin white separators used in the original figure.
A_SEG_LW     <- as.numeric(Sys.getenv("A_SEG_LW", "0"))
SHOW_P_POOL  <- Sys.getenv("SHOW_P_POOL", "perm")      # perm | raw | none
N_PERM       <- as.integer(Sys.getenv("N_PERM", "9999"))
N_PERM_ADONIS<- as.integer(Sys.getenv("N_PERM_ADONIS", "9999"))
MAT_D        <- Sys.getenv("FIG4_MAT_D", "1_Phylum_freq_raw.csv")   # Phylum-level matrix for panel D.
MAT_E        <- Sys.getenv("FIG4_MAT_E", "3_PP_Genus_freq_raw.csv") # P-P genus-level matrix for panels E/H.
MIN_UNIT_N   <- 10L
TRAJ_PRJ     <- "PRJNA505228"
EXPORT_TIFF  <- Sys.getenv("EXPORT_TIFF", "0") == "1"

# =============================================================================
# Section 1 - Basics.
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
tsize <- function(pt) pt / PT_MM       # geom_text/annotate size is in mm.

msg("Working directory: ", normalizePath(WORKDIR))

# ---- 1.1 Read pair matrix ----
read_pair_matrix <- function(fname, dirn = DATA_DIR, sep = "&") {
  f <- if (file.exists(fname)) fname else file.path(dirn, fname)
  if (!file.exists(f)) die("File not found: ", f)
  m <- read.csv(f, row.names = 1, check.names = FALSE)
  m[] <- lapply(m, as.numeric)
  keep <- grepl(sep, colnames(m), fixed = TRUE)
  if (!sum(keep)) die(fname, " has no pair columns separated by '&'; first 5 column names: ",
                      paste(head(colnames(m), 5), collapse = " | "))
  m <- as.matrix(m[, keep, drop = FALSE]); m[is.na(m)] <- 0
  msg(sprintf("%-34s %4d samples x %5d pairs", basename(f), nrow(m), ncol(m)))
  m
}

pretty_pair <- function(x, sep = "&") {
  vapply(strsplit(x, sep, fixed = TRUE),
         function(z) if (length(z) == 2) paste(z[1], "\u2192", z[2]) else paste(z, collapse = "\u2192"),
         character(1))
}

# ---- 1.2 Metadata: read valid_samples from RData ----
read_meta <- function() {
  if (!file.exists(META_RDATA)) die("Metadata not found: ", META_RDATA)
  e <- new.env(); load(META_RDATA, envir = e)
  v <- e$valid_samples
  if (is.null(v)) die(META_RDATA, " does not contain valid_samples")
  md <- as_tibble(v)
  if (!"Sampling_time_point" %in% colnames(md)) md$Sampling_time_point <- NA_character_
  r <- toupper(trimws(as.character(md$Response)))
  md$.R <- case_when(r %in% c("R","RESPONDER","YES","1") ~ "R",
                     r %in% c("NR","NONRESPONDER","NO","0") ~ "NR", TRUE ~ NA_character_)
  md$.id  <- as.character(md$TargetID)
  md$.prj <- as.character(md$ProjectID)
  md$.dis <- as.character(md$Disease)
  msg(sprintf("Metadata %d samples | R=%d NR=%d | cohorts %d | cancer types %d",
              nrow(md), sum(md$.R == "R", na.rm = TRUE), sum(md$.R == "NR", na.rm = TRUE),
              n_distinct(md$.prj), n_distinct(md$.dis)))
  md
}

# ---- 1.3 Longitudinal feature table (panels F/G) ----
read_longi <- function() {
  if (!file.exists(LONGI_FILE)) { message("!! Longitudinal table not found: ", LONGI_FILE); return(NULL) }
  lg <- read.csv(LONGI_FILE, stringsAsFactors = FALSE) %>% as_tibble()
  need <- c("ProjectID", "RunID", "Response", "phase", "PP_burden", "Sampling_time_point")
  miss <- setdiff(need, colnames(lg))
  if (length(miss)) { message("!! Longitudinal table missing columns: ", paste(miss, collapse = ", ")); return(NULL) }
  dmap <- c(Before_ICI = 0, ICI_1W = 7, ICI_1M = 30, ICI_3M = 90,
            ICI_6M = 180, ICI_1Y = 365, ICI_10Y = 730)
  lg <- lg %>% mutate(
    .prj = ProjectID, .id = RunID,
    .R   = recode(toupper(trimws(Response)), "R" = "R", "NR" = "NR", .default = NA_character_),
    .day = unname(dmap[as.character(Sampling_time_point)]),
    .is_base = phase == "pre")

  ## Link enriched metadata to obtain Patient_ID and actual days (required for paired analysis).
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
    msg(sprintf("Linked patient IDs: %d/%d have Patient_ID, %d have actual days",
                sum(!is.na(lut$.pat[match(lg$.id, lut$.id)])),
                nrow(lg), sum(is.finite(lg$.day))))
  } else {
    message("!! Enriched metadata not found (no Patient_ID / actual days): ", META_CSV)
    lg$.pat <- paste(lg$.prj, lg$.id, sep = "|")
  }
  msg(sprintf("Longitudinal table %d samples | pre=%d post=%d | cohorts %d",
              nrow(lg), sum(lg$.is_base), sum(!lg$.is_base), n_distinct(lg$.prj)))
  lg
}

# ---- 1.4 Pair detail (panels F / G) ----
## Five-number summary matching geom_boxplot (boxplot.stats uses fivenum, which differs from ggplot quantiles for small n;
## this can misalign caps and produce zero-length whiskers). Use type = 7 quantiles and the most extreme observations within 1.5 IQR.
box5 <- function(x) {
  q <- stats::quantile(x, c(0.25, 0.75), names = FALSE, type = 7)
  iqr <- diff(q)
  lo_lim <- q[1] - 1.5 * iqr
  hi_lim <- q[2] + 1.5 * iqr
  tibble::tibble(lo = min(x[x >= lo_lim]), q1 = q[1], med = stats::median(x),
                 q3 = q[2], hi = max(x[x <= hi_lim]))
}

read_pair_detail <- function() {
  if (!file.exists(PAIR_DETAIL)) { message("!! Pair detail not found: ", PAIR_DETAIL); return(NULL) }
  d <- read.csv(PAIR_DETAIL, stringsAsFactors = FALSE) %>% as_tibble()
  need <- c("RunID","tax_pair","proportion","ProjectID","Patient_ID",
            "timepoint_label","nominal_days","Response")
  miss <- setdiff(need, colnames(d))
  if (length(miss)) { message("!! Pair detail missing columns: ", paste(miss, collapse = ", ")); return(NULL) }
  d <- d %>% mutate(
    .id = as.character(RunID), .prj = as.character(ProjectID),
    .pat = as.character(Patient_ID), .pair = as.character(tax_pair),
    .day = suppressWarnings(as.numeric(nominal_days)),
    .R   = recode(toupper(trimws(Response)), "R" = "R", "NR" = "NR", .default = NA_character_))
  msg(sprintf("Pair detail %d rows | %d samples | %d pairs | cohorts %d",
              nrow(d), n_distinct(d$.id), n_distinct(d$.pair), n_distinct(d$.prj)))
  d
}

# =============================================================================
# Section 2 - Theme.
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

## Inset theme: white background, thin grey border, no axis text.
THEME_MINI <- THEME + theme(
    panel.background = element_rect(fill = "white", colour = "grey75", linewidth = 0.3),
    plot.background  = element_rect(fill = "white", colour = NA),
    axis.text = element_blank(), axis.title = element_blank(),
    axis.ticks = element_blank(), panel.grid = element_blank())

## geom_text / geom_label / annotate do not inherit the theme base_family;
## without an explicit setting they fall back to the device default (Helvetica under cairo),
## which mixed with Arial causes uneven spacing. Set the family explicitly.
update_geom_defaults("text",  list(family = BASE_FAMILY))
update_geom_defaults("label", list(family = BASE_FAMILY))

legend_in <- function(pos, just = c(0, 0)) {
  if (utils::packageVersion("ggplot2") >= "3.5.0")
    theme(legend.position = "inside", legend.position.inside = pos,
          legend.justification.inside = just)
  else theme(legend.position = pos, legend.justification = just)
}

## Generate PDF from SVG via rsvg-convert: cairo_pdf quantises glyph advances,
## producing different step sizes (for example 0.556/0.571/0.615/0.625) and uneven spacing.
## Layout with svglite using true font metrics, then convert to PDF; advances match Arial 0.556 em.
save_panel <- function(p, name, w, h) {
  pdf_path <- file.path(OUT_DIR, paste0(name, ".pdf"))
  svg_path <- file.path(OUT_DIR, paste0(name, ".svg"))
  ok <- tryCatch({ ggsave(svg_path, p, width = w, height = h,
                          units = "in", device = svglite::svglite); TRUE },
                 error = function(e) { message("  SVG skipped: ", e$message); FALSE })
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
  msg(sprintf("  -> %-24s %.0f x %.0f mm%s", name, w/MM_IN, h/MM_IN, ifelse(ok, "", " (SVG failed)")))
}

# =============================================================================
# Section 3 - Statistics.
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

## PERMANOVA (prefer vegan::adonis2).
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

## Patient-level permutation test.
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

