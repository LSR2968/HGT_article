# =============================================================================
# R/meta.R -- cohort-level Hedges' g and random-effects meta-analysis
#
#   statistical recipe (kept identical to the published analysis):
#     - Hedges' g per cohort unit (project_id x disease)
#     - random effects, tau^2 by REML with DerSimonian-Laird fallback
#     - Hartung-Knapp confidence intervals
#     - BH-FDR across all tested pairs
#     - leave-one-out heterogeneity for pairs with P < loo_max_p
# =============================================================================

#' Per unit x group statistics (n, mean, sd) for every pair
unit_group_stats <- function(P, meta, cfg) {
  stopifnot(nrow(P) == nrow(meta))
  units <- sort(unique(meta$unit))
  U  <- length(units)
  np <- ncol(P)

  nR  <- integer(U); nNR <- integer(U)
  mR  <- matrix(NA_real_, U, np); sR  <- matrix(NA_real_, U, np)
  mNR <- matrix(NA_real_, U, np); sNR <- matrix(NA_real_, U, np)

  for (i in seq_along(units)) {
    u  <- units[i]
    ir <- which(meta$unit == u & meta$group == "R")
    inr <- which(meta$unit == u & meta$group == "NR")
    nR[i]  <- length(ir);  nNR[i] <- length(inr)
    if (length(ir)) {
      X <- P[ir, , drop = FALSE]
      mR[i, ] <- colMeans(X)
      sR[i, ] <- if (length(ir) > 1) apply(X, 2, stats::sd) else NA_real_
    }
    if (length(inr)) {
      X <- P[inr, , drop = FALSE]
      mNR[i, ] <- colMeans(X)
      sNR[i, ] <- if (length(inr) > 1) apply(X, 2, stats::sd) else NA_real_
    }
  }
  list(units = units, nR = nR, nNR = nNR, mR = mR, sR = sR, mNR = mNR, sNR = sNR,
       pair = colnames(P))
}

.meta_valid <- function(st, cfg) {
  min_n <- cfg_get(cfg, "analysis", "min_group_n", default = 2)
  (st$nR >= min_n) & (st$nNR >= min_n) &
    !is.na(st$sR) & !is.na(st$sNR) & ((st$sR > 0) | (st$sNR > 0))
}

.metacont <- function(df, tau, ci = "HK") {
  suppressWarnings(meta::metacont(n.e = df$n.e, mean.e = df$m.e, sd.e = df$s.e,
                 n.c = df$n.c, mean.c = df$m.c, sd.c = df$s.c,
                 data = df, sm = "SMD", method.smd = "Hedges",
                 common = FALSE, random = TRUE,
                 method.tau = tau, method.random.ci = ci,
                 studlab = df$unit))
}

.exp_group <- function(cfg) toupper(cfg_get(cfg, "analysis", "experimental_group", default = "R"))

#' Other group label, e.g. "R" <-> "NR"
.other_group <- function(g) if (toupper(g) == "R") "NR" else "R"

.fit_one <- function(st, j, cfg, tau1, tau2, ci) {
  valid <- .meta_valid(st, cfg)
  k <- which(valid[, j])
  g <- .exp_group(cfg)
  df <- if (g == "NR") {
    data.frame(n.e = st$nNR[k], m.e = st$mNR[k, j], s.e = st$sNR[k, j],
               n.c = st$nR[k], m.c = st$mR[k, j], s.c = st$sR[k, j],
               unit = st$units[k], stringsAsFactors = FALSE)
  } else {
    data.frame(n.e = st$nR[k], m.e = st$mR[k, j], s.e = st$sR[k, j],
               n.c = st$nNR[k], m.c = st$mNR[k, j], s.c = st$sNR[k, j],
               unit = st$units[k], stringsAsFactors = FALSE)
  }
  fit <- tryCatch(.metacont(df, tau1, ci), error = function(e) NULL)
  used_tau <- tau1
  if (is.null(fit)) {
    fit <- tryCatch(.metacont(df, tau2, ci), error = function(e) NULL)
    used_tau <- tau2
  }
  list(fit = fit, tau = used_tau, df = df, k = length(k))
}

#' One pair: study-level table + pooled estimate (for forest plots)
pair_fit <- function(P, meta, pair, cfg) {
  st <- unit_group_stats(P, meta, cfg)
  j  <- match(pair, st$pair)
  if (is.na(j)) stop("pair not in matrix: ", pair)
  .fit_one(st, j, cfg, cfg_get(cfg, "analysis", "tau", default = "REML"),
           cfg_get(cfg, "analysis", "tau_fallback", default = "DL"),
           cfg_get(cfg, "analysis", "ci", default = "HK"))
}

#' Run the meta-analysis for every pair of a proportion matrix
run_meta_analysis <- function(P, meta, cfg, log = TRUE) {
  if (!identical(rownames(P), meta$sample_id)) {
    idx <- match(rownames(P), meta$sample_id)
    if (anyNA(idx)) stop("matrix rows and metadata are not aligned")
    meta <- meta[idx, , drop = FALSE]
  }
  excl <- cfg_get(cfg, "analysis", "exclude_projects", default = character())
  if (length(excl)) {
    keep <- !meta$project_id %in% excl
    if (log) log_info(sprintf("excluding %d samples from project(s): %s",
                              sum(!keep), paste(excl, collapse = ", ")))
    P <- P[keep, , drop = FALSE]; meta <- meta[keep, , drop = FALSE]
  }

  st <- unit_group_stats(P, meta, cfg)
  valid <- .meta_valid(st, cfg)
  min_k <- cfg_get(cfg, "analysis", "min_k", default = 2)
  cand  <- which(colSums(valid) >= min_k)
  if (log) log_info(sprintf("meta-analysis: %d of %d pairs have >= %d evaluable units",
                            length(cand), ncol(P), min_k))

  tau1 <- cfg_get(cfg, "analysis", "tau", default = "REML")
  tau2 <- cfg_get(cfg, "analysis", "tau_fallback", default = "DL")
  ci   <- cfg_get(cfg, "analysis", "ci", default = "HK")

  out <- vector("list", length(cand))
  for (ii in seq_along(cand)) {
    j <- cand[ii]
    if (log && ii %% 500 == 0) log_info(sprintf("  %d / %d pairs", ii, length(cand)))
    o <- .fit_one(st, j, cfg, tau1, tau2, ci)
    f <- o$fit
    if (is.null(f)) next
    if (as.integer(f$k) < min_k) next   # zero-variance studies may reduce k below min_k
    smd <- suppressWarnings(as.numeric(f$TE.random))
    if (!is.finite(smd)) next
    out[[ii]] <- data.frame(
      pair = st$pair[j],
      k = as.integer(f$k),
      SMD = smd,
      CI_lower = as.numeric(f$lower.random),
      CI_upper = as.numeric(f$upper.random),
      P_val = as.numeric(f$pval.random),
      I2 = as.numeric(f$I2),
      P_het = as.numeric(f$pval.Q),
      Method = o$tau,
      stringsAsFactors = FALSE)
  }
  res <- dplyr::bind_rows(out)
  if (!nrow(res)) stop("no pair could be meta-analysed (check min_group_n / min_k)")

  res$FDR <- stats::p.adjust(res$P_val, method = cfg_get(cfg, "analysis", "fdr_method", default = "BH"))
  eg <- .exp_group(cfg)
  res$higher_in <- ifelse(res$SMD > 0, eg, .other_group(eg))
  res$Het_Cohort <- NA_character_
  res$I2_without <- NA_real_
  res <- res[order(res$P_val), ]

  ## leave-one-out heterogeneity (only low-P pairs)
  if (isTRUE(cfg_get(cfg, "analysis", "loo", default = TRUE))) {
    p_cut <- cfg_get(cfg, "analysis", "loo_max_p", default = 0.05)
    idx <- which(res$P_val < p_cut & res$k >= 3)
    if (length(idx)) {
      if (log) log_info(sprintf("leave-one-out: %d pairs with P < %g", length(idx), p_cut))
      for (ii in idx) {
        j <- match(res$pair[ii], st$pair)
        k <- which(valid[, j])
        best <- c(NA_character_, NA_real_)
        for (d in seq_along(k)) {
          kk <- k[-d]
          df <- data.frame(n.e = st$nR[kk], m.e = st$mR[kk, j], s.e = st$sR[kk, j],
                           n.c = st$nNR[kk], m.c = st$mNR[kk, j], s.c = st$sNR[kk, j],
                           unit = st$units[kk], stringsAsFactors = FALSE)
          f <- tryCatch(.metacont(df, tau1, ci), error = function(e) NULL)
          if (is.null(f)) next
          i2 <- suppressWarnings(as.numeric(f$I2))
          if (is.na(i2)) next
          if (is.na(best[2]) || i2 < best[2]) best <- c(paste0("Omitting ", st$units[k[d]]), i2)
        }
        res$Het_Cohort[ii] <- best[1]
        res$I2_without[ii] <- as.numeric(best[2])
      }
    }
  }
  rownames(res) <- NULL
  res
}
