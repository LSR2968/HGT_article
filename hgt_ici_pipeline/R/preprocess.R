# =============================================================================
# R/preprocess.R -- long table -> sample x pair matrix -> proportions
# =============================================================================

pair_id <- function(from, to) paste(from, to, sep = "_to_")

#' Long table (sample_id, from, to, n_pairs) -> samples x pairs count matrix
counts_matrix <- function(long, samples) {
  if (!nrow(long)) stop("hgt calls table is empty")
  long <- as.data.frame(long)
  long$pair <- pair_id(long$from, long$to)
  long <- long[long$sample_id %in% samples, , drop = FALSE]

  agg <- stats::aggregate(n_pairs ~ sample_id + pair, data = long, FUN = sum)

  pairs <- sort(unique(agg$pair))
  m <- matrix(0, nrow = length(samples), ncol = length(pairs),
              dimnames = list(samples, pairs))
  ii <- match(agg$sample_id, samples)
  jj <- match(agg$pair, pairs)
  m[cbind(ii, jj)] <- agg$n_pairs

  missing <- setdiff(samples, unique(agg$sample_id))
  if (length(missing)) {
    log_warn(sprintf("%d samples have no HGT calls and are kept as all-zero rows", length(missing)))
  }
  m
}

#' Row-wise proportions; all-zero rows stay zero
proportion_matrix <- function(counts) {
  rs <- rowSums(counts)
  prop <- counts / rs
  prop[rs == 0, ] <- 0
  prop
}

#' Optional abundance adjustment: prop / sqrt(abun_A * abun_B), re-normalised per sample
#' mpa: matrix samples x genera (rownames = sample_id, colnames = genus)
adjust_abundance <- function(prop, mpa, min_abun = 1e-6, log = TRUE) {
  samples <- intersect(rownames(prop), rownames(mpa))
  if (!length(samples)) stop("no overlapping samples between HGT matrix and abundance matrix")
  if (length(samples) < nrow(prop)) {
    log_warn(sprintf("abundance adjustment: %d of %d samples have no abundance data and are dropped",
                     nrow(prop) - length(samples), nrow(prop)))
  }
  prop <- prop[samples, , drop = FALSE]
  mpa  <- mpa[samples, , drop = FALSE]

  sp <- strsplit(colnames(prop), "_to_", fixed = TRUE)
  ga <- vapply(sp, `[`, character(1), 1)
  gb <- vapply(sp, `[`, character(1), 2)

  miss_a <- setdiff(unique(ga), colnames(mpa))
  miss_b <- setdiff(unique(gb), colnames(mpa))
  miss <- union(miss_a, miss_b)
  if (length(miss)) {
    log_warn(sprintf("abundance adjustment: %d genera missing from abundance matrix (denominator floored at min_abun)",
                     length(miss)))
  }
  ab <- function(g) {
    v <- mpa[, g, drop = FALSE]
    v[is.na(v)] <- min_abun
    pmax(v, min_abun)
  }

  adj <- matrix(0, nrow = nrow(prop), ncol = ncol(prop), dimnames = dimnames(prop))
  for (j in seq_along(ga)) {
    adj[, j] <- prop[, j] / sqrt(ab(ga[j]) * ab(gb[j]))
  }
  rs <- rowSums(adj)
  adj <- adj / rs
  adj[rs == 0, ] <- 0
  adj
}
