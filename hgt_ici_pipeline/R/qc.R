# =============================================================================
# R/qc.R -- sample and pair level quality control
# =============================================================================

#' Per-sample QC table
sample_qc <- function(counts, meta, cfg) {
  min_total <- cfg_get(cfg, "analysis", "min_total_counts", default = 10)
  rs <- rowSums(counts)
  data.frame(
    sample_id   = rownames(counts),
    project_id  = meta$project_id[match(rownames(counts), meta$sample_id)],
    disease     = meta$disease[match(rownames(counts), meta$sample_id)],
    group       = meta$group[match(rownames(counts), meta$sample_id)],
    total_pairs = as.numeric(rs),
    n_pairs_pos = as.integer(rowSums(counts > 0)),
    pass_depth  = rs >= min_total,
    stringsAsFactors = FALSE
  )
}

#' Sample flow counts used for the QC diagram
qc_flow <- function(meta, counts, cfg) {
  min_total <- cfg_get(cfg, "analysis", "min_total_counts", default = 10)
  rs <- rowSums(counts)
  data.frame(
    step = c("samples with metadata",
             "samples with >= 1 HGT pair",
             "samples passing depth filter",
             "samples used in meta-analysis"),
    n = c(nrow(meta),
          sum(rs > 0),
          sum(rs >= min_total),
          sum(rs >= min_total & rownames(counts) %in% meta$sample_id)),
    stringsAsFactors = FALSE
  )
}

#' Pair detection QC and filtering
filter_pairs <- function(counts, cfg) {
  prop <- proportion_matrix(counts)
  min_det <- cfg_get(cfg, "analysis", "min_detection_rate", default = 0.01)
  det_rate <- colMeans(counts > 0)
  keep <- det_rate >= min_det & colSums(counts) > 0
  list(prop = prop[, keep, drop = FALSE],
       pair_qc = data.frame(pair = colnames(counts), detection_rate = as.numeric(det_rate),
                            total_counts = as.numeric(colSums(counts)),
                            keep = keep, stringsAsFactors = FALSE),
       kept = colnames(counts)[keep])
}
