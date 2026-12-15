# =============================================================================
# R/io.R -- reading and validating metadata, HGT calls and taxonomy
# =============================================================================

.extract_rank <- function(x, prefix) {
  x <- as.character(x)
  vapply(strsplit(x, ";", fixed = TRUE), function(tok) {
    hit <- tok[startsWith(tok, prefix)]
    if (!length(hit)) return(NA_character_)
    sub(paste0("^", prefix), "", hit[1])
  }, character(1))
}

.clean_taxon <- function(x) {
  x <- trimws(x)
  x[x == "" | tolower(x) %in% c("unclassified", "unknown", "na")] <- NA_character_
  x
}

#' UHGG genome taxonomy: genome -> phylum, genus
read_genome_taxonomy <- function(cfg) {
  path <- cfg_get(cfg, "inputs", "genome_taxonomy")
  assert_file(path, "genome_taxonomy")
  ct <- cfg_get(cfg, "columns", "taxonomy")
  d <- readr::read_tsv(path,
                       col_select = c(genome = ct$genome, lineage = ct$lineage),
                       show_col_types = FALSE, progress = FALSE)
  data.frame(
    genome = as.character(d$genome),
    phylum = .clean_taxon(.extract_rank(d$lineage, "p__")),
    genus  = .clean_taxon(.extract_rank(d$lineage, "g__")),
    stringsAsFactors = FALSE
  )
}

#' Metadata -> canonical columns sample_id / project_id / disease / response_raw / group / unit
read_metadata <- function(cfg, log = TRUE) {
  path <- cfg_get(cfg, "inputs", "metadata")
  assert_file(path, "metadata")
  if (grepl("\\.(rdata|rda)$", tolower(path))) {
    e <- new.env(); objs <- load(path, envir = e)
    obj <- cfg_get(cfg, "inputs", "metadata_object", default = objs[1])
    if (!obj %in% objs) die("object '", obj, "' not found in ", path, " (available: ", paste(objs, collapse = ", "), ")")
    d <- as.data.frame(e[[obj]])
  } else {
    d <- read_table_any(path)
  }
  cm <- cfg_get(cfg, "columns", "metadata")
  assert_cols(d, c(cm$sample_id, cm$project, cm$disease, cm$response), "metadata")

  out <- data.frame(
    sample_id   = as.character(d[[cm$sample_id]]),
    project_id  = as.character(d[[cm$project]]),
    disease     = as.character(d[[cm$disease]]),
    response_raw = as.character(d[[cm$response]]),
    stringsAsFactors = FALSE
  )

  pos <- toupper(trimws(as.character(cfg_get(cfg, "analysis", "response_positive",
                                             default = c("R", "CR", "PR", "RESPONDER", "YES", "1")))))
  neg <- toupper(trimws(as.character(cfg_get(cfg, "analysis", "response_negative",
                                             default = c("NR", "SD", "PD", "NON-RESPONDER", "NO", "0")))))
  rr <- toupper(trimws(out$response_raw))
  out$group <- ifelse(rr %in% pos, "R", ifelse(rr %in% neg, "NR", NA_character_))

  ## duplicates
  dup <- duplicated(out$sample_id)
  if (any(dup)) {
    log_warn(sprintf("metadata: %d duplicated sample_id rows removed (kept first)", sum(dup)))
    out <- out[!dup, , drop = FALSE]
  }
  ## unknown response codes
  bad <- is.na(out$group)
  if (any(bad)) {
    log_warn(sprintf("metadata: %d samples with unrecognised response code dropped: %s",
                     sum(bad), paste(unique(out$response_raw[bad]), collapse = ", ")))
    out <- out[!bad, , drop = FALSE]
  }
  out$unit <- paste(out$project_id, out$disease, sep = "|")
  rownames(out) <- NULL
  if (log) log_info(sprintf("metadata: %d samples, %d cohorts, %d units, %d R / %d NR",
                            nrow(out), length(unique(out$project_id)), length(unique(out$unit)),
                            sum(out$group == "R"), sum(out$group == "NR")))
  out
}

#' Read one LocalHGT acc table (delimiter auto-detected)
.read_acc_file <- function(f) {
  dt <- tryCatch(data.table::fread(f, showProgress = FALSE, integer64 = "double"),
                 error = function(e) NULL)
  if (is.null(dt) || nrow(dt) == 0) return(NULL)
  dt
}

#' Per-sample acc.csv directory -> genus-level and phylum-level long tables
.calls_from_acc_dir <- function(dir, cfg, tax, log = TRUE) {
  ca <- cfg_get(cfg, "columns", "acc")
  files <- list.files(dir, pattern = "\\.csv(\\.gz)?$", full.names = TRUE)
  if (!length(files)) die("no *.csv files found in hgt_calls directory: ", dir)

  gen_list <- vector("list", length(files))
  phy_list <- vector("list", length(files))
  n_skip <- 0L

  for (i in seq_along(files)) {
    f <- files[i]
    sid <- sub("\\.acc\\.csv(\\.gz)?$|\\.csv(\\.gz)?$", "", basename(f))
    d <- .read_acc_file(f)
    if (is.null(d) || nrow(d) == 0) { n_skip <- n_skip + 1L; next }
    assert_cols(d, c(ca$from, ca$to), paste0("acc file ", basename(f)))

    from_g <- sub("_[0-9]+$", "", as.character(d[[ca$from]]))
    to_g   <- sub("_[0-9]+$", "", as.character(d[[ca$to]]))
    from_p <- tax$phylum[match(from_g, tax$genome)]
    to_p   <- tax$phylum[match(to_g, tax$genome)]
    from_g <- tax$genus[match(from_g, tax$genome)]
    to_g   <- tax$genus[match(to_g, tax$genome)]

    reads <- if (!is.null(ca$reads) && ca$reads %in% names(d)) as.numeric(d[[ca$reads]]) else rep(NA_real_, nrow(d))

    gg <- data.table::data.table(sample_id = sid, from = from_g, to = to_g, reads = reads)[
      !is.na(from) & !is.na(to), .(n_pairs = .N, n_reads = sum(reads, na.rm = TRUE)),
      by = .(sample_id, from, to)]
    pp <- data.table::data.table(sample_id = sid, from = from_p, to = to_p)[
      !is.na(from) & !is.na(to), .(n_pairs = .N), by = .(sample_id, from, to)]
    gen_list[[i]] <- gg
    phy_list[[i]] <- pp
  }
  if (n_skip) log_warn(sprintf("%d acc files were empty or unreadable and skipped", n_skip))

  as_df <- function(x) as.data.frame(data.table::rbindlist(x, fill = TRUE))
  list(genus = as_df(gen_list), phylum = as_df(phy_list))
}

#' Load HGT calls: either a directory of acc.csv or one long table
load_hgt_calls <- function(cfg, tax = NULL, log = TRUE) {
  src <- cfg_get(cfg, "inputs", "hgt_calls")
  if (is.null(src) || is.na(src)) die("inputs.hgt_calls is not set")

  if (dir.exists(src)) {
    if (is.null(tax)) tax <- read_genome_taxonomy(cfg)
    log_info("hgt_calls: reading per-sample acc tables from ", src)
    res <- .calls_from_acc_dir(src, cfg, tax, log)
    if (log) log_info(sprintf("hgt_calls: %d samples, %d genus pairs, %d phylum pairs",
                              length(unique(res$genus$sample_id)),
                              length(unique(paste(res$genus$from, res$genus$to))),
                              length(unique(paste(res$phylum$from, res$phylum$to)))))
    return(res)
  }

  assert_file(src, "hgt_calls")
  log_info("hgt_calls: reading long table ", src)
  d  <- read_table_any(src)
  cm <- cfg_get(cfg, "columns", "hgt_calls")
  assert_cols(d, c(cm$sample_id, cm$from, cm$to), "hgt_calls table")
  cnt <- if (!is.null(cm$count) && cm$count %in% names(d)) as.numeric(d[[cm$count]]) else rep(1, nrow(d))
  out <- data.frame(sample_id = as.character(d[[cm$sample_id]]),
                    from = as.character(d[[cm$from]]),
                    to = as.character(d[[cm$to]]),
                    n_pairs = cnt, stringsAsFactors = FALSE)
  out <- out[!is.na(out$from) & !is.na(out$to), , drop = FALSE]
  lvl <- cfg_get(cfg, "inputs", "hgt_table_level", default = "genus")
  log_warn(sprintf("hgt_calls: long-table input is treated as level '%s' (set inputs.hgt_table_level to change)", lvl))
  res <- list(); res[[lvl]] <- out
  res
}


#' Optional whitelist of pairs to test (csv/tsv with a `pair` or `tax_pair` column)
read_pair_whitelist <- function(path) {
  assert_file(path, "pairs_whitelist")
  d <- read_table_any(path)
  col <- intersect(c("pair", "tax_pair"), names(d))
  if (!length(col)) die("pairs_whitelist needs a column named 'pair' or 'tax_pair': ", path)
  unique(as.character(d[[col[1]]]))
}
