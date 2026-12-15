# =============================================================================
# R/utils.R -- logging, configuration access, assertions, small helpers
# =============================================================================

`%||%` <- function(a, b) if (is.null(a)) b else a

.log_state <- new.env(parent = emptyenv())

#' Start a fresh log file (also prints to console)
init_log <- function(path = NULL) {
  if (!is.null(path) && nzchar(path)) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    .log_state$path <- path
    cat("", file = path)
  } else {
    .log_state$path <- NULL
  }
  invisible(path)
}

log_msg <- function(level, ...) {
  txt  <- paste0(...)
  line <- sprintf("[%s] %-5s %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), level, txt)
  cat(line, "\n", sep = "")
  p <- .log_state$path
  if (!is.null(p) && nzchar(p)) cat(line, "\n", sep = "", file = p, append = TRUE)
  invisible(line)
}
log_info  <- function(...) log_msg("INFO",  ...)
log_warn  <- function(...) log_msg("WARN",  ...)
log_error <- function(...) log_msg("ERROR", ...)

die <- function(...) {
  msg <- paste0(...)
  log_msg("ERROR", msg)
  stop(msg, call. = FALSE)
}

#' Read a nested config entry: cfg_get(cfg, "inputs", "metadata", default = NA)
cfg_get <- function(cfg, ..., default = NULL) {
  keys <- c(...)
  cur  <- cfg
  for (k in keys) {
    if (is.null(cur) || !is.list(cur) || !(k %in% names(cur))) return(default)
    cur <- cur[[k]]
  }
  if (is.null(cur)) default else cur
}

.expand_env <- function(x) {
  if (is.list(x)) return(lapply(x, .expand_env))
  if (!is.character(x)) return(x)
  vapply(x, function(s) {
    m <- regmatches(s, gregexpr("\\$\\{[A-Za-z0-9_]+\\}", s))[[1]]
    for (k in m) {
      var <- gsub("[{}]", "", sub("^\\$", "", k))
      s <- gsub(k, Sys.getenv(var, ""), s, fixed = TRUE)
    }
    s
  }, character(1), USE.NAMES = FALSE)
}

load_config <- function(path) {
  if (!file.exists(path)) die("config file not found: ", path)
  cfg <- .expand_env(yaml::read_yaml(path))
  if (is.null(cfg$project)) die("config has no 'project' block: ", path)
  cfg
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

assert_file <- function(path, what) {
  if (is.null(path) || length(path) == 0 || is.na(path) || !nzchar(path))
    die(what, ": no path given (check the config)")
  if (!file.exists(path)) die(what, " not found: ", path)
  invisible(path)
}

assert_cols <- function(df, cols, what) {
  cols <- cols[!is.na(cols) & nzchar(cols)]
  miss <- setdiff(cols, names(df))
  if (length(miss)) die(what, " is missing column(s): ", paste(miss, collapse = ", "))
  invisible(TRUE)
}

#' Read csv / tsv / rds without guessing about columns
read_table_any <- function(path, ...) {
  ext <- tolower(tools::file_ext(sub("\\.gz$", "", path)))
  if (ext == "rds") return(readRDS(path))
  if (ext == "csv") return(readr::read_csv(path, show_col_types = FALSE, progress = FALSE, ...))
  if (ext %in% c("tsv", "txt")) return(readr::read_tsv(path, show_col_types = FALSE, progress = FALSE, ...))
  die("unsupported table format (expected csv/tsv/rds): ", path)
}

write_csv_safe <- function(df, path) {
  ensure_dir(dirname(path))
  readr::write_csv(df, path)
  invisible(path)
}

#' Pretty p value
fmt_p <- function(p, digits = 2) {
  ifelse(is.na(p), "NA", formatC(p, format = "e", digits = digits))
}

#' Repo root from the calling script path
repo_root <- function(script_file) {
  normalizePath(file.path(dirname(normalizePath(script_file)), ".."))
}
