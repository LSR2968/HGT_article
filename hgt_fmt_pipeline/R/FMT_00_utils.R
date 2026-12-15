# ---------------------------------------------------------------------------
# FMT_00_utils.R -- logging and small helpers shared by the orchestrator
# ---------------------------------------------------------------------------
.log_env <- new.env(parent = emptyenv()); .log_env$con <- NULL

log_open <- function(path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  .log_env$con <- file(path, open = "a"); log_msg("INFO", "log started: ", path)
}
log_msg <- function(level, ...) {
  line <- sprintf("[%s] [%-5s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), level, paste0(...))
  cat(line, "\n", sep = "")
  if (!is.null(.log_env$con)) { writeLines(line, .log_env$con); flush(.log_env$con) }
}
log_close <- function() { if (!is.null(.log_env$con)) { close(.log_env$con); .log_env$con <- NULL } }
die <- function(...) { log_msg("ERROR", paste0(...)); stop(paste0(...), call. = FALSE) }
warn <- function(...) log_msg("WARN", ...)

resolve_path <- function(p, root) if (grepl("^(/|[A-Za-z]:)", p)) p else file.path(root, p)
