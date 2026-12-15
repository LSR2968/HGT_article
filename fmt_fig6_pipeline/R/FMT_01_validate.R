# ---------------------------------------------------------------------------
# FMT_01_validate.R -- schema checks for the four inputs feeding Fig. 6 (v92)
# ---------------------------------------------------------------------------

validate_inputs <- function(cfg, root) {
  log_msg("INFO", "---- validate inputs ----")
  ok <- TRUE
  chk <- function(cond, msg) {
    if (isTRUE(cond)) log_msg("INFO", "  PASS  ", msg) else { log_msg("ERROR", "  FAIL  ", msg); ok <<- FALSE }
  }

  p <- function(k) resolve_path(cfg$paths[[k]], root)
  need <- c("metadata", "donor_share", "module_matrix", "cohort_table")
  for (k in need) chk(file.exists(p(k)), paste("file exists:", cfg$paths[[k]]))
  if (!ok) return(invisible(FALSE))

  meta <- readxl::read_excel(p("metadata"))
  req_m <- c("RunID", "ProjectID", "Patient_ID", "Donor_or_Recipient", "donor_id",
             "TP_harmonized", "days_after_FMT", "PP_share", "Response_group")
  chk(all(req_m %in% names(meta)), "metadata has required columns")
  nd <- sum(duplicated(meta$RunID))
  if (nd > 0) warn(sprintf("%d duplicated RunIDs in metadata (allowed, e.g. dual-donor rows)", nd)) else log_msg("INFO", "  PASS  metadata RunID unique")
  chk(all(meta$Donor_or_Recipient %in% c("Donor", "Recipient")), "role values in {Donor, Recipient}")

  don <- read.csv(p("donor_share"), stringsAsFactors = FALSE)
  chk(all(c("RunID", "ProjectID", "Patient_ID", "PP_share") %in% names(don)), "donor_share columns")
  chk(all(don$PP_share >= 0 & don$PP_share <= 1, na.rm = TRUE), "donor PP_share within [0,1]")

  mat <- read.delim(p("module_matrix"), check.names = FALSE)
  id_col <- names(mat)[1]
  chk(all(c("Translation", "Colonization / adhesion") %in% names(mat)),
      "module_matrix has the two plotted modules (Translation, Colonization / adhesion)")
  chk(all(mat[[id_col]] %in% meta$RunID), "module_matrix sample IDs present in metadata")

  coh <- readxl::read_excel(p("cohort_table"), sheet = 1)
  chk(all(c("ProjectID", "Patient_ID", "Donor_or_Recipient", "days_after_FMT",
            "Sampling_time_point") %in% names(coh)), "cohort_table (panel A) columns")

  cohorts <- unique(meta$ProjectID[meta$Donor_or_Recipient == "Recipient"])
  chk(all(c("PRJNA672867", "PRJCA044560", "PRJNA1289847") %in% cohorts),
      "three FMT-ICI cohorts present (Davar / Suzhou / LUMINate)")
  log_msg("INFO", sprintf("rows: metadata=%d donor_share=%d module_matrix=%d cohort_table=%d",
                          nrow(meta), nrow(don), nrow(mat), nrow(coh)))
  invisible(ok)
}
