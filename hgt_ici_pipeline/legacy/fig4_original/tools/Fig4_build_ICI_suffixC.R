#!/usr/bin/env Rscript
# =============================================================================
# tools/Fig4_build_ICI_suffixC.R -- re-run ICI meta-analysis with GTDB-suffixed genus pairs.
#
#   Unlike the suffix-stripping approach, this script keeps GTDB-native genus names on both sides.
#   It aligns the ICI side exactly with the 973 pairs in Table S5,
#   without stripping suffixes or merging multiple genera into one.
#
#   Input 1: TableS5_Case_genus_meta (973 pairs, A&B, with _A/_B suffixes).
#   Input 2: data/261013/2_Genus_freq_raw.csv (667 samples x 24,347 pairs, suffixes retained).
#   Input 3: data/meta_with_acc_therapy.RData (valid_samples).
#
#   Statistical settings match 03therapy_meta_Vqi_ggplot.R:
#     proportion = pair count / total pair count in the sample.
#     cohort unit = ProjectID x Disease; each group needs n >= 2.
#     metacont(sm="SMD", method.smd="Hedges", common=FALSE, random=TRUE,
#              method.tau = REML with DL fallback, method.random.ci = "HK")
#     direction: n.e = R, n.c = NR (ICI_SMD > 0 means higher in R, as used in panel C).
#
#   Output: timeseries3/data/ts3_CC_vs_ICI_genus_shared_newCC_published.csv.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(readxl); library(meta)
})

WD   <- Sys.getenv("HGT_ROOT", ".")
TH   <- file.path(WD, "code/hgt/therapy")
XLSX <- Sys.getenv("HGT_SUPPLEMENTARY_XLSX",
                   file.path(WD, "manuscript/SupplementaryTables.xlsx"))
MAT  <- file.path(TH, "data/261013/2_Genus_freq_raw.csv")
META <- file.path(TH, "data/meta_with_acc_therapy.RData")
OUT  <- file.path(TH, "timeseries3/data")

## ---- 1. Table S5: updated case-control pairs ----
## The matrix and S5 both use "A&B" names with GTDB suffixes, so no separator conversion is needed.
cc <- read_excel(XLSX, sheet = "TableS5_Case_genus_meta") %>%
  transmute(key = tax_pair,                       # "Blautia_A&TF01-11"
            tax_pair = gsub("&", "_to_", tax_pair),  # Display format only.
            CC_SMD = SMD, CC_P = P_val, CC_adjP = FDR)

## ---- 2. Read matrix headers and keep the required columns ----
hdr <- names(read_csv(MAT, n_max = 0, show_col_types = FALSE))
need <- intersect(cc$key, hdr)
cat(sprintf("S5 %d pairs | matrix %d pairs | exact name matches %d (%.1f%%)\n",
            nrow(cc), length(hdr) - 1, length(need), 100 * length(need) / nrow(cc)))

## ---- 3. Read the full matrix to compute sample totals, then subset ----
cat("Reading pair matrix ...\n")
mat <- read_csv(MAT, show_col_types = FALSE,
                col_types = cols(TargetID = col_character(), .default = col_double()))
tot <- rowSums(as.matrix(mat[, -1]))
mat <- mat[, c("TargetID", need)]
cat(sprintf("  Matrix %d samples x %d pairs; median total count per sample %.0f\n",
            nrow(mat), ncol(mat) - 1, median(tot)))

## ---- 4. Proportion = count / total pair count per sample ----
prop <- mat %>% mutate(total = tot, .after = TargetID) %>%
  filter(total > 0) %>%
  mutate(across(-c(TargetID, total), ~ .x / total))

## ---- 5. Metadata and grouping ----
e <- new.env(); load(META, envir = e)
vs <- e$valid_samples %>%
  transmute(TargetID = RunID, ProjectID, Disease, Group2 = ifelse(Response == "R", "R", "NR"))

long <- prop %>%
  select(-total) %>%
  inner_join(vs, by = "TargetID") %>%
  pivot_longer(-c(TargetID, ProjectID, Disease, Group2),
               names_to = "key", values_to = "proportion")
cat(sprintf("  Long table %d rows | samples %d | cohort units %d\n",
            nrow(long), n_distinct(long$TargetID),
            n_distinct(paste(long$ProjectID, long$Disease))))

## ---- 6. Cohort-level summary and metacont ----
cohort <- long %>%
  group_by(key, ProjectID, Disease, Group2) %>%
  summarise(n = n(), m = mean(proportion), s = sd(proportion), .groups = "drop") %>%
  pivot_wider(names_from = Group2, values_from = c(n, m, s))

fit_one <- function(df) {
  df <- df %>% filter(!is.na(n_R), !is.na(n_NR), n_R >= 2, n_NR >= 2,
                      !is.na(s_R), !is.na(s_NR), (s_R > 0 | s_NR > 0))
  if (nrow(df) < 2) return(NULL)
  args <- list(n.e = df$n_R, mean.e = df$m_R, sd.e = df$s_R,
               n.c = df$n_NR, mean.c = df$m_NR, sd.c = df$s_NR,
               data = df, sm = "SMD", method.smd = "Hedges",
               common = FALSE, random = TRUE, method.random.ci = "HK",
               studlab = paste(df$ProjectID, df$Disease, sep = "|"),
               subgroup = df$Disease)
  f <- tryCatch(do.call(metacont, c(args, list(method.tau = "REML"))),
                error = function(e) NULL)
  if (is.null(f)) f <- tryCatch(do.call(metacont, c(args, list(method.tau = "DL"))),
                                error = function(e) NULL)
  if (is.null(f)) return(NULL)
  tibble(SMD = as.numeric(f$TE.random), P = as.numeric(f$pval.random),
         lo = as.numeric(f$lower.random), hi = as.numeric(f$upper.random),
         k = f$k, I2 = as.numeric(f$I2))
}

cat("Running metacont for each pair (about ", nrow(cc), " pairs)...\n", sep = "")
splits <- split(cohort, cohort$key)
res <- lapply(seq_along(splits), function(i) {
  if (i %% 200 == 0) cat(sprintf("  %d / %d\n", i, length(splits)))
  out <- fit_one(splits[[i]])
  if (is.null(out)) return(NULL)
  bind_cols(tibble(key = names(splits)[i]), out)
}) %>% bind_rows()

## ---- 7. Merge case-control and ICI results ----
shared <- cc %>%
  inner_join(res %>% rename(ICI_SMD = SMD, ICI_P = P, ICI_lo = lo, ICI_hi = hi,
                            ICI_k = k, ICI_I2 = I2),
             by = "key") %>%
  mutate(CC_dir  = ifelse(CC_SMD > 0, "CASE", "CTRL"),
         ICI_dir = ifelse(ICI_SMD > 0, "R", "NR"),
         consistent = (CC_dir == "CASE" & ICI_dir == "NR") |
                      (CC_dir == "CTRL" & ICI_dir == "R"))

write.csv(shared, file.path(OUT, "ts3_CC_vs_ICI_genus_shared_newCC_published.csv"), row.names = FALSE)
cat(sprintf("\nWriting published panel C shared table: %d rows -> %s\n", nrow(shared),
            file.path(OUT, "ts3_CC_vs_ICI_genus_shared_newCC_published.csv")))

## ---- 8. 2x2 table and chi-square test ----
s <- shared %>% filter(CC_P < 0.05, is.finite(CC_SMD), is.finite(ICI_SMD))
tb <- table(factor(ifelse(s$CC_SMD > 0, "case", "control"), levels = c("case", "control")),
            factor(ifelse(s$ICI_SMD < 0, "NR", "R"), levels = c("NR", "R")))
a <- tb["case", "NR"]; b <- tb["case", "R"]; c2 <- tb["control", "NR"]; d <- tb["control", "R"]
chi <- suppressWarnings(chisq.test(matrix(c(a, b, c2, d), nrow = 2, byrow = TRUE), correct = TRUE))
fish <- fisher.test(matrix(c(a, b, c2, d), nrow = 2, byrow = TRUE))
cat(sprintf("2×2：n=%d（case %d / ctrl %d）| case NR %.1f%% | ctrl NR %.1f%%\n",
            sum(tb), a + b, c2 + d, 100 * a / (a + b), 100 * c2 / (c2 + d)))
cat(sprintf("      chi2(Yates) P = %.2e | Fisher P = %.2e | OR = %.2f\n",
            chi$p.value, fish$p.value, unname(fish$estimate)))
cat(sprintf("ICI side: %d pairs with a meta-estimate (%.1f%% of S5), median k %d\n",
            nrow(shared), 100 * nrow(shared) / nrow(cc), median(shared$ICI_k)))
