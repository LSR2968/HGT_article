# Items to confirm before the release

1. **Panel D pooled-P annotations.** The published `Fig6d_…_wide_v121.pdf`
   contains `P = 0.006` and `P = 0.008` (pooled post-FMT tests). The last
   archived script (`Fig6d_PFAM_modules_baselineP_v116.R`) computes these
   (`p_post`) but does not draw them; the v117–v121 script iterations are not
   in the repository. Re-running the pipeline therefore reproduces A/B/C
   exactly and D minus those two labels. Decide: recover the intermediate
   script, or accept the current script and add the annotation in a new version.
2. **KO vs Pfam label.** The D-panel axis titles now say `(KO)` (v126) but the
   plotted matrix is `PFAM_module_matrix.tsv`. Confirm which layer the figure
   should show before the release.
3. **Data access.** The real inputs (metadata workbook, donor share, module
   matrix, cohort table) are not redistributed. Confirm which of them can be
   shared and under what licence.
4. **Environment pinning.** The scripts were run under R 4.3.3 with
   readxl 1.4.5, ggplot2 3.5.1, patchwork 1.3.0, png 0.1-8, scales 1.3.0,
   dplyr 1.1.4, tidyr 1.3.0 and PyMuPDF 1.28.0. Capture `sessionInfo()` and a
   `requirements.txt` in the release.
5. **Hard-coded trial metadata in panel A** (registration numbers, drug names,
   patient counts are computed from data). Confirm they match the final text.
6. **Cohort table for panel A** is a different workbook from the analysis
   metadata (`FMT_cohort_table.xlsx` here). Confirm whether a single source
   can feed both.
