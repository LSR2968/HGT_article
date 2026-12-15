# Default assumptions baked into the scripts

These are the choices the published panels were drawn with. They are listed so
that a reader knows what the code does without reading every line; each is a
fixed convention of the 2026-11 code, not a configurable option.

| # | Assumption | Where |
|---|---|---|
| A1 | Donor group = global median of donor mean Prot–Prot share across the donors linked to analysed recipients (`High` if above, else `Low`) | Fig6b v49 lines 56-62; Fig6c v51 line 45; Fig6d v116 line 78 |
| A2 | Donor frequency = unweighted mean of `PP_share` over the donor's samples | v49, v51, v116 |
| A3 | Baseline value per recipient = mean `PP_share` over `Before_FMT` samples | v49, v51 |
| A4 | "First post" = post-FMT sample with the smallest `days_after_FMT` | v49, v51 |
| A5 | Post-FMT bins for panel D: ≤45, ≤75, ≤120, ≤270, >270 days → `1M, 2M, 3M, 6M, >6M` | v116 |
| A6 | Paired tests: one-sided paired Wilcoxon signed-rank, direction prespecified (`less` in the low-donor group, `greater` in the high-donor group); baseline comparison two-sided | v49 |
| A7 | Response comparison: Fisher exact test; Wilson 95% CI per group; CMH stratified by cohort reported alongside | v51 |
| A8 | Module trajectories: two-sided Wilcoxon rank-sum per bin; pooled post-FMT Wilcoxon per module; **no multiplicity adjustment in the panel** | v116 |
| A9 | Two recipients (`FMT-101-022`, `FMT-102-013`) are excluded from panel B; recipient `L03` is coded NR per Supplementary Table 1 even without a RECIST grade | v49 line 45; v51 lines 33-34 |
| A10 | Panel A carries fixed trial metadata (accessions, registrations, drug labels) inside the script | v39 lines 21-33 |
| A11 | Panel D y-axis titles read `(KO)` (`v126` label step) while the plotted matrix is `PFAM_module_matrix.tsv` | make_Fig6d_v126_labels.py |
| A12 | Duplicated `RunID` rows in metadata (8 in the real file, dual-donor records) are allowed | FMT_01_validate.R |
