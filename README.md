# HGT_article

This repository contains code for submission.

## Contents

- `hgt_function_pipeline/` — HGT calling and annotation pipeline (steps 00–09).
- `hgt_fmt_pipeline/` — FMT–ICI cohort analysis and Figure 6 (v92) reproduction pipeline.
  Self-contained: see `hgt_fmt_pipeline/README.md` for inputs, parameters and output.
  Quick run: `cd hgt_fmt_pipeline && Rscript scripts/FMT_run_all.R`
- `hgt_ici_pipeline/` — ICI cohort HGT analysis and Figure 4 reproduction.
  - `R/`, `scripts/`, `config/`: configurable end-to-end pipeline
    (validation → preprocessing → QC → meta-analysis → figures).
  - `legacy/fig4_original/`: original scripts for the published Figure 4 V30 assembly.
  - A synthetic demo is included; real cohort data are not redistributed.
  - Quick run: `cd hgt_ici_pipeline && Rscript tests/test_smoke.R`
  - See `hgt_ici_pipeline/README.md` for setup, inputs and parameters.
