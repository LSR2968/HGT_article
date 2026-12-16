# HGT_article

This repository contains code for submission.

## Contents

- `hgt_function_pipeline/` — HGT calling and annotation pipeline (steps 00–09).
- `hgt_fmt_pipeline/` — FMT–ICI cohort analysis and Figure 6 (v92) reproduction pipeline.
  Self-contained: see `hgt_fmt_pipeline/README.md` for inputs, parameters and output.
  Quick run: `cd hgt_fmt_pipeline && Rscript scripts/FMT_run_all.R`
- `hgt_ici_pipeline/` — original scripts for reproducing the published Figure 4
  panels from the ICI HGT analysis.
  - `R/`: panel functions; `scripts/`: render entry points; `tools/`: assembly and
    data-preparation utilities; `docs/`: detailed guide.
  - Requires the original prepared study data (metadata, pair matrices, the
    CC–ICI shared table and longitudinal pair detail). No cohort data or
    synthetic demo are included.
  - Quick start: see `hgt_ici_pipeline/docs/README.md` for the expected data
    layout, environment variables and render commands.
