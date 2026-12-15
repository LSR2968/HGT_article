# fmt-fig6-v92

Reproduce **Figure 6 (`Fig6_combined_A4_v92.pdf`)** of the FMT–ICI manuscript from the four input tables, using the exact panel scripts that generated the published panels.

```
data ─▶ validate ─▶ A(v39→v40)  B(v49)  C(v51)  D(v116→v121→v125→v126) ─▶ assemble A4 (v92)
```

Only the example generator is included; synthetic inputs are created locally at run time. Real cohort data, generated figures and results are not redistributed. The four pictogram PNGs used by panel A are embedded as raw bytes in the R script, so no image files are shipped.

## Quick start

Requirements: R ≥ 4.3 (`readxl`, `png`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `scales`, `yaml`) and Python ≥ 3.10 with `PyMuPDF` (`fitz`). Dependency manifests are in `environment/`.

```bash
# 1. create the synthetic inputs locally (not committed)
python data/example/make_example.py
# 2. run the pipeline
Rscript scripts/FMT_run_all.R
# or with an explicit interpreter for the Python steps
FMT_PYTHON=/path/to/python Rscript scripts/FMT_run_all.R
Rscript tests/FMT_test_pipeline.R
```

Outputs land in `outputs/panels/`, logs in `logs/run_<timestamp>.log` and `logs/step_<name>.log`.

Use your own data by editing `config/config.yml` or the matching environment variables:

```bash
FMT_METADATA=/data/FMT_fig_input_filled.xlsx \
FMT_DONOR_SHARE=/data/donor_pp_share.csv \
FMT_MODULE_MATRIX=/data/PFAM_module_matrix.tsv \
FMT_COHORT_XLSX=/data/FMT_cohort_table.xlsx \
FMT_OUT_DIR=/data/fig6_out \
Rscript scripts/FMT_run_all.R
```

## What each panel needs

| Panel | Script (under `scripts/panels/`) | Input | Output |
|---|---|---|---|
| A | `Fig6a_cohort_overview_v39.R` → `make_Fig6a_wider_v40.py` | `FMT_cohort_table.xlsx` (Sheet1), `assets/icons/*.png` | `Fig6a_cohort_overview_v40.pdf` |
| B | `Fig6b_first_post_pooled_v49.R` | `FMT_fig_input_filled.xlsx`, `donor_pp_share.csv` | `Fig6b_first_post_pooled_v49.pdf` (+ `_stats.csv`, `_composition.csv`) |
| C | `Fig6c_response_pooled_v51.R` | `FMT_fig_input_filled.xlsx`, `donor_pp_share.csv` | `Fig6c_response_pooled_v51.pdf` (+ `.csv`) |
| D | `Fig6d_PFAM_modules_baselineP_v116.R` (`FIG6D_WIDE=1 BASE=16 ELEM=1.6 SPACER=0 TAG=_v121`) → `make_Fig6d_wider_v125.py` → `make_Fig6d_v126_labels.py` | `PFAM_module_matrix.tsv`, `FMT_fig_input_filled.xlsx`, `donor_pp_share.csv` | `Fig6d_…_wide_v121/v125/v126.pdf` (+ `_stats.csv`) |
| A4 | `make_Fig6_A4_v92.py` | the four panel PDFs above | `Fig6_combined_A4_v92.pdf` |

The D-panel environment variables live under `fig6d:` in `config/config.yml`. Panel A4 geometry (page size, margins, clip boxes) is inside `make_Fig6_A4_v92.py` unchanged from the original.

## Repository layout

```
fmt-fig6-v92/
├── config/config.yml          # paths + D-panel parameters
├── R/FMT_00_utils.R           # logging helpers
├── R/FMT_01_validate.R        # schema checks for the four inputs
├── scripts/FMT_run_all.R      # orchestrator (validate → panels → assemble)
├── scripts/panels/            # the four panel scripts + widen/label/A4 helpers
├── data/example/make_example.py  # generator; inputs are created locally and git-ignored
├── environment/               # Python + R dependency manifests
├── docs/ASSUMPTIONS.md        # explicit defaults
├── docs/OPEN_QUESTIONS.md     # items needing author confirmation
├── tests/FMT_test_pipeline.R  # end-to-end + invalid-input test
├── logs/  outputs/            # generated at run time (git-ignored)
```

## Input schema

- `FMT_fig_input_filled.xlsx` — one row per run: `RunID, ProjectID, Patient_ID, Donor_or_Recipient, donor_id, TP_harmonized (Before_FMT / FMT_1W / FMT_1M / FMT_2M / FMT_3M / FMT_6M / FMT_1Y), days_after_FMT, PP_share, Response_group (R / NR)`.
- `donor_pp_share.csv` — donor samples: `RunID, ProjectID, Patient_ID, PP_share`.
- `PFAM_module_matrix.tsv` — samples × 12 modules; first column is the sample id (`Sample_Name`), must include `Translation` and `Colonization / adhesion`.
- `FMT_cohort_table.xlsx` — Sheet1 with `ProjectID, Patient_ID, Donor_or_Recipient, days_after_FMT, Sampling_time_point` for panel A.

## Validation and failure behaviour

`R/FMT_01_validate.R` stops on: missing file, missing required column, unexpected role value, donor PP share outside [0,1], module matrix lacking the two plotted modules, sample ids absent from metadata, fewer than the three expected cohorts. It warns (and continues) on duplicated RunIDs — the real metadata has 8 such rows (dual-donor records).

## Known reproduction status

Run on the real study inputs: panels **A, B and C reproduce `Fig6_combined_A4_v92.pdf` pixel-identically**; panel **D differs** (≈2.7 % of page pixels, all inside D). The archived `Fig6d_…_wide_v121.pdf` carries two pooled-P annotations (`P = 0.006`, `P = 0.008`) that the last saved script (`…_v116.R`) does not draw — the intermediate script version that added them was not archived. See `docs/OPEN_QUESTIONS.md` item 1.

## Defaults that still need confirmation

See `docs/ASSUMPTIONS.md` (e.g. global-median donor split, one-sided paired tests, 45/75/120/270-day bins) and `docs/OPEN_QUESTIONS.md`.

## License

MIT — see `LICENSE`.
