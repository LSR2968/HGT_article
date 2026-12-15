# Original Figure 4 (V30) panel scripts

This folder archives the **original scripts that produced the assembled
Figure 4 PDF (V30 assembly)**. They are kept separate
from the generic, re-implemented pipeline in `../../R/` and `../../scripts/`.

The archived scripts are unchanged except for path sanitization and role-based
renaming (see *Sanitization and naming changes* below). They require the original study data and the original
directory layout; no cohort data are redistributed here.

---

## Panel map

| Panel | Entry / render script | Function script(s) | Output PDF |
|---|---|---|---|
| A | `Fig4_render_A.R` | `Fig4_panel_A_cohorts.R` | `Fig4_A_cohorts_V6.pdf` |
| B | `Fig4_render_B.R` | `Fig4_panel_B_pcoa.R` | `Fig4_B_PCoA_V10.pdf` |
| C | `Fig4_render_C_consistency.R` | `Fig4_panel_C_functions.R` | `Fig4_C_consistency_published.pdf` |
| D | `Fig4_render_D_forest.R` | same file (copied from `Fig4_render_D_forest_base.R`) | `Fig4_D_forest_v14_FDR050.pdf` |
| E | `Fig4_render_E_G.R` | `Fig4_panel_E_baseline.R` | `Fig4_E_baseline_PP_V9.pdf` |
| F | `Fig4_render_F.R` | `Fig4_panel_F_functions.R`, `Fig4_panel_F_data.R` | `Fig4_F_dumbbell_v28.pdf` |
| G | `Fig4_render_E_G.R` | `Fig4_panel_G_trajectory.R` | `Fig4_G_trajectory_V7.pdf` |

Shared code: `Fig4_common_shared.R` (paths, theme, `read_meta()`,
`save_panel()`, `read_pair_detail()`).

`Fig4_V30_script_map.md` contains the full panel -> script -> parameter -> input
crosswalk, including the version-similarity checks against the V30 PDF.

---

## Naming convention

All archived scripts use a role-based name with the `Fig4_` prefix:

```text
Fig4_panel_*    = function definitions (build / plot)
Fig4_render_*   = entry scripts (call functions and save PDF/SVG)
Fig4_common_*   = shared code
tools/Fig4_*    = command-line tools
```

The original filenames are mapped to their archived names below and in
`Fig4_V30_script_map.md`:

| Original name | Archived name |
|---|---|
| `Fig4_A_cohorts_V4uni.R` | `Fig4_panel_A_cohorts.R` |
| `Fig4_B_PCA_V4uni.R` | `Fig4_panel_B_pcoa.R` |
| `Fig4_C_consistency_v2.R` | `Fig4_panel_C_functions.R` |
| `Fig4_C_consistency_newCC.R` | `Fig4_render_C_consistency.R` |
| `Fig4_D_forest_v2_FDR.R` | `Fig4_render_D_forest_base.R` |
| `Fig4_D_forest_v3_FDR3dp.R` | `Fig4_render_D_forest.R` |
| `Fig4_E_baseline_PP_V4uni.R` | `Fig4_panel_E_baseline.R` |
| `Fig4_F_dumbbell_v18.R` | `Fig4_panel_F_functions.R` |
| `Fig4_F_dumbbell.R` | `Fig4_panel_F_data.R` |
| `Fig4_G_trajectory_V4uni.R` | `Fig4_panel_G_trajectory.R` |
| `Fig4_render_V12_whisker.R` | `Fig4_render_E_G.R` |
| `Fig4_render_V13_render_A.R` | `Fig4_render_A.R` |
| `Fig4_render_V15_BF.R` | `Fig4_render_F.R` |
| `Fig4_render_V16_B.R` | `Fig4_render_B.R` |
| `tools/assemble_main.py` | `tools/Fig4_assemble_main.py` |
| `tools/build_ICI_suffixC.R` | `tools/Fig4_build_ICI_suffixC.R` |
| `tools/normalize_spacing.py` | `tools/Fig4_normalize_spacing.py` |

---

## Expected data layout

The scripts expect the original study directory structure:

```text
<HGT_ROOT>/
└── code/hgt/therapy/
    ├── data/
    │   ├── meta_with_acc_therapy.RData          # valid_samples, 667 baseline samples
    │   ├── all_acc_PhylumV2.rds                 # phylum pair counts
    │   └── 261013/2_Genus_freq_raw.csv          # GTDB-suffixed genus pair counts
    ├── timeseries3/data/
    │   └── ts3_CC_vs_ICI_genus_shared_newCC_published.csv   # Fig 4C shared table
    └── longi_ici_20260917/
        ├── genus_pair_detail.csv                # Fig 4G per-sample pair detail
        └── data_longi/
            ├── all_acc_Genus_longi.rds
            ├── all_results_clean_Phylum_longi.rds
            └── genus_phylum_map.tsv
```

For Fig 4C, `tools/Fig4_build_ICI_suffixC.R` regenerates the shared table from
Supplementary Table S5 and `261013/2_Genus_freq_raw.csv`; set `HGT_ROOT` and
`HGT_SUPPLEMENTARY_XLSX` before running it.

---

## Environment variables

| Variable | Used by | Meaning |
|---|---|---|
| `THERAPY_DIR` | D script | path to `code/hgt/therapy` |
| `HGT_ROOT` | `tools/Fig4_build_ICI_suffixC.R` | study root containing `code/hgt/therapy` |
| `HGT_SUPPLEMENTARY_XLSX` | `tools/Fig4_build_ICI_suffixC.R` | SupplementaryTables workbook with Table S5 |
| `FIG4_WD` | `Fig4_common_shared.R` | therapy directory |
| `FIG4_RDATA` | common | metadata RData (default `data/meta_with_acc_therapy.RData`) |
| `FIG4_PHY_RDS` | common / B / D | phylum pair matrix (default `data/all_acc_PhylumV2.rds`) |
| `FIG4_C_SHARED` | common / C | CC-ICI shared pair table |
| `FIG4_PAIRDETAIL` | common / G | longitudinal genus-pair detail CSV |
| `FIG4_OUT` | common / render scripts | output directory |
| `FIG4_E_SCOPE` | common / E | `all_baseline` (default), `longi_baseline`, `paired_baseline`, `paired_all` |

---

## Re-render commands

Run from this folder (or set `FIG4_OUT` to your preferred output directory):

```bash
# A
Rscript Fig4_render_A.R

# B
Rscript Fig4_render_B.R

# C: regenerate the published shared table, then render
HGT_ROOT=/path/to/study \
HGT_SUPPLEMENTARY_XLSX=/path/to/SupplementaryTables.xlsx \
  Rscript tools/Fig4_build_ICI_suffixC.R
FIG4_C_SHARED=/path/to/ts3_CC_vs_ICI_genus_shared_newCC_published.csv \
  Rscript Fig4_render_C_consistency.R

# D (12 cohort units: HCC excluded; FDR printed to three decimals)
THERAPY_DIR=/path/to/code/hgt/therapy \
EXCLUDE_PRJ=PRJNA505228 OUT_SUFFIX=_v14 LABEL_PLAIN=dup SORT_BY_DISEASE=1 \
  Rscript Fig4_render_D_forest.R

# E and G
Rscript Fig4_render_E_G.R

# F
Rscript Fig4_render_F.R
```

D writes `Proteobacteria_to_Proteobacteria.pdf` under
`V2_ggplot_CaseNR_v14/ForestPlots_Phylum/`; the published panel file
`Fig4_D_forest_v14_FDR050.pdf` is a renamed copy of that PDF.

---

## A4 assembly

`tools/Fig4_assemble_main.py` replaces panels in an existing A4 PDF:

```text
V27 --(A-G panels)--> V28 --(C = published panel)--> V29 --(D = FDR 0.050)--> V30
```

The V27 base PDF is **not included**. To rebuild the exact V30 assembly, supply
the original `Fig4_assembly_A4_V27.pdf` and the seven panel PDFs, then follow the
commands recorded in `Fig4_V30_script_map.md`.

---

## Sanitization and naming changes

1. `Fig4_render_D_forest_base.R` and `Fig4_render_D_forest.R`: the default
   `THERAPY_DIR` no longer contains a user-specific absolute path; it now
   defaults to `.` and stops with a clear message if the expected data file is
   missing.
2. `tools/Fig4_build_ICI_suffixC.R`: `WD` now comes from `HGT_ROOT` (default `.`),
   and the SupplementaryTables path can be overridden with
   `HGT_SUPPLEMENTARY_XLSX`. Its output table uses the neutral name
   `ts3_CC_vs_ICI_genus_shared_newCC_published.csv`.
3. The C entry script was renamed to `Fig4_render_C_consistency.R` and reduced
   to a single published-data workflow: set `FIG4_C_SHARED`, then run it. The
   output is `Fig4_C_consistency_published.pdf`.
4. All panel, render and tool scripts were renamed to the role-based
   `Fig4_panel_*`, `Fig4_render_*` and `tools/Fig4_*` scheme. All `source()` and
   tool-path references were updated; the original names are listed in the
   rename table above.

No statistical or plotting code was changed.

---

## Relationship to the generic pipeline

The generic pipeline (`../../R/`, `../../scripts/`) is a clean re-implementation
with configurable inputs and thresholds. It reproduces the analyses closely but
is **not pixel-identical** to V30: panel styling, some labels, the BH family in
4D, and the 4F ranking differ. Use this folder when exact reproduction of the
published panels is required; use `../../scripts/` for a configurable re-run.
