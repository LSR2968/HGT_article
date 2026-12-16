# Figure 4 panel scripts - detailed guide

This repository contains the original scripts used to produce the published
Figure 4 panels. Comments and runtime messages are in English, and internal
version labels have been removed.

## Panel map

| Panel | Content | Entry script | Function script(s) | Output |
|---|---|---|---|---|
| A | Cohort composition | `scripts/Fig4_render_A.R` | `R/Fig4_panel_A_cohorts.R` | `Fig4_A_cohorts.pdf` |
| B | Bray-Curtis PCoA + PERMANOVA | `scripts/Fig4_render_B.R` | `R/Fig4_panel_B_pcoa.R` | `Fig4_B_PCoA.pdf` |
| C | Direction consistency | `scripts/Fig4_render_C_consistency.R` | `R/Fig4_panel_C_functions.R` | `Fig4_C_consistency_published.pdf` |
| D | Forest plot | `scripts/Fig4_render_D_forest.R` | same file | `Fig4_D_forest.pdf` |
| E | Baseline Prot-Prot frequency | `scripts/Fig4_render_E_G.R` | `R/Fig4_panel_E_baseline.R` | `Fig4_E_baseline.pdf` |
| F | Dumbbell plot | `scripts/Fig4_render_F.R` | `R/Fig4_panel_F_functions.R`, `R/Fig4_panel_F_data.R` | `Fig4_F_dumbbell.pdf` |
| G | Longitudinal trajectory | `scripts/Fig4_render_E_G.R` | `R/Fig4_panel_G_trajectory.R` | `Fig4_G_trajectory.pdf` |

Shared code: `R/Fig4_common_shared.R`.

## Expected data layout

```text
<HGT_ROOT>/
└── code/hgt/therapy/
    ├── data/
    │   ├── meta_with_acc_therapy.RData
    │   ├── all_acc_Phylum.rds
    │   ├── all_acc_Genus.rds
    │   └── 261013/2_Genus_freq_raw.csv
    ├── timeseries3/data/
    │   └── ts3_CC_vs_ICI_genus_shared_newCC_published.csv
    └── longi_ici_20260917/
        ├── genus_pair_detail.csv
        └── data_longi/
            ├── all_acc_Genus_longi.rds
            ├── all_results_clean_Phylum_longi.rds
            └── genus_phylum_map.tsv
```

If your files use different names, set the corresponding environment variable.

## Environment variables

| Variable | Used by | Meaning |
|---|---|---|
| `THERAPY_DIR` | D script | path to `code/hgt/therapy` |
| `HGT_ROOT` | `tools/Fig4_build_ICI_suffixC.R` | study root containing `code/hgt/therapy` |
| `HGT_SUPPLEMENTARY_XLSX` | `tools/Fig4_build_ICI_suffixC.R` | SupplementaryTables workbook with Table S5 |
| `FIG4_WD` | `R/Fig4_common_shared.R` | therapy directory |
| `FIG4_RDATA` | common | metadata RData |
| `FIG4_PHY_RDS` | common / B / D | phylum pair matrix |
| `FIG4_C_SHARED` | common / C | CC-ICI shared pair table |
| `FIG4_PAIRDETAIL` | common / G | longitudinal genus-pair detail CSV |
| `FIG4_OUT` | common / render scripts | output directory |
| `FIG4_E_SCOPE` | common / E | `all_baseline` (default), `longi_baseline`, `paired_baseline`, `paired_all` |

## Re-render commands

Run from the repository root:

```bash
# A
FIG4_WD=/path/to/code/hgt/therapy FIG4_OUT=/path/to/output \
  Rscript scripts/Fig4_render_A.R

# B
FIG4_WD=/path/to/code/hgt/therapy FIG4_OUT=/path/to/output \
  Rscript scripts/Fig4_render_B.R

# C: regenerate the published shared table, then render
HGT_ROOT=/path/to/study \
HGT_SUPPLEMENTARY_XLSX=/path/to/SupplementaryTables.xlsx \
  Rscript tools/Fig4_build_ICI_suffixC.R
FIG4_WD=/path/to/code/hgt/therapy \
FIG4_C_SHARED=/path/to/ts3_CC_vs_ICI_genus_shared_newCC_published.csv \
FIG4_OUT=/path/to/output \
  Rscript scripts/Fig4_render_C_consistency.R

# D (12 cohort units: HCC excluded; FDR printed to three decimals)
THERAPY_DIR=/path/to/code/hgt/therapy \
EXCLUDE_PRJ=PRJNA505228 LABEL_PLAIN=dup SORT_BY_DISEASE=1 \
  Rscript scripts/Fig4_render_D_forest.R

# E and G
FIG4_WD=/path/to/code/hgt/therapy FIG4_OUT=/path/to/output \
  Rscript scripts/Fig4_render_E_G.R

# F
FIG4_WD=/path/to/code/hgt/therapy FIG4_OUT=/path/to/output \
  Rscript scripts/Fig4_render_F.R
```

D writes `Proteobacteria_to_Proteobacteria.pdf` under
`ggplot_CaseNR/ForestPlots_Phylum/`; `Fig4_D_forest.pdf` is a renamed copy of
that PDF.

## A4 assembly

`tools/Fig4_assemble_main.py` replaces panels in an existing A4 PDF. The base
frame is not included. Supply the base frame and the seven panel PDFs, then
follow the command pattern in `docs/Fig4_script_map.md`.

## Sanitization and naming

- Machine-specific paths were replaced by environment variables.
- Panel, render and tool scripts use role-based names; all `source()` and tool
  references were updated for the `R/`, `scripts/` and `tools/` layout.
- Comments and runtime messages are in English.
- Internal version labels were removed from script names, comments and output
  names.

No statistical or plotting code was changed.
