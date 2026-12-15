# Original Figure 4 panel scripts

This folder archives the scripts used to produce the published Figure 4
assembly. They are kept separate from the configurable, re-implemented pipeline
in `../../R/` and `../../scripts/`.

The archived scripts require the original study data and directory layout. No
cohort data are redistributed here. Comments and messages are in English, and
internal version labels have been removed.

---

## Panel map

| Panel | Content | Entry script | Function script(s) | Output |
|---|---|---|---|---|
| A | Cohort composition | `Fig4_render_A.R` | `Fig4_panel_A_cohorts.R` | `Fig4_A_cohorts.pdf` |
| B | Bray-Curtis PCoA + PERMANOVA | `Fig4_render_B.R` | `Fig4_panel_B_pcoa.R` | `Fig4_B_PCoA.pdf` |
| C | Direction consistency | `Fig4_render_C_consistency.R` | `Fig4_panel_C_functions.R` | `Fig4_C_consistency_published.pdf` |
| D | Forest plot | `Fig4_render_D_forest.R` | same file | `Fig4_D_forest.pdf` |
| E | Baseline Prot-Prot frequency | `Fig4_render_E_G.R` | `Fig4_panel_E_baseline.R` | `Fig4_E_baseline.pdf` |
| F | Dumbbell plot | `Fig4_render_F.R` | `Fig4_panel_F_functions.R`, `Fig4_panel_F_data.R` | `Fig4_F_dumbbell.pdf` |
| G | Longitudinal trajectory | `Fig4_render_E_G.R` | `Fig4_panel_G_trajectory.R` | `Fig4_G_trajectory.pdf` |

Shared code: `Fig4_common_shared.R`.

`Fig4_script_map.md` contains the full panel-to-script-to-data crosswalk.

---

## Naming convention

```text
Fig4_panel_*    = function definitions (build / plot)
Fig4_render_*   = entry scripts (call functions and save PDF/SVG)
Fig4_common_*   = shared code
tools/Fig4_*    = command-line tools
```

Original filenames were normalised to this scheme; consult the git history for
the previous names.

---

## Expected data layout

```text
<HGT_ROOT>/
└── code/hgt/therapy/
    ├── data/
    │   ├── meta_with_acc_therapy.RData          # valid_samples, 667 baseline samples
    │   ├── all_acc_Phylum.rds                   # phylum pair counts
    │   ├── all_acc_Genus.rds                    # genus pair counts
    │   └── 261013/2_Genus_freq_raw.csv          # GTDB-suffixed genus pair counts
    ├── timeseries3/data/
    │   └── ts3_CC_vs_ICI_genus_shared_newCC_published.csv
    └── longi_ici_20260917/
        ├── genus_pair_detail.csv
        └── data_longi/
            ├── all_acc_Genus_longi.rds
            ├── all_results_clean_Phylum_longi.rds
            └── genus_phylum_map.tsv
```

If your files use different names, set the corresponding environment variable
(`FIG4_PHY_RDS`, `THERAPY_DIR`, `FIG4_PAIRDETAIL`, etc.).

For panel C, `tools/Fig4_build_ICI_suffixC.R` regenerates the shared table from
Supplementary Table S5 and `261013/2_Genus_freq_raw.csv`. Set `HGT_ROOT` and
`HGT_SUPPLEMENTARY_XLSX` before running it.

---

## Environment variables

| Variable | Used by | Meaning |
|---|---|---|
| `THERAPY_DIR` | D script | path to `code/hgt/therapy` |
| `HGT_ROOT` | `tools/Fig4_build_ICI_suffixC.R` | study root containing `code/hgt/therapy` |
| `HGT_SUPPLEMENTARY_XLSX` | `tools/Fig4_build_ICI_suffixC.R` | SupplementaryTables workbook with Table S5 |
| `FIG4_WD` | `Fig4_common_shared.R` | therapy directory |
| `FIG4_RDATA` | common | metadata RData |
| `FIG4_PHY_RDS` | common / B / D | phylum pair matrix |
| `FIG4_C_SHARED` | common / C | CC-ICI shared pair table |
| `FIG4_PAIRDETAIL` | common / G | longitudinal genus-pair detail CSV |
| `FIG4_OUT` | common / render scripts | output directory |
| `FIG4_E_SCOPE` | common / E | `all_baseline` (default), `longi_baseline`, `paired_baseline`, `paired_all` |

---

## Re-render commands

Run from this folder:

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
EXCLUDE_PRJ=PRJNA505228 LABEL_PLAIN=dup SORT_BY_DISEASE=1 \
  Rscript Fig4_render_D_forest.R

# E and G
Rscript Fig4_render_E_G.R

# F
Rscript Fig4_render_F.R
```

D writes `Proteobacteria_to_Proteobacteria.pdf` under
`ggplot_CaseNR/ForestPlots_Phylum/`; `Fig4_D_forest.pdf` is a renamed copy of
that PDF.

---

## A4 assembly

`tools/Fig4_assemble_main.py` replaces panels in an existing A4 PDF. The base
frame is **not included**. To rebuild the assembly, supply the base frame and
the seven panel PDFs, then follow the command pattern in `Fig4_script_map.md`.

---

## Sanitization and naming changes

1. Machine-specific paths were replaced by environment variables
   (`THERAPY_DIR`, `HGT_ROOT`, `HGT_SUPPLEMENTARY_XLSX`).
2. The C entry script uses a single published-data workflow: set
   `FIG4_C_SHARED`, then run `Fig4_render_C_consistency.R`.
3. Panel, render and tool scripts use the role-based names above; all `source()`
   and tool-path references were updated.
4. Comments and runtime messages are in English. Internal version labels were
   removed from script names, comments and output names.

No statistical or plotting code was changed.

---

## Relationship to the generic pipeline

The generic pipeline (`../../R/`, `../../scripts/`) is a clean re-implementation
with configurable inputs and thresholds. It reproduces the analyses closely but
is **not pixel-identical** to the published assembly: panel styling, some
labels, the BH family in panel D, and the panel F ranking differ. Use this
folder when exact reproduction of the published panels is required; use
`../../scripts/` for a configurable re-run.
