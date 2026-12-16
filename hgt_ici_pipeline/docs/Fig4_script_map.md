# Figure 4 panel scripts - crosswalk

| Panel | Content | Entry script | Function script(s) | Key settings | Input data |
|---|---|---|---|---|---|
| A | Cohort composition | `scripts/Fig4_render_A.R` | `R/Fig4_panel_A_cohorts.R` | default style | `data/meta_with_acc_therapy.RData` |
| B | Bray-Curtis PCoA + PERMANOVA | `scripts/Fig4_render_B.R` | `R/Fig4_panel_B_pcoa.R` | `AXES <- c(1, 3)`; `N_PERM_ADONIS = 9999` | phylum pair matrix + metadata |
| C | Direction consistency | `scripts/Fig4_render_C_consistency.R` | `R/Fig4_panel_C_functions.R` | `FIG4_C_SHARED`; `C_P_CUT = 0.05` | published CC-ICI shared table |
| D | Forest plot | `scripts/Fig4_render_D_forest.R` | same file | `EXCLUDE_PRJ=PRJNA505228`; `LABEL_PLAIN=dup`; `SORT_BY_DISEASE=1` | phylum pair matrix + metadata |
| E | Baseline Prot-Prot frequency | `scripts/Fig4_render_E_G.R` | `R/Fig4_panel_E_baseline.R` | `FIG4_E_SCOPE=all_baseline` | phylum pair matrix + metadata |
| F | Dumbbell plot | `scripts/Fig4_render_F.R` | `R/Fig4_panel_F_functions.R`, `R/Fig4_panel_F_data.R` | `TOP_N_PAIRS = 20` | longitudinal pair detail + genus/phylum map |
| G | Longitudinal trajectory | `scripts/Fig4_render_E_G.R` | `R/Fig4_panel_G_trajectory.R` | `TRAJ_PRJ = "PRJNA505228"` | longitudinal pair detail |

Shared code: `R/Fig4_common_shared.R`.

## Tools

| Tool | Purpose |
|---|---|
| `tools/Fig4_assemble_main.py` | Assemble panels on an A4 page |
| `tools/Fig4_build_ICI_suffixC.R` | Build the published CC-ICI shared table from Table S5 and the genus pair matrix |
| `tools/Fig4_normalize_spacing.py` | Normalize PDF glyph spacing after rendering |

## Notes

- The C shared table is generated from Table S5 and the GTDB-suffixed genus pair matrix; 971 of 973 pairs receive an ICI meta-estimate.
- The D forest plot excludes the HCC cohort, leaving 12 cohort units.
- The F panel uses longitudinal genus-pair detail; the G panel uses the HCC cohort.
- The base A4 PDF used for assembly is not included.
