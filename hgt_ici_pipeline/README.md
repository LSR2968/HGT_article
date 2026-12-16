# hgt-ici-pipeline

Original scripts for reproducing the published Figure 4 panels from the ICI HGT
analysis. The repository contains the panel functions, render entry points,
assembly tools and detailed documentation. It does not redistribute cohort
data.

## Repository layout

```text
hgt_ici_pipeline/
├── README.md
├── DESCRIPTION
├── LICENSE
├── .gitignore
├── R/                         # function definitions
│   ├── Fig4_common_shared.R
│   ├── Fig4_panel_A_cohorts.R
│   ├── Fig4_panel_B_pcoa.R
│   ├── Fig4_panel_C_functions.R
│   ├── Fig4_panel_E_baseline.R
│   ├── Fig4_panel_F_data.R
│   ├── Fig4_panel_F_functions.R
│   └── Fig4_panel_G_trajectory.R
├── scripts/                   # render entry points
│   ├── Fig4_render_A.R
│   ├── Fig4_render_B.R
│   ├── Fig4_render_C_consistency.R
│   ├── Fig4_render_D_forest.R
│   ├── Fig4_render_D_forest_base.R
│   ├── Fig4_render_E_G.R
│   └── Fig4_render_F.R
├── tools/
│   ├── Fig4_assemble_main.py
│   ├── Fig4_build_ICI_suffixC.R
│   └── Fig4_normalize_spacing.py
└── docs/
    ├── README.md
    ├── README.txt
    └── Fig4_script_map.md
```

## Requirements

- R >= 4.3 with the packages listed in `DESCRIPTION`;
- Python >= 3.10 with PyMuPDF for A4 assembly;
- `rsvg-convert` for SVG-to-PDF conversion.

## Quick start

The scripts require the original study data. See
[`docs/README.md`](docs/README.md) for the expected directory layout and
environment variables.

```bash
# Example: render panel A
FIG4_WD=/path/to/code/hgt/therapy \
FIG4_OUT=/path/to/output \
  Rscript scripts/Fig4_render_A.R

# See docs/README.md for the commands for panels B-G.
```

Panel C additionally requires `FIG4_C_SHARED`; panel D requires `THERAPY_DIR`.
The base A4 PDF used for assembly is not included.

## Documentation

- [`docs/README.md`](docs/README.md): data layout, environment variables and
  re-render commands.
- [`docs/Fig4_script_map.md`](docs/Fig4_script_map.md): panel-to-script-to-data
  crosswalk.

## Notes

Comments and runtime messages are in English. Machine-specific paths were
replaced by environment variables, and internal version labels were removed.
No statistical or plotting code was changed.
