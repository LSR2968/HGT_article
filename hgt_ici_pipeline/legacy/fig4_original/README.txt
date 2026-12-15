Figure 4 panel scripts - rendering notes
========================================

Entry scripts:
  Fig4_render_A.R
  Fig4_render_B.R
  Fig4_render_C_consistency.R
  Fig4_render_D_forest.R
  Fig4_render_E_G.R
  Fig4_render_F.R

Output chain:
  ggplot -> svglite (.svg) -> rsvg-convert -> PDF
  tools/Fig4_normalize_spacing.py is then run to correct uneven glyph spacing.

Data:
  Metadata: data/meta_with_acc_therapy.RData (valid_samples)
  Phylum pairs: data/all_acc_PhylumV2.rds
  Case-control shared table: timeseries3/data/ts3_CC_vs_ICI_genus_shared_newCC_published.csv
  Longitudinal pair detail: longi_ici_20260917/genus_pair_detail.csv

See README.md for the full panel map, environment variables and commands.
