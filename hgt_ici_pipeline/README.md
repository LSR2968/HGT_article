# hgt-ici-pipeline

End-to-end, reproducible pipeline for horizontal gene transfer (HGT) analysis in
immune checkpoint inhibitor (ICI) cohorts: from per-sample LocalHGT calls to the
published figures and supplementary tables.

The pipeline was extracted from the analysis code of a multi-cohort ICI
metagenomics study (11 cohorts, 667 baseline faecal metagenomes) and reorganised
into numbered, re-runnable steps with a single YAML configuration file.

---

## Two ways to reproduce the figures

- **Configurable pipeline** (`R/`, `scripts/`, `config/`): a clean re-implementation
  with validated inputs, QC, meta-analysis, logging and a synthetic demo. It is
  the recommended starting point for a new dataset.
- **Original Figure 4 scripts** (`legacy/fig4_original/`): the archived scripts
  that produced the published V30 assembly. They are kept for exact reproduction
  and require the original study data layout. See
  [`legacy/fig4_original/README.md`](legacy/fig4_original/README.md).

The two sets are independent: the generic pipeline is not pixel-identical to
V30, while the legacy archive preserves the original panel scripts.

---

## What the pipeline does

| Step | Script | What happens | Main output |
|---|---|---|---|
| 0 | `scripts/00_check_env.R` | Check R/Python versions, required packages, `rsvg-convert` | `results/logs/env_report.txt` |
| 1 | `scripts/01_validate_inputs.R` | Read metadata and HGT calls, validate columns/duplicates/response codes | `results/01_validation/` |
| 2 | `scripts/02_preprocess.R` | Count pairs per sample, build count matrix, convert to proportions (optional abundance adjustment) | `results/02_preprocess/` |
| 3 | `scripts/03_qc.R` | Sample depth QC, pair detection QC, flow counts for the QC diagram | `results/03_qc/` |
| 4 | `scripts/04_meta_analysis.R` | Per-cohort Hedges' g, random-effects meta-analysis (REML, DL fallback, Hartung-Knapp CI), BH-FDR, leave-one-out | `results/04_meta/` |
| 5 | `scripts/05_export_tables.R` | Export the supplementary-table style output (full scan + Fig 4C subset) | `results/05_tables/` |
| 6 | `scripts/06_make_figures.R` | Forest plot, volcano plot, consistency bars (Fig 4C), dumbbell (Fig 4F) | `results/06_figures/` |
| 7 | `python/assemble_a4.py` | Put rendered panels on an A4 page with panel letters | `results/06_figures/Fig4_assembly_A4.pdf` |

A small synthetic dataset is included so the whole chain can be run without
access to the study data (see *Quick start with the demo data*).

---

## Requirements

**R >= 4.3** with packages listed in `DESCRIPTION`:

```
ggplot2 dplyr tidyr readr tibble stringr data.table yaml optparse
meta svglite scales patchwork ggrepel
```

Install with:

```r
install.packages(c("ggplot2","dplyr","tidyr","readr","tibble","stringr",
                   "data.table","yaml","optparse","meta","svglite","scales",
                   "patchwork","ggrepel"))
```

**System tools**

- `rsvg-convert` (librsvg) - SVG -> PDF conversion used by `save_figure()`
  (macOS: `brew install librsvg`; Debian/Ubuntu: `apt install librsvg2-bin`)
- Python >= 3.10 with `pymupdf` - only needed for step 7 (A4 assembly)

If `rsvg-convert` is missing the pipeline falls back to `grDevices::cairo_pdf`
and logs a warning (cairo snaps glyph positions to whole points; spacing may be
slightly different from the published PDF).

---

## Quick start

```bash
git clone https://github.com/<org>/hgt-ici-pipeline.git
cd hgt-ici-pipeline

# 1. configure paths
cp config/config.example.yml config/config.yml
#    edit inputs.metadata, inputs.hgt_calls, ...

# 2. run
Rscript scripts/00_check_env.R      --config config/config.yml
Rscript scripts/01_validate_inputs.R --config config/config.yml
Rscript scripts/02_preprocess.R      --config config/config.yml
Rscript scripts/03_qc.R              --config config/config.yml
Rscript scripts/04_meta_analysis.R   --config config/config.yml
Rscript scripts/05_export_tables.R   --config config/config.yml
Rscript scripts/06_make_figures.R    --config config/config.yml
python3 python/assemble_a4.py --layout config/layout_fig4.json \
        --outdir results/06_figures
```

Every script accepts `--config <path>` (default `config/config.yml`) and
`--outdir <path>` (overrides `project.outdir`). Logs go to
`results/logs/<script>.log`.

### Quick start with the demo data

```bash
Rscript scripts/00_make_demo_data.R      # writes examples/demo/ (synthetic)
Rscript scripts/01_validate_inputs.R --config config/config.demo.yml
Rscript scripts/02_preprocess.R      --config config/config.demo.yml
Rscript scripts/03_qc.R              --config config/config.demo.yml
Rscript scripts/04_meta_analysis.R   --config config/config.demo.yml
Rscript scripts/05_export_tables.R   --config config/config.demo.yml
Rscript scripts/06_make_figures.R    --config config/config.demo.yml
```

or simply `Rscript tests/test_smoke.R`, which runs the full demo chain and
checks that the expected files and numbers are produced.

---

## Input formats

### 1. Sample metadata (required)

CSV/TSV/RDS, one row per sample. Column names are configurable in
`columns.metadata`:

| Canonical field | Default column | Notes |
|---|---|---|
| `sample_id` | `RunID` | unique |
| `project_id` | `ProjectID` | cohort identifier |
| `disease` | `Disease` | cancer type |
| `response` | `Response` | normalised to `R` / `NR` (see `analysis.response_positive/negative`) |

Rows with an unrecognised response code are **dropped with a warning** listing
the offending codes; duplicates on `sample_id` are kept once (first) with a
warning.

### 2. HGT calls (required)

Two accepted layouts:

**(a) a directory of LocalHGT `acc.csv` files** - `inputs.hgt_calls` points to a
directory. Each file must contain `from_ref` and `to_ref` (configurable via
`columns.hgt_calls`); genome IDs are mapped to genus/phylum using the UHGG
lineage table (`inputs.genome_taxonomy`). File name (without extension) is used
as `sample_id`.

**(b) a single long table** (csv/tsv/rds) with columns `sample_id`, `from`,
`to`, `n_pairs` (and optionally `n_reads`).

### 3. UHGG genome taxonomy (required for layout (a))

TSV with at least `Genome` and `Lineage`
(`d__Bacteria;p__...;g__Blautia_A;s__...`). Column names are configurable
(`columns.taxonomy.genome`, `columns.taxonomy.lineage`).

### 4. Optional inputs

| Input | Config key | Used for |
|---|---|---|
| Case-control pair meta (`pair, CC_SMD, CC_P`) | `inputs.cc_pair_meta` | Fig 4C consistency bars |
| Longitudinal pair deltas (`pair, mean_delta_R, mean_delta_NR, P_val`) | `inputs.longitudinal_delta` | Fig 4F dumbbell |
| Genus abundance matrix (samples x genera) | `inputs.metaphlan` | abundance-adjusted proportions |

If an optional input is absent the corresponding figure is skipped and a
message is logged; the rest of the pipeline still runs.

---

## Configuration

`config/config.example.yml` documents every key. Main blocks:

```yaml
project:   { outdir: results, seed: 1 }
inputs:    { metadata, hgt_calls, genome_taxonomy, cc_pair_meta, longitudinal_delta, metaphlan }
columns:   { metadata, hgt_calls, taxonomy }
analysis:  { level, min_total_counts, min_detection_rate, min_k, min_group_n,
             experimental_group, response_positive, response_negative,
             tau, tau_fallback, ci, fdr_method, loo, exclude_projects }
figures:   { width_mm, height_mm, dpi, top_n }
```

---

## Outputs

```
results/
├── logs/                      # one log per step + env_report.txt
├── 01_validation/
│   ├── validation_report.csv  # per-input checks and counts
│   └── issues.csv             # samples/pairs dropped, with reasons
├── 02_preprocess/
│   ├── pair_counts.rds        # samples x pairs (counts)
│   ├── pair_prop.rds          # samples x pairs (proportions, 0-1)
│   ├── sample_meta.rds        # metadata aligned to matrix rows
│   └── sample_qc.csv
├── 03_qc/
│   ├── flow.csv               # sample flow: raw -> in metadata -> with calls -> after depth filter
│   └── pair_qc.csv
├── 04_meta/
│   ├── meta_phylum.csv        # pair, k, SMD, CI, P, I2, P_het, Method, FDR, ...
│   └── meta_genus.csv
├── 05_tables/
│   ├── TableS8_ICI_genus_meta.csv
│   └── TableS8_Fig4C_subset.csv
└── 06_figures/
    ├── Fig4A_cohorts.pdf/.svg
    ├── Fig4B_pcoa.pdf/.svg
    ├── Fig4C_consistency.pdf/.svg
    ├── Fig4D_forest.pdf/.svg
    ├── Fig4E_baseline.pdf/.svg
    ├── Fig4F_dumbbell.pdf/.svg
    ├── FigS_volcano.pdf/.svg
    └── Fig4_assembly_A4.pdf
```

---

## Statistical conventions

- **SMD**: Hedges' g via `meta::metacont(sm = "SMD", method.smd = "Hedges")`.
- **Model**: random effects; tau^2 by REML, falling back to DerSimonian-Laird if
  REML fails; Hartung-Knapp confidence intervals.
- **Direction** (set by `analysis.experimental_group`, default `R`):
  `n.e = responders`, `n.c = non-responders` -> **SMD > 0 = higher in
  responders**. Published tables in this project flip the sign so that
  **SMD > 0 = higher in non-responders** - see `docs/ASSUMPTIONS.md` A1. The
  export step can flip the sign (`export.flip_sign_for_table: true`), but must
  be documented in the table legend.
- **Cohort unit**: `project_id x disease` (one project can contribute several
  disease subgroups).
- **Inclusion**: a unit enters a pair's meta-analysis only if both groups have
  n >= `min_group_n` (default 2) and non-zero variance; a pair is reported only
  if k >= `min_k` (default 2).
- **Multiple testing**: BH across all tested pairs; `FDR` column.

---

## Reproducibility

- All paths and thresholds live in `config/*.yml`; no absolute paths in code.
- `scripts/00_check_env.R` writes `results/logs/env_report.txt` with
  `sessionInfo()` (R, platform, package versions).
- Every script writes a timestamped log with row counts and dropped-row
  messages.
- `tests/test_smoke.R` runs the full demo chain deterministically (fixed seed).

---

## Figure 4 walkthrough (study data)

The panels of the assembled Figure 4 (A4, version V30) map to inputs and
functions as follows:

| Panel | Content | Input | Function (in `06_make_figures.R`) |
|---|---|---|---|
| 4A | Cohort composition (cancer type x response, n per cancer type) | metadata (667 baseline samples) | `plot_cohort_composition()` |
| 4B | Bray-Curtis PCoA (PCoA1 vs PCoA3) + PERMANOVA | phylum pair proportions | `plot_pcoa()` |
| 4C | Direction consistency of case-control-enriched genus pairs | `inputs.cc_pair_meta` (`CC_SMD`, `CC_P`, `ICI_SMD`) | `plot_consistency()` |
| 4D | Forest plot, Proteobacteria-Proteobacteria | phylum pair proportions, HCC excluded, `experimental_group: NR` | `plot_forest()` |
| 4E | Baseline frequency of the Prot-Prot pair (all cohorts pooled) | phylum pair proportions | `plot_baseline_pair()` |
| 4F | Dumbbell of the top-20 genus pairs by change | `inputs.longitudinal_delta` | `plot_dumbbell()` |
| 4G | Longitudinal trajectory, PRJNA505228 | `inputs.longitudinal_pairs` | `plot_trajectory()` |

`scripts/00_prepare_fig4_inputs.R` converts the study exports (phylum pair
counts RDS, Supplementary Table S5/S9, longitudinal genus-pair detail) into the
canonical inputs under `<outdir>/inputs/`:

```bash
export HGT_THERAPY=/path/to/code/hgt/therapy
export HGT_FIG4=$PWD/results_fig4
Rscript scripts/00_prepare_fig4_inputs.R \
    --therapy $HGT_THERAPY \
    --xlsx    SupplementaryTables_v261126.xlsx \
    --routeb  $HGT_THERAPY/timeseries3/data/ts3_CC_vs_ICI_genus_shared_newCC_routeB.csv \
    --longi   $HGT_THERAPY/longi_ici_20260917 \
    --outdir  results_fig4

for s in 00_check_env 01_validate_inputs 02_preprocess 03_qc \
         04_meta_analysis 05_export_tables 06_make_figures; do
  Rscript scripts/$s.R --config config/config.fig4.yml
done
python3 python/assemble_a4.py --layout config/layout_fig4.json --outdir results_fig4/06_figures
```

Reproduction check on the study data (667 baseline samples, phylum level):
56 pairs after the depth/detection filters and the exclusion of PRJNA505228,
top pair *Proteobacteria-Proteobacteria* SMD = 0.298 (95% CI 0.158-0.439),
P = 6.7e-4, FDR = 0.037, k = 12 units. The published panel shows SMD = 0.295
(0.155-0.435), P = 7.3e-4, FDR = 0.050; the difference comes from the BH family
(56 tested pairs here vs 77 pairs including k = 1 pseudo-merges in the original
script) and from applying the 1% detection filter before cohort exclusion.

## Validation

`tests/test_smoke.R` (18 assertions) runs the full demo chain and checks, among
other things, that the two planted pairs come out with the expected sign
(G03->G04 higher in responders, G01->G02 higher in non-responders).

The same scripts were also run on the study data (667 samples, 105 phylum
pairs, long-table input): 69 pairs pass the 1% detection filter and the top
pair *Proteobacteria-Proteobacteria* gives SMD = -0.292 with responders as the
experimental group (equivalent to +0.295 with non-responders as the
experimental group, the value shown in the paper).

## Repository layout

```
hgt-ici-pipeline/
├── README.md
├── LICENSE
├── DESCRIPTION              # R package-style dependency list
├── config/
│   ├── config.example.yml   # template (placeholders)
│   ├── config.demo.yml      # points at examples/demo
│   └── layout_fig4.json     # A4 panel layout for python/assemble_a4.py
├── R/                       # functions (utils, io, preprocess, qc, meta, figures)
├── scripts/                 # numbered entry points (00-06) + demo generator
├── python/
│   └── assemble_a4.py       # A4 composite with panel letters
├── examples/demo/           # synthetic data (generated, small)
├── docs/
│   ├── DATA_FORMATS.md      # column-by-column specification
│   ├── ASSUMPTIONS.md       # default assumptions + open questions
│   └── FIGURE_MAP.md        # which script/data produces which panel
├── tests/
│   └── test_smoke.R
└── results/                 # created at run time (git-ignored)
```

---

## Known limitations

- The genus-level meta-analysis is CPU-bound: ~24,000 pairs x ~13 cohort units
  takes roughly 10-15 minutes on a laptop. Use `analysis.max_pairs` to test on
  a subset.
- Abundance adjustment (`analysis.abundance_adjust`) expects a genus-level
  abundance matrix with matching genus names; name mismatches are reported and
  NOT silently dropped.
- The pipeline reproduces the *statistics and figures*; genome-level steps
  (LocalHGT calling, read mapping, annotation) are upstream and out of scope.

## License

MIT - see `LICENSE`.
