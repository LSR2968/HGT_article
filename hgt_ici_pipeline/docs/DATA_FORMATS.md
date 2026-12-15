# Data formats

All paths are given in `config/config.yml`. Column names are configurable under
`columns:` so that the pipeline can be pointed at existing exports without
renaming columns.

---

## 1. `inputs.metadata` (required)

One row per sample. Accepted formats: `.csv`, `.tsv`, `.rds`.

| Canonical field | Config key | Example | Notes |
|---|---|---|---|
| sample id | `columns.metadata.sample_id` | `ERR2162200` | must be unique; duplicates keep the first occurrence |
| cohort | `columns.metadata.project` | `PRJEB22893` | used to define cohort units |
| disease | `columns.metadata.disease` | `Melanoma` | cohort unit = project x disease |
| response | `columns.metadata.response` | `R` / `NR` | normalised; see below |

Response codes are matched case-insensitively against

- `analysis.response_positive` (default `R, CR, PR, Responder, YES, 1`)
- `analysis.response_negative` (default `NR, SD, PD, Non-responder, NO, 0`)

Anything else is dropped with a warning naming the offending codes.

Extra columns (age, sex, BMI, country, ...) are ignored by the pipeline.

---

## 2. `inputs.hgt_calls` (required)

### 2a. Directory of per-sample LocalHGT `acc.csv` files

Each file is one sample; the sample id is the file name with `.acc.csv`,
`.csv` or `.gz` stripped. Files may be tab- or comma-separated (auto-detected).

Required columns (configurable under `columns.acc`):

| Column | Default | Meaning |
|---|---|---|
| `from_ref` | `columns.acc.from` | UHGG genome/contig id, e.g. `MGYG000000251_4` (the `_N` suffix is stripped) |
| `to_ref` | `columns.acc.to` | same |
| `cross_split_reads` | `columns.acc.reads` | optional; summed into `n_reads` |

Genome ids are mapped to genus and phylum with `inputs.genome_taxonomy`.

### 2b. Single long table

`.csv`, `.tsv` or `.rds` with one row per (sample, pair):

| Column | Default | Meaning |
|---|---|---|
| sample | `columns.hgt_calls.sample_id` | sample id |
| from | `columns.hgt_calls.from` | donor taxon |
| to | `columns.hgt_calls.to` | recipient taxon |
| n_pairs | `columns.hgt_calls.count` | pair count (defaults to 1 per row if absent) |

Only one taxonomic level is available in this layout (whatever `from`/`to`
contain). Phylum-level output is therefore skipped.

---

## 3. `inputs.genome_taxonomy`

`.tsv` with `Genome` and `Lineage` (GTDB style, e.g.
`d__Bacteria;p__Firmicutes_A;c__...;g__Blautia_A;s__...`).

| Column | Default | Meaning |
|---|---|---|
| genome id | `columns.taxonomy.genome` | matches `from_ref`/`to_ref` after stripping `_N` |
| lineage | `columns.taxonomy.lineage` | ranks separated by `;`, `p__` and `g__` are parsed |

---

## 4. Optional inputs

### `inputs.cc_pair_meta` - case-control pair meta (for the Fig 4C style panel)

| Column | Meaning |
|---|---|
| `pair` (or `tax_pair`) | `<genus>_to_<genus>` |
| `CC_SMD` | case-control SMD, positive = higher in cases |
| `CC_P` | case-control P value (uncorrected) |

### `inputs.longitudinal_delta` - longitudinal pair deltas (for the Fig 4F style panel)

| Column | Meaning |
|---|---|
| `pair` (or `tax_pair`) | `<genus>_to_<genus>` |
| `mean_delta_R` | mean within-patient change, responders |
| `mean_delta_NR` | mean within-patient change, non-responders |
| `P_val` | optional, carried through only |

### `inputs.metaphlan` - genus abundance matrix (optional)

Rows = samples (first column), columns = genus. Only used when
`analysis.abundance_adjust: true`.

---

## 5. Intermediate files

| File | Content |
|---|---|
| `results/01_validation/metadata.rds` | canonical metadata (`sample_id, project_id, disease, response_raw, group, unit`) |
| `results/01_validation/calls.rds` | list `genus` / `phylum`; each a data.frame `sample_id, from, to, n_pairs[, n_reads]` |
| `results/02_preprocess/pair_counts_<level>.rds` | numeric matrix, samples x pairs |
| `results/02_preprocess/pair_prop_<level>.rds` | row proportions |
| `results/03_qc/pair_prop_filt_<level>.rds` | after sample depth and pair detection filters |
| `results/03_qc/sample_meta_filt.rds` | metadata aligned to the filtered matrix |
| `results/04_meta/meta_<level>.csv` | `pair,k,SMD,CI_lower,CI_upper,P_val,I2,P_het,Method,FDR,Het_Cohort,I2_without` |
| `results/05_tables/TableS8_ICI_genus_meta.csv` | supplementary-table style export |
| `results/06_figures/*.pdf` | figures |
