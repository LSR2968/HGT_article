# Default assumptions and open questions

The pipeline is written for a project whose data formats and analysis conventions
are not fully fixed yet. Every place where a decision had to be made is listed
here. Each assumption (A) has an explicit default in the code and a config key
where it can be changed; each open question (Q) needs a decision from the data
owner before submission.

---

## A. Default assumptions (implemented)

### A1. Sign convention of SMD

`meta::metacont` is called with `n.e = responders`, `n.c = non-responders`
(`analysis.experimental_group: R`). Therefore **SMD > 0 = higher in responders**.

Two other conventions exist in this project and must not be mixed up:

- some tables report **SMD > 0 = higher in non-responders** (the sign is
  flipped at export: `export.flip_sign_for_table: true`);
- case-control tables report **SMD > 0 = higher in cases**.

The direction is fixed in `R/meta.R` (n.e / n.c) and documented in the table
legend. If the export flip is enabled, the table legend must state it.

### A2. Response definition

`analysis.response_positive` / `response_negative` list the accepted codes.
Default: `R, CR, PR, Responder, YES, 1` -> responder; `NR, SD, PD, Non-responder, NO, 0`
-> non-responder. Samples with any other code are **dropped with a warning**.

The code does **not** attempt to harmonise DCR vs ORR vs ORR-style definitions
across cohorts; it assumes the response column is already harmonised upstream.
See Q1.

### A3. Cohort unit

The unit of meta-analysis is `project_id x disease` (a project contributing
several diseases contributes several units). `k` is the number of units, not
the number of projects.

### A4. Inclusion thresholds

| Setting | Default | Meaning |
|---|---|---|
| `analysis.min_total_counts` | 10 | sample must have >= 10 pair counts (QC filter) |
| `analysis.min_detection_rate` | 0.01 | pair must be detected in >= 1% of samples |
| `analysis.min_group_n` | 2 | each group within a unit needs >= 2 samples |
| `analysis.min_k` | 2 | pair needs >= 2 evaluable units to be reported |

A unit also needs non-zero variance (otherwise it cannot contribute to SMD).
After `metacont` drops zero-variance studies, pairs whose resulting `k` falls
below `min_k` are removed.

### A5. Multiple testing

`FDR` is Benjamini-Hochberg across **all pairs in the result table** (the
family is the set of pairs with `k >= min_k`). Pairs that could not be tested
are not part of the family. Changing the family (e.g. only pairs with k >= 4)
changes the FDR values; see Q2.

### A6. Leave-one-out heterogeneity

`Het_Cohort` / `I2_without` are computed only for pairs with `P_val < loo_max_p`
(default 0.05) and `k >= 3`. Other rows are `NA`. This bounds the runtime
(leave-one-out is O(k^2) per pair).

### A7. Abundance adjustment

When `analysis.abundance_adjust: true` and `inputs.metaphlan` is given:

    adjusted_ij = proportion_ij / sqrt(max(abundance_iA, min_abun) * max(abundance_iB, min_abun))

then re-normalised per sample. Genera missing from the abundance matrix are
floored at `min_abundance` and counted in a warning. This is **off by default**.

### A8. Taxonomic mapping

Genome ids are converted to genus/phylum from the UHGG lineage string
(`p__` and `g__` ranks). Suffixes such as `Blautia_A` are kept as they appear
in the lineage; no suffix merging is done. Ref genomes not present in the
taxonomy table are skipped (their reads are dropped, not re-assigned).

If `hgt_calls` is a long table, only one taxonomic level is available and the
phylum-level analysis is skipped (logged).

### A9. Samples without calls

Samples in the metadata without any HGT call are kept as all-zero rows in the
count matrix and then removed by the depth filter (`min_total_counts`). They
are listed in `results/01_validation/issues.csv`.

### A10. Duplicates

Duplicated `sample_id` rows in the metadata keep the first occurrence
(warning logged). Duplicated (sample, pair) rows in the long table are summed.

### A11. Unreadable input files

- Missing / misspecified paths stop the step with an explicit message.
- Empty or unreadable acc files are skipped with a warning (`n acc files skipped`).
- Unsupported table extensions stop with an error.
- Optional inputs that are absent cause the corresponding figure to be skipped
  with a log message; the rest of the pipeline continues.

### A12. Fig 4C direction logic

Given `CC_SMD` and `ICI_SMD` for the shared pairs:

- `CC_SMD > 0` -> case-enriched; `< 0` -> control-enriched
- `ICI_SMD < 0` -> higher in non-responders; `> 0` -> higher in responders
- 2x2 table: `group x ici_direction`, chi-square with Yates correction
- only pairs with `CC_P < 0.05` enter the table

### A13. Longitudinal deltas (Fig 4F)

`change = mean_delta_NR - mean_delta_R`; the top `figures.top_n` (20) pairs by
`change` are drawn as a dumbbell. The input table is assumed to be produced
upstream (baseline vs last post-treatment within patient).

---

## Q. Open questions (need confirmation)

| # | Question | Current default | Impact if changed |
|---|---|---|---|
| Q1 | Is the Response column harmonised across cohorts (DCR vs ORR vs ORR-style), or should ORR be recomputed from raw response strings? | use column as is | flips response labels for some cohorts; see the ORR sensitivity analysis in the study |
| Q2 | Should the BH family include only pairs with k >= 2, or also the k = 1 "pseudo-merges" that appear when a zero-variance study is dropped? | only reported pairs (k >= min_k) | FDR for the top phylum pair changes between ~0.04 and ~0.05 |
| Q3 | Should `min_k` be 2 (current) or a stricter threshold (e.g. 4) for the genus-level scan? | 2 | with k >= 4 the number of tested genus pairs drops by about half (demo: 200 -> ~150; real data: 3,425 -> 1,627) |
| Q4 | Is abundance adjustment required for the main analysis or only as sensitivity? | off | requires a genus abundance matrix with matching names |
| Q5 | Should QC-failed samples still present in the metadata be excluded explicitly? | not excluded (kept if they pass the depth filter) | may change n by a few samples |
| Q6 | Should the copy-number / detection-rate filters (0.01% abundance, 10% prevalence) be applied before meta-analysis? | only `min_detection_rate` (1%) | stricter filters reduce pair count |
| Q7 | Are there additional cohorts that were deliberately excluded (e.g. FMT trials, cohorts without baseline)? | not in metadata -> not analysed | adding them changes cohort units |
| Q8 | How should duplicate samples (same patient, multiple time points) be handled? | one row per sample; baseline only is expected in the metadata | repeated measures need mixed models |
| Q9 | Which figure panel layout should the A4 assembly use? | `config/layout_fig4.json` (7 panels, A4 portrait) | layout only |
| Q10 | Should the genus-level table keep GTDB suffix names or merge them to the base genus? | keep as in the lineage | merging changes the pair universe (see Q3) |

---

## How to change an assumption

1. Edit `config/config.yml` (thresholds, flags);
2. if the change is structural (e.g. sign convention), edit the relevant
   function in `R/meta.R` and the corresponding statement in the README;
3. re-run from the affected step onward (the steps are independent given the
   files in `results/`).
