# Re-audit analysis

This folder holds the full re-audit of the Ruckman et al. (2024) dataset and the reanalysis reported in our revised reply to Sánchez-Tójar and D'Amelio (2026). The editor asked us to independently recheck and correct the full dataset. This folder is self-contained.

The first reply's reanalysis is in `../response-analysis/` and is unchanged.

## What the re-audit did

Every one of the original 170 effect-size rows was rechecked against its source paper, along with the 4 effects we added in the first reply. One row (Pryke and Griffith) was split into its two sexes, giving 175 rows.

Each row was checked for:

- **Values:** the test statistic, means, SDs or SEs match the paper.
- **Sample size:** N counts individual animals, not acts, trials or groups.
- **Sign:** the direction matches the paper's own description of which color was more aggressive.
- **Eligibility:** the row measures aggression, the color is the focal animal's own color, and the test converts to r.

Value, N and sign problems were fixed in place. If a row failed eligibility, it was replaced with the correct test for the same effect or dropped. Re-audit preferences, judgment calls and small differences in figure reading were not counted as errors, and the original values were kept.

Effects found during re-extraction that were not in the original dataset appear only in a sensitivity analysis.

## Contents

### `data/`

- `corrected_dataset.csv`: all 175 rows. 138 are included in the main analysis. The first columns match `Excel Sheets/meta_complete_data2.csv`. Added columns:
  - `row_id`: row number. Rows 1 to 170 follow the order of the original dataset.
  - `status`: `matches`, `corrected` or `removed`, with a short reason.
  - `decision`: `include` or `exclude`.
  - `direction`: sign taken from the paper. `+` means the darker or more colorful animal was more aggressive, and `-` the reverse. `?` means the paper gives no direction, and `0` means no difference. Both are kept positive, as in the original analysis.
  - `change_vs_original`: what changed relative to the original row.
  - `issues`: notes on the row.
  - `source_location`, `source_quote`: where in the paper the value comes from.
  - `confidence`: high, medium or low confidence in the extraction.
  - `effect_id`: identifier linking rows that describe the same effect.
- `corrected_dataset_sensitivity_additions.csv`: 101 effects found during re-extraction that were not in the original dataset. Same columns. Used only in the sensitivity analyses.
- `error_breakdown_by_study.csv`: one row per study (76), with the error types found and what changed.
- `error_summary.csv`: counts of studies and rows by error type.

### `scripts/`

Run in order. Each script reads the outputs of the one before it.

- `01_effect_sizes.R`: converts the corrected data to signed r and Fisher's Z and builds the four datasets.
- `02_run_models.R`: pooled effect for each dataset, using two methods:
  - `metafor::rma.mv` on r, with the same random-effects structure as Sánchez-Tójar and D'Amelio (2026): species, phylogenetic species, study and effect, with sampling covariance among effects from the same study (rho = 0.5).
  - `MCMCglmm` on Fisher's Z, with the same model and priors as the original paper.
- `03_color_moderator.R`: the original color-class moderator (eumelanin, pheomelanin, carotenoid, structural, unknown) for each dataset. Gives metafor class means plus an omnibus test of whether classes differ, and the MCMCglmm class model.
- `04_mcmc_diagnostics.R`: effective sample sizes, variance components and the posterior probability that the pooled effect is positive.

### `results/`

- `results_four_datasets.csv`: pooled r, 95% interval, prediction interval and total I² for each dataset and method.
- `results_color_by_class.csv`: estimate for each color class.
- `results_color_omnibus.csv`: metafor test of whether color classes differ.
- `results_mcmc_diagnostics.csv`: written by `04_mcmc_diagnostics.R`.
- `effect_sizes/`: the four analysis datasets written by `01_effect_sizes.R`.
- `models/`: saved full-chain MCMCglmm models (`.rds`).

## The four datasets

| Dataset | Rows | Studies | Description |
|---|---|---|---|
| `main` | 138 | 69 | Corrected original rows. Main analysis. |
| `main_plus_added` | 239 | 69 | Main plus the effects found during re-extraction. |
| `main_no_domestic` | 125 | 63 | Main without domesticated or non-visual species. |
| `main_plus_added_no_domestic` | 225 | 63 | Main plus added, without those species. |

The species removed in the last two datasets are dog (Kim 2010), domestic chicken (Karlsson, Nie, O'Connor 2011), lab mouse (Carola 2014) and sea anemone (Brace 1981).

## Effect-size conversions

These follow Sánchez-Tójar and D'Amelio (2026), except that the sign comes from the paper (`direction`), not from the test statistic.

- **t:** r = t / sqrt(t² + df), with the sign kept. The original script squared t, which made every t positive.
- **F (df1 = 1):** r = sqrt(F × df1 / (F × df1 + df2)), signed by direction.
- **χ², df = 1:** phi = sqrt(χ² / N), signed by direction.
- **χ², df > 1:** z = qnorm(1 − p/2), r = z / sqrt(N), signed by direction.
- **Means:** biserial r from `metafor::escalc(measure = "RBIS")`. This fixes the parenthesis bug in the original custom function.
- **Mann-Whitney or Wilcoxon z:** entered as χ² = z² with df = 1.

## Phylogeny

The scripts use `Excel Sheets/list.nwk`, processed as in the original analysis: rooted at *Phymactis clematis*, made ultrametric, with zero-length branches set to 1e-6. *Haplochromis omnicaeruleus* (Dijkstra et al. 2009b) is missing from the tree, so the original analysis silently dropped that study. The scripts now add it as sister to its congener.

## Reproducibility

Set your R working directory to the root of this repository. Then run:

```r
source("reaudit-analysis/scripts/01_effect_sizes.R")
source("reaudit-analysis/scripts/02_run_models.R")
source("reaudit-analysis/scripts/03_color_moderator.R")
source("reaudit-analysis/scripts/04_mcmc_diagnostics.R")
```

Full MCMC chains run for 5,000,000 iterations with a 2,500,000 burn-in and a thinning interval of 1,000. That gives about 2,500 samples per model. Each full-chain model takes roughly 20 to 40 minutes. Set `CHAIN_LENGTH <- "short"` at the top of `02` and `03` for a quick check (500,000 iterations). Short runs save their models with a `_short` suffix, but they overwrite the results CSVs.

## Package versions

- `MCMCglmm` 2.36
- `metafor` 4.4 or later
- `ape`, `phytools`
