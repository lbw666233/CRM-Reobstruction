# Clinical-radiomic ensemble model (CRM)

**User guide and code map.** This repository contains the frozen final model, a fixed-specification refitting entry point, and the development source for a survival model predicting re-obstruction. Time is measured in months from the first successful endovascular recanalization. The supported prediction grid is 0 to 36 months.

The initial public release was v1.0.0, published on 30 November 2026. A documentation and time-origin metadata correction was prepared on 1 December 2026. This correction does not change the study follow-up values, fitted numerical parameters, or prediction code. See [CHANGELOG.md](CHANGELOG.md) and [DOCUMENTATION_UPDATE_CHECKS.json](DOCUMENTATION_UPDATE_CHECKS.json).

## 1. Choose what you want to do

| Your purpose | Start here | What is needed |
| --- | --- | --- |
| Apply the published final model to new observations | [Frozen prediction guide](frozen_prediction/README.md) | R, four prediction packages, and 27 compatible raw input variables per row |
| Inspect the exact model calculation and fitted parameters | [Prediction implementation](frozen_prediction/predict_crm.R) and [model specification](frozen_prediction/model_assets/model_specification.json) | No patient data needed to inspect the model |
| Refit the six selected components on the original study data | [Fixed-refit guide](fixed_refit/README.md) | Privately supplied original study data and the recorded R environment |
| Inspect or adapt the original selection, search, validation and ensemble procedure | [Development-source guide](development_source/README.md) | The development dependencies and private study data for any rerun |

**For using the final model, start with `frozen_prediction`.** It applies stored model parameters without feature selection, tuning, refitting or recalibration. Running the full development search is not required for prediction.

## 2. Install the prediction dependencies

The original prediction environment was R 4.4.2 on Windows x64. Recorded versions are in [tested_versions.csv](frozen_prediction/tested_versions.csv): `jsonlite` 2.0.0, `xgboost` 3.2.1.1, `ranger` 0.17.0 and `gbm` 2.2.3.

If these packages are not already installed, install them in R:

```r
install.packages(c("jsonlite", "xgboost", "ranger", "gbm"))
```

This command obtains the versions currently offered by your configured R repository; it does not pin the historical versions. Use the recorded versions when checking numerical reproducibility. Package installation may require an appropriate R/toolchain environment. The supplied prediction scripts do not install or download anything automatically.

## 3. Prepare inputs and obtain predictions

Work from the extracted repository root (the directory containing this README). Keep patient data in a private directory outside the repository.

1. Use [input_template.csv](frozen_prediction/input_template.csv) as the column template. It contains a header only, with no patient rows.
2. Supply the 27 required variables using their original column names. The [input dictionary](frozen_prediction/input_dictionary.csv) gives the variable names, frozen centers/scales, and component membership.
3. Enter original, unstandardized numeric values. The predictor applies frozen standardization. `Ascites`, `Liver cirrhosis`, and `Thrombosis` use 0/1 coding and remain unchanged.
4. Keep the same variable definitions, numerical scales and radiomics extraction conventions as the development study. The package does not infer units, extract features from images, or correct collection differences. See the input limitations in the frozen-prediction guide.

The following R code reads your private CSV and saves predictions locally:

```r
source("frozen_prediction/predict_crm.R")
model <- crm_load_model("frozen_prediction/model_assets")
newdata <- read.csv("../private_data/new_inputs.csv",
                    check.names = FALSE,
                    stringsAsFactors = FALSE,
                    fileEncoding = "UTF-8-BOM")
result <- crm_predict(newdata, model)

# These files contain individual predictions; keep them private.
dir.create("outputs", showWarnings = FALSE)
write.csv(result$risk, "outputs/crm_risk.csv", row.names = FALSE)
write.csv(result$survival, "outputs/crm_survival.csv", row.names = FALSE)
```

`result$survival` has one row per input and 37 columns (`month_0` to `month_36`). `result$risk` contains a positional row number and 12-/36-month risks. Survival is the probability of remaining free of re-obstruction; risk is `1 - survival`. Both are probabilities on a 0-to-1 scale.

Alternatively, after creating the output directory, run from a terminal:

```text
Rscript frozen_prediction/run_prediction.R ../private_data/new_inputs.csv outputs/crm
```

The command-line entry creates `crm_survival_monthly.csv` and `crm_risk_12_36_months.csv` and refuses to overwrite existing output files. Row order is preserved. Missing/nonfinite required values and invalid binary codes are rejected; additional columns are ignored.

Check the installation using artificial inputs only:

```text
Rscript frozen_prediction/synthetic_smoke_test.R
```

The check constructs two mathematical rows from published model constants. These are not patient records or recommended clinical values.

## 4. Model calculation

| Component | Input modality | Model | Frozen weight, rounded for display |
| --- | --- | --- | ---: |
| M1 | Clinical | XGBoost-AFT | 0.29288481932724825 |
| M2 | Radiomics | CoxBoost | 0.27778836128113976 |
| M3 | Radiomics | Random survival forest | 0.04418274434623881 |
| M4 | Radiomics | GBM-Cox | 0.10547769990769154 |
| M5 | Radiomics | Weibull AFT | 0.14141194392407908 |
| M6 | Clinical and radiomics | EN-Cox at the ridge endpoint (alpha = 0) | 0.13825443121360251 |

For each supported month, the six survival probabilities are combined and calibrated:

```text
S_mix(t | x) = sum_k w_k * S_k(t | x)
S_CRM(t | x) = exp(-exp(log_a) * [-log(max(S_mix(t | x), 1e-12))]^exp(log_b))
Risk_CRM(t | x) = 1 - S_CRM(t | x)
log_a = 0.83821678905194197
log_b = 0.41556299489163268
S_CRM(0 | x) = 1
```

The mixture is linear in the six predicted survival probabilities. The complete model is not a single linear equation in the original variables: several components use trees, and the final calibration is nonlinear. The stored coefficients, baselines and tree structures are therefore necessary parts of the usable model and must remain in `model_assets/`. The implementation uses full stored precision and enforces the documented probability bounds and monotonicity.

## 5. Random seeds and reproducibility

The original analysis used explicit seeds: **20261116 for the first round** and **20261117 for the second round**. Fold/task-specific seeds were derived from deterministic task/context hashes. The fixed-refit recipe separately records the original seed for each of the six final component fits and the random-number-generator configuration. Those seeds and all numeric model settings have been retained; see `fixed_refit/final_recipe.R` and its guide.

A fixed seed alone is not a complete reproducibility guarantee. Package versions, thread settings, input values/column order, and source/context hashes also matter. This release translates source paths, messages and labels to English. The historical development workflow incorporates source hashes into task identities and some derived seeds, so rerunning the translated search can follow a different random path. It is an inspectable English adaptation, not a claim that the entire historical search has been rerun identically.

The frozen prediction code and numerical model parameters are preserved from the previously verified export; only the descriptive time-origin metadata has been corrected. Applying them does not repeat the stochastic training or model-selection process. The fixed-refit entry preserves the six recorded training seeds, but it does not rerun feature selection, nested validation, weight optimization or calibration fitting.

## 6. What is included, and what is private

Included: English source code and instructions, frozen fitted parameters needed for prediction, a header-only input template, a 27-variable aggregate dictionary, software versions, aggregate verification records and file checksums.

Excluded: the four original study CSVs, backups, patient identifiers, individual outcomes/follow-up, individual predictions, historical OOF predictions, training-row indexes, checkpoints and complete original fitted-model bundles. The exported tree structures and aggregate node/baseline hazards are model parameters; they are necessary for prediction and are not original patient tables.

The four private training-data filenames expected by the English refitting/development readers are:

```text
development_clinical.csv
development_radiomics.csv
external_clinical.csv
external_radiomics.csv
```

These are input contracts, not supplied datasets. If you have authorized access to the original study tables, provide private copies with these names and unchanged contents, following the relevant guide. No endpoint or study ID is needed for frozen-model prediction.

The old `docs/` directory contained manuscript figures and explanatory attachments. It was omitted from this release because it is not a runtime dependency. Those original local materials were not deleted. The README files replace the package's user-facing instructions. The package does not include segmentation, radiomics extraction, the original ICC analysis, or every later manuscript table and supplementary evaluation script.

`.gitignore` excludes conventional data/output locations and common private files. It helps prevent accidental commits; it does not examine arbitrary files or replace checking what will be uploaded. Running development or refitting creates private outputs that must remain outside the public release.

## 7. Verification and scope

The original frozen export was compared with saved native predictions for 400 development and 126 external observations across all six components and all 37 time points. Only aggregate discrepancies are supplied in `frozen_prediction/verification_summary.csv`: maximum CRM difference approximately 6.66e-16 and maximum component difference approximately 2.39e-15. These were prediction-equivalence checks, not retraining or new clinical validation.

The historical release checks from 30 November 2026 are recorded in [RELEASE_CHECKS.json](RELEASE_CHECKS.json). Checks for the documentation and metadata correction are recorded separately in [DOCUMENTATION_UPDATE_CHECKS.json](DOCUMENTATION_UPDATE_CHECKS.json). The historical checks covered package language/privacy scope, R syntax, preserved frozen assets, preserved numeric refit specifications and artificial-input prediction checks. No full development search or model refitting was performed to prepare the original release. The present documentation checks are limited to file and metadata comparisons and checksum verification; no new prediction execution or model training was performed. `SHA256SUMS.txt` lists checksums of the release files, excluding the checksum file itself.

This package reproduces a saved model and documents its development. It does not establish compatibility with a new population, supply new performance estimates, or remove the limitations of the original study.
