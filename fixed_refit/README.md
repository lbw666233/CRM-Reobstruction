# Fixed-specification CRM refitting

This optional workflow refits the six final CRM component models on the **original study cohort**. Predictor sets, hyperparameters, random seeds, ensemble weights and calibration parameters remain fixed. It does not repeat feature selection, parameter search, nested cross-validation or ensemble-weight estimation. For applying the already fitted model to new records, use `../frozen_prediction/` instead.

No original datasets, individual predictions, historical out-of-fold predictions or fitted objects are included here. The four private input CSVs are not distributed. Preparing this English release did not retrain any model.

## Files

| File | Purpose |
|---|---|
| `run_fixed_crm.R` | Command-line entry point |
| `final_recipe.R` | Fixed inputs, hyperparameters, preprocessing constants, seeds, weights and calibration |
| `R/refit_pipeline.R` | Sequential six-component refitting, prediction and output workflow |
| `R/model_adapters.R` | Fitting and prediction implementations; the entry point registers only the six required algorithms |
| `R/data_and_evaluation.R` | Study-specific input checks and performance point estimates |
| `metadata/package_versions.csv` | Recorded versions from the original fixed-model reproduction |
| `validation/` | Aggregate checks for this English adaptation; no patient records |

The internal `Cxxx` and `Rxxxx` keys in the recipe are computational identifiers. `final_recipe$dict$original` provides the required original CSV column names. These keys are not the manuscript's shorter display labels.

## Environment

The original environment was **R 4.4.2 on Windows x64**.

| Package | Recorded version |
|---|---|
| survival | 3.8.3 |
| glmnet | 4.1.10 |
| CoxBoost | 1.5.1 |
| ranger | 0.17.0 |
| gbm | 2.2.3 |
| xgboost | 3.2.1.1 |
| prodlim | 2025.4.28 |

Install these packages separately. This workflow does not install or download packages. Version differences are logged. The same seed alone does not guarantee identical results across R versions, package versions, platforms or thread settings.

## Private inputs

Place the following files in a private directory outside the release. Use these English filenames; renaming a private copy must not change any values, columns or row order.

| Filename | Cohort and modality | Required rows |
|---|---|---:|
| `development_clinical.csv` | Development clinical data | 400 |
| `development_radiomics.csv` | Development radiomics | 400 |
| `external_clinical.csv` | External clinical data | 126 |
| `external_radiomics.csv` | External radiomics | 126 |

- Inputs are UTF-8 or UTF-8 BOM CSVs with original column names and unstandardized values. No missing, nonnumeric or nonfinite required input values are accepted.
- Each clinical/radiomics pair must have the same row order and identical `ID`, `event`, `time`, `lost_followup` and `death_status` fields. Duplicate IDs are not merged or removed. Pairing follows the original row correspondence.
- `time` is positive follow-up in months from the first successful endovascular recanalization to the first target-vessel re-obstruction or censoring. Preserve the study endpoint definition: `event` uses 0/1, `lost_followup` uses 0/1, and `death_status` uses 0/2. These fields support input checking and evaluation and do not automatically enter the predictors.
- The workflow checks 117 development events and 34 external events. Only the 27 distinct retained predictor columns are required. Extra candidate columns can remain but are not screened again.
- Required predictor names and their model-specific order are in `final_recipe.R`. Keep the original numerical scale and radiomics extraction protocol; this script does not harmonize units or extract radiomics from images.
- Continuous clinical predictors and radiomics use development means and sample standard deviations. Binary clinical inputs remain 0/1. Recomputed development means and standard deviations must agree with the frozen recipe; external data use the same development constants.

These checks deliberately target the original study cohort. This is not a generic training script for a new cohort. Reusing the original weights and calibration after fitting to different data would need a new development and validation design.

## Run

From this directory:

```sh
Rscript run_fixed_crm.R --help
Rscript run_fixed_crm.R ../../private_data ../../private_outputs
```

An optional third argument supplies an existing local R package library:

```sh
Rscript run_fixed_crm.R ../../private_data ../../private_outputs ../../R-library
```

Data, output and library paths are resolved from the shell's current working directory. Source files are found relative to `run_fixed_crm.R`. A normal invocation starts refitting; `--help` does not fit models. The original per-model thread count of 3 is retained and the six fits run sequentially.

## Fixed components and random seeds

| Component | Inputs | Algorithm | Input columns | Recorded seed |
|---|---|---|---:|---:|
| M1 | Clinical | XGBoost-AFT | 6 | 34373386 |
| M2 | Radiomics | CoxBoost | 4 | 60051637 |
| M3 | Radiomics | Random survival forest | 4 | 188387146 |
| M4 | Radiomics | GBM-Cox | 12 | 48668485 |
| M5 | Radiomics | Weibull AFT | 12 | 23351685 |
| M6 | Clinical and radiomics | EN-Cox family at alpha = 0 (ridge endpoint) | 21 | 171968840 |

The workflow restores `RNGkind("Mersenne-Twister", "Inversion", "Rejection")` and passes each recorded seed to the fitting adapter. These are the original component seeds; no new seeds were chosen for this release. The 59 input occurrences across the six components correspond to 27 distinct inputs. Predictor order, numeric preprocessing constants, hyperparameters and all ensemble parameters are retained at the stored precision.

## Ensemble calculation

For each integer month `t = 0, ..., 36`:

```text
S_mix(t | x) = sum_m w_m * S_m(t | x)
S_CRM(t | x) = exp(-exp(log_a) * [-log(max(S_mix(t | x), 1e-12))]^exp(log_b))
S_CRM(0 | x) = 1
Risk_CRM(t | x) = 1 - S_CRM(t | x)
```

The six positive weights and `log_a`/`log_b` are stored in `final_recipe.R`. They were learned during the original development workflow. This entry point does not relearn them using apparent predictions or external outcomes. The numerical floor is an implementation safeguard. The supplied grid is 0 to 36 months, without interpolation or extrapolation.

## Outputs

Each invocation creates a new timestamped run directory under the requested output parent. It includes progress, package/version checks, preprocessing and fitting logs, model weights, performance point estimates, patient-level survival/risk predictions and a fitted-model RDS.

**Keep generated patient predictions and fitted-model objects private.** Fitted objects can retain individual outcomes or other training information. The supplied `.gitignore` excludes conventional private data/output directories and serialized R objects; it cannot protect files saved under arbitrary names or locations.

Performance outputs are development **apparent** and external point estimates: IPCW integrated Brier score over months 0-36, Harrell's C-index using 36-month risk as the ranking score, 12-/36-month time-dependent AUC, and 12-/36-month Brier scores. They retain the original reverse-KM censoring estimate and 0.05 censoring-probability floor. This entry point does not calculate internal-validation results, confidence intervals, bootstrap validation, recall, decision curves or five-year results.

## Validation and release changes

English adaptation changed comments, messages, descriptive labels and the four expected private filenames. It removed the forced system-locale change. It preserved model-fitting mathematics, predictor order, numeric recipe contents, seeds, thread settings, weights and calibration. The recipe retains its original internal version identifier as provenance; this English packaging update does not define a new fitted model.

Release checks cover R syntax, recipe preservation, unchanged fitting/prediction function bodies apart from descriptive catalog text, and equivalence of input reading on generated synthetic data. Validation results contain only aggregate pass/fail records. No patient data were read for these checks, and no model was trained. A complete numerical reproduction through this adapted refitting entry point has not been run; do not treat parsing or synthetic input checks as evidence that all fitted outputs reproduce the historical analysis exactly.
