# Frozen final CRM prediction

This directory applies the final six-component clinical–radiomics model to new rows without training, feature selection, tuning, or recalibration. It reproduces the final frozen CRM, rather than the repeated cross-validation development procedure.

## Quick start

The required R packages are `jsonlite`, `xgboost`, `ranger`, and `gbm`. Tested versions are recorded in `tested_versions.csv`. No packages are installed automatically.

From the repository root, run:

```r
source("frozen_prediction/predict_crm.R")
model <- crm_load_model("frozen_prediction/model_assets")
newdata <- read.csv("new_inputs.csv", check.names = FALSE,
                    stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
result <- crm_predict(newdata, model)
result$survival  # n rows by 37 columns, month_0 through month_36
result$risk      # row_number, risk_12_months, risk_36_months
```

Alternatively, use the command-line entry point. The output directory must already exist; existing output files are not overwritten.

```text
Rscript frozen_prediction/run_prediction.R new_inputs.csv outputs/crm
```

This writes `outputs/crm_survival_monthly.csv` and `outputs/crm_risk_12_36_months.csv`. No data are uploaded. Row order is preserved. The generated `row_number` is a positional index, not a study identifier.

Run the artificial-data check with:

```text
Rscript frozen_prediction/synthetic_smoke_test.R
```

The smoke test constructs two mathematical inputs from published centers and scales. They are not patient records or examples of clinically plausible values.

## Inputs and units

`input_template.csv` contains the 27 required original variable names as an empty header-only CSV. `input_dictionary.csv` maps them to supplementary-table IDs, frozen centers, scales, and model components. There are 6 clinical variables, 9 liver radiomics features, and 12 spleen radiomics features.

- Supply unstandardized numeric inputs. The function applies `(x - center) / scale` using the frozen development constants. Do not recompute centers or scales from new patients.
- `Ascites`, `Liver cirrhosis`, and `Thrombosis` must use `0 = absent` and `1 = present`. Their values are unchanged by preprocessing.
- `HCT`, `IBIL`, and `Cr` must use the numerical scale of the original development data. Physical units are not documented in the frozen specification. In particular, HCT was retained as collected, without harmonizing fraction and percentage values. This package reproduces that model and does not infer units or perform unit conversion. Confirm source-data compatibility before applying it to a new dataset; the frozen means and standard deviations do not establish physical units.
- Radiomics inputs must use the same image preprocessing, segmentation, extraction definitions, and feature scales as the study. Raw images cannot be used as input to this package, and matching column names alone does not establish extraction compatibility.
- Time is measured in **months from the first successful endovascular recanalization**. The supported output is the integer grid **0 through 36 months**. There is no extrapolation beyond 36 months and no arbitrary-time interpolation interface.
- Output survival is the predicted probability of remaining free of re-obstruction. Risk is its complement, `1 - survival`. Probabilities are between 0 and 1; multiply by 100 to display percentages.

Every row must have all 27 finite numeric values. Missing values, duplicate column names, missing required columns, and invalid binary codes cause an error. Other columns are ignored, including any supplied outcome or identifier columns. Patients are never joined or deduplicated by ID.

## Frozen calculation

The six components are clinical XGBoost-AFT, radiomics CoxBoost, radiomics random survival forest, radiomics GBM-Cox, radiomics Weibull-AFT, and joint ridge-endpoint EN-Cox. Only nonzero-weight final components are included. Their frozen weights, coefficient vectors, preprocessing constants, and calibration parameters are stored in `model_assets/model_specification.json`.

The ensemble first averages **survival probabilities** with the fixed weights, then applies the frozen power-hazard transformation:

```text
S_mix(t) = sum_k w_k * S_k(t)
S_CRM(t) = exp[-a * {-log(max(S_mix(t), 1e-12))}^b]
Risk_CRM(t) = 1 - S_CRM(t)
a = 2.31224008647993
b = 1.5152235637280762
```

The implementation uses the stored `log_a` and `log_b` constants to preserve the original numerical calculation. Probabilities are bounded to [0, 1], kept nonincreasing over time, and set to 1 at month 0.

- XGBoost-AFT uses the native raw margin. Its log base score and tree shrinkage are already included; neither is applied a second time.
- CoxBoost and joint EN-Cox use the stored final coefficients plus the matching centered Breslow baseline hazards. The centering convention is retained.
- The survival forest computes `exp(-mean tree cumulative hazard)`. It does not average individual tree survival probabilities.
- GBM-Cox uses the saved trees, native link prediction, and the matching baseline center and cumulative hazard. Shrinkage is not applied a second time.
- Weibull-AFT uses the frozen intercept, coefficients, and scale. It does not require a Cox baseline hazard.

For an audit, `crm_predict(..., return_components = TRUE)` also returns the six component survival matrices. There is no refitting or updating option.

## Export scope and numerical verification

Only fields needed for prediction were exported. No raw patient rows, IDs, individual follow-up/outcome vectors, per-patient fitted predictions, training-row indexes, or complete fitted model bundles are included. Serialized formula environments and training diagnostics were excluded. Cox baseline hazards and forest terminal-node cumulative hazards were sampled from their original step functions onto the 0–36-month grid; exact development-event-time vectors were not published.

The retained tree splits, terminal-node hazards, coefficients, and preprocessing constants are fitted model parameters derived from development data. This structural export removes individual records; it is not a differential privacy guarantee. The field-level scope is documented in `asset_audit.json`.

The package was checked locally against the saved native final-model predictions for all 400 development and 126 external patients, without refitting. All six component curves and the CRM were compared over the full 37-column grid. Only aggregate numerical errors are included in `verification_summary.csv`; no patient predictions or performance metrics are distributed. The maximum CRM absolute difference was approximately `6.66e-16`; the largest component difference was approximately `2.39e-15`. These are numerical equivalence checks, not a new validation study.

The saved model's development and validation limitations remain applicable. This package does not harmonize collection errors, recalibrate risks for a new population, validate a treatment threshold, or supply individual prediction confidence intervals.
