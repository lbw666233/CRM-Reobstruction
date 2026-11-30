# Full development source: English adaptation

This directory contains the 13 core R files used by the historical second-round development workflow and its first-round dependencies. It covers raw-table reading, encoding, preprocessing, feature selection, parameter search, repeated nested validation, out-of-fold (OOF) ensemble learning, final fitting and the original reporting modules.

**This is source for inspection and adaptation, not a validated one-command rerun.** No patient data, prepared private input, fitted development objects, folds, predictions or checkpoints are included. No model was trained when preparing this English release. To use the published fitted CRM, use `../frozen_prediction/`. To refit only its fixed six-component specification, use `../fixed_refit/`.

## File map

| File | Role |
| --- | --- |
| `R/common_v2.R` | Second-round settings, cache signatures, seed derivation, ensemble weights and calibration |
| `R/nested_pipeline_v2.R` | Training-subset preprocessing, selection, tuning, OOF predictions, outer jobs and the final job |
| `R/search_space_v2.R` | Expanded feature-selection routes and parameter candidates |
| `R/model_adapters_v2.R` | Survival algorithms and conversion to survival probabilities |
| `R/first_round_snapshot/common.R` | Four-table reader, encoding/exclusions, preprocessing, folds and evaluation helpers |
| `R/first_round_snapshot/screening.R` | EN-Cox, survival mRMR/Boruta/RFE, permutation importance and minimum-depth selection |
| `R/first_round_snapshot/model_adapters.R` | First-round algorithm helpers loaded before second-round overrides |
| `R/setup_v2.R` | Sets up second-round inputs and the fixed task plan; requires private prepared input and file hashes |
| `R/worker_v2.R` | Runs one named outer-fold or FINAL job from the plan |
| `R/finalize_v2.R` | Assembles completed jobs, freezes final models, then evaluates external data |
| `R/inference_reports_v2.R` | Original performance, available analytic uncertainty and reporting functions |
| `R/delivery_v2.R` | Detailed search, feature and model audit/export |
| `R/predict_v2.R` | Historical prediction helper for a locally generated full model bundle |

The historical full prediction bundle is intentionally absent: it can retain patient-level information. The separate `frozen_prediction/` interface uses reduced model assets appropriate for this release.

## What was adapted

Source files, paths, comments, error messages, report labels and table-field names are English. The source directory is now `R/`, the snapshot is `first_round_snapshot/`, and the drivers are `setup_v2.R` and `finalize_v2.R`. Relative workspace folders are `first_round/` and `second_round/`. The reader explicitly expects the four English filenames below. Research IDs generated privately are `DEV_...` and `EXT_...`. Forced Windows Chinese-locale setup was removed and the plot font is `sans`.

Scientific algorithms, numerical constants, hyperparameter ranges and seed-derivation logic were retained. `validation_checks.csv` records R syntax checks and comparisons of numerical constants, non-string token types, original English identifiers and operators after excluding the documented locale/filename-lookup adaptations. These checks do not constitute end-to-end execution. `source_provenance.json` gives historical-source and adapted-source SHA-256 hashes against the English file map; the original source files were not modified.

The included `v2_report_smoke()` was also run successfully on generated synthetic outcomes and prediction arrays, with plots disabled. It exercised the translated report fields, metric aggregation, analytic checks and workbook output; no real patient tables or fitted models were read, and no model was trained. These temporary synthetic outputs are not included in the release.

## Random seeds and reproducibility

- The first-round master seed is **20261116**; the second-round master seed is **20261117**.
- `v2_seed()` derives reproducible task-specific integers from an `xxhash64` digest. Outer/inner folds, screening and model fitting use explicit master or derived seeds; stochastic model adapters call `set.seed()`.
- **Some fitting seeds depend on hashed task/context specifications that include source-code hashes, data signatures, package versions and thread counts.** Translating source, labels and research IDs changes those signatures. A complete search with this English adaptation can therefore produce different derived seeds, selected features, configurations and performance than the historical run, even though the master seed and algorithms are unchanged.
- Different R/package versions, BLAS implementations or threading can also change results. A seed is not a promise of cross-environment bit-for-bit equality.
- The unchanged fitted model in `../frozen_prediction/` is the route for reproducing the published CRM predictions. The fixed final seeds and specification are retained separately in `../fixed_refit/final_recipe.R`.

## Dependencies

The historical environment was R 4.4.2 on Windows x64. The seven core fitting-package versions are recorded in `../fixed_refit/metadata/package_versions.csv`. Full development additionally uses `mRMRe`, `Boruta`, `randomForestSRC`, `mboost`, `survivalsvm`, `digest`, `jsonlite`, `openxlsx` and `timeROC`, with their dependencies. That version table is not a complete lockfile for the full search. These source files do not install packages. Configure a library through the regular R environment or the optional private `first_round/library/` folder.

## Private workspace and input contract

Use a separate private study directory, not the public repository:

```text
private_workspace/
  development_clinical.csv
  development_radiomics.csv
  external_clinical.csv
  external_radiomics.csv
  first_round/
    library/                                      # optional private R library
    results/models/analysis_input_raw.rds          # generated privately
    logs/source_file_hashes.csv                    # generated privately
  second_round/
    R/                                            # copy this directory's R tree
      first_round_snapshot/
    reuse_records/
```

Rename private copies of the original four source tables to the names above without modifying their contents. Full historical development expects 400 development and 126 external patients, the complete eligible clinical columns and all post-ICC radiomic columns. Keep their order, coding, units and values. In paired clinical/radiomic tables, `ID`, `event`, `time`, `lost_followup` and `death_status` agree row by row. Duplicate original IDs are not deduplicated. The reader constructs internal feature keys from column order; the fixed-refit interface instead uses a frozen dictionary. See `../fixed_refit/README.md` for endpoint conventions.

The private initial RDS is a data-reading/encoding artifact, not a fitted model. After arranging the files and installing the dependencies, the following illustrates how its fields are generated:

```r
# Run only inside the separate private workspace.
source("second_round/R/first_round_snapshot/common.R", encoding = "UTF-8")
old <- load_data()
saveRDS(old, "first_round/results/models/analysis_input_raw.rds")
write_table(data.frame(file = old$source,
                      MD5 = unname(tools::md5sum(old$source))),
            "first_round/logs/source_file_hashes.csv")
dir.create("second_round/reuse_records", recursive = TRUE, showWarnings = FALSE)
```

This snippet reads and encodes data; it does not fit models. Its objects include raw clinical data and must remain private. This preparation was not executed as part of release validation.

## Historical execution sequence

With the working directory set to the private workspace, the sequence is:

1. Run `second_round/R/setup_v2.R` after creating the private input above.
2. Run `second_round/R/worker_v2.R` with one job name as the trailing command-line argument: `R1F1` through `R3F5`, plus `FINAL` (16 jobs in total).
3. After every job completes, run `second_round/R/finalize_v2.R`.

Sourcing common modules creates local directories. Running a worker starts substantial model development. No automatic scheduler is included. Default second-round model-thread setting is three, controlled by `SURV_THREADS_EACH` and capped at four. The historical maximum-worker and memory-reserve values document the original orchestration, not a guarantee that an included scheduler enforces them. Choose concurrency for the available computer. `V2_MODE=smoke` reduces search budgets for a smoke mode; it is not the full study search. Creating `second_round/PAUSE.txt` pauses at polling points; removing it resumes.

New runs create their own private caches and folds. Do not reuse original-language checkpoints with this translated source.

## Scope and interpretation

The implementation uses three repeats of five outer folds and three inner folds. Preprocessing and feature selection are estimated in each relevant training subset. Clinical routes include individual selectors and intersections; radiomic routes also include unions followed by EN reselection. The 14 algorithm families undergo representative checks, coarse search and fine tuning within finite budgets. The primary objective is monthly IPCW IBS over 0-36 months. Inner OOF predictions train and compare nonnegative unit-sum ensembles and cumulative-hazard calibration. Final fitting uses all 400 development patients; it does not average the 15 outer-fold fitted models.

The historical reporting module includes apparent/internal/external point metrics, original external analytic C-index/AUC intervals and paired comparisons, external grouped KM calibration, search/feature audits and some plots. It does **not** contain the later recall/specificity tables, later three-cohort Brier/IBS uncertainty calculations, risk-group KM figures, decision curves or final manuscript Word/PDF production. It also does not include CT segmentation, radiomic extraction or the initial ICC screen.

Earlier exploration, including inspection of external performance, informed the study. The existing external cohort should not be described as previously untouched solely because final second-round models were frozen before second-round external evaluation.

Running these scripts generates patient rows, outcomes, predictions, caches and model objects that may retain patient data. Keep the entire private workspace outside version control. Only the source and aggregate release checks are provided here; no full selection, training, nested validation or patient-performance rerun was performed for this adaptation.
