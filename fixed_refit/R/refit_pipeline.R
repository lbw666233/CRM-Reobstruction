# Adapted fixed-specification CRM refitting pipeline; definitions only.
# No private benchmark or saved OOF predictions are required or read.

crm_write_csv <- function(x, path) {
  con <- file(path, "wb")
  writeBin(as.raw(c(0xef, 0xbb, 0xbf)), con)
  close(con)
  suppressWarnings(write.table(x, path, sep = ",", row.names = FALSE,
    col.names = TRUE, quote = TRUE, append = TRUE, fileEncoding = "UTF-8", na = ""))
}

crm_transform <- function(prep, x) {
  if (!all(prep$keep %in% colnames(x))) stop("Missing fixed input columns.")
  sweep(sweep(x[, prep$keep, drop = FALSE], 2, prep$center, "-"), 2, prep$scale, "/")
}

crm_design <- function(w, data) {
  if (w$modality == "joint") {
    do.call(cbind, lapply(c("clinical", "radiomics"), function(m)
      crm_transform(w$preps[[m]], data[[m]])))
  } else crm_transform(w$prep, data[[w$modality]])
}

crm_refit_preprocessing <- function(old, x) {
  x <- x[, old$keep, drop = FALSE]
  mu <- colMeans(x)
  ss <- apply(x, 2, stats::sd)
  if (old$modality == "clinical") {
    binary <- vapply(seq_len(ncol(x)), function(j) all(x[, j] %in% 0:1), logical(1))
    mu[binary] <- 0
    ss[binary] <- 1
  }
  if (any(!is.finite(ss)) || any(ss <= 0)) stop("A fixed predictor has zero or invalid variance.")
  if (!isTRUE(all.equal(mu, old$center, tolerance = 1e-12)) ||
      !isTRUE(all.equal(ss, old$scale, tolerance = 1e-12))) {
    stop("Development means/SDs differ from the fixed study specification. ",
         "Check data, units and row selection. This entry point is for the original cohort.")
  }
  list(prep = list(keep = old$keep, center = mu, scale = ss, modality = old$modality),
       max_error = max(abs(mu - old$center), abs(ss - old$scale)))
}

crm_combine <- function(base, recipe, runtime) {
  en <- recipe$ensembles$CRM
  weights <- en$weights
  if (length(weights) != 6L || any(!is.finite(weights)) || any(weights <= 0) ||
      abs(sum(weights) - 1) > 1e-12 || !all(names(weights) %in% names(base))) {
    stop("Invalid fixed CRM weights/components.")
  }
  s <- Reduce("+", Map(function(p, w) p * w, base[names(weights)], as.list(weights)))
  cal <- en$calibration
  if (identical(cal$type, "power_hazard")) {
    if (!all(is.finite(c(cal$log_a, cal$log_b)))) stop("Invalid calibration parameters.")
    s <- exp(-exp(cal$log_a) * (-log(pmax(s, 1e-12)))^exp(cal$log_b))
    s[, recipe$times == 0] <- 1
  } else if (!identical(cal$type, "identity")) stop("Unknown calibration transform.")
  s <- runtime$ma_valid_survival(s, nrow(s), recipe$times)
  colnames(s) <- paste0("month_", recipe$times)
  s
}

refit_fixed_crm <- function(package_dir, data_dir, output_parent, library_path = NULL) {
  started <- Sys.time()
  package_dir <- normalizePath(package_dir, winslash = "/", mustWork = TRUE)
  data_dir <- normalizePath(data_dir, winslash = "/", mustWork = TRUE)
  if (!is.null(library_path)) {
    library_path <- normalizePath(library_path, winslash = "/", mustWork = TRUE)
    .libPaths(c(library_path, .libPaths()))
  }
  # Preserve the original per-model thread setting; models run sequentially.
  Sys.setenv(OMP_NUM_THREADS = "3", OPENBLAS_NUM_THREADS = "1",
             MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
  # Input CSV encoding is explicit; preserve the caller's locale.
  cfg <- new.env(parent = baseenv())
  source(file.path(package_dir, "final_recipe.R"), local = cfg, encoding = "UTF-8")
  recipe <- cfg$final_recipe
  stopifnot(identical(recipe$version, "public-fixed-crm-v2-20261128"),
            length(recipe$models) == 6L, identical(names(recipe$ensembles), "CRM"),
            identical(as.numeric(recipe$times), as.numeric(0:36)))
  dir.create(output_parent, recursive = TRUE, showWarnings = FALSE)
  output_parent <- normalizePath(output_parent, winslash = "/", mustWork = TRUE)
  output_dir <- file.path(output_parent,
    paste0("CRM_fixed_refit_", format(started, "%Y%m%d_%H%M%S"), "_", Sys.getpid()))
  if (dir.exists(output_dir)) stop("Output run directory already exists: ", output_dir)
  if (!dir.create(output_dir)) stop("Cannot create output directory.")
  progress <- function(stage) {
    line <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), stage)
    cat(line, "\n")
    flush.console()
    writeLines(enc2utf8(line), file.path(output_dir, "progress.txt"), useBytes = TRUE)
  }
  progress("Checking packages and reading the original four input tables")
  versions <- read.csv(file.path(package_dir, "metadata", "package_versions.csv"),
                       stringsAsFactors = FALSE)
  available <- vapply(versions$package, requireNamespace, logical(1), quietly = TRUE)
  if (!all(available)) stop("Missing R packages: ", paste(versions$package[!available], collapse = ", "))
  versions$current <- vapply(versions$package,
    function(x) as.character(utils::packageVersion(x)), character(1))
  versions$same_as_original <- versions$current == versions$version
  crm_write_csv(versions, file.path(output_dir, "package_version_check.csv"))
  if (!all(versions$same_as_original)) {
    warning("Some package versions differ from the original. Numeric agreement is not guaranteed.")
  }
  runtime <- new.env(parent = globalenv())
  source(file.path(package_dir, "R", "model_adapters.R"), local = runtime, encoding = "UTF-8")
  runtime$model_catalog <- function() {
    ids <- c("EN", "CoxBoost", "RSF", "GBM_Cox", "XGB_AFT", "AFT")
    pk <- c("glmnet", "CoxBoost", "ranger", "gbm", "xgboost", "survival")
    data.frame(id = ids, package = pk,
               available = vapply(pk, requireNamespace, logical(1), quietly = TRUE))
  }
  io <- new.env(parent = globalenv())
  source(file.path(package_dir, "R", "data_and_evaluation.R"), local = io, encoding = "UTF-8")
  data <- io$read_repro_data(data_dir, recipe$dict, recipe$required_features)
  stopifnot(nrow(data$train$clinical) == recipe$training_n,
            nrow(data$external$clinical) == recipe$external_n,
            sum(data$train$event) == recipe$training_events,
            sum(data$external$event) == recipe$external_events)
  do.call(RNGkind, as.list(recipe$rng_kind))
  fits <- fitting <- prep_checks <- list()
  for (i in seq_along(recipe$models)) {
    nm <- names(recipe$models)[i]
    w <- recipe$models[[i]]
    progress(paste0("Refitting component ", i, "/6: ", nm))
    modalities <- if (w$modality == "joint") c("clinical", "radiomics") else w$modality
    for (m in modalities) {
      old <- if (w$modality == "joint") w$preps[[m]] else w$prep
      check <- crm_refit_preprocessing(old, data$train[[m]])
      if (w$modality == "joint") w$preps[[m]] <- check$prep else w$prep <- check$prep
      prep_checks[[paste(nm, m)]] <- data.frame(component = nm, modality = m,
                                               max_absolute_difference = check$max_error)
    }
    warnings <- character()
    before <- Sys.time()
    w$fit <- withCallingHandlers(runtime$fit_surv_model(w$model, crm_design(w, data$train),
      data$train$time, data$train$event, w$params, w$seed, w$nthreads),
      warning = function(e) {
        warnings <<- c(warnings, conditionMessage(e))
        invokeRestart("muffleWarning")
      })
    fitting[[nm]] <- data.frame(component = nm, model = w$model, predictors = w$fit$p,
      seed = w$seed, seconds = as.numeric(difftime(Sys.time(), before, units = "secs")),
      warnings = paste(unique(warnings), collapse = " | "))
    fits[[nm]] <- w
    crm_write_csv(do.call(rbind, fitting), file.path(output_dir, "fitting_log.csv"))
  }
  crm_write_csv(do.call(rbind, prep_checks), file.path(output_dir, "preprocessing_check.csv"))
  progress("Predicting development and external survival on the fixed monthly grid")
  predictions <- base_predictions <- list()
  metrics <- risks <- curves <- list()
  for (ds in c("Development_apparent", "External")) {
    dat <- if (ds == "External") data$external else data$train
    base <- lapply(fits, function(w)
      runtime$predict_surv_model(w$fit, crm_design(w, dat), recipe$times))
    s <- crm_combine(base, recipe, runtime)
    predictions[[ds]] <- list(CRM = s)
    base_predictions[[ds]] <- base
    mm <- io$evaluate_repro_predictions(list(CRM = s), dat, recipe$times)
    mm$dataset <- ds
    mm$prediction_source <- "six_fixed_components_refitted_frozen_weights_and_calibration"
    metrics[[ds]] <- mm
    risks[[ds]] <- data.frame(dataset = ds, id = dat$id, time = dat$time, event = dat$event,
                              risk_12 = 1 - s[, 13], risk_36 = 1 - s[, 37])
    curves[[ds]] <- data.frame(dataset = ds, id = dat$id, s, check.names = FALSE)
  }
  metrics <- do.call(rbind, metrics)
  rownames(metrics) <- NULL
  crm_write_csv(metrics, file.path(output_dir, "CRM_point_estimates.csv"))
  crm_write_csv(do.call(rbind, risks), file.path(output_dir, "patient_risks_PRIVATE.csv"))
  crm_write_csv(do.call(rbind, curves), file.path(output_dir, "patient_survival_PRIVATE.csv"))
  crm_write_csv(data.frame(component = names(recipe$ensembles$CRM$weights),
    weight = unname(recipe$ensembles$CRM$weights)), file.path(output_dir, "fixed_CRM_weights.csv"))
  # These newly generated local outputs can contain patient-level data inside fitted objects.
  # They are intentionally excluded from the public source package and must not be uploaded blindly.
  saveRDS(list(recipe = recipe, models = fits, predictions = predictions,
               base_predictions = base_predictions, metrics = metrics),
          file.path(output_dir, "refitted_CRM_PRIVATE.rds"))
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
  writeLines(c(
    "Six fixed CRM components refitted on the original 400 development patients.",
    "The 126 external patients are used only for prediction and evaluation.",
    "The original selected variables, hyperparameters, seeds, ensemble weights and calibration are fixed.",
    "Preprocessing was recomputed on development data and checked against aggregate reference values.",
    "This is not a repeat of screening, hyperparameter search, nested CV or meta-learning.",
    "No historical OOF predictions, private benchmark, bootstrap or confidence intervals were used.",
    "Development results are apparent performance, not internal validation estimates.",
    "Numerical equality to the historical predictions is not tested by this public entry point.",
    "Patient-level predictions and fitted objects in this output directory must remain private.",
    paste0("Elapsed seconds: ", round(as.numeric(difftime(Sys.time(), started, units = "secs")), 2))),
    file.path(output_dir, "run_summary.txt"))
  progress(paste0("Complete. Outputs: ", output_dir))
  invisible(list(output_dir = output_dir, metrics = metrics))
}
