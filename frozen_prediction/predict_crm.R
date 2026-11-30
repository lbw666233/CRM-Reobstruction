# Frozen final CRM prediction only. No fitting, selection, or recalibration.

crm_load_model <- function(model_dir = "frozen_prediction/model_assets") {
  packages <- c("jsonlite", "xgboost", "ranger", "gbm")
  absent <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(absent)) stop("Missing R packages: ", paste(absent, collapse = ", "))
  model_dir <- normalizePath(model_dir, winslash = "/", mustWork = TRUE)
  spec <- jsonlite::fromJSON(file.path(model_dir, "model_specification.json"), simplifyVector = FALSE)
  if (!identical(spec$format_version, "frozen-crm-prediction-1")) stop("Unsupported model specification.")
  # Read through R first so native Windows XGBoost never has to resolve a Unicode path.
  xgb_path <- file.path(model_dir, "M1_xgb_aft.json")
  xgb <- xgboost::xgb.load.raw(readBin(xgb_path, "raw", n = file.info(xgb_path)$size))
  forest <- readRDS(file.path(model_dir, "M3_rsf_monthly_forest.rds"))
  gbm <- readRDS(file.path(model_dir, "M4_gbm_cox_trees.rds"))
  if (!inherits(forest, "ranger.forest") || !inherits(gbm, "gbm")) stop("Invalid prediction objects.")
  list(spec = spec, xgb = xgb, forest = forest, gbm = gbm)
}

crm_prepare_inputs <- function(newdata, model) {
  if (!is.data.frame(newdata) || !nrow(newdata)) stop("newdata must be a nonempty data.frame.")
  if (anyDuplicated(names(newdata))) stop("Duplicate input column names are not allowed.")
  mapping <- model$spec$inputs
  original <- vapply(mapping, `[[`, character(1), "original")
  missing <- setdiff(original, names(newdata))
  if (length(missing)) stop("Missing model input columns: ", paste(missing, collapse = ", "))
  z <- matrix(NA_real_, nrow(newdata), length(mapping),
              dimnames = list(NULL, vapply(mapping, `[[`, character(1), "id")))
  for (j in seq_along(mapping)) {
    item <- mapping[[j]]
    x <- newdata[[item$original]]
    if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)))
      stop("Input must contain finite numeric values: ", item$original)
    if (isTRUE(item$identity) && any(!x %in% c(0, 1)))
      stop("Binary input must be 0=absent, 1=present: ", item$original)
    z[, j] <- (x - as.numeric(item$center)) / as.numeric(item$scale)
  }
  z
}

crm_validate_survival <- function(s) {
  if (any(!is.finite(s)) || any(s < -1e-7 | s > 1 + 1e-7))
    stop("Nonfinite or invalid survival probabilities.")
  s[] <- pmax(0, pmin(1, s))
  for (i in seq_len(nrow(s))) s[i, ] <- cummin(s[i, ])
  s[, 1] <- 1
  colnames(s) <- paste0("month_", 0:36)
  s
}

crm_ph_survival <- function(lp, baseline) {
  h <- as.numeric(unlist(baseline$cumulative_hazard))
  if (length(h) != 37L) stop("The frozen baseline must cover 0:36 months.")
  eta <- pmax(-50, pmin(50, as.numeric(lp) - as.numeric(baseline$center)))
  exp(-outer(exp(eta), h))
}

crm_predict <- function(newdata, model, return_components = FALSE, num_threads = 1L) {
  # A row is one individual. Row order is retained; outcome and ID columns are unused.
  if (length(num_threads) != 1L || !is.finite(num_threads) || num_threads < 1)
    stop("num_threads must be a positive integer.")
  num_threads <- as.integer(num_threads)
  z <- crm_prepare_inputs(newdata, model)
  components <- model$spec$components
  n <- nrow(z)
  times <- 0:36
  log_time <- log(pmax(times, .Machine$double.xmin))
  predictions <- setNames(vector("list", 6L), paste0("M", 1:6))
  for (k in seq_along(components)) {
    item <- components[[k]]
    x <- z[, unlist(item$features), drop = FALSE]
    colnames(x) <- unlist(item$internal_names)
    if (item$id == "M1") {
      # Native raw margin already includes log(base_score) and learning-rate-scaled trees.
      mu <- as.numeric(stats::predict(model$xgb, x, outputmargin = TRUE))
      zz <- outer(mu, log_time, function(a, b) (b-a)/as.numeric(item$params$scale))
      s <- stats::pnorm(zz, lower.tail = FALSE)
    } else if (item$id == "M2" || item$id == "M6") {
      lp <- as.numeric(x %*% as.numeric(unlist(item$coefficients)))
      s <- crm_ph_survival(lp, item$baseline)
    } else if (item$id == "M3") {
      # ranger returns exp(-mean tree CHF), not the mean of tree survival curves.
      pp <- stats::predict(model$forest, data = x, num.threads = num_threads, seed = 1L, verbose = FALSE)
      h <- matrix(pp$chf, nrow = n, ncol = length(pp$unique.death.times))
      stopifnot(identical(as.numeric(pp$unique.death.times), as.numeric(times)))
      s <- exp(-h)
    } else if (item$id == "M4") {
      lp <- as.numeric(stats::predict(model$gbm, newdata = as.data.frame(x),
                         n.trees = as.integer(item$params$trees), type = "link"))
      s <- crm_ph_survival(lp, item$baseline)
    } else if (item$id == "M5") {
      mu <- as.numeric(item$intercept) + as.numeric(x %*% as.numeric(unlist(item$coefficients)))
      zz <- outer(mu, log_time, function(a,b) (b-a)/as.numeric(item$aft_scale))
      s <- exp(-exp(pmin(zz, 700)))
    } else stop("Unexpected component.")
    s <- matrix(s, nrow = n, ncol = 37L)
    s[, 1] <- 1
    predictions[[item$id]] <- crm_validate_survival(s)
  }
  weights <- vapply(components, function(x) as.numeric(x$weight), numeric(1))
  if (any(weights < 0) || abs(sum(weights)-1) > 1e-12) stop("Invalid frozen ensemble weights.")
  mixed <- Reduce(`+`, Map(function(s,w) s*w, predictions, as.list(weights)))
  cal <- model$spec$ensemble
  s <- exp(-exp(as.numeric(cal$log_a)) * (-log(pmax(mixed,1e-12)))^exp(as.numeric(cal$log_b)))
  s <- crm_validate_survival(s)
  result <- list(survival = s,
    risk = data.frame(row_number = seq_len(n), risk_12_months = 1-s[,13], risk_36_months = 1-s[,37]))
  if (isTRUE(return_components)) result$component_survival <- predictions
  result
}
