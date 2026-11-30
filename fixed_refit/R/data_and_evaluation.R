# Final second-round model: read original data using the fixed dictionary and evaluate predictions.
# Function definitions only. Sourcing does not read data, create directories, screen, fit or tune.
# Data reading uses base R; evaluation requires survival and prodlim.

repro_read_csv <- function(path) {
  if (!file.exists(path)) stop("Input file does not exist: ", path)
  x <- utils::read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM",
                       stringsAsFactors = FALSE)
  if (anyDuplicated(names(x))) stop("Duplicate input column names in: ", basename(path))
  x
}

repro_numeric_column <- function(x, label) {
  z <- suppressWarnings(as.numeric(x))
  if (length(z) != length(x) || anyNA(z) || any(!is.finite(z))) {
    stop("Missing, nonfinite or nonnumeric values in required input column: ", label)
  }
  z
}

read_repro_data <- function(data_dir, dict, required_features) {
  # Read the four explicit filenames; do not scan the directory or read backups.
  # required_features is an internal-key character vector or a named clinical/radiomics list.
  # Check modalities row by row; do not deduplicate or merge by repeated IDs.
  if (!is.data.frame(dict) || !all(c("feature", "original", "variable", "kind") %in% names(dict)) ||
      anyNA(dict$feature) || anyDuplicated(dict$feature)) stop("Incomplete fixed dictionary or duplicate feature keys")
  if (is.list(required_features)) {
    if (!all(c("clinical", "radiomics") %in% names(required_features))) {
      stop("required_features must include clinical and radiomics")
    }
    needed <- unique(as.character(unlist(required_features[c("clinical", "radiomics")], use.names = FALSE)))
  } else needed <- unique(as.character(required_features))
  if (!length(needed) || anyNA(needed) || !all(needed %in% dict$feature)) {
    stop("Required features are empty or contain keys absent from the fixed dictionary: ", paste(setdiff(needed, dict$feature), collapse = ", "))
  }
  dd <- dict[match(needed, dict$feature), , drop = FALSE]
  is_clin <- grepl("^C[0-9]+$", dd$feature)
  is_rad <- grepl("^R[0-9]+$", dd$feature)
  if (any(!is_clin & !is_rad)) stop("Unrecognized clinical/radiomics key in the fixed dictionary")
  paths <- file.path(data_dir, c("development_clinical.csv", "development_radiomics.csv", "external_clinical.csv", "external_radiomics.csv"))
  names(paths) <- c("train_clinical", "train_radiomics", "external_clinical", "external_radiomics")
  src <- lapply(paths, repro_read_csv)
  keys <- c("ID", "event", "time", "lost_followup", "death_status")
  binary <- c("Sex", "HTN", "Ascites", "HE", "Liver cirrhosis", "Thrombosis")
  path_levels <- c("Obstructed HV", "Obstructed IVC", "Obstructed HV + AHV")

  encode_cohort <- function(cl, im, expected_n, prefix) {
    if (nrow(cl) != expected_n || nrow(im) != expected_n) {
      stop(prefix, " clinical and radiomics row counts must both equal ", expected_n, "; observed ", nrow(cl), "/", nrow(im))
    }
    if (!all(keys %in% names(cl)) || !all(keys %in% names(im))) {
      stop(prefix, " clinical or radiomics file is missing pairing fields")
    }
    for (key in keys) {
      if (anyNA(cl[[key]]) || anyNA(im[[key]]) ||
          !isTRUE(all.equal(cl[[key]], im[[key]], check.attributes = FALSE))) {
        stop(prefix, " clinical and radiomics field ", key, " is not identical row by row; no automatic reordering or merging by repeated IDs")
      }
    }
    if (any(!nzchar(trimws(as.character(cl$ID))))) stop(prefix, " contains empty IDs")
    time <- repro_numeric_column(cl$time, paste0(prefix, "/time"))
    event <- repro_numeric_column(cl$event, paste0(prefix, "/event"))
    lost <- repro_numeric_column(cl$lost_followup, paste0(prefix, "/lost_followup"))
    death <- repro_numeric_column(cl$death_status, paste0(prefix, "/death_status"))
    if (any(time <= 0) || any(!event %in% 0:1) || any(!lost %in% 0:1) || any(!death %in% c(0, 2))) {
      stop(prefix, " follow-up or endpoint coding differs from the frozen study specification")
    }
    # These fields support pairing, quality checks and outcome evaluation; they are not automatically predictors.
    for (v in intersect(binary, names(cl))) {
      val <- repro_numeric_column(cl[[v]], paste0(prefix, "/", v))
      if (any(!val %in% 0:1)) stop(prefix, "/", v, " has unrecognized binary coding")
    }
    if ("PathType_Label" %in% names(cl) &&
        (anyNA(cl$PathType_Label) || any(!cl$PathType_Label %in% path_levels))) {
      stop(prefix, "/PathType_Label has an unknown category; the fixed reference is Obstructed HV")
    }

    encode_matrix <- function(d, rows, modality) {
      out <- matrix(0, nrow(d), nrow(rows), dimnames = list(NULL, as.character(rows$feature)))
      for (j in seq_len(nrow(rows))) {
        nm <- as.character(rows$original[j])
        if (modality == "clinical" && identical(as.character(rows$variable[j]), "PathType_Label")) {
          if (!"PathType_Label" %in% names(d)) stop(prefix, " is missing the original PathType_Label column")
          level <- sub("^PathType_Label=", "", nm)
          if (!level %in% path_levels[-1L] || !startsWith(nm, "PathType_Label=")) {
            stop("Invalid PathType_Label dummy definition in the fixed dictionary: ", nm)
          }
          out[, j] <- as.numeric(d$PathType_Label == level)
        } else {
          if (!nm %in% names(d)) stop(prefix, " is missing a required original input column: ", nm)
          out[, j] <- repro_numeric_column(d[[nm]], paste0(prefix, "/", nm))
        }
      }
      if (any(!is.finite(out))) stop(prefix, " contains nonfinite encoded values")
      storage.mode(out) <- "double"
      out
    }
    list(clinical = encode_matrix(cl, dd[is_clin, , drop = FALSE], "clinical"),
         radiomics = encode_matrix(im, dd[is_rad, , drop = FALSE], "radiomics"),
         time = time, event = event,
         id = sprintf(paste0(prefix, "_%03d"), seq_len(nrow(cl))),
         raw_id = cl$ID, lost_followup = lost, death_status = death)
  }
  list(train = encode_cohort(src$train_clinical, src$train_radiomics, 400L, "Development"),
       external = encode_cohort(src$external_clinical, src$external_radiomics, 126L, "External"),
       source = vapply(paths, normalizePath, character(1), winslash = "/", mustWork = TRUE))
}

repro_censor_fit <- function(time, event) {
  # Reverse KM follows the original common.R; tied events are removed before censoring.
  fit <- prodlim::prodlim(prodlim::Hist(time, event) ~ 1, reverse = TRUE)
  list(time = as.numeric(fit$time), surv = as.numeric(fit$surv), convention = "prodlim reverse-KM")
}

repro_censor_at <- function(g, t, left = FALSE) {
  idx <- findInterval(t, g$time)
  if (left) {
    eq <- idx > 0
    eq[eq] <- g$time[idx[eq]] == t[eq]
    idx[eq] <- idx[eq] - 1L
  }
  c(1, as.numeric(g$surv))[idx + 1L]
}

repro_ipcw_parts <- function(time, event, times, g = NULL) {
  if (is.null(g)) g <- repro_censor_fit(time, event)
  Y <- outer(time, times, ">") * 1
  W <- matrix(0, length(time), length(times))
  ge <- pmax(repro_censor_at(g, time, TRUE), .05)
  for (j in seq_along(times)) {
    cases <- time <= times[j] & event == 1
    control <- time > times[j]
    W[cases, j] <- 1 / ge[cases]
    W[control, j] <- 1 / pmax(repro_censor_at(g, times[j]), .05)
  }
  list(y = Y, w = W)
}

repro_integrate_grid <- function(y, times = 0:36) {
  sum(diff(times) * (head(y, -1) + tail(y, -1)) / 2) / (max(times) - min(times))
}

repro_evaluate_pred <- function(s, time, event, times = 0:36, g = NULL) {
  # The six point estimates follow common.R; no new CI, hypothesis test or internal validation is run.
  if (!is.matrix(s)) s <- matrix(s, nrow = length(time))
  stopifnot(all(dim(s) == c(length(time), length(times))))
  if (any(!is.finite(s)) || any(s < -1e-8 | s > 1 + 1e-8) ||
      any(apply(s, 1, function(v) any(diff(v) > 1e-6)))) stop("Invalid survival probabilities")
  ip <- repro_ipcw_parts(time, event, times, g)
  bs <- colMeans(ip$w * (ip$y - s)^2)
  risk <- 1 - s[, length(times)]
  ci <- tryCatch(survival::concordance(survival::Surv(time, event) ~ risk, reverse = TRUE)$concordance,
                 error = function(e) NA_real_)
  auc <- function(t) {
    j <- which.min(abs(times - t))
    ca <- which(event == 1 & time <= t)
    co <- which(time > t)
    if (!length(ca) || !length(co)) return(NA_real_)
    r <- 1 - s[, j]
    wc <- ip$w[ca, j]
    wn <- ip$w[co, j]
    m <- outer(r[ca], r[co], ">") + .5 * outer(r[ca], r[co], "==")
    sum(m * outer(wc, wn)) / sum(outer(wc, wn))
  }
  list(IBS = repro_integrate_grid(bs, times), C_index = ci, AUC_12 = auc(12), AUC_36 = auc(36),
       Brier_12 = bs[which(times == 12)], Brier_36 = bs[which(times == 36)], brier = bs)
}

evaluate_repro_predictions <- function(predictions, data, times = 0:36) {
  if (!requireNamespace("prodlim", quietly = TRUE) || !requireNamespace("survival", quietly = TRUE)) {
    stop("Evaluation requires the prodlim and survival R packages")
  }
  if (!is.list(predictions) || !length(predictions) || is.null(names(predictions)) ||
      anyDuplicated(names(predictions))) stop("predictions must be a nonempty, model-named list of survival probability matrices")
  if (!is.list(data) || !all(c("time", "event") %in% names(data)) ||
      length(data$time) != length(data$event) || !length(data$time) ||
      any(!is.finite(data$time)) || any(data$time <= 0) ||
      anyNA(data$event) || any(!data$event %in% 0:1)) stop("Invalid outcome format for evaluation")
  if (!identical(as.numeric(times), as.numeric(0:36))) stop("Reproduction evaluation requires the frozen monthly 0:36 grid")
  g <- repro_censor_fit(data$time, data$event)
  metrics <- c("IBS", "C_index", "AUC_12", "AUC_36", "Brier_12", "Brier_36")
  values <- lapply(predictions, repro_evaluate_pred, time = data$time, event = data$event, times = times, g = g)
  tab <- do.call(rbind, lapply(names(values), function(nm) {
    data.frame(model = nm, n = length(data$time), events = sum(data$event),
               as.data.frame(values[[nm]][metrics]), check.names = FALSE, row.names = NULL)
  }))
  rownames(tab) <- NULL
  attr(tab, "brier_curves") <- data.frame(time_month = times,
      as.data.frame(lapply(values, function(x) x$brier)), check.names = FALSE)
  tab
}
