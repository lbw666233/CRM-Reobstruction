# Version 2 inference and reports. Does not fit, tune, or select models.
# Requires common.R; RUN/DIRS must point to version 2.
# External inference is conditional on the frozen fitted models. Repeated outer
# folds are not treated as independent samples for confidence intervals.
# Fixed reference models and paired external metric differences.
# Requires common.R. No model fitting, retuning, weight updates or bootstrap.

v2r_capture <- function(expr) {
  warns <- character()
  value <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) e)
  if (inherits(value, "error"))
    list(value = NULL, error = conditionMessage(value), warnings = unique(warns))
  else list(value = value, error = NULL, warnings = unique(warns))
}

v2r_reference_selection <- function(base_metrics) {
  if (!all(c("model", "IBS") %in% names(base_metrics))) stop("base_oof_metrics lacks model or IBS")
  if (anyDuplicated(base_metrics$model)) stop("Nonunique model names in base_oof_metrics")
  rows <- lapply(c("clinical", "radiomics"), function(modality) {
    d <- base_metrics[grepl(paste0("^", modality, "__"), base_metrics$model) & is.finite(base_metrics$IBS), , drop = FALSE]
    if (!nrow(d)) stop("No available", modality, "Development OOF IBS records")
    # ASCII internal model identifiers and radix ordering make exact ties deterministic.
    d <- d[order(d$IBS, as.character(d$model), method = "radix"), , drop = FALSE]
    data.frame(modality = if (modality == "clinical") "clinical" else "radiomics",
               reference_model = if (modality == "clinical") "Best clinical model CM" else "Best radiomic model RM",
               plot_label = if (modality == "clinical") "CM" else "RM",
               base_model_id = as.character(d$model[1]), development_OOF_IBS = d$IBS[1],
               available_candidates = nrow(d),
               selection_rule = "Minimum development OOF IBS within modality; exact ties use alphabetical model order; external performance is not used",
               check.names = FALSE, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

v2r_interval <- function(delta, variance, reason = "") {
  if (!is.finite(delta) || !is.finite(variance) || variance < -1e-10)
    return(list(se = NA_real_, lower = NA_real_, upper = NA_real_,
                status = paste0("Point estimate only; analytic variance unavailable", if (nzchar(reason)) paste0("：", reason) else "")))
  variance <- max(0, variance)
  se <- sqrt(variance)
  if (se <= 1e-12)
    return(list(se = se, lower = NA_real_, upper = NA_real_,
                status = "Point estimate only; degenerate zero difference variance, so no normal-approximation interval"))
  z <- stats::qnorm(.975)
  list(se = se, lower = delta - z * se, upper = delta + z * se,
       status = "Analytic pointwise 95% normal intervals without multiplicity adjustment")
}

v2r_cindex_inference <- function(predictions, time, event, times, metric_values, tolerance = 1e-7) {
  models <- names(predictions)
  risk_columns <- sprintf("risk%02d", seq_along(models))
  risks <- as.data.frame(lapply(predictions, function(s) 1 - s[, match(36, times)]), check.names = FALSE)
  names(risks) <- risk_columns
  d <- data.frame(time = time, event = event, risks, check.names = FALSE)
  formula <- stats::reformulate(risk_columns, response = "survival::Surv(time, event)")
  ans <- v2r_capture(survival::concordance(formula, data = d, reverse = TRUE,
                                         timewt = "n", influence = 1, na.action = stats::na.fail))
  if (!is.null(ans$error)) return(list(covariance = NULL, valid = FALSE, reason = ans$error))
  fit <- ans$value
  estimate <- as.numeric(fit$concordance)
  covariance <- as.matrix(stats::vcov(fit))
  if (length(estimate) != length(models) || !all(dim(covariance) == length(models)))
    return(list(covariance = NULL, valid = FALSE, reason = "Unexpected concordance result dimensions"))
  names(estimate) <- models; dimnames(covariance) <- list(models, models)
  error <- abs(estimate - metric_values[models])
  valid <- is.finite(error) & error <= tolerance
  names(valid) <- models
  list(covariance = covariance, valid = valid, point = estimate, point_error = error,
       warnings = ans$warnings, reason = "survival::concordance multivariate IJ covariance; checked against the primary C-index")
}

v2r_auc_inference <- function(predictions, time, event, times, horizon, metric_values, tolerance = 1e-7) {
  models <- names(predictions)
  if (!requireNamespace("timeROC", quietly = TRUE))
    return(list(results = NULL, valid = stats::setNames(rep(FALSE, length(models)), models), reason = "timeROC is not installed"))
  # timeROC/pec construct a formula containing bare Surv(), as in the official
  # examples. Loading only the namespace is insufficient in this package version.
  suppressPackageStartupMessages(require("survival", character.only = TRUE, quietly = TRUE))
  diag <- censor_diagnostics(time, event, times = horizon)
  if (any(diag$total_weights_truncated > 0))
    return(list(results = NULL, valid = stats::setNames(rep(FALSE, length(models)), models),
                reason = "Primary IPCW reaches the 0.05 floor at this horizon; untruncated timeROC iid variance is not substituted"))
  if (!any(event == 1 & time <= horizon) || !any(time > horizon))
    return(list(results = NULL, valid = stats::setNames(rep(FALSE, length(models)), models), reason = "No cases or no controls at this horizon"))
  result <- lapply(models, function(model) {
    marker <- 1 - predictions[[model]][, match(horizon, times)]
    ans <- v2r_capture(timeROC::timeROC(T = time, delta = event, marker = marker,
                                       cause = 1, weighting = "marginal", times = horizon,
                                       ROC = FALSE, iid = TRUE))
    if (!is.null(ans$error)) return(list(valid = FALSE, reason = ans$error))
    fit <- ans$value; j <- match(horizon, fit$times)
    if (!inherits(fit, "ipcwsurvivalROC") || is.na(j) || fit$n != length(time))
      return(list(valid = FALSE, reason = "Unexpected timeROC return type, time or sample size"))
    point <- fit$AUC[j]
    iid <- fit$inference$mat_iid_rep_1[, j]
    error <- abs(point - metric_values[model])
    valid <- is.finite(point) && is.finite(error) && error <= tolerance &&
      length(iid) == length(time) && all(is.finite(iid))
    list(valid = valid, point = unname(point), point_error = unname(error), iid = iid,
         n = fit$n, fit = fit, warnings = ans$warnings,
         reason = if (valid) "timeROC marginal-KM iid variance; checked against the primary AUC" else "timeROC point estimate or iid result differs from the primary metric, possibly because of strict versus inclusive horizon handling; analytic variance not substituted")
  })
  names(result) <- models
  list(results = result, valid = vapply(result, function(z) isTRUE(z$valid), logical(1)),
       reason = "Paired variance uses sd(iid_CRM-iid_ref)^2/n as in timeROC::compare")
}


# R-only reporting. Requires common.R. No model selection or weight fitting occurs here.

v2r_flat_table <- function(x) {
  if (is.null(x)) return(data.frame(notes = "Not supplied", check.names = FALSE))
  x <- as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)
  for (j in seq_along(x)) if (is.list(x[[j]]))
    x[[j]] <- vapply(x[[j]], function(z) paste(z, collapse = "; "), character(1))
  if (!ncol(x)) x <- data.frame(notes = "No records", check.names = FALSE)
  x
}

v2r_research_ids <- function(cohort, prefix) {
  n <- length(cohort$time)
  ids <- as.character(cohort$id)
  # Never expose an unrecognised source ID in the report.
  if (length(ids) != n || anyNA(ids) || anyDuplicated(ids) ||
      any(!grepl("^(DEV|EXT)_[0-9]+$", ids)))
    ids <- sprintf("%s_%03d", prefix, seq_len(n))
  ids
}

v2r_risk_groups <- function(risk) {
  if (any(!is.finite(risk))) stop("Nonfinite predicted risks in grouped calibration")
  unique_risk <- sort(unique(risk))
  if (length(unique_risk) <= 3L) return(match(risk, unique_risk))
  cuts <- unique(as.numeric(stats::quantile(risk, c(1 / 3, 2 / 3), names = FALSE, type = 8)))
  cuts <- cuts[cuts > min(risk) & cuts < max(risk)]
  raw <- as.integer(cut(risk, breaks = c(-Inf, cuts, Inf), right = TRUE, include.lowest = TRUE))
  match(raw, sort(unique(raw)))
}

v2r_calibration <- function(s, time, event, times, model, horizons = c(12, 36)) {
  rows <- list(); k <- 0L
  for (h in horizons) {
    j <- match(h, times)
    if (is.na(j)) stop("Prediction grid lacks ", h, " months")
    risk <- 1 - s[, j]
    group <- v2r_risk_groups(risk)
    levels <- sort(unique(group)); ng <- length(levels)
    labels <- if (ng == 1L) "Single group" else if (ng == 2L) c("Low risk", "High risk") else c("Low risk", "Intermediate risk", "High risk")
    for (g in levels) {
      ii <- which(group == g)
      d <- data.frame(time = time[ii], event = event[ii])
      fit <- survival::survfit(survival::Surv(time, event) ~ 1, data = d,
                               conf.type = "log-log", conf.int = 0.95)
      ss <- summary(fit, times = h, extend = TRUE)
      sv <- if (length(ss$surv)) as.numeric(ss$surv[1]) else NA_real_
      lower_s <- if (length(ss$lower)) as.numeric(ss$lower[1]) else NA_real_
      upper_s <- if (length(ss$upper)) as.numeric(ss$upper[1]) else NA_real_
      support <- max(d$time) >= h || (is.finite(sv) && sv <= .Machine$double.eps)
      if (!support) sv <- lower_s <- upper_s <- NA_real_
      # At KM boundary probabilities the usual log-log interval may be undefined.
      # Preserve that uncertainty instead of manufacturing a 0-width interval.
      note <- if (!support) "Last observation precedes the horizon and KM remains positive; no tail extrapolation" else if (!is.finite(lower_s) || !is.finite(upper_s)) "Analytic KM confidence interval is undefined at the boundary" else "KM and log-log analytic 95% confidence intervals; no bootstrap"
      if (ng < 3L) note <- paste0(note, "; tied or constant risk, actual groups: ", ng, "group")
      k <- k + 1L
      rows[[k]] <- data.frame(
        dataset = "external_validation", models = model, time_months = h,
        risk_group = labels[match(g, levels)], risk_group_index = g, actual_groups = ng,
        group_n = length(ii), group_total_events = sum(d$event),
        events_before_horizon = sum(d$event == 1 & d$time <= h), at_risk_at_horizon = sum(d$time >= h),
        mean_predicted_risk = mean(risk[ii]), minimum_predicted_risk = min(risk[ii]), maximum_predicted_risk = max(risk[ii]),
        KM_event_probability = 1 - sv, KM_CI_lower = 1 - upper_s, KM_CI_upper = 1 - lower_s,
        last_observation_months = max(d$time), sufficient_time_support = support, notes = note,
        check.names = FALSE, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

v2r_png <- function(path, fun, width = 2200, height = 1400) {
  open_png(path, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  fun()
  invisible(path)
}

v2r_palette <- function(n) {
  base <- c("#2667A8", "#16877B", "#B87820", "#9A4E9F", "#BF4B45", "#637D4D", "#535E8D")
  if (n <= length(base)) head(base, n) else grDevices::colorRampPalette(base)(n)
}

# English display labels only; stored model names and all tables remain unchanged.
v2r_model_labels <- function(models) {
  map <- c("CM" = "CM ensemble", "RM" = "RM ensemble", "CRM" = "CRM",
           "JointEN" = "Simple joint EN", "BestSingle" = "Best single",
           "Clinical ensemble CM" = "CM ensemble", "Radiomic ensemble RM" = "RM ensemble",
           "Best clinical model CM" = "CM", "Best radiomic model RM" = "RM",
           "Simple joint EN" = "Simple joint EN", "Joint ensemble CRM" = "CRM",
           "Best single model" = "Best single")
  labels <- unname(map[as.character(models)])
  missing <- is.na(labels)
  ascii <- !grepl("[^ -~]", as.character(models))
  labels[missing & ascii] <- as.character(models)[missing & ascii]
  unresolved <- is.na(labels)
  labels[unresolved] <- paste("Model", match(as.character(models)[unresolved], unique(as.character(models))))
  labels
}

v2r_plot_comparison <- function(metrics, path) {
  d <- metrics[metrics$dataset == "external_validation", , drop = FALSE]
  cols <- v2r_palette(nrow(d))
  v2r_png(path, function() {
    graphics::par(mfrow = c(1, 2), mar = c(4.8, 9.8, 4.1, 2.1), oma = c(2.6, 0, 2.5, 0),
                  cex = 1.05, las = 1)
    for (metric in c("IBS", "C_index")) {
      v <- d[[metric]]
      xmax <- if (metric == "C_index") 1.12 else max(0.05, v[is.finite(v)], na.rm = TRUE) * 1.25
      bars <- graphics::barplot(ifelse(is.finite(v), v, 0), horiz = TRUE, names.arg = v2r_model_labels(d$models),
                                col = cols, border = NA, xlim = c(0, xmax), cex.names = 1,
                                xlab = if (metric == "IBS") "IBS (0-36 months)" else "Harrell C-index",
                                main = if (metric == "IBS") "Prediction error (lower is better)" else "Discrimination (higher is better)")
      labels <- ifelse(is.finite(v), sprintf("%.3f", v), "Not estimable")
      graphics::text(ifelse(is.finite(v), v, 0) + xmax * 0.025, bars, labels, adj = 0, cex = 1.05)
      if (metric == "C_index") graphics::abline(v = 0.5, lty = 3, col = "#8F969E")
      graphics::box(bty = "l", col = "#86919A")
    }
    graphics::mtext("External validation of fixed models", outer = TRUE, side = 3, line = .5, cex = 1.4, font = 2)
    graphics::mtext("External data are used for evaluation only. C-index ranks 36-month risks using all available follow-up.", outer = TRUE, side = 1, line = .6, cex = .86)
  }, width = 2600, height = 1350)
}

v2r_plot_auc <- function(metrics, path) {
  d <- metrics[metrics$dataset == "external_validation", , drop = FALSE]
  vals <- rbind(d$AUC_12, d$AUC_36)
  v2r_png(path, function() {
    graphics::par(mar = c(4.8, 10, 4.8, 3.6), oma = c(4.8, 0, 0, 0), las = 1, cex = 1.1)
    bars <- graphics::barplot(ifelse(is.finite(vals), vals, 0), horiz = TRUE, beside = TRUE,
                              names.arg = v2r_model_labels(d$models), col = c("#2667A8", "#B87820"), border = NA,
                              xlim = c(0, 1.13), xlab = "Cumulative/dynamic time-dependent AUC (IPCW)",
                              main = "External validation: discrimination at 12 and 36 months")
    graphics::abline(v = .5, lty = 3, col = "#8F969E")
    graphics::text(ifelse(is.finite(vals), vals, 0) + .025, bars,
                   labels = ifelse(is.finite(vals), sprintf("%.3f", vals), "Not estimable"), adj = 0, cex = .95)
    # A separate footer keeps the legend clear of every bar and numeric label.
    graphics::par(fig = c(0, 1, 0, .10), mar = rep(0, 4), oma = rep(0, 4), new = TRUE)
    graphics::plot.new()
    graphics::legend("top", legend = c("12 months", "36 months"), fill = c("#2667A8", "#B87820"),
                     border = NA, bty = "n", horiz = TRUE, inset = .02, cex = 1)
    graphics::text(.5, .12, "Censoring is handled by inverse probability weights. No retuning uses external validation results.", cex = .8)
  }, width = 2200, height = max(1200, 230 * nrow(d)))
}

v2r_plot_brier <- function(curves, path) {
  cohorts <- unique(curves$dataset); models <- unique(curves$models)
  colors <- stats::setNames(v2r_palette(length(models)), models)
  ymax <- max(curves$Brier_score, na.rm = TRUE) * 1.15
  if (!is.finite(ymax) || ymax <= 0) ymax <- .1
  v2r_png(path, function() {
    graphics::par(mfrow = c(1, length(cohorts)), mar = c(4.7, 5.0, 3.5, 1.4),
                  oma = c(4.5, 0, 2.5, 0), las = 1, cex = 1.05)
    for (cohort in cohorts) {
      d <- curves[curves$dataset == cohort, , drop = FALSE]
      graphics::plot(range(d$time_months), c(0, ymax), type = "n", xlab = "Follow-up time (months)",
                      ylab = "IPCW Brier score (lower is better)",
                      main = if (cohort == "development_OOF") "Development OOF (used to fit weights)" else "Fixed models: external validation")
      graphics::grid(col = "#E5E9ED", lty = 1)
      for (model in models) {
        q <- d[d$models == model, , drop = FALSE]
        if (nrow(q)) graphics::lines(q$time_months, q$Brier_score, col = colors[model], lwd = 2.4)
      }
    }
    graphics::mtext("Prediction error over follow-up", side = 3, outer = TRUE, line = .5, cex = 1.35, font = 2)
    graphics::par(fig = c(0, 1, 0, .10), mar = rep(0, 4), oma = rep(0, 4), new = TRUE)
    graphics::plot.new()
    graphics::legend("center", legend = v2r_model_labels(models), col = colors, lwd = 2.5,
                     ncol = min(3, length(models)), bty = "n", cex = .95)
  }, width = 2500, height = 1350)
}

v2r_plot_calibration <- function(calibration, horizon, path) {
  d <- calibration[calibration$time_months == horizon, , drop = FALSE]
  models <- unique(d$models); nc <- min(3L, length(models)); nr <- ceiling(length(models) / nc)
  model_labels <- stats::setNames(v2r_model_labels(models), models)
  cols <- c("#2667A8", "#B87820", "#BF4B45")
  limit <- max(.30, d$mean_predicted_risk, d$KM_event_probability, d$KM_CI_upper, na.rm = TRUE)
  limit <- min(1, ceiling(limit * 1.08 / .1) * .1)
  v2r_png(path, function() {
    graphics::par(mfrow = c(nr, nc), mar = c(4.7, 4.9, 3.0, 1.0),
                  oma = c(3.0, .5, 3.0, .5), las = 1, cex = 1.05)
    for (model in models) {
      q <- d[d$models == model, , drop = FALSE]
      graphics::plot(c(0, limit), c(0, limit), type = "n", xlab = "Mean predicted risk",
                      ylab = "KM observed event probability", main = model_labels[model], xaxs = "i", yaxs = "i")
      graphics::grid(col = "#E7EBEF", lty = 1)
      graphics::abline(a = 0, b = 1, lty = 2, col = "#7E8791", lwd = 1.5)
      for (j in seq_len(nrow(q))) {
        color <- if (q$actual_groups[j] == 1) "#16877B" else if (q$actual_groups[j] == 2) cols[c(1, 3)[q$risk_group_index[j]]] else cols[q$risk_group_index[j]]
        if (is.finite(q$KM_event_probability[j])) {
          if (is.finite(q$KM_CI_lower[j]) && is.finite(q$KM_CI_upper[j])) {
            graphics::segments(q$mean_predicted_risk[j], q$KM_CI_lower[j], q$mean_predicted_risk[j], q$KM_CI_upper[j], col = color, lwd = 1.6)
            half <- limit * .012
            graphics::segments(q$mean_predicted_risk[j] - half, c(q$KM_CI_lower[j], q$KM_CI_upper[j]),
                                q$mean_predicted_risk[j] + half, c(q$KM_CI_lower[j], q$KM_CI_upper[j]), col = color, lwd = 1.6)
          }
          graphics::points(q$mean_predicted_risk[j], q$KM_event_probability[j], pch = 21, bg = color, col = "white", cex = 1.5)
        }
      }
      if (any(!q$sufficient_time_support)) graphics::mtext("Some groups lack follow-up; no extrapolation", side = 3, line = .15, cex = .70, col = "#965424")
    }
    legend_drawn <- FALSE
    while (graphics::par("mfg")[1] * nc - (nc - graphics::par("mfg")[2]) < nr * nc) {
      graphics::plot.new()
      if (!legend_drawn) graphics::legend("center", legend = c("Low risk", "Intermediate risk", "High risk", "Constant predictions: one group", "Dashed line: ideal calibration"),
                       pch = c(21, 21, 21, 21, NA), pt.bg = c(cols, "#16877B", NA),
                       col = c(rep("white", 4), "#7E8791"), lty = c(NA, NA, NA, NA, 2),
                       bty = "n", cex = 1)
      legend_drawn <- TRUE
    }
    graphics::mtext(paste0("External validation: grouped calibration at ", horizon, " months"), outer = TRUE, side = 3, line = .8, cex = 1.4, font = 2)
    graphics::mtext(c("Points show group means; bars show analytic KM 95% confidence intervals.",
                      "Tied risks remain together. Group sizes, events and numbers at risk are in the calibration table."),
                    outer = TRUE, side = 1, line = c(.35, 1.35), cex = .86)
  }, width = max(1500, nc * 900), height = max(1100, nr * 850))
}

v2r_validate <- function(bundle) {
  required <- c('train','external','times','outer_results','oof','external_predictions','final','dict')
  if (!all(required %in% names(bundle))) stop('Second-round report lacks fields: ', paste(setdiff(required,names(bundle)),collapse=', '))
  times <- as.numeric(bundle$times); n <- length(bundle$train$time)
  if (!identical(times,as.numeric(0:36))) stop('Second-round report requires the monthly grid 0-36')
  models <- c('CM','RM','CRM','JointEN','BestSingle')
  check_preds <- function(preds,nn,where) {
    if (!setequal(names(preds),models)||anyDuplicated(names(preds))) stop(where,'Model names differ')
    for (m in models) {
      z <- as.matrix(preds[[m]])
      if (!identical(dim(z),c(as.integer(nn),length(times)))||any(!is.finite(z))) stop(where,'Unexpected prediction dimensions or values: ',m)
      if (any(z < -1e-8 | z > 1+1e-8)||any(apply(z,1,function(x)any(diff(x)>1e-6)))) stop(where,'Invalid survival curves: ',m)
    }
  }
  if (is.null(names(bundle$oof))||anyDuplicated(names(bundle$oof))) stop('Repeated OOF predictions require unique names R1/R2/...')
  for (nm in names(bundle$oof)) check_preds(bundle$oof[[nm]],n,nm)
  check_preds(bundle$external_predictions,length(bundle$external$time),'EXT')
  if (!is.null(bundle$apparent_predictions)) check_preds(bundle$apparent_predictions,n,'apparent')
  rows <- list()
  for (nm in names(bundle$oof)) {
    repetition <- as.integer(sub('^R','',nm))
    outer <- Filter(function(x)as.integer(x$rep)==repetition,bundle$outer_results)
    if (!length(outer)) stop(nm,'Missing outer results')
    seen <- integer(n)
    fold_ids <- vapply(outer,function(x)as.integer(x$fold),integer(1))
    if (anyDuplicated(fold_ids)) stop(nm,'Duplicate outer-fold identifiers')
    for (z in outer) {
      train <- as.integer(z$train_rows); test <- as.integer(z$test_rows)
      if (!length(test)||anyNA(c(train,test))||anyDuplicated(train)||anyDuplicated(test)||
          length(intersect(train,test))||!setequal(c(train,test),seq_len(n))) stop(nm,'Invalid outer training/test split')
      check_preds(z$predictions,length(test),paste(nm,z$fold))
      seen[test] <- seen[test]+1L
      err <- max(vapply(models,function(m)max(abs(as.matrix(z$predictions[[m]])-as.matrix(bundle$oof[[nm]][[m]])[test,,drop=FALSE])),numeric(1)))
      if (!is.finite(err)||err>1e-10) stop(nm,'Fold predictions disagree with OOF aggregation')
      rows[[length(rows)+1L]] <- data.frame(repeat_id=repetition,outer_fold=z$fold,training_rows=length(train),heldout_rows=length(test),
        heldout_events=sum(bundle$train$event[test]),training_test_disjoint=TRUE,max_fold_aggregate_difference=err,check.names=FALSE)
    }
    if (!all(seen==1L)) stop(nm,'Patients must be held out exactly once per repeat')
  }
  if (length(bundle$outer_results)!=nrow(do.call(rbind,rows))) stop('Outer results are missing from repeated OOF aggregation')
  do.call(rbind,rows)
}

v2r_metrics <- function(preds,cohort,times,cohort_name,repetition=NA_integer_,fold=NA_integer_) {
  g <- censor_fit(cohort$time,cohort$event)
  rows <- lapply(names(preds),function(m) {
    s <- evaluate_pred(as.matrix(preds[[m]]),cohort$time,cohort$event,times,g)
    data.frame(dataset=cohort_name,repeat_id=repetition,outer_fold=fold,models=m,sample_size=length(cohort$time),events=sum(cohort$event),
      IBS=s$IBS,C_index=s$C_index,AUC_12=s$AUC_12,AUC_36=s$AUC_36,Brier_12=s$Brier_12,Brier_36=s$Brier_36,
      check.names=FALSE)
  })
  do.call(rbind,rows)
}

v2r_repeated_summary <- function(metrics) {
  cols <- c('IBS','C_index','AUC_12','AUC_36','Brier_12','Brier_36')
  rows <- list()
  for (model in unique(metrics$models)) for (metric in cols) {
    d <- metrics[metrics$models==model,,drop=FALSE]; v <- d[[metric]]; ok <- is.finite(v); v <- v[ok]
    rows[[length(rows)+1L]] <- data.frame(models=model,metric=metric,planned_repeats=nrow(d),valid_repeats=length(v),
      mean=if(length(v))mean(v) else NA_real_,between_repeat_SD=if(length(v)>1)stats::sd(v) else NA_real_,
      min=if(length(v))min(v) else NA_real_,max=if(length(v))max(v) else NA_real_,
      notes='Same patients across repeated splits; SD/range describes split sensitivity, not independent-sample 95% confidence intervals',check.names=FALSE)
  }
  do.call(rbind,rows)
}

v2r_external_inference <- function(preds,cohort,times,metric_table) {
  models <- names(preds); metrics <- c('C_index','AUC_12','AUC_36','IBS','Brier_12','Brier_36')
  values <- lapply(metrics,function(m)stats::setNames(metric_table[[m]],metric_table$models));names(values)<-metrics
  ci <- v2r_cindex_inference(preds,cohort$time,cohort$event,times,values$C_index)
  auc <- list(AUC_12=v2r_auc_inference(preds,cohort$time,cohort$event,times,12,values$AUC_12),
              AUC_36=v2r_auc_inference(preds,cohort$time,cohort$event,times,36,values$AUC_36))
  rows <- checks <- differences <- list()
  for (model in models) for (metric in metrics) {
    estimate <- unname(values[[metric]][model]); variance <- NA_real_; method <- ''; reason <- ''
    analytic <- error <- NA_real_; valid <- FALSE
    if (metric=='C_index') {
      valid <- isTRUE(ci$valid[model])
      if(valid)variance<-ci$covariance[model,model]
      analytic<-if(!is.null(ci$point))unname(ci$point[model]) else NA_real_
      error<-if(!is.null(ci$point_error))unname(ci$point_error[model]) else NA_real_
      method<-'Harrell C-index; survival::concordance analytic IJ variance';reason<-ci$reason
    } else if (metric %in% names(auc)) {
      a<-auc[[metric]];valid<-isTRUE(a$valid[model]);item<-a$results[[model]]
      if(valid)variance<-stats::var(item$iid)/length(cohort$time)
      analytic<-if(!is.null(item$point))item$point else NA_real_;error<-if(!is.null(item$point_error))item$point_error else NA_real_
      method<-'Cumulative/dynamic AUC; timeROC marginal-KM iid analytic variance';reason<-if(!is.null(item))item$reason else a$reason
    } else reason<-'Point estimate only: no verified analytic variance matching the current truncated IPCW and integration definitions; no bootstrap'
    interval<-v2r_interval(estimate,variance,reason)
    rows[[length(rows)+1L]]<-data.frame(dataset='external_validation',models=model,metric=metric,estimate=estimate,SE=interval$se,
      CI95_lower=interval$lower,CI95_upper=interval$upper,method=method,notes=interval$status,
      interval_scope='Evaluation uncertainty for fixed models in this external sample; excludes full model-development uncertainty',check.names=FALSE)
    if(metric %in% c('C_index','AUC_12','AUC_36'))checks[[length(checks)+1L]]<-data.frame(
      models=model,metric=metric,primary_estimate=estimate,analytic_point_estimate=analytic,absolute_difference=error,check_passed=valid,notes=reason,check.names=FALSE)
  }
  for(metric in metrics) {
    delta<-unname(values[[metric]]['CRM']-values[[metric]]['JointEN']);variance<-NA_real_;method<-'';reason<-''
    if(metric=='C_index') {
      if(all(ci$valid[c('CRM','JointEN')] %in% TRUE))variance<-ci$covariance['CRM','CRM']+ci$covariance['JointEN','JointEN']-2*ci$covariance['CRM','JointEN']
      method<-'Paired linear contrast using IJ covariance';reason<-ci$reason
    } else if(metric %in% names(auc)) {
      a<-auc[[metric]];method<-'Paired timeROC iid-difference variance'
      if(all(a$valid[c('CRM','JointEN')] %in% TRUE)) {
        one<-a$results$CRM;two<-a$results$JointEN
        variance<-stats::var(one$iid-two$iid)/length(cohort$time)
        if(is.finite(variance)&&variance>1e-24) {
          cmp<-v2r_capture(timeROC::compare(one$fit,two$fit,adjusted=FALSE))
          j<-match(if(metric=='AUC_12')12 else 36,one$fit$times)
          official<-if(is.null(cmp$error))unname(cmp$value$p_values_AUC[j]) else NA_real_
          expected<-2*stats::pnorm(abs(delta)/sqrt(variance),lower.tail=FALSE)
          if(!is.finite(official)||abs(official-expected)>1e-6){variance<-NA_real_;reason<-'timeROC::compare verification failed'}
        }
      } else reason<-'timeROC point estimate or weighting conditions fail primary-metric verification; variance is not substituted'
    } else reason<-'IBS/Brier paired point estimates only; no verified analytic variance for the primary estimator and no bootstrap'
    interval<-v2r_interval(delta,variance,reason)
    differences[[length(differences)+1L]]<-data.frame(dataset='external_validation',metric=metric,CRM=unname(values[[metric]]['CRM']),
      JointEN=unname(values[[metric]]['JointEN']),difference_CRM_minus_JointEN=delta,difference_SE=interval$se,
      difference_CI95_lower=interval$lower,difference_CI95_upper=interval$upper,
      direction_favoring_CRM=if(metric %in% c('IBS','Brier_12','Brier_36'))'negative' else 'positive',method=method,notes=interval$status,check.names=FALSE)
  }
  list(intervals=do.call(rbind,rows),checks=do.call(rbind,checks),differences=do.call(rbind,differences))
}

v2r_weights_table <- function(x) {
  if(is.data.frame(x))return(v2r_flat_table(x))
  rows<-list()
  walk<-function(z,path='final') {
    if(is.numeric(z)&&length(z)) {
      keys<-names(z);if(is.null(keys))keys<-as.character(seq_along(z))
      rows[[length(rows)+1L]]<<-data.frame(combination=path,base_model=keys,weight=as.numeric(z),check.names=FALSE)
    } else if(is.list(z))for(i in seq_along(z))walk(z[[i]],paste(path,if(!is.null(names(z)))names(z)[i] else i,sep='/'))
  }
  walk(x)
  if(length(rows))do.call(rbind,rows) else data.frame(notes='No expandable weight records supplied',check.names=FALSE)
}

v2r_plot_repeat <- function(summary,path) {
  models<-unique(summary$models); colors<-v2r_palette(length(models))
  v2r_png(path,function() {
    graphics::par(mfrow=c(1,2),mar=c(4.8,9.7,3.5,1.5),oma=c(3,0,2.5,0),las=1)
    for(metric in c('IBS','C_index')) {
      d<-summary[summary$metric==metric,,drop=FALSE];d<-d[match(models,d$models),,drop=FALSE]
      rr<-range(c(d$min,d$max),na.rm=TRUE);pad<-max(diff(rr)*.15,.005);xx<-rr+c(-pad,pad)
      graphics::plot(xx,c(.5,length(models)+.5),type='n',yaxt='n',xlab=if(metric=='IBS')'IBS (lower is better)' else 'Harrell C-index (higher is better)',
        ylab='',main=if(metric=='IBS')'Prediction error' else 'Discrimination')
      graphics::axis(2,at=seq_along(models),labels=v2r_model_labels(models),tick=FALSE)
      graphics::abline(h=seq_along(models),col='#E7EBEF',lty=1)
      graphics::segments(d$min,seq_along(models),d$max,seq_along(models),col=colors,lwd=3)
      graphics::points(d$mean,seq_along(models),pch=21,bg=colors,col='white',cex=1.7)
    }
    graphics::mtext('Repeated nested validation: complete outer-test predictions',side=3,outer=TRUE,line=.5,cex=1.35,font=2)
    graphics::mtext('Points: mean across repeats. Lines: minimum to maximum across repeats, NOT confidence intervals.',side=1,outer=TRUE,line=.7,cex=.85)
  },width=2500,height=1300)
}

v2r_plot_external_ci <- function(intervals,path) {
  models<-unique(intervals$models);colors<-v2r_palette(length(models))
  v2r_png(path,function() {
    graphics::par(mfrow=c(1,3),mar=c(4.7,8.3,3.2,1.5),oma=c(3,0,2.5,0),las=1)
    for(metric in c('C_index','AUC_12','AUC_36')) {
      d<-intervals[intervals$metric==metric,,drop=FALSE];d<-d[match(models,d$models),,drop=FALSE]
      rr<-range(c(.5,d$estimate,d$CI95_lower,d$CI95_upper),na.rm=TRUE);xx<-rr+c(-.03,.03)
      graphics::plot(xx,c(.5,length(models)+.5),type='n',yaxt='n',xlab='Estimate and analytic 95% CI',ylab='',
        main=switch(metric,C_index='Harrell C-index',AUC_12='AUC at 12 months',AUC_36='AUC at 36 months'))
      graphics::axis(2,at=seq_along(models),labels=v2r_model_labels(models),tick=FALSE)
      graphics::abline(h=seq_along(models),col='#E7EBEF');graphics::abline(v=.5,col='#8F969E',lty=3)
      ok<-is.finite(d$CI95_lower)&is.finite(d$CI95_upper)
      graphics::segments(d$CI95_lower[ok],which(ok),d$CI95_upper[ok],which(ok),col=colors[ok],lwd=2.5)
      graphics::points(d$estimate,seq_along(models),pch=21,bg=colors,col='white',cex=1.7)
    }
    graphics::mtext('External evaluation of frozen models',side=3,outer=TRUE,line=.5,cex=1.4,font=2)
    graphics::mtext('Pointwise intervals are conditional on fitted models. This cohort was previously inspected in version 1.',side=1,outer=TRUE,line=.7,cex=.87)
  },width=3300,height=1400)
}

v2r_plot_curves <- function(curves,path) {
  models<-unique(curves$models);colors<-stats::setNames(v2r_palette(length(models)),models)
  v2r_png(path,function() {
    graphics::par(mfrow=c(1,2),mar=c(4.7,5,3.3,1.5),oma=c(5,0,2,0),las=1)
    ymax<-max(curves$Brier_score,na.rm=TRUE)*1.1
    for(cohort in c('repeated_nested_outer','external_validation')) {
      d<-curves[curves$dataset==cohort,,drop=FALSE]
      graphics::plot(c(0,36),c(0,ymax),type='n',xlab='Follow-up time (months)',ylab='IPCW Brier score',
        main=if(cohort=='repeated_nested_outer')'Outer-test error: mean across repeats' else 'External evaluation: frozen models')
      graphics::grid(col='#E7EBEF',lty=1)
      for(m in models) {
        z<-d[d$models==m,,drop=FALSE];zz<-stats::aggregate(Brier_score~time_months,data=z,FUN=mean)
        graphics::lines(zz$time_months,zz$Brier_score,col=colors[m],lwd=2.5)
      }
    }
    graphics::par(fig=c(0,1,0,.12),mar=rep(0,4),oma=rep(0,4),new=TRUE);graphics::plot.new()
    graphics::legend('center',legend=v2r_model_labels(models),col=colors,lwd=2.5,ncol=3,bty='n',cex=.95)
  },width=2700,height=1400)
}

v2_write_reports <- function(bundle) {
  checks<-v2r_validate(bundle);times<-as.numeric(bundle$times)
  repeated<-do.call(rbind,lapply(names(bundle$oof),function(nm)v2r_metrics(bundle$oof[[nm]],bundle$train,times,'repeated_nested_outer',as.integer(sub('^R','',nm)))))
  fold_metrics<-do.call(rbind,lapply(bundle$outer_results,function(z) {
    cohort<-list(time=bundle$train$time[z$test_rows],event=bundle$train$event[z$test_rows])
    v2r_metrics(z$predictions,cohort,times,'outer_single_fold',z$rep,z$fold)
  }))
  summary<-v2r_repeated_summary(repeated)
  external<-v2r_metrics(bundle$external_predictions,bundle$external,times,'external_validation')
  inference<-v2r_external_inference(bundle$external_predictions,bundle$external,times,external)
  apparent<-if(!is.null(bundle$apparent_predictions))v2r_metrics(bundle$apparent_predictions,bundle$train,times,'apparent_full400') else data.frame(notes='No apparent predictions supplied',check.names=FALSE)
  calibration<-do.call(rbind,lapply(names(bundle$external_predictions),function(m)v2r_calibration(bundle$external_predictions[[m]],bundle$external$time,bundle$external$event,times,m)))
  repeat_differences<-do.call(rbind,lapply(sort(unique(repeated$repeat_id)),function(r) {
    d<-repeated[repeated$repeat_id==r,,drop=FALSE]
    do.call(rbind,lapply(c('IBS','C_index','AUC_12','AUC_36'),function(metric)data.frame(repeat_id=r,metric=metric,
      CRM=d[d$models=='CRM',metric],JointEN=d[d$models=='JointEN',metric],difference_CRM_minus_JointEN=d[d$models=='CRM',metric]-d[d$models=='JointEN',metric],check.names=FALSE)))
  }))
  curves<-risks<-censoring<-list();allsets<-c(bundle$oof,list(external_validation=bundle$external_predictions))
  if(!is.null(bundle$apparent_predictions))allsets$apparent_fit<-bundle$apparent_predictions
  for(nm in names(allsets)) {
    is_ext<-nm=='external_validation';is_app<-nm=='apparent_fit';cohort<-if(is_ext)bundle$external else bundle$train
    dataset<-if(is_ext)'external_validation' else if(is_app)'apparent_full400' else 'repeated_nested_outer'
    repnum<-if(is_ext||is_app)NA_integer_ else as.integer(sub('^R','',nm));ids<-v2r_research_ids(cohort,if(is_ext)'EXT' else 'DEV')
    dg<-censor_diagnostics(cohort$time,cohort$event,times)
    censoring[[length(censoring)+1L]]<-data.frame(dataset=dataset,repeat_id=repnum,outer_fold=NA_integer_,dg,check.names=FALSE)
    for(m in names(allsets[[nm]])) {
      pred<-as.matrix(allsets[[nm]][[m]]);sc<-evaluate_pred(pred,cohort$time,cohort$event,times)
      curves[[length(curves)+1L]]<-data.frame(dataset=dataset,repeat_id=repnum,models=m,time_months=times,Brier_score=sc$brier,check.names=FALSE)
      risks[[length(risks)+1L]]<-data.frame(dataset=dataset,repeat_id=repnum,models=m,research_id=ids,followup_months=cohort$time,event=cohort$event,
        predicted_risk_12m=1-pred[,match(12,times)],predicted_risk_36m=1-pred[,match(36,times)],check.names=FALSE)
    }
  }
  for(z in bundle$outer_results) {
    dg<-censor_diagnostics(bundle$train$time[z$test_rows],bundle$train$event[z$test_rows],times)
    censoring[[length(censoring)+1L]]<-data.frame(dataset='outer_single_fold',repeat_id=z$rep,outer_fold=z$fold,dg,check.names=FALSE)
  }
  curves<-do.call(rbind,curves);risks<-do.call(rbind,risks);censoring<-do.call(rbind,censoring)
  tables<-list(pooled_outer_metrics_by_repeat=repeated,outer_fold_metrics=fold_metrics,between_repeat_summary=summary,within_repeat_CRM_EN_difference=repeat_differences,
    external_point_estimates=external,external_analytic_CI=inference$intervals,external_CRM_EN_differences=inference$differences,
    external_analytic_checks=inference$checks,external_grouped_calibration=calibration,apparent_metrics=apparent,
    ensemble_weights=v2r_weights_table(bundle$final$weights),variable_dictionary=v2r_flat_table(bundle$dict),
    fold_prediction_checks=checks,censoring_weight_diagnostics=censoring,Brier_time_curves=curves,private_patient_risks=risks)
  paths<-character()
  for(nm in names(tables)) {
    path<-file.path(DIRS$tables,paste0('round2_',nm,'.csv'));write_table(tables[[nm]],path);paths<-c(paths,path)
  }
  workbook<-file.path(DIRS$tables,'round2_nested_validation_CI.xlsx');save_workbook(tables,workbook);paths<-c(paths,workbook)
  if(!isFALSE(getOption('v2.report.plots',TRUE))) {
    figs<-c(file.path(DIRS$figs,'round2_nested_validation_variation.png'),file.path(DIRS$figs,'round2_external_discrimination_CI.png'),
      file.path(DIRS$figs,'round2_internal_external_Brier_curves.png'),file.path(DIRS$figs,'round2_external_12m_calibration_CI.png'),
      file.path(DIRS$figs,'round2_external_36m_calibration_CI.png'),file.path(DIRS$figs,'round2_external_IBS_Cindex.png'))
    v2r_plot_repeat(summary,figs[1]);v2r_plot_external_ci(inference$intervals,figs[2]);v2r_plot_curves(curves,figs[3])
    v2r_plot_calibration(calibration,12,figs[4]);v2r_plot_calibration(calibration,36,figs[5]);v2r_plot_comparison(external,figs[6]);paths<-c(paths,figs)
  }
  explanation<-c('results_readme_v2',paste0('Generated: ',format(Sys.time(),'%Y-%m-%d %H:%M:%S')),'',
    paste0('Development cohort',length(bundle$train$time),'patients, events:',sum(bundle$train$event),'patients; external cohort:',length(bundle$external$time),'patients, events:',sum(bundle$external$event),'patients.'),
    '1. Primary internal metrics pool outer held-out predictions within each repeat. Each patient is held out once per repeat. Preprocessing, selection, tuning and ensembling remain within the corresponding outer training subset. Training/test separation and prediction aggregation are checked.',
    '2. Fold-level metrics are diagnostic. Their average differs from pooled-cohort metrics because test patients and censoring differ. Across-repeat SD and range describe split sensitivity, not 95% confidence intervals. Overlapping folds and repeated patients are not independent samples for ordinary standard errors or t intervals.',
    '3. Apparent performance on all 400 development patients reuses fitting patients and is expected to be optimistic. It is not independent validation. Final models are refitted on all development patients.',
    '4. The second-round algorithms, search ranges and resource allocation were informed by first-round exploration of all 400 patients. Correct outer-fold separation does not make this a wholly data-naive confirmation. First-round OOF predictions informed ensemble weights, so their metrics are not directly comparable to second-round full-pipeline outer validation as evidence of algorithm superiority.',
    '5. The 126 external patients had already been inspected during the first round. Second-round external metrics are computed after final freezing and do not tune that round, but this is not a previously untouched cohort. Independent confirmation requires new patients.',
    '6. CM and RM are clinical and radiomic ensembles; CRM combines modalities; JointEN is a simple joint elastic-net model; BestSingle is selected within training. Selected configurations may differ across outer folds.',
    '7. IBS is the trapezoidal average of monthly IPCW Brier scores over 0-36 months; lower is better. C-index ranks 36-month risk using all follow-up. Horizon-specific cumulative/dynamic IPCW AUC is higher when discrimination improves. Discrimination does not establish calibration.',
    '8. External C-index uses survival::concordance analytic IJ variance; AUC uses timeROC marginal-KM iid variance. Paired differences use within-patient covariance or iid-difference variance. Analytic estimates must match primary metrics within 1e-7; AUC also checks the IPCW 0.05 floor. Failed checks retain point estimates without intervals.',
    '9. Analytic 95% intervals are pointwise asymptotic normal intervals without multiplicity adjustment or forced truncation to [0,1]. They quantify evaluation uncertainty conditional on fixed models, not the full uncertainty of selection, tuning, fitting and ensembling. This historical module does not attach conditional analytic intervals to internal OOF metrics.',
    '10. No bootstrap is performed. This historical module has no verified analytic IBS/Brier variance matching its truncated IPCW and integration definitions, so it reports their point estimates only. It does not substitute intervals for different estimators or zero-width intervals.',
    '11. Grouped calibration uses KM estimates with log-log analytic 95% intervals. Tied risks remain together, possibly yielding fewer than three groups. Unsupported tails are not extrapolated and undefined boundary intervals remain missing. Display groups do not recalibrate the model.',
    '12. This module evaluates fixed predictions without fitting, selection or weight updates. Figures, filenames and tables in this public adaptation use English. Patient outputs use research IDs and remain private.',
    '', 'External fixed-model metrics in supplied order, without reselection by external performance:',capture.output(print(external,row.names=FALSE,digits=4)),
    '', 'Method references:',
    'survival::concordance IJ variance and covariance; timeROC::timeROC and timeROC::compare iid implementations; survival::survfit log-log confidence intervals.',
    'https://scikit-survival.readthedocs.io/en/stable/user_guide/evaluating-survival-models.html',
    'https://www.bmj.com/content/384/bmj-2023-074820')
  readme<-file.path(dirname(DIRS$tables),'results_readme_v2.txt');write_utf8(explanation,readme);paths<-c(paths,readme)
  session<-file.path(DIRS$logs,'report_session_info_v2.txt');write_utf8(capture.output(utils::sessionInfo()),session);paths<-c(paths,session)
  result<-list(tables=tables,metrics=repeated,external_metrics=external,summary=summary,calibration=calibration,inference=inference,files=paths)
  invisible(result)
}

# Synthetic only. No source patient CSV or fitted real models are read.
v2_report_smoke <- function(base=file.path(tempdir(),'v2_report_smoke'),plots=FALSE) {
  old_dirs<-DIRS;old_plots<-getOption('v2.report.plots');on.exit({assign('DIRS',old_dirs,.GlobalEnv);options(v2.report.plots=old_plots)},add=TRUE)
  assign('DIRS',list(tables=file.path(base,'tables'),figs=file.path(base,'figures'),logs=file.path(base,'logs')),.GlobalEnv)
  invisible(lapply(DIRS,dir.create,recursive=TRUE,showWarnings=FALSE));options(v2.report.plots=plots)
  set.seed(202611171L);times<-0:36
  make<-function(n,prefix) {
    eta<-rnorm(n,0,.7);ft<-rexp(n,exp(eta)/55);ct<-runif(n,25,95)
    co<-list(time=pmin(ft,ct),event=as.integer(ft<=ct),id=sprintf('%s_%03d',prefix,seq_len(n)))
    p<-exp(-outer(exp(eta)/55,times));noisy<-exp(-outer(exp(eta+rnorm(n,0,.4))/55,times))
    list(cohort=co,predictions=list(CM=p^.8,RM=noisy^1.1,CRM=.7*p+.3*noisy,JointEN=p,BestSingle=noisy))
  }
  a<-make(150,'DEV');b<-make(120,'EXT');oof<-outer<-list()
  for(r in 1:3) {
    folds<-make_folds(a$cohort$event,3,20261117+r)
    preds<-lapply(a$predictions,function(p)p^(1+(r-2)*.05));oof[[paste0('R',r)]]<-preds
    for(f in 1:3) {
      te<-which(folds==f);tr<-which(folds!=f)
      outer[[length(outer)+1L]]<-list(rep=r,fold=f,train_rows=tr,test_rows=te,predictions=lapply(preds,function(p)p[te,,drop=FALSE]),weights=c(a=.7,b=.3),selection=list())
    }
  }
  bundle<-list(train=a$cohort,external=b$cohort,times=times,outer_results=outer,oof=oof,external_predictions=b$predictions,
    apparent_predictions=a$predictions,final=list(weights=list(CRM=c(a=.7,b=.3)),models=list(),selection=list()),
    dict=data.frame(feature='C001',original='synthetic_variable',variable='synthetic_variable',kind='continuous'))
  result<-v2_write_reports(bundle)
  stopifnot(nrow(result$metrics)==15,nrow(result$tables$outer_fold_metrics)==45,nrow(result$summary)==30,
    all(file.exists(result$files)),all(result$inference$checks$check_passed),
    all(is.na(result$inference$intervals$CI95_lower[result$inference$intervals$metric %in% c('IBS','Brier_12','Brier_36')])))
  bad<-bundle;bad$outer_results[[1]]$test_rows[1]<-bad$outer_results[[1]]$train_rows[1]
  stopifnot(inherits(try(v2r_validate(bad),silent=TRUE),'try-error'))
  tied<-b$predictions;tied$CRM<-tied$JointEN
  mt<-v2r_metrics(tied,b$cohort,times,'external_validation');zero<-v2r_external_inference(tied,b$cohort,times,mt)$differences
  stopifnot(all(abs(zero$difference_CRM_minus_JointEN)<1e-12),all(is.na(zero$difference_CI95_lower)))
  cat('V2_REPORT_SMOKE_OK\n',base,'\n');invisible(result)
}
