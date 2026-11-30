# Survival model adapters. Inputs must already have training-only preprocessing.
# Every prediction is P(T > t), not an uncalibrated ranking score.
# This module performs no resampling, feature selection or hyperparameter selection.

ma_or <- function(x, y) if (is.null(x)) y else x

model_catalog <- function() {
  ids <- c("Cox", "Ridge", "EN", "CoxBoost", "RSF", "GBM_Cox",
           "XGB_Cox", "XGB_AFT", "AFT", "MSR_RF", "ExtraTrees",
           "BGLM_Cox", "SurvivalSVM", "DeepSurv")
  packages <- c("survival", "glmnet", "glmnet", "CoxBoost", "ranger", "gbm",
                "xgboost", "xgboost", "survival", "ranger", "ranger",
                "mboost", "survivalsvm", "base")
  labels <- c("Multivariable Cox", "Ridge Cox", "Elastic-net Cox", "Likelihood boosting Cox", "Random survival forest",
              "Gradient-boosted Cox", "XGBoost-Cox", "XGBoost-AFT", "Parametric survival AFT",
              "Maximally selected rank survival forest", "Extremely randomized survival trees", "Linear gradient-boosted Cox",
              "Survival SVM with within-training Cox calibration", "Neural Cox with two hidden layers")
  notes <- c("Breslow ties and baseline hazard", "glmnet alpha=0", "Includes the alpha=1 LASSO endpoint; no separate LASSO algorithm",
             "CoxBoost; training-set Breslow baseline", "ranger logrank splitting", "gbm coxph; training-set Breslow baseline",
             "survival:cox; training-set Breslow baseline", "survival:aft; fitted error distribution",
             "survreg Weibull/exponential/log-normal/log-logistic", "ranger maxstat splitting", "ranger extratrees splitting",
             "mboost::glmboost with CoxPH; not a Bayesian model", "Ranking SVM followed by a univariable Cox probability mapping fitted within training data",
             "Pure-R two-hidden-layer tanh neural Cox; Breslow partial likelihood + L2 + full-batch Adam; fixed epochs without additional internal CV")
  data.frame(id = ids, label = labels, package = packages,
             available = vapply(packages, requireNamespace, logical(1), quietly = TRUE),
             note = notes, stringsAsFactors = FALSE)
}

ma_grid <- function(...) {
  z <- expand.grid(..., KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  lapply(seq_len(nrow(z)), function(i) as.list(z[i, , drop = FALSE]))
}

model_grid <- function(id, p, n_events, stage = "coarse", best = NULL) {
  if (!id %in% model_catalog()$id) stop("Unknown model id: ", id)
  if (stage == "fine" && !is.null(best)) {
    out <- list(best)
    add <- function(key, values) {
      for (v in values) { z <- best; z[[key]] <- v; out[[length(out) + 1L]] <<- z }
    }
    if (id %in% c("Ridge", "EN")) {
      add("lambda", best$lambda * c(0.5, 0.75, 1.5, 2))
      if (id == "EN") add("alpha", unique(pmin(1, pmax(0.05, best$alpha + c(-0.15, 0.15)))))
    } else if (id %in% c("RSF", "MSR_RF", "ExtraTrees")) {
      add("mtry_fraction", unique(pmin(1, pmax(1 / p, best$mtry_fraction * c(0.65, 1.4)))))
      add("min_node", unique(pmax(3L, as.integer(best$min_node * c(0.6, 1.6)))))
      out <- lapply(out, function(z) { z$num_trees <- 700L; z })
    } else if (id == "CoxBoost") {
      add("steps", as.integer(pmax(20, best$steps * c(0.6, 1.5))))
      add("penalty_factor", best$penalty_factor * c(0.5, 2))
    } else if (id %in% c("GBM_Cox", "XGB_Cox", "XGB_AFT")) {
      add("trees", as.integer(best$trees * c(0.65, 1.5)))
      add("depth", unique(pmax(1L, best$depth + c(-1L, 1L))))
      add("learning_rate", best$learning_rate * 0.65)
    } else if (id == "BGLM_Cox") {
      add("mstop", as.integer(best$mstop * c(0.6, 1.5, 2)))
      add("nu", best$nu * 0.6)
    } else if (id == "SurvivalSVM") {
      add("gamma", best$gamma * c(0.3, 0.6, 2, 4))
    } else if (id == "DeepSurv") {
      add("l2", best$l2 * c(0.3, 3))
      add("epochs", as.integer(best$epochs * c(0.6, 1.5)))
      add("learning_rate", best$learning_rate * 0.5)
    }
    keys <- vapply(out, function(z) paste(names(z), unlist(z), collapse = "|"), character(1))
    return(out[!duplicated(keys)][seq_len(min(6L, sum(!duplicated(keys))))])
  }
  switch(id,
    Cox = list(list(ties = "breslow")),
    Ridge = ma_grid(lambda = c(0.003, 0.01, 0.03, 0.1, 0.3, 1), alpha = 0),
    EN = ma_grid(alpha = c(0.1, 0.5, 0.9, 1), lambda = c(0.02, 0.1)),
    CoxBoost = ma_grid(steps = c(100L, 300L, 600L), penalty_factor = c(0.5, 2)),
    RSF = ma_grid(mtry_fraction = if (p > 80) c(sqrt(p) / p, 0.25, 0.5, 1) else c(0.25, 0.5, 1),
                  min_node = c(5L, 15L), num_trees = 400L),
    MSR_RF = ma_grid(mtry_fraction = if (p > 80) c(sqrt(p) / p, 0.25, 0.5, 1) else c(0.25, 0.5, 1),
                     min_node = c(5L, 15L), num_trees = 400L),
    ExtraTrees = ma_grid(mtry_fraction = if (p > 80) c(sqrt(p) / p, 0.25, 0.5, 1) else c(0.25, 0.5, 1),
                         min_node = c(5L, 15L), num_trees = 400L),
    GBM_Cox = ma_grid(trees = c(300L, 800L), depth = c(1L, 2L, 3L), learning_rate = 0.03),
    XGB_Cox = ma_grid(trees = c(150L, 450L), depth = c(1L, 2L, 3L), learning_rate = 0.03),
    XGB_AFT = ma_grid(trees = c(150L, 450L), depth = c(1L, 2L), learning_rate = 0.03,
                      distribution = c("normal", "logistic"), scale = 1),
    AFT = ma_grid(distribution = c("weibull", "exponential", "lognormal", "loglogistic")),
    BGLM_Cox = ma_grid(mstop = c(100L, 300L, 600L), nu = c(0.05, 0.1)),
    SurvivalSVM = ma_grid(gamma = c(0.01, 0.1, 1), kernel = c("lin_kernel", "rbf_kernel")),
    DeepSurv = ma_grid(hidden = c(8L, 16L), l2 = c(0.01, 0.1),
                       epochs = 500L, learning_rate = 0.005)
  )
}

ma_matrix <- function(x) {
  x <- as.matrix(x)
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x))) stop("x must be a finite numeric matrix")
  if (!nrow(x) || !ncol(x)) stop("At least one row and one predictor are required")
  storage.mode(x) <- "double"
  x
}

ma_prepare_new <- function(object, newx) {
  x <- ma_matrix(newx)
  if (!is.null(colnames(x)) && !is.null(object$original_names)) {
    if (!all(object$original_names %in% colnames(x))) stop("New data omit fitted features")
    x <- x[, object$original_names, drop = FALSE]
  }
  if (ncol(x) != object$p) stop("Wrong number of predictors")
  colnames(x) <- object$internal_names
  x
}

ma_frame <- function(x, time = NULL, event = NULL) {
  d <- as.data.frame(x, check.names = FALSE)
  if (!is.null(time)) { d$.time <- time; d$.event <- event }
  d
}

ma_baseline <- function(time, event, lp) {
  if (length(lp) != length(time) || any(!is.finite(lp))) stop("Invalid training risk scores")
  center <- mean(lp)
  eta <- pmax(-50, pmin(50, lp - center))
  tt <- sort(unique(time[event == 1L]))
  rr <- exp(eta)
  hh <- vapply(tt, function(t) sum(event[time == t]) / sum(rr[time >= t]), numeric(1))
  list(time = tt, cumhaz = cumsum(hh), center = center)
}

ma_step <- function(times, knots, values, initial = 0) {
  ix <- findInterval(times, knots)
  c(initial, values)[ix + 1L]
}

ma_ph_survival <- function(lp, baseline, times) {
  h <- ma_step(times, baseline$time, baseline$cumhaz)
  eta <- pmax(-50, pmin(50, as.numeric(lp) - baseline$center))
  exp(-outer(exp(eta), h))
}

ma_valid_survival <- function(s, n, times) {
  s <- matrix(as.numeric(s), nrow = n, ncol = length(times))
  if (any(!is.finite(s))) stop("Nonfinite survival probabilities")
  if (any(s < -1e-7 | s > 1 + 1e-7)) stop("Invalid survival probability range")
  s[] <- pmin(1, pmax(0, s))
  if (length(times) > 1L) {
    oo <- order(times)
    for (i in seq_len(n)) s[i, oo] <- cummin(s[i, oo])
  }
  colnames(s) <- as.character(times)
  s
}

# Exact Breslow negative partial log-likelihood and derivative with respect to eta.
# Matrix columns represent event-time risk sets. Ties use one shared denominator.
ma_risksets <- function(time, event) {
  tt <- sort(unique(time[event == 1L]))
  list(risk = outer(time, tt, `>=`) * 1,
       deaths = vapply(tt, function(t) sum(event[time == t]), numeric(1)),
       event = event, n_events = sum(event))
}

ma_cox_loss_gradient <- function(eta, risksets) {
  offset <- max(eta)
  ee <- exp(eta - offset)
  den <- as.numeric(crossprod(risksets$risk, ee))
  den <- pmax(den, .Machine$double.xmin)
  loss <- (sum(risksets$deaths * (log(den) + offset)) - sum(risksets$event * eta)) / risksets$n_events
  gradient <- (ee * as.numeric(risksets$risk %*% (risksets$deaths / den)) - risksets$event) / risksets$n_events
  list(loss = loss, gradient = gradient)
}

ma_nn_layout <- function(p, h1, h2) {
  lengths <- c(p * h1, h1, h1 * h2, h2, h2)
  ends <- cumsum(lengths)
  starts <- c(1L, head(ends, -1L) + 1L)
  indices <- Map(seq.int, starts, ends)
  list(p = p, h1 = h1, h2 = h2, indices = indices, length = tail(ends, 1L),
       penalized = c(indices[[1L]], indices[[3L]], indices[[5L]]))
}

ma_nn_unpack <- function(theta, layout) {
  ii <- layout$indices
  list(w1 = matrix(theta[ii[[1L]]], layout$p, layout$h1), b1 = theta[ii[[2L]]],
       w2 = matrix(theta[ii[[3L]]], layout$h1, layout$h2), b2 = theta[ii[[4L]]],
       w3 = theta[ii[[5L]]])
}

ma_nn_forward <- function(theta, layout, x) {
  z <- ma_nn_unpack(theta, layout)
  a1 <- tanh(sweep(x %*% z$w1, 2L, z$b1, `+`))
  a2 <- tanh(sweep(a1 %*% z$w2, 2L, z$b2, `+`))
  list(eta = as.numeric(a2 %*% z$w3), a1 = a1, a2 = a2, weights = z)
}

ma_nn_loss_gradient <- function(theta, layout, x, risksets, l2) {
  f <- ma_nn_forward(theta, layout, x)
  cg <- ma_cox_loss_gradient(f$eta, risksets)
  d2 <- outer(cg$gradient, f$weights$w3) * (1 - f$a2^2)
  d1 <- (d2 %*% t(f$weights$w2)) * (1 - f$a1^2)
  grad <- c(as.numeric(crossprod(x, d1)), colSums(d1),
            as.numeric(crossprod(f$a1, d2)), colSums(d2),
            as.numeric(crossprod(f$a2, cg$gradient)))
  penalty <- numeric(length(theta)); penalty[layout$penalized] <- theta[layout$penalized]
  list(loss = cg$loss + l2 * sum(penalty^2) / 2, gradient = grad + l2 * penalty)
}

ma_nn_fit <- function(x, time, event, params) {
  h1 <- as.integer(ma_or(params$hidden, 16L)); h2 <- max(2L, h1 %/% 2L)
  layout <- ma_nn_layout(ncol(x), h1, h2)
  theta <- c(rnorm(ncol(x) * h1, sd = sqrt(2 / (ncol(x) + h1))), rep(0, h1),
             rnorm(h1 * h2, sd = sqrt(2 / (h1 + h2))), rep(0, h2),
             rnorm(h2, sd = sqrt(2 / (h2 + 1))))
  risksets <- ma_risksets(time, event)
  l2 <- ma_or(params$l2, 0.01); lr <- ma_or(params$learning_rate, 0.005)
  epochs <- as.integer(ma_or(params$epochs, 500L))
  m <- v <- numeric(length(theta)); losses <- numeric(epochs)
  best_loss <- Inf; best_theta <- theta
  for (it in seq_len(epochs)) {
    lg <- ma_nn_loss_gradient(theta, layout, x, risksets, l2)
    if (!is.finite(lg$loss) || any(!is.finite(lg$gradient))) stop("Neural Cox optimization diverged")
    losses[it] <- lg$loss
    if (lg$loss < best_loss) { best_loss <- lg$loss; best_theta <- theta }
    g <- lg$gradient
    gn <- sqrt(sum(g^2)); if (gn > 10) g <- g * 10 / gn
    m <- 0.9 * m + 0.1 * g; v <- 0.999 * v + 0.001 * g^2
    theta <- theta - lr * (m / (1 - 0.9^it)) / (sqrt(v / (1 - 0.999^it)) + 1e-8)
  }
  last <- ma_nn_loss_gradient(theta, layout, x, risksets, l2)$loss
  if (is.finite(last) && last < best_loss) best_theta <- theta
  list(theta = best_theta, layout = layout, losses = losses, l2 = l2,
       implementation = "Two tanh hidden layers; exact Breslow partial likelihood; full-batch Adam")
}

ma_risk_predict <- function(object, x) {
  id <- object$id
  if (id %in% c("Cox", "Ridge", "EN")) return(as.numeric(x %*% object$coefficients))
  if (id == "CoxBoost") return(as.numeric(stats::predict(object$fit, newdata = x, at.step = object$params$steps, type = "lp")))
  if (id == "GBM_Cox") return(as.numeric(stats::predict(object$fit, newdata = ma_frame(x), n.trees = object$params$trees, type = "link")))
  if (id == "XGB_Cox") {
    fit <- xgboost::xgb.load.raw(object$fit_raw)
    return(as.numeric(stats::predict(fit, x, outputmargin = TRUE)))
  }
  if (id == "BGLM_Cox") return(as.numeric(stats::predict(object$fit, newdata = x, type = "link")))
  if (id == "SurvivalSVM") {
    score <- ma_svm_score(object$fit, x)
    return(score * object$calibration_slope)
  }
  if (id == "DeepSurv") return(ma_nn_forward(object$fit$theta, object$fit$layout, x)$eta)
  stop("This model does not use the proportional-hazards prediction adapter")
}

ma_svm_score <- function(fit, x) {
  n <- nrow(x)
  if (ncol(x) == 1L) x <- cbind(x, .dummy = 0)
  # Package 0.0.5 drops matrix dimensions for a one-row prediction.
  if (n == 1L) x <- rbind(x, x)
  as.numeric(stats::predict(fit, newdata = ma_frame(x))$predicted)[seq_len(n)]
}

fit_surv_model <- function(id, x, time, event, params, seed = 1, nthreads = 1) {
  catalog <- model_catalog(); entry <- catalog[catalog$id == id, , drop = FALSE]
  if (!nrow(entry)) stop("Unknown model: ", id)
  if (!entry$available) stop("Package unavailable for ", id, ": ", entry$package)
  x <- ma_matrix(x); original_names <- colnames(x)
  internal_names <- sprintf("x%05d", seq_len(ncol(x))); colnames(x) <- internal_names
  time <- as.numeric(time); event <- as.integer(event)
  if (length(time) != nrow(x) || length(event) != nrow(x) ||
      any(!is.finite(time)) || any(time <= 0) || anyNA(event) ||
      any(!event %in% c(0L, 1L)) || sum(event) < 2L) stop("Invalid survival outcomes")
  set.seed(seed)
  nthreads <- max(1L, as.integer(nthreads))
  object <- list(id = id, params = params, seed = seed, p = ncol(x),
                 original_names = original_names, internal_names = internal_names,
                 n = nrow(x), n_events = sum(event), nthreads = nthreads,
                 package_version = as.character(utils::packageVersion(entry$package)))
  class(object) <- "local_survival_model"
  y <- survival::Surv(time, event)
  if (id == "Cox") {
    fit <- survival::coxph(survival::Surv(.time, .event) ~ ., data = ma_frame(x, time, event),
                          ties = "breslow", singular.ok = TRUE, x = FALSE, y = FALSE,
                          control = survival::coxph.control(iter.max = 100))
    object$fit <- fit; object$coefficients <- stats::coef(fit)
    object$coefficients[is.na(object$coefficients)] <- 0
  } else if (id %in% c("Ridge", "EN")) {
    alpha <- if (id == "Ridge") 0 else params$alpha
    # glmnet requires two columns; a zero-penalty-information column allows p=1.
    xg <- if (ncol(x) == 1L) cbind(x, .dummy = 0) else x
    fit <- glmnet::glmnet(xg, y, family = "cox", alpha = alpha,
                          lambda = params$lambda, standardize = FALSE, maxit = 100000L)
    object$fit <- fit
    object$coefficients <- as.numeric(stats::coef(fit, s = params$lambda))[seq_len(ncol(x))]
  } else if (id == "CoxBoost") {
    object$fit <- CoxBoost::CoxBoost(time = time, status = event, x = x,
                     stepno = as.integer(params$steps), penalty = params$penalty_factor * sum(event),
                     standardize = FALSE, trace = FALSE)
  } else if (id %in% c("RSF", "MSR_RF", "ExtraTrees")) {
    splitrule <- switch(id, RSF = "logrank", MSR_RF = "maxstat", ExtraTrees = "extratrees")
    object$fit <- ranger::ranger(dependent.variable.name = ".time", status.variable.name = ".event",
                     data = ma_frame(x, time, event), num.trees = as.integer(params$num_trees),
                     mtry = max(1L, min(ncol(x), as.integer(ceiling(ncol(x) * params$mtry_fraction)))),
                     min.node.size = as.integer(params$min_node), splitrule = splitrule,
                     num.random.splits = if (id == "ExtraTrees") 5L else 1L,
                     replace = FALSE, sample.fraction = 0.8, importance = "none",
                     num.threads = nthreads, seed = seed, write.forest = TRUE,
                     verbose = FALSE, oob.error = TRUE)
    object$oob_error <- object$fit$prediction.error
  } else if (id == "GBM_Cox") {
    object$fit <- gbm::gbm(survival::Surv(.time, .event) ~ ., data = ma_frame(x, time, event),
                     distribution = "coxph", n.trees = as.integer(params$trees),
                     interaction.depth = as.integer(params$depth), shrinkage = params$learning_rate,
                     n.minobsinnode = max(5L, min(15L, floor(nrow(x) / 15))),
                     bag.fraction = 0.8, train.fraction = 1, cv.folds = 0L,
                     keep.data = FALSE, n.cores = nthreads, verbose = FALSE)
  } else if (id %in% c("XGB_Cox", "XGB_AFT")) {
    dm <- xgboost::xgb.DMatrix(data = x)
    par <- list(objective = if (id == "XGB_Cox") "survival:cox" else "survival:aft",
                max_depth = as.integer(params$depth), eta = params$learning_rate,
                min_child_weight = 5, subsample = 0.8, colsample_bytree = 0.8,
                lambda = 1, alpha = 0, nthread = nthreads, tree_method = "hist", seed = seed)
    if (id == "XGB_Cox") {
      xgboost::setinfo(dm, "label", ifelse(event == 1L, time, -time))
    } else {
      xgboost::setinfo(dm, "label_lower_bound", time)
      xgboost::setinfo(dm, "label_upper_bound", ifelse(event == 1L, time, Inf))
      par$aft_loss_distribution <- params$distribution
      par$aft_loss_distribution_scale <- params$scale
    }
    fit <- xgboost::xgb.train(params = par, data = dm, nrounds = as.integer(params$trees), verbose = 0)
    object$fit_raw <- xgboost::xgb.save.raw(fit)
  } else if (id == "AFT") {
    object$fit <- survival::survreg(survival::Surv(.time, .event) ~ ., data = ma_frame(x, time, event),
                                 dist = params$distribution, control = survival::survreg.control(maxiter = 100))
  } else if (id == "BGLM_Cox") {
    object$fit <- mboost::glmboost(x = x, y = y, family = mboost::CoxPH(), center = FALSE,
                                 control = mboost::boost_control(mstop = as.integer(params$mstop), nu = params$nu))
  } else if (id == "SurvivalSVM") {
    # survivalsvm 0.0.5 resolves the difference method in its caller's frame.
    makediff3 <- survivalsvm::makediff3
    xs <- if (ncol(x) == 1L) cbind(x, .dummy = 0) else x
    object$fit <- survivalsvm::survivalsvm(data = ma_frame(xs, time, event),
                     time.variable.name = ".time", status.variable.name = ".event",
                     type = "vanbelle2", diff.meth = "makediff3", gamma.mu = params$gamma,
                     kernel = params$kernel, kernel.pars = if (params$kernel == "rbf_kernel") 1 / ncol(x) else NULL,
                     opt.meth = "quadprog")
    score <- ma_svm_score(object$fit, x)
    if (any(!is.finite(score))) stop("Nonfinite SVM training scores")
    if (stats::sd(score) < 1e-10) {
      object$calibration_slope <- 0
    } else {
      cal <- survival::coxph(survival::Surv(time, event) ~ score, ties = "breslow")
      object$calibration_slope <- unname(stats::coef(cal)[1L])
      if (!is.finite(object$calibration_slope)) stop("SVM Cox calibration failed")
    }
  } else if (id == "DeepSurv") {
    object$fit <- ma_nn_fit(x, time, event, params)
  }
  if (!id %in% c("RSF", "MSR_RF", "ExtraTrees", "AFT", "XGB_AFT")) {
    lp <- ma_risk_predict(object, x)
    object$baseline <- ma_baseline(time, event, lp)
  }
  object
}

predict_surv_model <- function(object, newx, times) {
  x <- ma_prepare_new(object, newx); times <- as.numeric(times)
  if (!length(times) || any(!is.finite(times)) || any(times < 0)) stop("Invalid prediction times")
  id <- object$id
  if (id %in% c("RSF", "MSR_RF", "ExtraTrees")) {
    pp <- stats::predict(object$fit, data = ma_frame(x), num.threads = object$nthreads)
    ss <- matrix(pp$survival, nrow = nrow(x))
    ix <- findInterval(times, pp$unique.death.times)
    s <- cbind(1, ss)[, ix + 1L, drop = FALSE]
  } else if (id == "AFT") {
    mu <- as.numeric(stats::predict(object$fit, newdata = ma_frame(x), type = "lp"))
    z <- outer(mu, log(pmax(times, .Machine$double.xmin)), function(a, b) (b - a) / object$fit$scale)
    s <- switch(object$params$distribution,
                weibull = exp(-exp(pmin(z, 700))), exponential = exp(-exp(pmin(z, 700))),
                lognormal = stats::pnorm(z, lower.tail = FALSE),
                loglogistic = stats::plogis(z, lower.tail = FALSE))
    s[, times == 0] <- 1
  } else if (id == "XGB_AFT") {
    fit <- xgboost::xgb.load.raw(object$fit_raw)
    mu <- as.numeric(stats::predict(fit, x, outputmargin = TRUE))
    z <- outer(mu, log(pmax(times, .Machine$double.xmin)), function(a, b) (b - a) / object$params$scale)
    s <- switch(object$params$distribution,
                normal = stats::pnorm(z, lower.tail = FALSE), logistic = stats::plogis(z, lower.tail = FALSE),
                extreme = exp(-exp(pmin(z, 700))))
    s[, times == 0] <- 1
  } else {
    s <- ma_ph_survival(ma_risk_predict(object, x), object$baseline, times)
  }
  ma_valid_survival(s, nrow(x), times)
}
