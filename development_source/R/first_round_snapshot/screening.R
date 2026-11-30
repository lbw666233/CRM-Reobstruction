# Survival feature screening. All operations use only the supplied training rows.
# No cross-validation, held-out outcomes, or external cohort data enter this file.
# Clinical encoded columns are returned as complete original-variable groups.

sf_require <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Package unavailable: ", pkg)
}

sf_groups <- function(x, groups = NULL) {
  nm <- colnames(x)
  if (is.null(groups)) return(stats::setNames(nm, nm))
  if (is.null(names(groups)) || any(!nm %in% names(groups)))
    stop("groups must map every encoded column to its original variable")
  groups <- as.character(groups[nm]); names(groups) <- nm
  if (anyNA(groups) || any(!nzchar(groups))) stop("Missing original-variable group")
  groups
}

sf_expand <- function(features, groups) {
  features <- intersect(as.character(features), names(groups))
  selected <- unique(unname(groups[features]))
  names(groups)[groups %in% selected]
}

sf_group_order <- function(ordered_features, groups) {
  unique(unname(groups[intersect(ordered_features, names(groups))]))
}

sf_take_groups <- function(ordered_features, k, groups) {
  selected <- head(sf_group_order(ordered_features, groups), k)
  names(groups)[groups %in% selected]
}

sf_rank <- function(method, scores, decreasing = TRUE) {
  scores <- as.numeric(scores) |> stats::setNames(names(scores))
  ok <- is.finite(scores)
  scores <- scores[ok]
  if (!length(scores)) return(data.frame(method = character(), feature = character(),
                                        importance = numeric(), rank = integer()))
  o <- order(scores, decreasing = decreasing)
  data.frame(method = method, feature = names(scores)[o],
             importance = unname(scores[o]), rank = seq_along(o), row.names = NULL)
}

sf_rank_sets <- function(method, ranking, groups, sizes) {
  if (!nrow(ranking)) return(list())
  # Keep requested route names invariant across folds even when fewer features survive QC.
  ans <- lapply(sizes, function(k) sf_take_groups(ranking$feature, k, groups))
  names(ans) <- paste0(method, "_top", sizes)
  ans
}

sf_ranger <- function(x, time, event, seed, nthreads, trees,
                      importance = "permutation", write.forest = FALSE) {
  sf_require("ranger"); sf_require("survival")
  d <- as.data.frame(x, check.names = FALSE)
  names(d) <- paste0("v", seq_len(ncol(d)))
  d$.sf_time <- time; d$.sf_event <- event
  fit <- ranger::ranger(data = d, dependent.variable.name = ".sf_time",
                        status.variable.name = ".sf_event", num.trees = trees,
                        mtry = max(1L, floor(sqrt(ncol(x)))), min.node.size = 10,
                        splitrule = "logrank", importance = importance,
                        num.threads = nthreads, seed = seed, write.forest = write.forest,
                        na.action = "na.fail", verbose = FALSE)
  if (!is.null(fit$variable.importance))
    names(fit$variable.importance) <- colnames(x)
  fit
}

sf_en <- function(x, time, event, groups, stage) {
  sf_require("glmnet"); sf_require("survival")
  if (ncol(x) < 2L) stop("EN-Cox needs at least two encoded columns")
  alphas <- c(0.1, 0.5, 0.9, 1)
  event_count <- sum(event)
  max_df <- max(1L, floor(event_count / 5))
  lists <- list(); rankings <- list(); path_tables <- list(); selections <- list()
  for (a in alphas) {
    fit <- glmnet::glmnet(x, survival::Surv(time, event), family = "cox",
                          alpha = a, standardize = FALSE,
                          nlambda = if (stage == "smoke") 30L else 80L,
                          lambda.min.ratio = if (ncol(x) > nrow(x)) 0.01 else 0.001)
    dev <- fit$nulldev * (1 - fit$dev.ratio)
    bic <- dev + log(max(2, event_count)) * fit$df
    allowed <- fit$df <= max_df & is.finite(bic)
    if (!any(allowed)) stop("No finite EN-Cox BIC path within event/5 cap")
    idx <- which(allowed)[which.min(bic[allowed])]
    coef <- as.matrix(stats::coef(fit, s = fit$lambda[idx]))[, 1]
    names(coef) <- colnames(x)
    label <- paste0("EN_Cox_alpha", gsub("\\.", "p", format(a, trim = TRUE)))
    lists[[label]] <- sf_expand(names(coef)[abs(coef) > 1e-10], groups)
    rankings[[label]] <- sf_rank(label, abs(coef))
    path_tables[[label]] <- data.frame(alpha = a, lambda = fit$lambda,
                                       df = fit$df, deviance = dev, BIC = bic,
                                       eligible = allowed, selected = seq_along(bic) == idx)
    selections[[label]] <- list(alpha = a, lambda = fit$lambda[idx],
                                BIC = bic[idx], df = fit$df[idx], coefficients = coef)
  }
  best <- names(which.min(vapply(selections, function(z) z$BIC, numeric(1))))
  lists[["EN_Cox_BIC_best"]] <- lists[[best]]
  list(lists = lists, rankings = do.call(rbind, rankings),
       details = list(path = do.call(rbind, path_tables), selected = selections,
                      best = best, max_nonzero_columns = max_df,
                      note = "BIC uses Cox partial deviance + log(events)*nonzero coefficients. No CV. Clinical groups expand after coefficient selection."),
       note = paste0("Four alpha paths including 1; partial-likelihood BIC; df <= ", max_df))
}

sf_mrmr <- function(x, time, event, groups, sizes, nthreads) {
  sf_require("mRMRe"); sf_require("survival")
  old_threads <- mRMRe::get.thread.count()
  on.exit(mRMRe::set.thread.count(old_threads), add = TRUE)
  mRMRe::set.thread.count(as.integer(nthreads))
  d <- as.data.frame(x, check.names = FALSE)
  d[] <- lapply(d, as.numeric)
  # Keep Surv as a genuine matrix-valued data.frame column, not two numeric outcomes.
  d$.sf_survival_outcome <- survival::Surv(time, event)
  obj <- mRMRe::mRMR.data(data = d)
  count <- min(ncol(x), max(sizes) * if (length(unique(groups)) < ncol(x)) 3L else 1L)
  fit <- mRMRe::mRMR.classic(data = obj, target_indices = ncol(d), feature_count = count)
  selected_indices <- as.integer(mRMRe::solutions(fit)[[1]][, 1])
  raw_scores <- as.numeric(mRMRe::scores(fit)[[1]][, 1])
  keep <- !is.na(selected_indices) & selected_indices >= 1L & selected_indices <= ncol(x)
  selected_indices <- selected_indices[keep]; raw_scores <- raw_scores[keep]
  if (!length(selected_indices)) stop("mRMRe returned no usable features")
  # Selection order is mRMR's sequential relevance/redundancy order; do not resort scores.
  ranking <- data.frame(method = "Survival_mRMR", feature = colnames(x)[selected_indices],
                        importance = raw_scores, rank = seq_along(selected_indices))
  list(lists = sf_rank_sets("Survival_mRMR", ranking, groups, sizes), rankings = ranking,
       details = list(target_class = class(d$.sf_survival_outcome),
                      target_index = ncol(d), sequence = ranking),
       note = "mRMRe::mRMR.classic with genuine Surv target, censoring-aware association; no event-only classification")
}

sf_rsf_importance <- function(x, time, event, groups, sizes, seed, nthreads, trees) {
  fit <- sf_ranger(x, time, event, seed, nthreads, trees)
  ranking <- sf_rank("RSF_permutation", fit$variable.importance)
  lists <- sf_rank_sets("RSF_permutation", ranking, groups, sizes)
  lists$RSF_permutation_positive <- sf_expand(ranking$feature[ranking$importance > 0], groups)
  list(lists = lists, rankings = ranking,
       details = list(oob_error = fit$prediction.error, trees = trees,
                      importance = fit$variable.importance),
       note = "ranger survival forest; permutation importance and OOB concordance error")
}

sf_boruta <- function(x, time, event, groups, sizes, seed, nthreads, trees, stage) {
  sf_require("Boruta"); sf_require("survival"); sf_require("ranger")
  set.seed(seed)
  d <- as.data.frame(x, check.names = FALSE)
  original <- colnames(x); names(d) <- paste0("v", seq_len(ncol(x)))
  runs <- switch(stage, smoke = 12L, fine = 61L, 31L)
  fit <- Boruta::Boruta(x = d, y = survival::Surv(time, event),
                        getImp = Boruta::getImpRfZ, pValue = 0.01, mcAdj = TRUE,
                        maxRuns = runs, num.trees = trees, num.threads = nthreads,
                        min.node.size = 10, splitrule = "logrank",
                        doTrace = 0, holdHistory = TRUE)
  stats <- Boruta::attStats(fit)
  rownames(stats) <- original[match(rownames(stats), names(d))]
  imp <- stats$medianImp; names(imp) <- rownames(stats)
  ranking <- sf_rank("Survival_Boruta", imp)
  decisions <- stats::setNames(as.character(fit$finalDecision), original)
  lists <- list(Survival_Boruta_confirmed = sf_expand(names(decisions)[decisions == "Confirmed"], groups),
                Survival_Boruta_confirmed_tentative = sf_expand(names(decisions)[decisions != "Rejected"], groups))
  fixed <- tryCatch(Boruta::TentativeRoughFix(fit), error = function(e) NULL)
  if (!is.null(fixed)) {
    fixed_decisions <- stats::setNames(as.character(fixed$finalDecision), original)
    lists$Survival_Boruta_roughfix <- sf_expand(names(fixed_decisions)[fixed_decisions == "Confirmed"], groups)
  } else fixed_decisions <- NULL
  # Ranked subsets are exploratory alternatives; they are not Boruta confirmation decisions.
  lists <- c(lists, sf_rank_sets("Survival_Boruta_rank", ranking, groups, sizes))
  colnames(fit$ImpHistory) <- c(original, "shadowMax", "shadowMean", "shadowMin")
  list(lists = lists, rankings = ranking,
       details = list(decisions = decisions, roughfix_decisions = fixed_decisions,
                      statistics = stats, importance_history = fit$ImpHistory,
                      max_runs = runs, trees_per_run = trees,
                      note = "Rank-top candidates are exploratory ranked subsets, not confirmed sets. TentativeRoughFix is separately labelled."),
       note = "Official Boruta with getImpRfZ and Surv response; ranger scaled survival permutation importance; multiplicity correction")
}

sf_min_depth <- function(x, time, event, groups, sizes, seed, nthreads, trees) {
  sf_require("randomForestSRC"); sf_require("survival")
  old_options <- options(rf.cores = as.integer(nthreads)); on.exit(options(old_options), add = TRUE)
  d <- as.data.frame(x, check.names = FALSE)
  original <- colnames(x); names(d) <- paste0("v", seq_len(ncol(x)))
  map <- stats::setNames(original, names(d))
  d$.sf_time <- time; d$.sf_event <- event
  Surv <- survival::Surv
  # randomForestSRC's formula parser expects an unqualified Surv constructor.
  formula <- stats::as.formula("Surv(.sf_time, .sf_event) ~ .", env = environment())
  fit <- randomForestSRC::rfsrc(formula, data = d, ntree = trees, nodesize = 10,
                               mtry = max(1L, floor(sqrt(ncol(x)))), nsplit = 10,
                               importance = "none", splitrule = "logrank",
                               forest = TRUE, seed = -abs(as.integer(seed)))
  depth <- randomForestSRC::max.subtree(fit, max.order = 1, sub.order = FALSE,
                                      conservative = FALSE)
  vals <- depth$order[, 1]; names(vals) <- unname(map[rownames(depth$order)])
  ranking <- sf_rank("RSF_minimum_depth", vals, decreasing = FALSE)
  lists <- sf_rank_sets("RSF_minimum_depth", ranking, groups, sizes)
  lists$RSF_minimum_depth_threshold <- sf_expand(unname(map[depth$topvars]), groups)
  lists$RSF_minimum_depth_threshold_1se <- sf_expand(unname(map[depth$topvars.1se]), groups)
  list(lists = lists, rankings = ranking,
       details = list(threshold = depth$threshold, threshold_1se = depth$threshold.1se,
                      depths = vals, trees = trees,
                      implementation = "randomForestSRC::rfsrc + randomForestSRC::max.subtree"),
       note = "Official max.subtree minimal-depth ranking and thresholds (var.select not exported in installed randomForestSRC)")
}

sf_rfe <- function(x, time, event, groups, sizes, seed, nthreads, trees) {
  count <- length(unique(groups))
  # Fixed elimination schedule, with a new fitted forest and new importance at each step.
  schedule <- sort(unique(pmin(count, c(count, 160L, 80L, 40L, 20L, 15L, 10L, 5L))), decreasing = TRUE)
  if (count <= 40L) schedule <- sort(unique(pmin(count, c(count, sizes, 3L))), decreasing = TRUE)
  current <- colnames(x); history <- list(); subsets <- list(); all_ranks <- list()
  for (i in seq_along(schedule)) {
    if (i > 1L) current <- sf_take_groups(ranking$feature, schedule[i], groups[current])
    fit <- sf_ranger(x[, current, drop = FALSE], time, event,
                     seed + i * 101L, nthreads, trees)
    ranking <- sf_rank(paste0("Survival_RFE_step", i), fit$variable.importance)
    if (!nrow(ranking)) stop("RFE importance unavailable at step ", i)
    history[[i]] <- data.frame(step = i, original_variables = length(unique(groups[current])),
                               encoded_columns = length(current), oob_error = fit$prediction.error)
    subsets[[i]] <- current; all_ranks[[i]] <- ranking
  }
  path <- do.call(rbind, history)
  valid <- which(is.finite(path$oob_error))
  if (!length(valid)) stop("RFE has no finite OOB error")
  best <- valid[order(path$oob_error[valid], path$original_variables[valid])[1]]
  lists <- list(Survival_RFE_OOB_best = subsets[[best]])
  for (k in sizes) {
    idx <- which(path$original_variables == min(count, k))
    if (length(idx)) lists[[paste0("Survival_RFE_top", k)]] <- subsets[[idx[1]]]
  }
  list(lists = lists, rankings = do.call(rbind, all_ranks),
       details = list(path = path, best_step = best, subsets = subsets, trees_each_step = trees,
                      note = "OOB-selected elimination size is a development selection criterion, not unbiased final performance."),
       note = "Survival recursive elimination: refit ranger at every step, remove weakest original-variable groups, select size by OOB error")
}

screen_features <- function(x, time, event, groups = NULL, modality = "radiomics",
                            seed = 1, nthreads = 2, stage = "coarse") {
  x <- as.matrix(x); storage.mode(x) <- "double"
  if (is.null(colnames(x)) || anyDuplicated(colnames(x))) stop("x needs unique column names")
  if (nrow(x) != length(time) || length(time) != length(event)) stop("Outcome length mismatch")
  if (!ncol(x) || any(!is.finite(x)) || any(!is.finite(time)) || any(time <= 0))
    stop("Screening input must be finite, positive-time and nonempty")
  if (anyNA(event) || any(!event %in% c(0, 1)) || sum(event) < 5L) stop("Invalid or too few events")
  event <- as.integer(event); time <- as.numeric(time)
  groups <- sf_groups(x, groups)
  nthreads <- max(1L, as.integer(nthreads)); seed <- max(1L, abs(as.integer(seed)))
  stage <- match.arg(stage, c("coarse", "fine", "smoke"))
  sizes <- if (modality == "clinical") c(5L, 10L, 15L) else c(10L, 20L, 40L)
  trees <- switch(stage, smoke = 40L, fine = 500L, 250L)
  lists <- list(); rankings <- list(); registry <- list(); details <- list()
  calls <- list(
    EN_Cox = function() sf_en(x, time, event, groups, stage),
    Survival_mRMR = function() sf_mrmr(x, time, event, groups, sizes, nthreads),
    RSF_permutation = function() sf_rsf_importance(x, time, event, groups, sizes, seed + 31L, nthreads, trees),
    Survival_Boruta = function() sf_boruta(x, time, event, groups, sizes, seed + 43L, nthreads, max(40L, floor(trees * 0.8)), stage),
    RSF_minimum_depth = function() sf_min_depth(x, time, event, groups, sizes, seed + 59L, nthreads, trees),
    Survival_RFE = function() sf_rfe(x, time, event, groups, sizes, seed + 71L, nthreads, trees)
  )
  for (method in names(calls)) {
    start <- Sys.time(); warnings <- character()
    message("Screening ", modality, " / ", method, " (", nrow(x), " rows, ", ncol(x), " columns)")
    ans <- tryCatch(withCallingHandlers(calls[[method]](), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) e)
    elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    if (inherits(ans, "error")) {
      registry[[method]] <- data.frame(method = method, status = "failed",
                                      note = conditionMessage(ans), seconds = elapsed,
                                      warnings = paste(unique(warnings), collapse = " | "))
      details[[method]] <- list(error = conditionMessage(ans), warnings = unique(warnings))
      message("Screening failed: ", method, ": ", conditionMessage(ans))
    } else {
      # Expansion is repeated at the public boundary to guarantee categorical integrity.
      ans$lists <- lapply(ans$lists, sf_expand, groups = groups)
      lists <- c(lists, ans$lists); rankings[[method]] <- ans$rankings
      details[[method]] <- ans$details
      details[[method]]$warnings <- unique(warnings)
      registry[[method]] <- data.frame(method = method, status = "completed",
                                      note = ans$note, seconds = elapsed,
                                      warnings = paste(unique(warnings), collapse = " | "))
      message("Screening completed: ", method, "; ", round(elapsed, 1), " s")
    }
    gc(verbose = FALSE)
  }
  empty_rank <- data.frame(method = character(), feature = character(), importance = numeric(), rank = integer())
  list(lists = lists, rankings = if (length(rankings)) do.call(rbind, rankings) else empty_rank,
       registry = do.call(rbind, registry), details = details)
}
