# Two artificial rows constructed from published model constants. No patient data.
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("Run with Rscript synthetic_smoke_test.R")
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), winslash="/", mustWork=TRUE))
source(file.path(script_dir, "predict_crm.R"), encoding="UTF-8")
model <- crm_load_model(file.path(script_dir, "model_assets"))
mapping <- model$spec$inputs
original_names <- vapply(mapping, `[[`, character(1), "original")
artificial <- as.data.frame(setNames(lapply(mapping, function(x) {
  if (isTRUE(x$identity)) c(0,1) else as.numeric(x$center) + c(0,0.25)*as.numeric(x$scale)
}), original_names), check.names=FALSE)
p <- crm_predict(artificial, model)
stopifnot(identical(dim(p$survival), c(2L,37L)), all(p$survival[,1]==1),
          all(is.finite(p$survival)), all(p$survival >= 0 & p$survival <= 1),
          all(apply(p$survival,1,function(x)all(diff(x)<=1e-12))),
          identical(p$risk$risk_12_months, 1-p$survival[,13]),
          identical(p$risk$risk_36_months, 1-p$survival[,37]))
single <- crm_predict(artificial[1,,drop=FALSE], model)
stopifnot(max(abs(single$survival-p$survival[1,,drop=FALSE]))<1e-12)
cat("PASS: 2 artificial rows, 37 monthly survival probabilities, and 12/36-month risks.\n")
cat("These rows are mathematical test inputs, not patients or recommended clinical values.\n")
