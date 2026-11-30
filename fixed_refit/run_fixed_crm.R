# Explicit entry point. Parsing this script does not execute it.
# From this directory: Rscript run_fixed_crm.R ../private_data ./outputs
# Optional third argument: path to a local R package library.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1L && args[1L] %in% c("--help", "-h")) {
  cat("Usage: Rscript run_fixed_crm.R DATA_DIR OUTPUT_PARENT [R_LIBRARY]\n",
      "DATA_DIR: the four original CSVs, with 400 development and 126 external rows.\n",
      "Relative paths are resolved from the current working directory.\n",
      "This explicitly refits the six fixed CRM components; no search or CV is run.\n",
      sep = "")
  quit(save = "no", status = 0L)
}
if (!length(args) %in% 2:3) {
  stop("Supply DATA_DIR and OUTPUT_PARENT. Use --help for usage.")
}
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this entry point with Rscript.")
script_path <- normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE)
package_dir <- dirname(script_path)
runner <- new.env(parent = globalenv())
source(file.path(package_dir, "R", "refit_pipeline.R"), local = runner, encoding = "UTF-8")
runner$refit_fixed_crm(package_dir = package_dir, data_dir = args[1L],
                      output_parent = args[2L],
                      library_path = if (length(args) == 3L) args[3L] else NULL)
