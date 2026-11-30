script_dir <- dirname(normalizePath(sub(
  "^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]]
)))

run_script <- function(filename) {
  path <- file.path(script_dir, filename)
  message("\n==> Running ", filename)
  status <- system2(file.path(R.home("bin"), "Rscript"), path)
  if (status != 0L) stop(filename, " failed with exit status ", status, call. = FALSE)
}

run_script("reproduce_tables.R")
run_script("reproduce_figures.R")
run_script("validate_results.R")

message("\nReproduction completed successfully.")
