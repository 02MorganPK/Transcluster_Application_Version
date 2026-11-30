#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(jsonlite))

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
ROOT <- normalizePath(file.path(dirname(script_file), "../.."), mustWork = TRUE)
TABLE_DIR <- file.path(ROOT, "outputs", "full", "tables")
DESIGN_FILE <- file.path(ROOT, "data", "design", "mobility_design.json")
OUTPUT_FILE <- file.path(TABLE_DIR, "estimation_summary.csv")

input_files <- list.files(
  TABLE_DIR,
  pattern = "^estimation_summary_p[0-9]+\\.csv$",
  full.names = TRUE
)
if (!length(input_files)) stop("No partitioned estimation summaries were found.", call. = FALSE)

summary_data <- do.call(rbind, lapply(input_files, read.csv, stringsAsFactors = FALSE))
design <- fromJSON(DESIGN_FILE, simplifyVector = FALSE)

summary_data$mobility_id <- sub(
  "^[a-z]+__", "", sub("__seed[0-9]+$", "", summary_data$run_id)
)
summary_data$pop_arm <- sub("__.*", "", summary_data$run_id)
summary_data$n_cities <- vapply(
  summary_data$mobility_id,
  function(id) as.integer(design[[id]]$n_cities),
  integer(1)
)
summary_data$level <- vapply(
  summary_data$mobility_id,
  function(id) as.character(design[[id]]$level),
  character(1)
)
summary_data$k_eff <- vapply(
  summary_data$mobility_id,
  function(id) as.integer(design[[id]]$k_eff),
  integer(1)
)
summary_data$lam2 <- vapply(
  summary_data$mobility_id,
  function(id) as.numeric(design[[id]]$lambda_2),
  numeric(1)
)
summary_data$s_mob <- vapply(
  summary_data$mobility_id,
  function(id) as.numeric(design[[id]]$s),
  numeric(1)
)
summary_data$g_v1 <- summary_data$mae_v1 - summary_data$mae_v0
summary_data$g_v1u <- summary_data$mae_v1u - summary_data$mae_v0
summary_data$g_v1perm <- summary_data$mae_v1perm - summary_data$mae_v0
summary_data$g_v1relab <- summary_data$mae_v1relab - summary_data$mae_v0

write.csv(summary_data, OUTPUT_FILE, row.names = FALSE)
message("Wrote ", OUTPUT_FILE, " (", nrow(summary_data), " rows)")
