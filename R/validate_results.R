source(file.path(dirname(normalizePath(sub("^--file=", "", grep(
  "^--file=", commandArgs(trailingOnly = FALSE), value = TRUE
)[[1]]))), "utils.R"))

expected_tables <- sprintf("%02d_%s.csv", 1:8, c(
  "primary_results",
  "estimator_controls",
  "population_arm_contrasts",
  "mutation_rate_by_distance_cap",
  "window_sensitivity",
  "phase_sensitivity",
  "sampling_design_sensitivity",
  "bias_decomposition"
))
expected_figures <- sprintf("%02d_%s.png", 1:7, c(
  "gain_by_mobility_and_mutation",
  "population_arm_pairs",
  "mutation_rate_by_distance_cap",
  "window_sensitivity",
  "phase_sensitivity",
  "sampling_design_sensitivity",
  "bias_decomposition"
))

assert_that(all(file.exists(file.path(TABLE_DIR, expected_tables))), "A result table is missing.")
assert_that(all(file.exists(file.path(FIGURE_DIR, expected_figures))), "A result figure is missing.")

input_hash <- unname(tools::md5sum(DATA_FILE))
frozen_input <- normalizePath(DATA_FILE, mustWork = TRUE) == normalizePath(
  file.path(PROJECT_ROOT, "data", "processed", "estimation_summary.csv"),
  mustWork = TRUE
)
if (frozen_input) {
  assert_that(
    identical(input_hash, "a7a4b2248813f83845faad50c228d584"),
    paste("Unexpected processed-data checksum:", input_hash)
  )
}

primary <- fread(file.path(TABLE_DIR, "01_primary_results.csv"))
assert_that(nrow(primary) == 32L, "The primary table must contain 32 rows.")
assert_that(
  all(abs(primary[level == "uniform", delta_mae]) < 1e-12),
  "Uniform mobility must produce exactly zero V1-V0 difference."
)

if (frozen_input) {
  reference <- primary[
    level == "low" & population_arm == "equal" & mutation_rate == 0.05
  ]
  assert_that(nrow(reference) == 1L, "The validation reference row is missing.")
  assert_that(abs(reference$mae_v0 - 4.99177777777778) < 1e-10, "V0 reference MAE changed.")
  assert_that(abs(reference$mae_v1 - 4.39711111111111) < 1e-10, "V1 reference MAE changed.")
  assert_that(abs(reference$delta_mae + 0.594666666666667) < 1e-10, "Reference delta MAE changed.")
}

manifest <- data.table(
  item = c("processed_data_md5", "input_rows", "simulated_trajectories",
           "mobility_matrices", "result_tables", "result_figures", "frozen_input",
           "r_version", "data_table_version"),
  value = c(
    input_hash,
    nrow(load_summary()),
    uniqueN(load_summary()$run_id),
    uniqueN(load_summary()$mobility_id),
    length(expected_tables),
    length(expected_figures),
    frozen_input,
    paste(R.version$major, R.version$minor, sep = "."),
    as.character(packageVersion("data.table"))
  )
)
write_table(manifest, "reproduction_manifest.csv")

if (frozen_input) {
  message("Validation passed: the regenerated results match the frozen thesis analysis.")
} else {
  message(
    "Validation passed: structure, dimensions, and the uniform-mobility identity. ",
    "The checksum and frozen-value comparisons apply only to the committed dataset ",
    "and were skipped for this input."
  )
}
