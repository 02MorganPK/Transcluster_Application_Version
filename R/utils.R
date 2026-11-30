suppressPackageStartupMessages(library(data.table))

required_packages <- c("data.table")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing R packages: ", paste(missing_packages, collapse = ", "),
    ". Install them before running the analysis.",
    call. = FALSE
  )
}

command_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(command_file)) {
  stop("Run this workflow with Rscript from the repository checkout.", call. = FALSE)
}
entry_script <- normalizePath(sub("^--file=", "", command_file[[1]]), mustWork = TRUE)
PROJECT_ROOT <- normalizePath(file.path(dirname(entry_script), ".."), mustWork = TRUE)

DATA_FILE <- Sys.getenv(
  "ESTIMATION_SUMMARY",
  unset = file.path(PROJECT_ROOT, "data", "processed", "estimation_summary.csv")
)
DESIGN_FILE <- file.path(PROJECT_ROOT, "data", "design", "mobility_design.json")
TABLE_DIR <- file.path(PROJECT_ROOT, "results", "tables")
FIGURE_DIR <- file.path(PROJECT_ROOT, "results", "figures")
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

MAIN_SLICE <- list(
  design = "strat500",
  phase = "stable_mid",
  width = 5,
  cap = 10L
)
LEVELS <- c("low", "mid", "high", "uniform")
POPULATION_ARMS <- c("equal", "unequal")
MUTATION_RATES <- c(0.05, 0.2, 0.5, 1.0)
CAPS <- c(3L, 5L, 10L)
WINDOW_WIDTHS <- c(1, 5, 30)
PHASES <- c(
  "outbreak_peak", "pre_stable", "stable_early",
  "stable_mid", "stable_late", "post_stable"
)
BOOTSTRAP_REPLICATES <- 2000L
SESOI <- 0.25

MAIN_SLICE_NOTE <- paste(
  "Main slice: stratified 500-pair validation sample, stable midpoint,",
  "5-year window, and true transmission distance <= 10."
)
CI_NOTE <- paste(
  "The 95% cluster-bootstrap interval captures variation among mobility",
  "matrices, not variation among epidemic realizations; one simulation seed was used."
)

LEVEL_LABELS <- c(
  low = "Low mobility",
  mid = "Medium mobility",
  high = "High mobility",
  uniform = "Uniform mobility"
)
ARM_LABELS <- c(equal = "Equal population", unequal = "Unequal population")
PHASE_LABELS <- c(
  outbreak_peak = "Outbreak peak",
  pre_stable = "Pre-stable",
  stable_early = "Early stable",
  stable_mid = "Mid stable",
  stable_late = "Late stable",
  post_stable = "Post-stable"
)
LEVEL_COLORS <- c(
  low = "#0072B2", mid = "#009E73", high = "#D55E00", uniform = "#6B6B6B"
)
ARM_COLORS <- c(equal = "#0072B2", unequal = "#CC79A7")

assert_that <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
}

load_summary <- function() {
  assert_that(file.exists(DATA_FILE), paste("Missing input:", DATA_FILE))
  x <- fread(DATA_FILE)
  expected <- c(
    "run_id", "phase", "width", "design", "lambda_mut", "cap", "n",
    "mae_v0", "mae_v1", "mae_v1u", "mae_v1perm", "mae_v1relab",
    "bias_v0", "bias_v1", "mobility_id", "pop_arm", "n_cities",
    "level", "g_v1", "g_v1u", "g_v1perm", "g_v1relab"
  )
  assert_that(nrow(x) == 25916L, sprintf("Expected 25,916 rows; found %s.", nrow(x)))
  assert_that(all(expected %in% names(x)), "The processed input schema is incomplete.")
  assert_that(uniqueN(x$run_id) == 60L, "Expected 60 simulated trajectories.")
  assert_that(uniqueN(x$mobility_id) == 30L, "Expected 30 mobility matrices.")
  assert_that(all(POPULATION_ARMS %in% x$pop_arm), "A population arm is missing.")
  x
}

main_slice <- function(x = load_summary()) {
  z <- x[
    design == MAIN_SLICE$design & phase == MAIN_SLICE$phase &
      width == MAIN_SLICE$width & cap == MAIN_SLICE$cap
  ]
  assert_that(uniqueN(z$run_id) == 60L, "The main slice must contain 60 trajectories.")
  z
}

cluster_values <- function(x, value = "g_v1", cluster = "mobility_id") {
  x[is.finite(get(value)), .(cluster_value = mean(get(value))), by = cluster]$cluster_value
}

bootstrap_mean <- function(
  x, value = "g_v1", cluster = "mobility_id",
  replicates = BOOTSTRAP_REPLICATES, seed = 1L
) {
  values <- cluster_values(x, value, cluster)
  if (length(values) < 2L) {
    return(c(estimate = mean(values), lower = NA_real_, upper = NA_real_, n = length(values)))
  }
  set.seed(seed)
  draws <- replicate(replicates, mean(sample(values, length(values), replace = TRUE)))
  c(
    estimate = mean(values),
    lower = unname(quantile(draws, 0.025)),
    upper = unname(quantile(draws, 0.975)),
    n = length(values)
  )
}

bootstrap_vector <- function(values, replicates = BOOTSTRAP_REPLICATES, seed = 1L) {
  values <- values[is.finite(values)]
  if (length(values) < 2L) {
    return(c(estimate = mean(values), lower = NA_real_, upper = NA_real_, n = length(values)))
  }
  set.seed(seed)
  draws <- replicate(replicates, mean(sample(values, length(values), replace = TRUE)))
  c(
    estimate = mean(values),
    lower = unname(quantile(draws, 0.025)),
    upper = unname(quantile(draws, 0.975)),
    n = length(values)
  )
}

one_sample_p <- function(x, value = "g_v1", cluster = "mobility_id") {
  values <- cluster_values(x, value, cluster)
  if (length(values) < 2L || max(values) - min(values) < 1e-15) {
    return(if (all(abs(values) < 1e-14)) 1 else NA_real_)
  }
  t.test(values, mu = 0)$p.value
}

paired_population_arms <- function(x, value = "g_v1") {
  a <- dcast(x, mobility_id ~ pop_arm, value.var = value, fun.aggregate = mean)
  a <- a[is.finite(equal) & is.finite(unequal)]
  a[, difference := unequal - equal]
  a
}

sesoi_class <- function(x) {
  magnitude <- abs(x)
  ifelse(
    magnitude < 0.10, "Negligible",
    ifelse(magnitude < 0.25, "Small", ifelse(magnitude < 0.50, "Moderate", "Large"))
  )
}

level_factor <- function(x) factor(LEVEL_LABELS[x], levels = LEVEL_LABELS[LEVELS])
arm_factor <- function(x) factor(ARM_LABELS[x], levels = ARM_LABELS[POPULATION_ARMS])
phase_factor <- function(x) factor(PHASE_LABELS[x], levels = PHASE_LABELS[PHASES])

write_table <- function(x, filename) {
  path <- file.path(TABLE_DIR, filename)
  fwrite(x, path)
  message("Wrote ", path)
  invisible(path)
}

