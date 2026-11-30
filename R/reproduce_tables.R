source(file.path(dirname(normalizePath(sub("^--file=", "", grep(
  "^--file=", commandArgs(trailingOnly = FALSE), value = TRUE
)[[1]]))), "utils.R"))

summary_data <- load_summary()
main <- main_slice(summary_data)

# Table 1: primary V1-versus-V0 comparison.
keys <- unique(main[, .(level, pop_arm, lambda_mut)])
primary <- rbindlist(lapply(seq_len(nrow(keys)), function(i) {
  key <- keys[i]
  group <- main[key, on = .(level, pop_arm, lambda_mut)]
  interval <- bootstrap_mean(group, seed = 9000L + i)
  data.table(
    level = key$level,
    population_arm = key$pop_arm,
    mutation_rate = key$lambda_mut,
    n_matrices = uniqueN(group$mobility_id),
    median_pairs = median(group$n),
    mae_v0 = mean(group$mae_v0),
    mae_v1 = mean(group$mae_v1),
    delta_mae = mean(group$g_v1),
    ci_lower = interval["lower"],
    ci_upper = interval["upper"],
    p_value = one_sample_p(group),
    effect_size = sesoi_class(mean(group$g_v1)),
    analysis_slice = MAIN_SLICE_NOTE,
    ci_note = CI_NOTE
  )
}))
primary[, q_value := p.adjust(p_value, method = "BH")]
setcolorder(primary, c(
  "level", "population_arm", "mutation_rate", "n_matrices", "median_pairs",
  "mae_v0", "mae_v1", "delta_mae", "ci_lower", "ci_upper", "p_value",
  "q_value", "effect_size", "analysis_slice", "ci_note"
))
write_table(primary, "01_primary_results.csv")

# Registered estimator variants and negative controls.
control_columns <- c(
  g_v1 = "V1", g_v1u = "V1-U",
  g_v1perm = "V1-permuted", g_v1relab = "V1-relabeled"
)
controls <- rbindlist(lapply(seq_along(control_columns), function(j) {
  value_column <- names(control_columns)[j]
  rbindlist(lapply(seq_len(nrow(keys)), function(i) {
    key <- keys[i]
    group <- main[key, on = .(level, pop_arm, lambda_mut)]
    interval <- bootstrap_mean(group, value = value_column, seed = 95000L + j * 100L + i)
    data.table(
      level = key$level,
      population_arm = key$pop_arm,
      mutation_rate = key$lambda_mut,
      estimator = unname(control_columns[j]),
      n_matrices = uniqueN(group$mobility_id),
      delta_mae = mean(group[[value_column]]),
      ci_lower = interval["lower"],
      ci_upper = interval["upper"],
      effect_size = sesoi_class(mean(group[[value_column]])),
      analysis_slice = MAIN_SLICE_NOTE,
      ci_note = CI_NOTE
    )
  }))
}))
write_table(controls, "02_estimator_controls.csv")

# Population-arm contrasts paired by mobility matrix.
arm_keys <- unique(main[, .(level, lambda_mut)])
population_contrasts <- rbindlist(lapply(seq_len(nrow(arm_keys)), function(i) {
  key <- arm_keys[i]
  group <- main[key, on = .(level, lambda_mut)]
  paired <- paired_population_arms(group, "g_v1")
  interval <- bootstrap_vector(paired$difference, seed = 10000L + i)
  data.table(
    level = key$level,
    mutation_rate = key$lambda_mut,
    n_pairs_of_matrices = nrow(paired),
    delta_mae_equal = mean(paired$equal),
    delta_mae_unequal = mean(paired$unequal),
    unequal_minus_equal = mean(paired$difference),
    ci_lower = interval["lower"],
    ci_upper = interval["upper"],
    p_value = if (nrow(paired) > 1L && sd(paired$difference) > 0) {
      t.test(paired$difference)$p.value
    } else {
      1
    },
    effect_size = sesoi_class(mean(paired$difference)),
    analysis_slice = MAIN_SLICE_NOTE,
    ci_note = CI_NOTE
  )
}))
population_contrasts[, q_value := p.adjust(p_value, method = "BH")]
write_table(population_contrasts, "03_population_arm_contrasts.csv")

# Mutation rate by evaluated transmission-distance range.
cap_data <- summary_data[
  design == MAIN_SLICE$design & phase == MAIN_SLICE$phase &
    width == MAIN_SLICE$width & cap %in% CAPS
]
cap_keys <- unique(cap_data[, .(level, pop_arm, lambda_mut, cap)])
cap_interaction <- rbindlist(lapply(seq_len(nrow(cap_keys)), function(i) {
  key <- cap_keys[i]
  group <- cap_data[key, on = .(level, pop_arm, lambda_mut, cap)]
  interval <- bootstrap_mean(group, seed = 12000L + i)
  data.table(
    level = key$level,
    population_arm = key$pop_arm,
    mutation_rate = key$lambda_mut,
    maximum_true_distance = key$cap,
    n_matrices = uniqueN(group$mobility_id),
    median_pairs = median(group$n),
    mae_v0 = mean(group$mae_v0),
    mae_v1 = mean(group$mae_v1),
    delta_mae = mean(group$g_v1),
    ci_lower = interval["lower"],
    ci_upper = interval["upper"],
    effect_size = sesoi_class(mean(group$g_v1)),
    analysis_slice = paste(
      "Sensitivity analysis: stratified 500-pair validation sample,",
      "stable midpoint, 5-year window; each distance cap analyzed separately."
    ),
    ci_note = CI_NOTE
  )
}))
write_table(cap_interaction, "04_mutation_rate_by_distance_cap.csv")

summarize_gain <- function(data, by, seed_base, note) {
  group_keys <- unique(data[, ..by])
  rbindlist(lapply(seq_len(nrow(group_keys)), function(i) {
    key <- group_keys[i]
    group <- data[key, on = by]
    interval <- bootstrap_mean(group, seed = seed_base + i)
    cbind(key, data.table(
      n_matrices = uniqueN(group$mobility_id),
      median_pairs = median(group$n),
      mae_v0 = mean(group$mae_v0),
      mae_v1 = mean(group$mae_v1),
      delta_mae = mean(group$g_v1),
      ci_lower = interval["lower"],
      ci_upper = interval["upper"],
      effect_size = sesoi_class(mean(group$g_v1)),
      analysis_slice = note,
      ci_note = CI_NOTE
    ))
  }))
}

# Sampling-window and epidemic-phase sensitivity analyses.
window_data <- summary_data[
  design == MAIN_SLICE$design & phase == MAIN_SLICE$phase &
    cap == MAIN_SLICE$cap & width %in% WINDOW_WIDTHS
]
window_sensitivity <- summarize_gain(
  window_data,
  c("level", "pop_arm", "lambda_mut", "width"),
  13000L,
  "Sensitivity analysis: stable midpoint and true transmission distance <= 10."
)
setnames(window_sensitivity, c("pop_arm", "lambda_mut", "width"),
         c("population_arm", "mutation_rate", "window_years"))
write_table(window_sensitivity, "05_window_sensitivity.csv")

phase_data <- summary_data[
  design == MAIN_SLICE$design & width == MAIN_SLICE$width &
    cap == MAIN_SLICE$cap & phase %in% PHASES
]
phase_sensitivity <- summarize_gain(
  phase_data,
  c("level", "pop_arm", "lambda_mut", "phase"),
  14000L,
  "Sensitivity analysis: 5-year window and true transmission distance <= 10."
)
setnames(phase_sensitivity, c("pop_arm", "lambda_mut"),
         c("population_arm", "mutation_rate"))
write_table(phase_sensitivity, "06_phase_sensitivity.csv")

# Comparison of the two validation sampling designs.
design_data <- summary_data[
  phase == MAIN_SLICE$phase & width == MAIN_SLICE$width &
    cap == MAIN_SLICE$cap & design %in% c("n300", "strat500")
]
sampling_design <- summarize_gain(
  design_data,
  c("design", "level", "pop_arm", "lambda_mut"),
  15000L,
  paste(
    "Sensitivity analysis: stable midpoint, 5-year window, and true",
    "transmission distance <= 10; sampling designs have different estimands."
  )
)
setnames(sampling_design, c("pop_arm", "lambda_mut"),
         c("population_arm", "mutation_rate"))
write_table(sampling_design, "07_sampling_design_sensitivity.csv")

# Bias decomposition for the main slice.
bias_decomposition <- main[, .(
  n_matrices = uniqueN(mobility_id),
  median_pairs = median(n),
  mae_v0 = mean(mae_v0),
  mae_v1 = mean(mae_v1),
  delta_mae = mean(g_v1),
  bias_v0 = mean(bias_v0),
  bias_v1 = mean(bias_v1)
), by = .(level, population_arm = pop_arm, mutation_rate = lambda_mut)]
bias_decomposition[, delta_absolute_bias := abs(bias_v1) - abs(bias_v0)]
bias_decomposition[, bias_to_mae_ratio := fifelse(
  abs(delta_mae) < 1e-12, NA_real_, delta_absolute_bias / delta_mae
)]
bias_decomposition[, `:=`(
  effect_size = sesoi_class(delta_mae),
  analysis_slice = MAIN_SLICE_NOTE
)]
write_table(bias_decomposition, "08_bias_decomposition.csv")

message("All result tables were reproduced from the committed processed dataset.")
