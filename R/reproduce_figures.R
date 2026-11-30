source(file.path(dirname(normalizePath(sub("^--file=", "", grep(
  "^--file=", commandArgs(trailingOnly = FALSE), value = TRUE
)[[1]]))), "utils.R"))

read_result <- function(filename) fread(file.path(TABLE_DIR, filename))

open_png <- function(filename, width, height) {
  path <- file.path(FIGURE_DIR, filename)
  grDevices::png(
    path, width = width, height = height, units = "in", res = 300,
    type = if (capabilities("cairo")) "cairo-png" else getOption("bitmapType")
  )
  message("Writing ", path)
}

panel_range <- function(...) {
  values <- unlist(list(...), use.names = FALSE)
  values <- values[is.finite(values)]
  span <- diff(range(c(values, 0)))
  padding <- if (span > 0) 0.08 * span else 0.1
  range(c(values, 0)) + c(-padding, padding)
}

draw_zero <- function() abline(h = 0, col = "grey65", lwd = 1)

primary <- read_result("01_primary_results.csv")
open_png("01_gain_by_mobility_and_mutation.png", 12, 5)
par(mfrow = c(1, 4), mar = c(5, 4, 3, 1), oma = c(6, 1, 3, 1), las = 1)
for (rate in MUTATION_RATES) {
  panel <- primary[mutation_rate == rate]
  ylim <- panel_range(panel$ci_lower, panel$ci_upper)
  plot(1:4, rep(NA_real_, 4), type = "n", xlim = c(0.8, 4.2), ylim = ylim,
       xaxt = "n", xlab = "",
       ylab = if (rate == MUTATION_RATES[1]) "Delta MAE" else "",
       main = paste("Mutation rate =", rate))
  axis(1, at = 1:4, labels = c("Low", "Medium", "High", "Uniform"), las = 2)
  draw_zero()
  for (j in seq_along(POPULATION_ARMS)) {
    arm <- POPULATION_ARMS[j]
    z <- panel[population_arm == arm][match(LEVELS, level)]
    x <- 1:4 + c(-0.05, 0.05)[j]
    lines(x, z$delta_mae, col = ARM_COLORS[arm], lwd = 2, type = "b", pch = 15 + j)
    segments(x, z$ci_lower, x, z$ci_upper, col = ARM_COLORS[arm])
    segments(x - 0.025, z$ci_lower, x + 0.025, z$ci_lower, col = ARM_COLORS[arm])
    segments(x - 0.025, z$ci_upper, x + 0.025, z$ci_upper, col = ARM_COLORS[arm])
  }
}
mtext("Mobility information is most useful at low mutation rates", outer = TRUE,
      side = 3, line = 1, font = 2, cex = 1.2)
mtext("Mobility level", outer = TRUE, side = 1, line = 3.2)
legend("bottom", inset = -0.42, xpd = NA, horiz = TRUE, bty = "n",
       legend = ARM_LABELS[POPULATION_ARMS], col = ARM_COLORS[POPULATION_ARMS],
       lwd = 2, pch = 16:17)
dev.off()

main <- main_slice()
paired <- main[, .(delta_mae = mean(g_v1)),
               by = .(mobility_id, level, pop_arm, lambda_mut)]
open_png("02_population_arm_pairs.png", 11, 10)
par(mfrow = c(4, 4), mar = c(3, 3, 2, 1), oma = c(2, 2, 3, 1), las = 1)
for (level_name in LEVELS) {
  for (rate in MUTATION_RATES) {
    panel <- paired[level == level_name & lambda_mut == rate]
    wide <- dcast(panel, mobility_id ~ pop_arm, value.var = "delta_mae")
    ylim <- panel_range(wide$equal, wide$unequal)
    plot(c(1, 2), c(NA, NA), type = "n", xlim = c(0.8, 2.2), ylim = ylim,
         xaxt = "n", xlab = "", ylab = "",
         main = paste0(LEVEL_LABELS[level_name], ", rate ", rate), cex.main = 0.85)
    axis(1, at = 1:2, labels = c("Equal", "Unequal"), cex.axis = 0.8)
    draw_zero()
    apply(wide[, .(equal, unequal)], 1, function(values) {
      lines(1:2, values, col = adjustcolor("#555555", alpha.f = 0.55))
    })
    points(rep(1, nrow(wide)), wide$equal, pch = 16, col = ARM_COLORS["equal"])
    points(rep(2, nrow(wide)), wide$unequal, pch = 17, col = ARM_COLORS["unequal"])
  }
}
mtext("Paired population-arm comparison within each mobility matrix", outer = TRUE,
      side = 3, line = 1, font = 2, cex = 1.2)
mtext("Delta MAE (negative values favor V1)", outer = TRUE, side = 2, line = 0.5)
dev.off()

cap_results <- read_result("04_mutation_rate_by_distance_cap.csv")
open_png("03_mutation_rate_by_distance_cap.png", 11, 7)
par(mfrow = c(2, 4), mar = c(4, 4, 2.5, 1), oma = c(5, 1, 3, 1), las = 1)
for (arm in POPULATION_ARMS) {
  for (rate in MUTATION_RATES) {
    panel <- cap_results[population_arm == arm & mutation_rate == rate]
    ylim <- panel_range(panel$ci_lower, panel$ci_upper)
    plot(1:3, rep(NA_real_, 3), type = "n", ylim = ylim, xaxt = "n",
         xlab = "Maximum true distance", ylab = "Delta MAE",
         main = paste0(ARM_LABELS[arm], ", rate ", rate), cex.main = 0.9)
    axis(1, at = 1:3, labels = CAPS)
    draw_zero()
    for (level_name in LEVELS) {
      z <- panel[level == level_name][match(CAPS, maximum_true_distance)]
      lines(1:3, z$delta_mae, type = "b", pch = match(level_name, LEVELS) + 14,
            col = LEVEL_COLORS[level_name], lwd = 1.8)
    }
  }
}
mtext("Mutation rate changes the distance range where mobility helps", outer = TRUE,
      side = 3, line = 1, font = 2, cex = 1.2)
legend("bottom", inset = -0.35, xpd = NA, ncol = 2, bty = "n",
       legend = LEVEL_LABELS[LEVELS], col = LEVEL_COLORS[LEVELS], lwd = 2,
       pch = 15:18, cex = 0.8)
dev.off()

window_results <- read_result("05_window_sensitivity.csv")
open_png("04_window_sensitivity.png", 12, 5)
par(mfrow = c(1, 4), mar = c(4, 4, 3, 1), oma = c(1, 1, 3, 1), las = 1)
for (rate in MUTATION_RATES) {
  panel <- window_results[mutation_rate == rate]
  ylim <- panel_range(panel$delta_mae)
  plot(1:3, rep(NA_real_, 3), type = "n", ylim = ylim, xaxt = "n",
       xlab = "Window width (years)",
       ylab = if (rate == MUTATION_RATES[1]) "Delta MAE" else "",
       main = paste("Mutation rate =", rate))
  axis(1, at = 1:3, labels = WINDOW_WIDTHS)
  draw_zero()
  for (level_name in LEVELS) for (arm in POPULATION_ARMS) {
    z <- panel[level == level_name & population_arm == arm][match(WINDOW_WIDTHS, window_years)]
    lines(1:3, z$delta_mae, type = "b", col = LEVEL_COLORS[level_name],
          lty = match(arm, POPULATION_ARMS), pch = if (arm == "equal") 16 else 1)
  }
}
mtext("Sensitivity to sampling-window width", outer = TRUE, side = 3, line = 1,
      font = 2, cex = 1.2)
dev.off()

phase_results <- read_result("06_phase_sensitivity.csv")
open_png("05_phase_sensitivity.png", 12, 8)
par(mfrow = c(2, 2), mar = c(6, 4, 3, 1), oma = c(1, 1, 3, 1), las = 1)
for (rate in MUTATION_RATES) {
  panel <- phase_results[mutation_rate == rate]
  ylim <- panel_range(panel$delta_mae)
  plot(seq_along(PHASES), rep(NA_real_, length(PHASES)), type = "n", ylim = ylim,
       xaxt = "n", xlab = "Epidemic phase", ylab = "Delta MAE",
       main = paste("Mutation rate =", rate))
  axis(1, at = seq_along(PHASES), labels = unname(PHASE_LABELS[PHASES]),
       las = 2, cex.axis = 0.75)
  draw_zero()
  for (level_name in LEVELS) for (arm in POPULATION_ARMS) {
    z <- panel[level == level_name & population_arm == arm][match(PHASES, phase)]
    lines(seq_along(PHASES), z$delta_mae, type = "b", col = LEVEL_COLORS[level_name],
          lty = match(arm, POPULATION_ARMS), pch = if (arm == "equal") 16 else 1)
  }
}
mtext("Sensitivity to epidemic phase", outer = TRUE, side = 3, line = 1,
      font = 2, cex = 1.2)
dev.off()

design_results <- read_result("07_sampling_design_sensitivity.csv")
open_png("06_sampling_design_sensitivity.png", 11, 7)
par(mfrow = c(2, 4), mar = c(4, 4, 2.5, 1), oma = c(1, 1, 3, 1), las = 1)
for (arm in POPULATION_ARMS) {
  for (rate in MUTATION_RATES) {
    panel <- design_results[population_arm == arm & mutation_rate == rate]
    ylim <- panel_range(panel$delta_mae)
    plot(1:2, rep(NA_real_, 2), type = "n", ylim = ylim, xaxt = "n",
         xlab = "Sampling design", ylab = "Delta MAE",
         main = paste0(ARM_LABELS[arm], ", rate ", rate), cex.main = 0.9)
    axis(1, at = 1:2, labels = c("n300", "strat500"))
    draw_zero()
    for (level_name in LEVELS) {
      z <- panel[level == level_name][match(c("n300", "strat500"), design)]
      lines(1:2, z$delta_mae, type = "b", col = LEVEL_COLORS[level_name],
            pch = match(level_name, LEVELS) + 14, lwd = 1.8)
    }
  }
}
mtext("Sensitivity to the validation sampling design", outer = TRUE, side = 3,
      line = 1, font = 2, cex = 1.2)
dev.off()

bias_results <- read_result("08_bias_decomposition.csv")
open_png("07_bias_decomposition.png", 10, 7)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(1, 1, 3, 1), las = 1)
for (rate in MUTATION_RATES) {
  panel <- bias_results[mutation_rate == rate]
  xlim <- panel_range(panel$delta_mae)
  ylim <- panel_range(panel$delta_absolute_bias)
  plot(panel$delta_mae, panel$delta_absolute_bias, type = "n", xlim = xlim, ylim = ylim,
       xlab = "Delta MAE", ylab = "Delta absolute bias",
       main = paste("Mutation rate =", rate))
  abline(h = 0, v = 0, col = "grey75")
  abline(a = 0, b = 1, lty = 2)
  for (i in seq_len(nrow(panel))) {
    points(panel$delta_mae[i], panel$delta_absolute_bias[i],
           col = LEVEL_COLORS[panel$level[i]],
           pch = if (panel$population_arm[i] == "equal") 16 else 17, cex = 1.1)
  }
}
mtext("V1 primarily reduces the positive bias of V0", outer = TRUE, side = 3,
      line = 1, font = 2, cex = 1.2)
dev.off()

message("All English figures were reproduced with base R graphics.")
