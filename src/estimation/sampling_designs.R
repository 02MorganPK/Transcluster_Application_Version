###############################################################################
# sampling_designs.R
#
#
#
# ---------------------------------------------------------------------------
#
#
#
# ---------------------------------------------------------------------------
#
#
###############################################################################

SD_ROOT     <- Sys.getenv("PROJECT_ROOT", unset = normalizePath(getwd()))
SD_SIM_DIR  <- file.path(SD_ROOT, "outputs", "full", "simulation")
SD_DESIGN   <- file.path(SD_ROOT, "data", "design", "mobility_design.json")
SD_HELPERS  <- file.path(SD_ROOT, "src", "simulation_engine", "R")

if (!exists("rmmt_read_track")) {
  source(file.path(SD_HELPERS, "rubella_mmt_helpers.R"))
}

## ---------------------------------------------------------------------------
##
##   Thesis_session_4_random_city_resolution/config/random_city_config.R L17-30
## ---------------------------------------------------------------------------
SD_STAB_DEFAULT <- list(
  grid_dt        = 0.2,
  earliest       = 100,
  window         = 80,
  candidate_step = 1,

  total_I_relative_slope_limit = 0.003,  total_I_cv_limit = 0.25,
  city_I_relative_slope_limit  = 0.02,   city_I_cv_limit  = 0.75,
  total_U_relative_slope_limit = 0.003,  total_U_cv_limit = 0.08,
  city_U_relative_slope_limit  = 0.01,   city_U_cv_limit  = 0.15,
  city_q_relative_slope_limit  = 0.01,   city_q_cv_limit  = 0.15,

  sampling_width = 1,
  duration       = 600
)

SD_PHASE_LEVELS <- c("outbreak_peak", "pre_stable", "stable_early",
                     "stable_mid", "stable_late", "post_stable")

## ===========================================================================
## ===========================================================================
`%||%` <- function(a, b) if (is.null(a)) b else a

.sd_assert <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)

.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(force(expr))
  has <- exists(".Random.seed", envir = .GlobalEnv)
  old <- if (has) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (has) assign(".Random.seed", old, envir = .GlobalEnv)
    else suppressWarnings(rm(list = ".Random.seed", envir = .GlobalEnv))
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(expr)
}

.sd_pool <- function(track, t_lo = NULL, t_hi = NULL) {
  .sd_assert(all(c("host_id", "host_city", "infection_time") %in% names(track)),
             "track must contain host_id, host_city, infection_time, source_id, and source_city")
  if (nrow(track) == 0L) return(track)
  if (is.null(t_lo)) t_lo <- min(track$infection_time)
  if (is.null(t_hi)) t_hi <- max(track$infection_time) + 1e-9
  keep <- track$infection_time >= t_lo & track$infection_time < t_hi
  out <- track[keep, , drop = FALSE]
  out[order(out$infection_time), , drop = FALSE]
}

.sd_result <- function(design, smp, t_lo, t_hi, n_req, seed, pool_size, meta = list()) {
  tab <- if (nrow(smp)) table(factor(smp$host_city, levels = sort(unique(smp$host_city)))) else table(integer())
  structure(list(
    design      = design,
    t_lo        = t_lo,
    t_hi        = t_hi,
    width       = t_hi - t_lo,
    n_requested = n_req,
    n_obtained  = nrow(smp),
    pool_size   = pool_size,
    seed        = seed,
    t_first     = if (nrow(smp)) min(smp$infection_time) else NA_real_,
    t_last      = if (nrow(smp)) max(smp$infection_time) else NA_real_,
    span        = if (nrow(smp)) max(smp$infection_time) - min(smp$infection_time) else NA_real_,
    city_counts = tab,
    sample      = smp,
    meta        = meta
  ), class = "sd_sample")
}

print.sd_sample <- function(x, ...) {
  cat(sprintf("<sd_sample> design=%s  window=[%.3f, %.3f)  width=%.3f\n",
              x$design, x$t_lo, x$t_hi, x$width))
  cat(sprintf("  n_requested=%d  n_obtained=%d  pool=%d  seed=%s\n",
              x$n_requested, x$n_obtained, x$pool_size, as.character(x$seed %||% NA)))
  cat(sprintf("  sampled span=[%.3f, %.3f]  (%.3f yr)\n", x$t_first, x$t_last, x$span))
  cat("  city counts: ", paste(sprintf("city%s=%d", names(x$city_counts),
                                       as.integer(x$city_counts)), collapse = "  "), "\n")
  invisible(x)
}

sd_summarize <- function(x, nc = 4L) {
  cnt <- setNames(integer(nc), paste0("city", seq_len(nc)))
  if (length(x$city_counts)) {
    nm <- paste0("city", names(x$city_counts))
    cnt[nm] <- as.integer(x$city_counts)
  }
  data.frame(
    design      = x$design,
    t_lo        = x$t_lo,
    t_hi        = x$t_hi,
    width       = x$width,
    n_requested = x$n_requested,
    n_obtained  = x$n_obtained,
    pool_size   = x$pool_size,
    t_first     = x$t_first,
    t_last      = x$t_last,
    span        = x$span,
    as.list(cnt),
    stringsAsFactors = FALSE
  )
}

## ===========================================================================
## ===========================================================================
sd_regularize_state <- function(prev, ncity = NULL,
                                horizon = SD_STAB_DEFAULT$duration,
                                dt = SD_STAB_DEFAULT$grid_dt) {
  if (is.null(ncity)) ncity <- length(grep("^I[0-9]+$", names(prev)))
  need <- c(paste0("I", seq_len(ncity)), paste0("U", seq_len(ncity)))
  .sd_assert(all(need %in% names(prev)),
             "Two-stage stability screening requires both I(t) and U(t) prevalence columns")
  prev <- prev[order(prev$time), , drop = FALSE]
  tt  <- seq(0, horizon, by = dt)
  idx <- findInterval(tt, prev$time)
  if (any(idx == 0L)) {
    first <- prev[1L, need, drop = FALSE]
    ans <- matrix(rep(as.numeric(first), each = length(tt)), nrow = length(tt))
    use <- idx > 0L
    ans[use, ] <- as.matrix(prev[idx[use], need, drop = FALSE])
  } else {
    ans <- as.matrix(prev[idx, need, drop = FALSE])
  }
  colnames(ans) <- need
  out <- data.frame(time = tt, ans, check.names = FALSE)
  out$I_total <- rowSums(out[, paste0("I", seq_len(ncity)), drop = FALSE])
  out$U_total <- rowSums(out[, paste0("U", seq_len(ncity)), drop = FALSE])
  attr(out, "icols") <- paste0("I", seq_len(ncity))
  attr(out, "ucols") <- paste0("U", seq_len(ncity))
  attr(out, "ncity") <- ncity
  attr(out, "dt")    <- dt
  out
}

sd_locf_grid <- function(prev, dt = SD_STAB_DEFAULT$grid_dt,
                         t_from = 0, t_to = SD_STAB_DEFAULT$duration, ...) {
  g <- sd_regularize_state(prev, horizon = t_to %||% SD_STAB_DEFAULT$duration, dt = dt)
  g[g$time >= t_from, , drop = FALSE]
}

sd_relative_slope <- function(t, y) {
  m <- mean(y)
  if (!is.finite(m) || m <= 1e-12) return(Inf)
  tc <- t - mean(t)
  sum(tc * (y - m)) / sum(tc^2) / m
}

sd_safe_cv <- function(y) if (mean(y) > 0) sd(y) / mean(y) else Inf

sd_q_series <- function(reg, C, N) {
  nc <- length(N)
  U  <- as.matrix(reg[, paste0("U", seq_len(nc)), drop = FALSE])
  Q  <- U %*% t(as.matrix(C))          # Q[a, i] = sum_j C[i,j] * U[a,j]
  sweep(Q, 2L, as.numeric(N), `/`)
}

## ===========================================================================
## ===========================================================================
##

sd_window_diagnostics <- function(reg, start, width, C, N,
                                  thr = SD_STAB_DEFAULT, q_all = NULL) {
  nc  <- length(N)
  use <- reg$time >= start & reg$time <= start + width + 1e-10
  t   <- reg$time[use]
  I   <- as.matrix(reg[use, paste0("I", seq_len(nc)), drop = FALSE])
  U   <- as.matrix(reg[use, paste0("U", seq_len(nc)), drop = FALSE])
  q   <- if (is.null(q_all)) sd_q_series(reg[use, , drop = FALSE], C, N)
         else q_all[use, , drop = FALSE]

  total_I <- rowSums(I); total_U <- rowSums(U)
  city_I_slope <- apply(I, 2L, function(y) sd_relative_slope(t, y))
  city_U_slope <- apply(U, 2L, function(y) sd_relative_slope(t, y))
  city_q_slope <- apply(q, 2L, function(y) sd_relative_slope(t, y))

  vals <- list(
    total_I_relative_slope    = sd_relative_slope(t, total_I),
    total_I_cv                = sd_safe_cv(total_I),
    max_city_I_relative_slope = max(abs(city_I_slope)),
    max_city_I_cv             = max(apply(I, 2L, sd_safe_cv)),
    total_U_relative_slope    = sd_relative_slope(t, total_U),
    total_U_cv                = sd_safe_cv(total_U),
    max_city_U_relative_slope = max(abs(city_U_slope)),
    max_city_U_cv             = max(apply(U, 2L, sd_safe_cv)),
    max_city_q_relative_slope = max(abs(city_q_slope)),
    max_city_q_cv             = max(apply(q, 2L, sd_safe_cv)),
    mean_total_I              = mean(total_I),
    min_total_I               = min(total_I),
    min_mean_city_I           = min(colMeans(I)),
    mean_U_fraction           = mean(sweep(U, 2L, as.numeric(N), `/`))
  )

  ok <- c(
    total_I_slope = abs(vals$total_I_relative_slope) <= thr$total_I_relative_slope_limit,
    total_I_cv    = vals$total_I_cv                  <= thr$total_I_cv_limit,
    city_I_slope  = vals$max_city_I_relative_slope   <= thr$city_I_relative_slope_limit,
    city_I_cv     = vals$max_city_I_cv               <= thr$city_I_cv_limit,
    total_U_slope = abs(vals$total_U_relative_slope) <= thr$total_U_relative_slope_limit,
    total_U_cv    = vals$total_U_cv                  <= thr$total_U_cv_limit,
    city_U_slope  = vals$max_city_U_relative_slope   <= thr$city_U_relative_slope_limit,
    city_U_cv     = vals$max_city_U_cv               <= thr$city_U_cv_limit,
    city_q_slope  = vals$max_city_q_relative_slope   <= thr$city_q_relative_slope_limit,
    city_q_cv     = vals$max_city_q_cv               <= thr$city_q_cv_limit)
  ok[is.na(ok)] <- FALSE

  ratio <- c(
    total_I_slope = abs(vals$total_I_relative_slope) / thr$total_I_relative_slope_limit,
    total_I_cv    = vals$total_I_cv                  / thr$total_I_cv_limit,
    city_I_slope  = vals$max_city_I_relative_slope   / thr$city_I_relative_slope_limit,
    city_I_cv     = vals$max_city_I_cv               / thr$city_I_cv_limit,
    total_U_slope = abs(vals$total_U_relative_slope) / thr$total_U_relative_slope_limit,
    total_U_cv    = vals$total_U_cv                  / thr$total_U_cv_limit,
    city_U_slope  = vals$max_city_U_relative_slope   / thr$city_U_relative_slope_limit,
    city_U_cv     = vals$max_city_U_cv               / thr$city_U_cv_limit,
    city_q_slope  = vals$max_city_q_relative_slope   / thr$city_q_relative_slope_limit,
    city_q_cv     = vals$max_city_q_cv               / thr$city_q_cv_limit)
  ratio[!is.finite(ratio)] <- Inf

  cbind(
    data.frame(window_start = start, window_end = start + width,
               n_grid = sum(use), pass = all(ok),
               violation = max(ratio),
               binding = names(which.max(ratio)),
               stringsAsFactors = FALSE),
    as.data.frame(vals),
    as.data.frame(as.list(ok)),
    stringsAsFactors = FALSE)
}

##
screen_stability <- function(prev, C, N,
                             dt             = SD_STAB_DEFAULT$grid_dt,
                             earliest       = SD_STAB_DEFAULT$earliest,
                             window         = SD_STAB_DEFAULT$window,
                             candidate_step = SD_STAB_DEFAULT$candidate_step,
                             duration       = SD_STAB_DEFAULT$duration,
                             thr            = SD_STAB_DEFAULT,
                             reg            = NULL) {

  .sd_assert(!missing(C) && !is.null(C), "screen_stability requires encounter matrix C")
  .sd_assert(!missing(N) && !is.null(N), "screen_stability requires city populations N")
  N  <- as.numeric(N)
  nc <- length(N)
  reg <- reg %||% sd_regularize_state(prev, ncity = nc, horizon = duration, dt = dt)
  .sd_assert(duration - window >= earliest,
             sprintf("No %.0f-year candidate window exists with duration=%.0f and earliest=%.0f",
                     window, duration, earliest))

  q_all  <- sd_q_series(reg, C, N)
  starts <- seq(earliest, duration - window, by = candidate_step)
  tab <- do.call(rbind, lapply(starts, function(s)
    sd_window_diagnostics(reg, s, window, C, N, thr = thr, q_all = q_all)))

  hit <- which(tab$pass)
  status <- if (length(hit)) "stable" else "no_stable_window"
  q1 <- if (length(hit)) hit[[1L]] else NA_integer_

  structure(list(
    status       = status,
    stable_start = if (length(hit)) tab$window_start[q1] else NA_real_,
    stable_end   = if (length(hit)) tab$window_end[q1]   else NA_real_,
    n_pass       = length(hit),
    n_candidates = nrow(tab),
    windows      = tab,
    best_relaxed = tab[which.min(tab$violation), , drop = FALSE],
    reg          = reg,
    q            = q_all,
    settings     = list(dt = dt, earliest = earliest, window = window,
                        candidate_step = candidate_step, duration = duration,
                        thresholds = thr[grep("_limit$", names(thr))])
  ), class = "sd_stability")
}

print.sd_stability <- function(x, ...) {
  s <- x$settings
  cat(sprintf("<sd_stability> stage=1 window=%.0f yr dt=%.2f earliest=%.0f step=%.0f candidates=%d passed=%d\n",
              s$window, s$dt, s$earliest, s$candidate_step, x$n_candidates, x$n_pass))
  if (x$status == "stable") {
    cat(sprintf("  status=%s  stable period = [%.1f, %.1f]  (%.0f yr)\n",
                x$status, x$stable_start, x$stable_end, x$stable_end - x$stable_start))
  } else {
    b <- x$best_relaxed
    cat(sprintf("  status=%s closest_window=[%.1f, %.1f] violation=%.3f binding=%s\n",
                x$status, b$window_start, b$window_end, b$violation, b$binding))
  }
  invisible(x)
}

diagnose_window <- function(reg, t_lo, width, C, N, thr = SD_STAB_DEFAULT) {
  sd_window_diagnostics(reg, t_lo, width, C, N, thr = thr)
}

## ===========================================================================
## ===========================================================================
##   pre_stable    : stable_start - 10
##   stable_early  : stable_start + 5
##   stable_mid    : (stable_start + stable_end) / 2
##   stable_late   : stable_end - 5
make_phase_windows <- function(reg, stable_start, stable_end,
                               width    = SD_STAB_DEFAULT$sampling_width,
                               duration = SD_STAB_DEFAULT$duration) {
  .sd_assert(is.finite(stable_start) && is.finite(stable_end),
             "make_phase_windows requires finite stable_start and stable_end values")
  icols   <- grep("^I[0-9]+$", names(reg), value = TRUE)
  total_I <- rowSums(reg[, icols, drop = FALSE])

  eligible_peak <- which(reg$time >= 1 & reg$time < max(1.2, stable_start - 15))
  if (!length(eligible_peak)) eligible_peak <- which(reg$time < stable_start)
  peak <- reg$time[eligible_peak[which.max(total_I[eligible_peak])]]

  centers <- c(peak,
               stable_start - 10,
               stable_start + 5,
               (stable_start + stable_end) / 2,
               stable_end - 5,
               min(duration - width / 2, stable_end + 20))

  data.frame(
    phase        = factor(SD_PHASE_LEVELS, levels = SD_PHASE_LEVELS),
    phase_order  = seq_along(SD_PHASE_LEVELS),
    center       = centers,
    sample_start = pmax(0, centers - width / 2),
    sample_end   = pmin(duration, centers + width / 2),
    width        = width,
    stringsAsFactors = FALSE)
}

## ===========================================================================
## ===========================================================================
##
noextinction_scan <- function(prev, establish_at = 100) {
  icols <- grep("^I[0-9]+$", names(prev), value = TRUE)
  it <- rowSums(prev[, icols, drop = FALSE])
  i0 <- which(it >= establish_at)[1L]
  t_est <- if (is.na(i0)) NA_real_ else prev$time[i0]
  post  <- if (is.na(t_est)) rep(FALSE, length(it)) else prev$time > t_est
  list(
    establish_at       = establish_at,
    t_est              = t_est,
    n_rows_I1_all      = sum(it == 1),
    n_rows_I1_post_est = sum(it[post] == 1),
    t_last_I1          = if (any(it == 1)) max(prev$time[it == 1]) else NA_real_,
    min_I_post_est     = if (any(post)) min(it[post]) else NA_real_,
    flag_post_est      = sum(it[post] == 1) > 0
  )
}

noextinction_footprint <- function(prev, t_lo, t_hi) {
  icols <- grep("^I[0-9]+$", names(prev), value = TRUE)
  keep  <- prev$time >= t_lo & prev$time < t_hi
  sub   <- prev[keep, , drop = FALSE]
  it    <- rowSums(sub[, icols, drop = FALSE])
  list(
    t_lo          = t_lo,
    t_hi          = t_hi,
    n_rows        = nrow(sub),
    min_I_total   = if (length(it)) min(it) else NA_real_,
    n_rows_I_eq_1 = sum(it == 1),
    frac_I_eq_1   = if (length(it)) mean(it == 1) else NA_real_,
    flag          = isTRUE(length(it) > 0 && min(it) <= 1)
  )
}

## ===========================================================================
## ===========================================================================

sample_random <- function(track, n = 300, t_lo = NULL, t_hi = NULL, seed = NULL) {
  pool <- .sd_pool(track, t_lo, t_hi)
  tl <- if (is.null(t_lo)) min(track$infection_time) else t_lo
  th <- if (is.null(t_hi)) max(track$infection_time) + 1e-9 else t_hi
  smp <- .with_seed(seed, {
    if (nrow(pool) <= n) pool
    else pool[sort(sample.int(nrow(pool), n)), , drop = FALSE]
  })
  .sd_result("random", smp, tl, th, n, seed, nrow(pool))
}

sample_monthly <- function(track, n = 300, t_lo = NULL, t_hi = NULL, seed = NULL,
                           months_per_year = 12) {
  pool <- .sd_pool(track, t_lo, t_hi)
  tl <- if (is.null(t_lo)) min(track$infection_time) else t_lo
  th <- if (is.null(t_hi)) max(track$infection_time) + 1e-9 else t_hi

  m_lo <- floor(tl * months_per_year)
  m_hi <- ceiling(th * months_per_year) - 1
  n_months <- as.integer(m_hi - m_lo + 1)
  .sd_assert(n_months >= 1L, "The time window is too short for monthly stratification")
  quota <- ceiling(n / n_months)

  res <- .with_seed(seed, {
    if (nrow(pool) == 0L) {
      list(idx = integer(0), n_months_used = 0L, n_after_quota = 0L, topped_up = 0L, trimmed = 0L)
    } else {
      m   <- floor(pool$infection_time * months_per_year)
      grp <- split(seq_len(nrow(pool)), factor(m, levels = m_lo:m_hi))
      picked <- unlist(lapply(grp, function(ii) {
        if (length(ii) == 0L) integer(0)
        else if (length(ii) <= quota) ii
        else sample(ii, quota)
      }), use.names = FALSE)
      n_after <- length(picked)
      n_used  <- sum(vapply(grp, length, integer(1)) > 0L)
      topped <- 0L; trimmed <- 0L
      if (length(picked) < n) {
        rest <- setdiff(seq_len(nrow(pool)), picked)
        take <- min(n - length(picked), length(rest))
        if (take > 0L) {
          picked <- c(picked, if (length(rest) == 1L) rest else sample(rest, take))
          topped <- take
        }
      } else if (length(picked) > n) {
        trimmed <- length(picked) - n
        picked  <- sample(picked, n)
      }
      list(idx = sort(picked), n_months_used = n_used, n_after_quota = n_after,
           topped_up = topped, trimmed = trimmed)
    }
  })

  smp <- pool[res$idx, , drop = FALSE]
  .sd_result("monthly", smp, tl, th, n, seed, nrow(pool),
             meta = list(months_per_year = months_per_year,
                         n_months        = n_months,
                         n_months_with_cases = res$n_months_used,
                         quota_per_month = quota,
                         n_after_quota   = res$n_after_quota,
                         topped_up       = res$topped_up,
                         trimmed         = res$trimmed))
}

sample_fixed_window <- function(track, n = 300, width = 30, stride = width,
                                t_lo = NULL, t_hi = NULL, seed = NULL,
                                method = c("random", "monthly"),
                                drop_empty = TRUE) {
  method <- match.arg(method)
  if (is.null(t_lo)) t_lo <- 0
  if (is.null(t_hi)) t_hi <- ceiling(max(track$infection_time))
  .sd_assert(width > 0 && stride > 0, "width and stride must be positive")
  starts <- seq(from = t_lo, to = t_hi - width, by = stride)
  .sd_assert(length(starts) > 0L, "No complete fixed window fits the available time span")

  wins <- vector("list", length(starts))
  for (i in seq_along(starts)) {
    s   <- starts[i]
    sd_i <- if (is.null(seed)) NULL else as.integer(seed) + i - 1L
    f   <- if (method == "random") sample_random else sample_monthly
    z   <- f(track, n = n, t_lo = s, t_hi = s + width, seed = sd_i)
    z$design <- paste0("fixed_window[", method, "]")
    z$meta$window_index <- i
    wins[[i]] <- z
  }
  names(wins) <- sprintf("w%02d_%g_%g", seq_along(starts), starts, starts + width)
  if (drop_empty) wins <- wins[vapply(wins, function(z) z$n_obtained > 0L, logical(1))]
  summ <- do.call(rbind, lapply(wins, sd_summarize))
  structure(list(design = paste0("fixed_window[", method, "]"),
                 width = width, stride = stride, n_requested = n,
                 n_windows = length(wins), windows = wins, summary = summ),
            class = "sd_window_set")
}

print.sd_window_set <- function(x, ...) {
  cat(sprintf("<sd_window_set> %s  width=%g  stride=%g  n_windows=%d  n/window=%d\n",
              x$design, x$width, x$stride, x$n_windows, x$n_requested))
  print(x$summary, row.names = FALSE)
  invisible(x)
}

sd_eligible_cases <- function(track, t_lo, t_hi) {
  which(track$source_id > 0 &
        track$infection_time >= t_lo & track$infection_time < t_hi)
}

sample_phase_windows <- function(track, prev, C, N, n = 300,
                                 width  = SD_STAB_DEFAULT$sampling_width,
                                 method = c("random", "monthly"),
                                 seed   = NULL,
                                 stability = NULL,
                                 duration  = SD_STAB_DEFAULT$duration,
                                 ...) {
  method <- match.arg(method)
  st <- stability %||% screen_stability(prev, C, N, duration = duration, ...)
  .sd_assert(st$status == "stable",
             "No stable period was found, so phase windows cannot be assigned")
  win <- make_phase_windows(st$reg, st$stable_start, st$stable_end,
                            width = width, duration = duration)

  wins <- vector("list", nrow(win))
  for (i in seq_len(nrow(win))) {
    sd_i <- if (is.null(seed)) NULL else as.integer(seed) + i - 1L
    f <- if (method == "random") sample_random else sample_monthly
    z <- f(track, n = n, t_lo = win$sample_start[i], t_hi = win$sample_end[i], seed = sd_i)
    z$design <- paste0("phase_window[", method, "]")
    ne <- noextinction_footprint(prev, win$sample_start[i], win$sample_end[i])
    z$meta <- c(z$meta, list(
      phase        = as.character(win$phase[i]),
      phase_order  = win$phase_order[i],
      center       = win$center[i],
      stable_start = st$stable_start,
      stable_end   = st$stable_end,
      n_eligible   = length(sd_eligible_cases(track, win$sample_start[i], win$sample_end[i])),
      noextinction = ne,
      noextinction_flag = ne$flag))
    wins[[i]] <- z
  }
  names(wins) <- as.character(win$phase)
  summ <- do.call(rbind, lapply(seq_along(wins), function(i)
    cbind(phase = names(wins)[i], sd_summarize(wins[[i]], nc = length(N)),
          n_eligible = wins[[i]]$meta$n_eligible,
          stringsAsFactors = FALSE)))
  structure(list(design = paste0("phase_window[", method, "]"),
                 width = width, stride = NA_real_, n_requested = n,
                 stable_start = st$stable_start, stable_end = st$stable_end,
                 n_windows = length(wins), windows = wins,
                 phase_table = win, summary = summ, stability = st),
            class = "sd_window_set")
}

sample_stable_window <- function(track, prev, C, N, n = 300,
                                 phase  = "stable_mid",
                                 width  = SD_STAB_DEFAULT$sampling_width,
                                 method = c("random", "monthly"),
                                 seed   = NULL,
                                 stability = NULL,
                                 ...) {
  method <- match.arg(method)
  .sd_assert(phase %in% SD_PHASE_LEVELS,
             sprintf("phase must be one of: %s", paste(SD_PHASE_LEVELS, collapse = "/")))
  z <- sample_phase_windows(track, prev, C, N, n = n, width = width,
                            method = method, seed = seed, stability = stability, ...)
  out <- z$windows[[phase]]
  out$design <- paste0("stable_window[", method, ", ", phase, "]")
  out
}

## ===========================================================================
## ===========================================================================
sd_run_ids <- function(sim_dir = SD_SIM_DIR, pattern = NULL) {
  ids <- sort(list.dirs(sim_dir, full.names = FALSE, recursive = FALSE))
  if (!is.null(pattern)) ids <- grep(pattern, ids, value = TRUE)
  ids
}

sd_run_ids_n04 <- function(sim_dir = SD_SIM_DIR)
  sd_run_ids(sim_dir, "^(equal|unequal)__n04")

##    N = pop_vec(n, arm)，C = M %*% t(M)）
SD_N_PER_CITY <- 10000L
sd_pop_vec <- function(n, arm) {
  if (arm == "equal") return(rep(SD_N_PER_CITY, n))
  as.integer(round(SD_N_PER_CITY * seq(1.6, 0.4, length.out = n)))
}

sd_run_CN <- function(run_id, design_path = SD_DESIGN) {
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("The jsonlite package is required to read mobility_design.json", call. = FALSE)
  parts  <- strsplit(run_id, "__", fixed = TRUE)[[1L]]
  .sd_assert(length(parts) >= 3L, sprintf("Cannot parse run_id: %s", run_id))
  arm    <- parts[[1L]]
  mob_id <- parts[[2L]]
  design <- jsonlite::fromJSON(design_path, simplifyVector = FALSE)
  .sd_assert(!is.null(design[[mob_id]]), sprintf("mobility_design.json is missing %s", mob_id))
  spec <- design[[mob_id]]
  n    <- as.integer(spec$n_cities)
  M    <- matrix(unlist(spec$M), nrow = n, byrow = TRUE)
  M    <- M / rowSums(M)
  N    <- sd_pop_vec(n, arm)
  C    <- M %*% t(M)
  dimnames(C) <- list(paste0("city", seq_len(n)), paste0("city", seq_len(n)))
  list(run_id = run_id, pop_arm = arm, mobility_id = mob_id,
       n_cities = n, M = M, C = C, N = N)
}

sd_load_run <- function(run_id, sim_dir = SD_SIM_DIR, nc = NULL,
                        what = c("both", "prev", "track")) {
  what <- match.arg(what)
  d <- file.path(sim_dir, run_id)
  .sd_assert(dir.exists(d), sprintf("Run directory not found: %s", d))
  cn <- sd_run_CN(run_id)
  if (is.null(nc)) nc <- cn$n_cities
  out <- list(run_id = run_id, dir = d, C = cn$C, N = cn$N,
              n_cities = cn$n_cities, pop_arm = cn$pop_arm,
              mobility_id = cn$mobility_id)
  if (what %in% c("both", "prev"))
    out$prev  <- rmmt_read_pop(file.path(d, "prevalence.txt"), nc)
  if (what %in% c("both", "track"))
    out$track <- rmmt_read_track(file.path(d, "case_tracking.txt"))
  out
}

## ===========================================================================
## ===========================================================================
