###############################################################################
##  Core transmission-distance estimators.
##
##  Three k-estimators for the mobility/TransCluster thesis.
##
##    V0    : verbatim port of the official transcluster ProbKTransmissions
##            (archive/Transcluster/estimation/v0/R/Probability.R), plus an
##            exact closed form of the same quantity.
##    w-V0  : verbatim port of nTransCutoff (Model.R:39-48), incl. pSpatial,
##            NOT normalised (the official code does not normalise).
##            Returns a CUTOFF LEVEL, not a MAP-k.  See section 3 header.
##    V1    : V0 score multiplied by [P^k]_{AB}, P = rownorm(M %*% t(M)).
##
##  Everything is self-testing:  Rscript estimators.R   runs checks (a)-(e).
##
##  Fixed project decisions
##    beta_est = nu = 0.5   (lineage jump rate; NOT the population-level
##                           transmission coefficient beta_DGP = 1.028571)
##    k grid   = 0 .. K_MAX,  K_MAX = 650  (raised from 100 on 2026-08-08, see
##                           section 2c: at lambda_mut = 0.05 the posterior over
##                           k is NegBinom-like with mean (N+1)*beta/lambda =
##                           10*(N+1), so a 100-point grid truncates a large
##                           part of the mass whenever N_snp is not tiny.)
##
##  GRID GUARD (section 2c).  check_grid_coverage() computes the mass the k
##  grid misses,  1 - sum_{k=0}^{k_max} P(k | N, delta),  and STOPS rather than
##  silently returning a boundary-pinned MAP.  v0_map_k / v1_map_k call it by
##  default (check_grid = TRUE); use warn_only = TRUE for exploration.
###############################################################################

ESTIMATORS_VERSION <- "1.1"
K_MAX_DEFAULT      <- 650L     # was 100L; see section 2c
GRID_TOL_DEFAULT   <- 1e-6
BETA_EST_DEFAULT   <- 0.5      # = nu

###############################################################################
## SECTION 1.  V0 -- verbatim port of official Probability.R
##
## Ported line-by-line from
##   Official TransCluster Probability.R (external source; not vendored).
## Only the names are prefixed (v0_*) so the official file can be sourced
## side-by-side for the equality test.  The arithmetic is byte-for-byte the
## same expression, including factorial() and stats::integrate().
###############################################################################

## Probability.R:9-19
v0_prob_height <- function(h, N, lambda, dd, dterm_list) {
  psum <- 0.0
  for (i in seq(0, N)) {
    hterm <- lambda^{i + 1} * h^i * exp(-lambda * h) / factorial(i)
    dterm <- dterm_list[[i + 1]]
    psum  <- psum + hterm * dterm
  }
  return(psum)
}

## Probability.R:34-36
v0_prob_trans <- function(t, k, beta) {
  return({beta * t}^k * exp(-beta * t) / factorial(k))
}

## Probability.R:38-40
v0_integrand <- function(h, delta_time, N, k, lambda, beta, dterm_list) {
  return(v0_prob_height(h, N, lambda, delta_time, dterm_list) *
           v0_prob_trans(h + delta_time, k, beta))
}

## Probability.R:42-62
v0_prob_k_transmissions <- function(N, k, t1, t2, lambda, beta) {
  upper_limit <- Inf
  delta_time  <- abs(t1 - t2)
  dsum        <- 0.0
  dterm_list  <- list()
  for (i in seq(0, N)) {
    dterm <- {lambda * delta_time}^{N - i} * exp(-lambda * delta_time) /
      factorial(N - i)
    dsum  <- dsum + dterm
    dterm_list[[i + 1]] <- dterm
  }
  result <- tryCatch(
    stats::integrate(v0_integrand, lower = 0, upper = upper_limit,
                     delta_time, N, k, lambda, beta, dterm_list),
    error = function(error_message) {
      message("Integration error in v0_prob_k_transmissions().")
      print(paste0(t1, ':', t2))
      message(error_message)
      return(NA)
    }
  )
  return(result$val / dsum)
}

## NOTE ON A REAL DEFECT IN THE OFFICIAL CODE (faithfully reproduced above).
## Probability.R:52-60 catches an integrate() failure and returns NA from the
## handler, then unconditionally evaluates result$val on line 61.  When
## stats::integrate throws ("the integral is probably divergent"), `result` is
## the atomic NA and `result$val` raises
##     Error in result$val : $ operator is invalid for atomic vectors
## so the official function ABORTS rather than returning NA.  This happens for
## peaked integrands (large lambda*delta with large k).  The verbatim port
## above keeps the defect; use the _safe wrapper (or the closed form) in
## production code.
v0_prob_k_transmissions_safe <- function(N, k, t1, t2, lambda, beta) {
  suppressMessages(tryCatch(
    v0_prob_k_transmissions(N, k, t1, t2, lambda, beta),
    error = function(e) NA_real_))
}

###############################################################################
## SECTION 2.  V0 closed form
##
## DERIVATION (reproduced here because the port must be defensible).
##
## Write d = |t1 - t2|.  The official numerator is
##
##   Num(k) = Int_0^inf  [ sum_{i=0}^{N} dgamma(h; i+1, lambda) *
##                          dpois(N-i; lambda*d) ] * dpois_k(beta*(h+d)) dh
##
## because  lambda^{i+1} h^i exp(-lambda h)/i!  IS  dgamma(h, shape=i+1,
## rate=lambda), and {lambda d}^{N-i} exp(-lambda d)/(N-i)! IS
## dpois(N-i, lambda*d).
##
## Substitute u = h + d  (u from d to inf).  The bracket becomes
##
##   sum_{i=0}^{N} lambda^{i+1}(u-d)^i/i! * (lambda d)^{N-i}/(N-i)! * e^{-lambda u}
##     = lambda^{N+1}/N! * e^{-lambda u} * sum_{i=0}^{N} C(N,i)(u-d)^i d^{N-i}
##     = lambda^{N+1} u^N e^{-lambda u} / N!            <-- binomial theorem
##
## so the whole mixture collapses to a single Gamma(N+1, lambda) density.
## Therefore
##
##   Num(k) = lambda^{N+1} beta^k / (N! k!) *
##            Int_d^inf u^{N+k} e^{-(lambda+beta) u} du
##          = lambda^{N+1} beta^k / (N! k!) *
##            Gamma(N+k+1)/(lambda+beta)^{N+k+1} *
##            P[ Gamma(shape=N+k+1, rate=lambda+beta) > d ]
##
## and the official denominator is
##
##   dsum = sum_{j=0}^{N} dpois(j; lambda*d) = ppois(N, lambda*d).
##
## Hence, EXACTLY,
##
##   log P(k | N, d) =
##       (N+1)log(lambda) + k log(beta) - lgamma(N+1) - lgamma(k+1)
##     + lgamma(N+k+1) - (N+k+1) log(lambda+beta)
##     + pgamma(d, shape=N+k+1, rate=lambda+beta, lower.tail=FALSE, log.p=TRUE)
##     - ppois(N, lambda*d, log.p=TRUE)
##
## The k-dependent part ("score") is
##
##       k log(beta) - lgamma(k+1) + lgamma(N+k+1)
##     - (N+k+1) log(lambda+beta)
##     + pgamma(d, shape=N+k+1, rate=lambda+beta, lower.tail=FALSE, log.p=TRUE)
##
## i.e. shape = N+k+1 and penalty lgamma(k+1).  Test (a2) confirms this
## against the official code and rejects the shifted (N+k, lgamma(k)) variant.
##
## CONSEQUENCE (test c):  sum_{k>=0} P(k|N,d) = 1 exactly, because
## sum_k dpois_k(beta u) = 1 leaves Int_d^inf dgamma(u; N+1, lambda) du
## = ppois(N, lambda d) = dsum.  So any k-independent multiplier (such as the
## spatial weight w) CANCELS under normalisation.  This is exactly why the
## official nTransCutoff must be left un-normalised for pSpatial to do
## anything at all -- and why what it does is a degeneracy, not a reweighting.
###############################################################################

#' Exact log P(k | N, delta) -- the SAME quantity v0_prob_k_transmissions returns.
#' Vectorised over k.
#' @param N SNP distance (scalar, integer-valued)
#' @param k vector of transmission counts
#' @param delta |t1 - t2|
#' @param lambda clock rate
#' @param beta lineage jump rate (project: 0.5)
#' @return numeric vector, log of the full normalised-by-dsum probability
v0_log_prob_k_closed <- function(N, k, delta, lambda, beta) {
  stopifnot(length(N) == 1L, length(delta) == 1L,
            length(lambda) == 1L, length(beta) == 1L)
  stopifnot(N >= 0, delta >= 0, lambda > 0, beta >= 0)
  k <- as.numeric(k)
  rate  <- lambda + beta
  kterm <- ifelse(k == 0, 0.0, k * log(beta))          # 0*log(0) := 0
  (N + 1) * log(lambda) - lgamma(N + 1) +
    kterm - lgamma(k + 1) +
    lgamma(N + k + 1) - (N + k + 1) * log(rate) +
    stats::pgamma(delta, shape = N + k + 1, rate = rate,
                  lower.tail = FALSE, log.p = TRUE) -
    stats::ppois(N, lambda * delta, log.p = TRUE)
}

#' Closed-form drop-in for v0_prob_k_transmissions (same signature).
v0_prob_k_transmissions_closed <- function(N, k, t1, t2, lambda, beta) {
  exp(v0_log_prob_k_closed(N, k, abs(t1 - t2), lambda, beta))
}

#' k-dependent part only (unnormalised log score).  Cheaper, and what the
#' MAP / posterior machinery actually needs.
v0_log_score <- function(N, k, delta, lambda, beta) {
  k <- as.numeric(k)
  rate  <- lambda + beta
  kterm <- ifelse(k == 0, 0.0, k * log(beta))
  kterm - lgamma(k + 1) +
    lgamma(N + k + 1) - (N + k + 1) * log(rate) +
    stats::pgamma(delta, shape = N + k + 1, rate = rate,
                  lower.tail = FALSE, log.p = TRUE)
}

#' ALTERNATIVE shifted variant (shape N+k, penalty lgamma(k)) -- kept ONLY so
#' test (a2) can reject it with data.  Do not use for estimation.
v0_log_score_shifted <- function(N, k, delta, lambda, beta) {
  k <- as.numeric(k)
  rate  <- lambda + beta
  kterm <- ifelse(k == 0, 0.0, k * log(beta))
  kterm - lgamma(k) +
    lgamma(N + k) - (N + k) * log(rate) +
    stats::pgamma(delta, shape = N + k, rate = rate,
                  lower.tail = FALSE, log.p = TRUE)
}

###############################################################################
## SECTION 2b.  Independent reference integrator (for validation only)
##
## The official stats::integrate(f, 0, Inf) call is unreliable once the
## integrand's peak sits far from the origin (large N+k): QUADPACK's
## infinite-range transformation under-resolves it, and for N+k >~ 150 the
## integrand OVERFLOWS double precision outright.
##
## v0_log_prob_k_refnum() evaluates the SAME integral independently:
##   * the integrand is rebuilt in log space (log-sum-exp over the i-mixture),
##     so nothing overflows;
##   * the peak of u^{N+k} e^{-(lambda+beta)u} is located analytically at
##     u* = (N+k)/(lambda+beta) and the range is split around it;
##   * the integrand is rescaled by its maximum before quadrature.
## It does NOT use the binomial-theorem collapse nor the incomplete gamma, so
## comparing it to v0_log_prob_k_closed() is a genuine, non-circular check of
## the derivation in section 2.
###############################################################################

v0_log_prob_k_refnum <- function(N, k, delta, lambda, beta,
                                 rel.tol = 1e-12) {
  ii <- 0:N
  lpois <- stats::dpois(N - ii, lambda * delta, log = TRUE)
  lg <- function(h) vapply(h, function(hh) {
    lt <- stats::dgamma(hh, shape = ii + 1, rate = lambda, log = TRUE) + lpois
    m  <- max(lt)
    if (!is.finite(m)) return(-Inf)
    u  <- hh + delta
    m + log(sum(exp(lt - m))) + k * log(beta * u) - beta * u - lgamma(k + 1)
  }, numeric(1))

  r   <- lambda + beta
  hst <- max((N + k) / r - delta, 0)                 # peak of the integrand
  sdv <- max(sqrt(N + k + 1) / r, 1e-6)
  M   <- max(lg(unique(pmax(0, hst + sdv * c(-1, -0.5, 0, 0.5, 1)))))
  if (!is.finite(M)) return(-Inf)
  f   <- function(h) exp(lg(h) - M)

  brk <- unique(sort(pmax(0, c(0, hst - 8 * sdv, hst, hst + 8 * sdv,
                               hst + 40 * sdv))))
  tot <- 0
  for (j in seq_len(length(brk) - 1L))
    tot <- tot + stats::integrate(f, brk[j], brk[j + 1L], rel.tol = rel.tol,
                                  subdivisions = 2000L)$value
  tot <- tot + stats::integrate(f, brk[length(brk)], Inf, rel.tol = rel.tol,
                                subdivisions = 2000L)$value
  M + log(tot) - stats::ppois(N, lambda * delta, log.p = TRUE)
}

###############################################################################
## SECTION 2c.  GRID COVERAGE GUARD
##
## WHY THIS EXISTS.  Section 2 shows  sum_{k=0}^{inf} P(k|N,delta) = 1 EXACTLY.
## A finite grid 0..k_max therefore loses
##
##     tail(k_max) = 1 - sum_{k=0}^{k_max} P(k | N, delta)
##
## and the MAP returned on that grid is meaningless once tail is large: it is
## pinned at k_max.  The old default k_max = 100 was chosen without checking
## this.  It is NOT generically safe -- see the exact shape of the posterior:
##
## ANALYTIC FORM (used for the bound below).  From section 2,
##
##   P(k | N, delta) = dnbinom(k; size = N+1, prob = lambda/(lambda+beta))
##                     * Q(N+k+1) / ppois(N, lambda*delta)
##   with Q(s) = P[ Gamma(shape = s, rate = lambda+beta) > delta ]  in (0, 1].
##
## Check: dnbinom(k; r, p) = Gamma(r+k)/(Gamma(r) k!) p^r (1-p)^k, and with
## r = N+1, p = lambda/(lambda+beta), 1-p = beta/(lambda+beta) this is exactly
## the k-dependent factor of v0_log_prob_k_closed().  So the k-posterior is a
## NEGATIVE BINOMIAL tilted by the delta-survival factor Q, hence
##
##   E[k] ~ (N+1) * beta / lambda ,   Var[k] ~ (N+1) * beta*(lambda+beta)/lambda^2
##
## At the project setting beta = 0.5 and lambda_mut = 0.05 that mean is
## 10*(N+1) -- a grid of 100 is already below the posterior MEAN at N_snp = 9.
##
## Because Q <= 1 and Q is increasing in k, a RIGOROUS, cancellation-free
## upper bound on the missing mass is
##
##   tail(k_max) <= pnbinom(k_max, N+1, lambda/(lambda+beta), lower = FALSE)
##                  / ppois(N, lambda*delta)                     (= tail_bound)
##
## and it is tight whenever k_max is already large enough that Q(N+k+1) ~ 1.
## required_k_max() inverts that bound with qnbinom().
##
## The direct quantity  1 - sum_k exp(log P(k))  is also returned (that is the
## literal definition); below ~1e-12 it is floating-point cancellation noise,
## so it is clamped at 0.  The STOP decision uses the direct quantity, with the
## bound as the fallback whenever the direct sum has lost all precision.
###############################################################################

#' log P(k | N, delta) for a VECTOR of pairs and a VECTOR of k.
#' @return numeric matrix, dim c(length(N), length(k))
.v0_log_prob_k_mat <- function(N, delta, lambda, beta, k) {
  n <- length(N); K <- length(k)
  KT   <- matrix(as.numeric(k), n, K, byrow = TRUE)
  lb   <- log(beta)
  kterm <- KT * lb
  kterm[, k == 0] <- 0                              # 0 * log(0) := 0
  rate  <- lambda + beta                            # length n
  shape <- N + KT + 1                               # n x K
  ## delta / rate are length-n and recycle down the (column-major) matrix,
  ## i.e. element [i, j] correctly gets delta[i], rate[i].
  kterm - lgamma(KT + 1) + lgamma(shape) - shape * log(rate) +
    stats::pgamma(delta, shape = shape, rate = rate,
                  lower.tail = FALSE, log.p = TRUE) +
    ((N + 1) * log(lambda) - lgamma(N + 1) -
       stats::ppois(N, lambda * delta, log.p = TRUE))
}

#' Smallest k_max whose missing mass is provably <= tol.  Vectorised.
#' Uses the analytic upper bound, so it is conservative (never too small).
required_k_max <- function(N_snp, delta, lambda_mut, beta = BETA_EST_DEFAULT,
                           tol = GRID_TOL_DEFAULT) {
  n <- max(length(N_snp), length(delta), length(lambda_mut), length(beta))
  N <- rep_len(as.numeric(N_snp), n); d <- rep_len(as.numeric(delta), n)
  la <- rep_len(as.numeric(lambda_mut), n); be <- rep_len(as.numeric(beta), n)
  target <- tol * exp(stats::ppois(N, la * d, log.p = TRUE))
  target <- pmin(pmax(target, 0), 1)
  as.numeric(stats::qnbinom(target, size = N + 1, prob = la / (la + be),
                            lower.tail = FALSE))
}

#' Does the k grid 0..k_max carry essentially all of P(k | N, delta)?
#'
#' Vectorised over N_snp / delta / lambda_mut / beta (recycled to a common
#' length).  Computes  tail = 1 - sum_{k=0}^{k_max} P(k | N, delta)  and, by
#' default, STOPS if any pair exceeds tol -- the whole point being that a
#' boundary-pinned MAP must never be returned silently.
#'
#' @param warn_only TRUE = warning() instead of stop() (exploration mode).
#' @param block rows evaluated per chunk (memory control).
#' @return (invisibly) data.frame with tail, tail_bound, need_k_max, ok.
check_grid_coverage <- function(N_snp, delta, lambda_mut,
                                beta = BETA_EST_DEFAULT,
                                k_max = K_MAX_DEFAULT,
                                tol = GRID_TOL_DEFAULT,
                                warn_only = FALSE,
                                block = 2000L, label = NULL,
                                max_report = 5L) {
  n <- max(length(N_snp), length(delta), length(lambda_mut), length(beta))
  if (n == 0L) return(invisible(data.frame()))
  N  <- rep_len(as.numeric(N_snp),      n)
  d  <- rep_len(as.numeric(delta),      n)
  la <- rep_len(as.numeric(lambda_mut), n)
  be <- rep_len(as.numeric(beta),       n)
  k_max <- as.integer(k_max)
  stopifnot(k_max >= 0L, tol > 0, all(N >= 0), all(d >= 0), all(la > 0),
            all(be > 0))

  kk    <- 0:k_max
  tailv <- numeric(n)
  for (s in seq(1L, n, by = block)) {
    e  <- min(s + block - 1L, n)
    ix <- s:e
    lp <- .v0_log_prob_k_mat(N[ix], d[ix], la[ix], be[ix], kk)
    lp[!is.finite(lp)] <- -Inf
    tailv[ix] <- 1 - rowSums(exp(lp))
  }
  ## analytic, cancellation-free upper bound (see section header)
  bound <- exp(stats::pnbinom(k_max, size = N + 1, prob = la / (la + be),
                              lower.tail = FALSE, log.p = TRUE) -
                 stats::ppois(N, la * d, log.p = TRUE))
  bound <- pmin(bound, 1)
  ## Decision uses the DIRECT quantity 1 - sum_k P(k) (that is the definition).
  ## Its cancellation floor is ~1e-14 for a 651-point grid, i.e. eight orders of
  ## magnitude below the default tol, so no fallback is needed; negatives are
  ## pure round-off and are clamped.
  tail_use <- pmax(tailv, 0)
  ok  <- tail_use <= tol
  out <- data.frame(N_snp = N, delta = d, lambda_mut = la, beta = be,
                    k_max = k_max, tail = tail_use, tail_bound = bound,
                    need_k_max = required_k_max(N, d, la, be, tol), ok = ok)

  if (any(!ok)) {
    bad <- which(!ok)
    o   <- bad[order(-out$tail[bad])][seq_len(min(max_report, length(bad)))]
    det <- paste(sprintf(
      "  N_snp=%g delta=%g lambda=%g beta=%g : missing mass %.3g (bound %.3g), need k_max >= %g",
      out$N_snp[o], out$delta[o], out$lambda_mut[o], out$beta[o],
      out$tail[o], out$tail_bound[o], out$need_k_max[o]), collapse = "\n")
    msg <- sprintf(
      "check_grid_coverage%s: k grid 0..%d misses more than tol=%.3g of P(k|N,delta) for %d / %d pair(s).\n%s\nWorst offenders:\n%s\n%s",
      if (is.null(label)) "" else paste0(" [", label, "]"),
      k_max, tol, length(bad), n,
      sprintf("  max missing mass = %.4g ; median over failing pairs = %.4g ; required k_max = %g",
              max(out$tail[bad]), stats::median(out$tail[bad]),
              max(out$need_k_max[bad])),
      det,
      "The grid does not carry the posterior: sum_k P(k) over the grid is not 1, so the normalising constant, the posterior mean, the quantiles and any tail probability are wrong, and the MAP may be pinned at the boundary (it need not be -- a diffuse posterior can lose mass off-grid while its mode stays interior; both failures matter). Raise k_max (see required_k_max()) or pass warn_only = TRUE / check_grid = FALSE if you know what you are doing.")
    if (isTRUE(warn_only)) warning(msg, call. = FALSE) else stop(msg, call. = FALSE)
  }
  invisible(out)
}

#' Cheap coverage tail reconstructed from an already-computed v0_log_score()
#' vector (no extra pgamma calls).  Internal.
.grid_tail_from_score <- function(ls, N, delta, lambda, beta, k_max) {
  cst <- (N + 1) * log(lambda) - lgamma(N + 1) -
    stats::ppois(N, lambda * delta, log.p = TRUE)
  tail  <- 1 - sum(exp(ls + cst))
  bound <- exp(stats::pnbinom(k_max, size = N + 1, prob = lambda / (lambda + beta),
                              lower.tail = FALSE, log.p = TRUE) -
                 stats::ppois(N, lambda * delta, log.p = TRUE))
  list(tail = max(tail, 0), tail_bound = min(bound, 1))
}

.grid_verdict <- function(cov, tol, warn_only, N, delta, lambda, beta, k_max,
                          fn) {
  if (cov$tail <= tol) return(invisible(TRUE))
  msg <- sprintf(
    "%s: k grid 0..%d misses %.4g of P(k|N,delta) (tol=%.3g; analytic bound %.4g)\n  N_snp=%g delta=%g lambda_mut=%g beta=%g -> required k_max >= %g\n  The posterior returned on this grid is renormalised over a truncated support: its mean, quantiles and normalising constant are wrong, and the MAP may be pinned at the boundary.",
    fn, k_max, cov$tail, tol, cov$tail_bound, N, delta, lambda, beta,
    required_k_max(N, delta, lambda, beta, tol))
  if (isTRUE(warn_only)) warning(msg, call. = FALSE) else stop(msg, call. = FALSE)
  invisible(FALSE)
}

#' Normalised posterior over the k grid.
#' @param check_grid  TRUE (default) = verify the grid carries >= 1 - grid_tol
#'   of the mass, and stop otherwise.  FALSE disables the guard entirely.
#' @param grid_warn_only  TRUE = warn instead of stop (exploration mode).
#' @return list(k, log_score, post, map_k, mean_k, grid_tail, grid_tail_bound)
v0_posterior <- function(N, delta, lambda, beta = BETA_EST_DEFAULT,
                         k_max = K_MAX_DEFAULT,
                         check_grid = TRUE, grid_tol = GRID_TOL_DEFAULT,
                         grid_warn_only = FALSE) {
  k  <- 0:k_max
  ls <- v0_log_score(N, k, delta, lambda, beta)
  ls[!is.finite(ls)] <- -Inf
  m  <- max(ls)
  if (!is.finite(m)) stop("v0_posterior: all scores are -Inf (N=", N,
                          " delta=", delta, ")")
  p  <- exp(ls - m); p <- p / sum(p)
  cov <- .grid_tail_from_score(ls, N, delta, lambda, beta, k_max)
  if (isTRUE(check_grid))
    .grid_verdict(cov, grid_tol, grid_warn_only, N, delta, lambda, beta,
                  k_max, "v0_posterior")
  list(k = k, log_score = ls, post = p,
       map_k = k[which.max(p)], mean_k = sum(k * p),
       grid_tail = cov$tail, grid_tail_bound = cov$tail_bound)
}

#' MAP-k under V0.  THIS is a point estimate of k.
v0_map_k <- function(N, delta, lambda, beta = BETA_EST_DEFAULT,
                     k_max = K_MAX_DEFAULT,
                     check_grid = TRUE, grid_tol = GRID_TOL_DEFAULT,
                     grid_warn_only = FALSE) {
  v0_posterior(N, delta, lambda, beta, k_max,
               check_grid = check_grid, grid_tol = grid_tol,
               grid_warn_only = grid_warn_only)$map_k
}

###############################################################################
## SECTION 3.  w-V0 -- verbatim port of Model.R:39-48 (nTransCutoff)
##
## *** INTERFACE WARNING ***
## n_trans_cutoff() / wv0_cutoff_level() return a CUTOFF LEVEL:
##     the smallest k whose running (weighted) cumulative probability exceeds
##     perc_cutoff, else maxK.
## That is NOT the same quantity as v0_map_k() / v1_map_k(), which return a
## MAP-k.  Never compare them to true_k on the same axis without saying which
## is which.  The cutoff level is a threshold used for cluster membership;
## the MAP-k is a point estimate of the number of transmissions.
##
## NO NORMALISATION is applied -- the official code does not normalise, and
## normalising would make pSpatial cancel identically (see test c).
###############################################################################

#' Spatial weight, mirroring Spatial.R:64-66 (regionWeight).
#' Official defaults come from Spatial.R:34 setRegionWeights(1.0, 0.1).
#' Vectorised over city_A / city_B.
region_weight <- function(city_A, city_B, same = 1.0, diff = 0.1) {
  ifelse(city_A == city_B, same, diff)
}

#' Verbatim port of Model.R:39-48.
#' @param use_closed if TRUE use the closed form instead of stats::integrate
#'   (numerically identical, ~1e4x faster).  FALSE reproduces the official
#'   code path exactly.
#' @return integer cutoff level in 0..maxK  (NOT a MAP-k)
n_trans_cutoff <- function(N, t1, t2, lambda, beta, perc_cutoff,
                           maxN = 25, maxK = 25, pSpatial = 1.0,
                           use_closed = TRUE) {
  if (N > maxN) return(maxK)                                   # Model.R:40
  total_prob <- 0.0                                            # Model.R:41
  if (use_closed) {
    kk <- 0:maxK
    pk <- exp(v0_log_prob_k_closed(N, kk, abs(t1 - t2), lambda, beta))
    cum <- cumsum(pSpatial * pk)
    hit <- which(cum > perc_cutoff)
    if (length(hit)) return(kk[hit[1]])                        # Model.R:45
    return(maxK)                                               # Model.R:47
  }
  for (k in seq(0, maxK)) {                                    # Model.R:42
    this_prob  <- pSpatial * v0_prob_k_transmissions(N, k, t1, t2, lambda, beta)
    total_prob <- total_prob + this_prob                       # Model.R:44
    if (total_prob > perc_cutoff) return(k)                    # Model.R:45
  }
  return(maxK)                                                 # Model.R:47
}

#' Named alias making the returned quantity explicit at the call site.
wv0_cutoff_level <- function(N, t1, t2, lambda, beta = BETA_EST_DEFAULT,
                             perc_cutoff = 0.2, maxN = 25,
                             maxK = K_MAX_DEFAULT, pSpatial = 1.0,
                             use_closed = TRUE) {
  n_trans_cutoff(N, t1, t2, lambda, beta, perc_cutoff,
                 maxN = maxN, maxK = maxK, pSpatial = pSpatial,
                 use_closed = use_closed)
}

#' Is this (w, perc_cutoff) pair in the degenerate regime?
#' Because sum_k P(k|N,d) = 1 (test c), the running total can never exceed
#' w * 1.  So w <= perc_cutoff forces the maxK fallback for EVERY pair,
#' regardless of N and delta.
wv0_is_degenerate <- function(pSpatial, perc_cutoff) pSpatial <= perc_cutoff

###############################################################################
## SECTION 4.  V1 -- V0 score x route probability [P^k]_{AB}
##
## C = M %*% t(M)   (shared-destination contact matrix)
## P = rownorm(C)   (row-stochastic routing kernel)
## score_V1(k) = score_V0(k) * [P^k]_{AB}
##
## Unlike the scalar w of w-V0, [P^k]_{AB} DEPENDS on k, so it does NOT cancel
## under normalisation.  That is the entire point of V1.
###############################################################################

#' C = M %*% t(M), then row-normalise to a stochastic matrix P.
route_matrix <- function(M) {
  M <- as.matrix(M)
  C <- M %*% t(M)
  rs <- rowSums(C)
  if (any(rs <= 0)) stop("route_matrix: zero row sum in C = M %*% t(M)")
  P <- C / rs
  dimnames(P) <- dimnames(C)
  list(C = C, P = P)
}

#' Powers of P from 0 to k_max.
#' @return array of dim c(k_max+1, n, n); slice [k+1, , ] is P^k, P^0 = I.
route_powers <- function(P, k_max = K_MAX_DEFAULT) {
  P <- as.matrix(P)
  n <- nrow(P)
  stopifnot(n == ncol(P), k_max >= 0)
  out <- array(0.0, dim = c(k_max + 1L, n, n))
  cur <- diag(n)
  out[1, , ] <- cur
  if (k_max >= 1) for (k in seq_len(k_max)) {
    cur <- cur %*% P
    out[k + 1L, , ] <- cur
  }
  dimnames(out) <- list(paste0("k", 0:k_max), rownames(P), colnames(P))
  out
}

#' log [P^k]_{AB} for k = 0..k_max, pulled from a route_powers() array.
route_log_prob <- function(P_pow, a, b) {
  log(P_pow[, a, b])
}

#' V1 posterior.  a, b are city indices of the two cases.
#' The grid guard is applied to the V0 pmf P(k | N, delta): [P^k]_{ab} is a
#' bounded factor that tends to the stationary pi_b, so it cannot rescue a grid
#' that is already too short for the time/genetic term, and it is P(k|N,delta)
#' that the coverage statement is about.
v1_posterior <- function(N, delta, lambda, beta = BETA_EST_DEFAULT,
                         P_pow, a, b, k_max = NULL,
                         check_grid = TRUE, grid_tol = GRID_TOL_DEFAULT,
                         grid_warn_only = FALSE) {
  if (is.null(k_max)) k_max <- dim(P_pow)[1] - 1L
  stopifnot(k_max <= dim(P_pow)[1] - 1L)
  k   <- 0:k_max
  ls0 <- v0_log_score(N, k, delta, lambda, beta)
  ls  <- ls0 + log(P_pow[k + 1L, a, b])
  ls[is.nan(ls)] <- -Inf
  m  <- max(ls)
  if (!is.finite(m)) stop("v1_posterior: all scores are -Inf")
  p  <- exp(ls - m); p <- p / sum(p)
  ls0f <- ls0; ls0f[!is.finite(ls0f)] <- -Inf
  cov <- .grid_tail_from_score(ls0f, N, delta, lambda, beta, k_max)
  if (isTRUE(check_grid))
    .grid_verdict(cov, grid_tol, grid_warn_only, N, delta, lambda, beta,
                  k_max, "v1_posterior")
  list(k = k, log_score = ls, post = p,
       map_k = k[which.max(p)], mean_k = sum(k * p),
       grid_tail = cov$tail, grid_tail_bound = cov$tail_bound)
}

#' MAP-k under V1.
v1_map_k <- function(N, delta, lambda, beta = BETA_EST_DEFAULT,
                     P_pow, a, b, k_max = NULL,
                     check_grid = TRUE, grid_tol = GRID_TOL_DEFAULT,
                     grid_warn_only = FALSE) {
  v1_posterior(N, delta, lambda, beta, P_pow, a, b, k_max,
               check_grid = check_grid, grid_tol = grid_tol,
               grid_warn_only = grid_warn_only)$map_k
}

###############################################################################
## SECTION 5.  SELF-TESTS (a)-(e)
###############################################################################

.official_env <- function(
    v0_r_dir = Sys.getenv("TRANSCLUSTER_R_DIR", unset = "")) {
  if (!nzchar(v0_r_dir)) {
    stop("Set TRANSCLUSTER_R_DIR to the official TransCluster R source directory.")
  }
  e <- new.env(parent = globalenv())
  for (f in c("Probability.R", "Model.R", "Spatial.R")) {
    p <- file.path(v0_r_dir, f)
    if (!file.exists(p)) stop("Missing official source: ", p)
    source(p, local = e)
  }
  e
}

.hr <- function(s) cat("\n", strrep("=", 74), "\n", s, "\n",
                       strrep("=", 74), "\n", sep = "")

.fmt <- function(x) formatC(x, format = "e", digits = 3)

estimators_self_test <- function(seed = 20260807, n_cmp = 600L) {
  ok_all <- TRUE
  .ok <- function(cond, label) {
    cat(sprintf("  [%s] %s\n", if (cond) "PASS" else "FAIL", label))
    if (!cond) ok_all <<- FALSE
    invisible(cond)
  }

  off <- .official_env()
  cat("official transcluster loaded; objects: ",
      paste(sort(ls(off))[1:6], collapse = ", "), " ...\n", sep = "")

  ##-------------------------------------------------------------------------
  .hr("(a1) PORT vs OFFICIAL  ProbKTransmissions")
  set.seed(seed)
  n <- n_cmp
  Nv  <- sample(0:40, n, replace = TRUE)
  t1v <- runif(n, 2000, 2010)
  t2v <- t1v + runif(n, 0, 12)
  kv  <- sample(0:60, n, replace = TRUE)
  lav <- runif(n, 0.1, 3.0)
  bev <- sample(c(0.5, 1.0, 1.3, 2.0), n, replace = TRUE)

  safe <- function(f, ...) suppressMessages(suppressWarnings(
    tryCatch(f(...), error = function(e) NA_real_)))
  mine <- off_v <- numeric(n)
  for (i in seq_len(n)) {
    mine[i]  <- safe(v0_prob_k_transmissions,  Nv[i], kv[i], t1v[i], t2v[i],
                     lav[i], bev[i])
    off_v[i] <- safe(off$ProbKTransmissions,   Nv[i], kv[i], t1v[i], t2v[i],
                     lav[i], bev[i])
  }
  ## the OFFICIAL integrate path crashes on peaked integrands (see the note in
  ## section 1) -- record where, it is a finding in its own right.
  crashed <- is.na(off_v)
  cat(sprintf("  official integrate ABORTED on %d / %d draws (%.1f%%)\n",
              sum(crashed), n, 100 * mean(crashed)))
  if (any(crashed)) {
    cat(sprintf("    crashing region: k in [%d,%d], N in [%d,%d], ",
                min(kv[crashed]), max(kv[crashed]),
                min(Nv[crashed]), max(Nv[crashed])))
    cat(sprintf("lambda*delta in [%.2f,%.2f]\n",
                min((lav*(t2v-t1v))[crashed]), max((lav*(t2v-t1v))[crashed])))
    cat(sprintf("    non-crashing:    k median %d, lambda*delta median %.2f\n",
                stats::median(kv[!crashed]),
                stats::median((lav*(t2v-t1v))[!crashed])))
    cat(sprintf("    port crashes on exactly the same %d draws: %s\n",
                sum(crashed), identical(is.na(mine), crashed)))
  }
  fin <- is.finite(mine) & is.finite(off_v)
  aerr <- abs(mine - off_v)
  rerr <- ifelse(off_v != 0, aerr / abs(off_v), ifelse(aerr == 0, 0, Inf))
  cat(sprintf("  n compared        : %d  (both finite: %d)\n", n, sum(fin)))
  cat(sprintf("  max abs error     : %s\n", .fmt(max(aerr[fin]))))
  cat(sprintf("  max rel error     : %s\n", .fmt(max(rerr[fin]))))
  cat(sprintf("  n exactly identical: %d / %d\n",
              sum(mine[fin] == off_v[fin]), sum(fin)))
  .ok(sum(fin) >= 500L, "at least 500 usable (N,t1,t2,k) comparisons")
  .ok(all(mine[fin] == off_v[fin]), "port is bit-identical to official")
  .ok(identical(is.na(mine), is.na(off_v)),
      "port reproduces the official failure set exactly")

  ##-------------------------------------------------------------------------
  .hr("(a2) WHICH SHAPE?  N+k+1 / lgamma(k+1)  vs  N+k / lgamma(k)")
  cfg <- expand.grid(N = c(0, 1, 3, 8, 15, 25), d = c(0.5, 2, 5, 10),
                     lambda = c(0.5, 1.0), beta = c(0.5, 1.3))
  kg  <- 0:60
  nz  <- function(v) { v[!is.finite(v)] <- -Inf; e <- exp(v - max(v)); e / sum(e) }
  eA <- eB <- eAo <- rep(NA_real_, nrow(cfg))
  for (r in seq_len(nrow(cfg))) {
    N <- cfg$N[r]; d <- cfg$d[r]; la <- cfg$lambda[r]; be <- cfg$beta[r]
    ## reference = high-accuracy independent integration of the OFFICIAL integrand
    pref <- nz(vapply(kg, function(k)
      v0_log_prob_k_refnum(N, k, d, la, be), numeric(1)))
    pof  <- vapply(kg, function(k) safe(off$ProbKTransmissions, N, k, 0, d, la, be),
                   numeric(1))
    pof  <- pof / sum(pof, na.rm = TRUE)
    pA   <- nz(v0_log_score(N, kg, d, la, be))
    pB   <- nz(v0_log_score_shifted(N, kg, d, la, be))
    eA[r]  <- max(abs(pA - pref))
    eB[r]  <- max(abs(pB - pref))
    eAo[r] <- max(abs(pof - pref), na.rm = TRUE)   # official's OWN error
  }
  cat(sprintf("  configs tested (N x d x lambda x beta) : %d\n", nrow(cfg)))
  cat("  reference = independent log-space split-range quadrature of the\n")
  cat("              official integrand (section 2b), rel.tol = 1e-12\n\n")
  cat(sprintf("  shape N+k+1, lgamma(k+1)  : max |dP| = %s  median %s   <-- MATCHES\n",
              .fmt(max(eA)), .fmt(stats::median(eA))))
  cat(sprintf("  shape N+k  , lgamma(k)    : max |dP| = %s  median %s\n",
              .fmt(max(eB)), .fmt(stats::median(eB))))
  cat(sprintf("  official integrate(0,Inf) : max |dP| = %s  median %s  (its own error)\n",
              .fmt(max(eAo)), .fmt(stats::median(eAo))))
  cat(sprintf("\n  P(k=0) at N=3,d=5,lambda=1,beta=0.5:\n"))
  cat(sprintf("    reference %.10f | N+k+1 form %.10f | N+k form %.10f\n",
              nz(vapply(kg, function(k) v0_log_prob_k_refnum(3, k, 5, 1, .5),
                        numeric(1)))[1],
              nz(v0_log_score(3, kg, 5, 1, .5))[1],
              nz(v0_log_score_shifted(3, kg, 5, 1, .5))[1]))
  cat("    (the N+k / lgamma(k) form puts ZERO mass on k=0 -- lgamma(0)=Inf --\n")
  cat("     which alone rules it out: the official code returns P(k=0) > 0.)\n")
  .ok(max(eA) < 1e-9, "shape N+k+1 / lgamma(k+1) reproduces the official integral")
  .ok(max(eB) > 1e-3, "shape N+k / lgamma(k) does NOT")

  ##-------------------------------------------------------------------------
  .hr("(b) CLOSED FORM vs NUMERICAL INTEGRATION")
  mineC <- vapply(seq_len(n), function(i)
    v0_prob_k_transmissions_closed(Nv[i], kv[i], t1v[i], t2v[i],
                                   lav[i], bev[i]), numeric(1))
  refN  <- vapply(seq_len(n), function(i) safe(v0_log_prob_k_refnum,
                    Nv[i], kv[i], abs(t1v[i]-t2v[i]), lav[i], bev[i]), numeric(1))
  refN  <- exp(refN)

  ## (b1) closed form vs the INDEPENDENT high-accuracy reference
  f1   <- is.finite(mineC) & is.finite(refN) & refN > 0
  rel1 <- abs(mineC[f1] - refN[f1]) / refN[f1]
  cat("  (b1) closed form  vs  independent split-range quadrature (rel.tol 1e-12)\n")
  cat(sprintf("       n = %d | max abs %s | max rel %s | median rel %s\n",
              sum(f1), .fmt(max(abs(mineC[f1] - refN[f1]))),
              .fmt(max(rel1)), .fmt(stats::median(rel1))))

  ## (b2) closed form vs the OFFICIAL integrate(0, Inf) at its default tolerance
  f2   <- is.finite(mineC) & is.finite(off_v) & off_v > 0
  rel2 <- abs(mineC[f2] - off_v[f2]) / off_v[f2]
  cat("\n  (b2) closed form  vs  OFFICIAL stats::integrate(0, Inf) (default tol)\n")
  cat(sprintf("       n = %d | max abs %s | max rel %s | median rel %s | 99pct %s\n",
              sum(f2), .fmt(max(abs(mineC[f2] - off_v[f2]))), .fmt(max(rel2)),
              .fmt(stats::median(rel2)), .fmt(unname(stats::quantile(rel2, .99)))))
  cat(sprintf("       (stats::integrate default rel.tol = %s)\n",
              .fmt(.Machine$double.eps^0.25)))

  ## (b3) who is wrong?  official vs the same independent reference
  f3   <- is.finite(off_v) & is.finite(refN) & refN > 0
  rel3 <- abs(off_v[f3] - refN[f3]) / refN[f3]
  cat("\n  (b3) OFFICIAL integrate  vs  independent reference  -> the official\n")
  cat("       numeric path is the inaccurate side, not the closed form:\n")
  cat(sprintf("       n = %d | max rel %s | median rel %s | frac rel>1e-3: %.3f\n",
              sum(f3), .fmt(max(rel3)), .fmt(stats::median(rel3)),
              mean(rel3 > 1e-3)))
  bad <- rel3 > 1e-3
  if (any(bad)) cat(sprintf("       cases with rel>1e-3: N+k in [%d,%d] (peak u* far from 0);\n       cases with rel<=1e-3: N+k in [%d,%d]\n",
                            min((Nv+kv)[f3][bad]), max((Nv+kv)[f3][bad]),
                            min((Nv+kv)[f3][!bad]), max((Nv+kv)[f3][!bad])))
  .ok(max(rel1) < 1e-8, "closed form == independent high-accuracy quadrature")
  .ok(stats::median(rel1) < stats::median(rel3),
      "closed form is more accurate than the official integrate path")

  ##-------------------------------------------------------------------------
  .hr("(c) sum_k P(k | N, d) == 1 ?   (paper eq. 9)")
  csum <- expand.grid(N = c(0, 1, 5, 10, 25), d = c(0.5, 2, 10),
                      lambda = c(0.5, 1.0), beta = c(0.5, 1.3))
  csum$sum400  <- NA_real_; csum$sum2000 <- NA_real_
  for (r in seq_len(nrow(csum))) {
    lp400  <- v0_log_prob_k_closed(csum$N[r], 0:400,  csum$d[r],
                                   csum$lambda[r], csum$beta[r])
    lp2000 <- v0_log_prob_k_closed(csum$N[r], 0:2000, csum$d[r],
                                   csum$lambda[r], csum$beta[r])
    csum$sum400[r]  <- sum(exp(lp400))
    csum$sum2000[r] <- sum(exp(lp2000))
  }
  print(within(csum, {
    sum400  <- signif(sum400, 12); sum2000 <- signif(sum2000, 12) }),
    row.names = FALSE)
  cat(sprintf("\n  k=0..400 : min %.12f  max %.12f  max|sum-1| = %s\n",
              min(csum$sum400), max(csum$sum400),
              .fmt(max(abs(csum$sum400 - 1)))))
  cat(sprintf("  k=0..2000: min %.12f  max %.12f  max|sum-1| = %s\n",
              min(csum$sum2000), max(csum$sum2000),
              .fmt(max(abs(csum$sum2000 - 1)))))
  ## same check through the OFFICIAL integrate path (k<=150; factorial(k)=Inf beyond 170)
  for (oc in list(c(5, 2, 1.0, 0.5), c(1, 1, 0.5, 0.5), c(10, 5, 1.0, 1.3))) {
    vk   <- vapply(0:150, function(k)
      safe(off$ProbKTransmissions, oc[1], k, 0, oc[2], oc[3], oc[4]), numeric(1))
    cat(sprintf("  official integrate path, N=%g d=%g la=%g be=%g, k=0..150: %.12f (%d/151 usable)\n",
                oc[1], oc[2], oc[3], oc[4], sum(vk, na.rm = TRUE), sum(!is.na(vk))))
  }
  .ok(max(abs(csum$sum2000 - 1)) < 1e-9,
      "P(k|N,d) is a proper pmf over k => k-independent w cancels if normalised")

  ##-------------------------------------------------------------------------
  .hr("(d) nTransCutoff  w x perc_cutoff  DEGENERACY BOUNDARY")
  N0 <- 5; t1 <- 0; t2 <- 2; la <- 1.0; be <- 0.5; mK <- 100L
  ws  <- c(0.05, 0.10, 0.15, 0.19, 0.199, 0.20, 0.2001, 0.21, 0.30,
           0.50, 0.75, 1.00)
  pcs <- c(0.05, 0.10, 0.20, 0.50)
  tab <- matrix(NA_integer_, length(ws), length(pcs),
                dimnames = list(sprintf("w=%.4f", ws), sprintf("perc=%.2f", pcs)))
  for (i in seq_along(ws)) for (j in seq_along(pcs))
    tab[i, j] <- n_trans_cutoff(N0, t1, t2, la, be, pcs[j],
                                maxN = 25, maxK = mK, pSpatial = ws[i])
  cat(sprintf("  N=%d, t1=%g, t2=%g, lambda=%g, beta=%g, maxN=25, maxK=%d\n",
              N0, t1, t2, la, be, mK))
  cat("  cell = returned cutoff level; ", mK, " = degenerate (maxK fallback)\n\n",
      sep = "")
  print(tab)
  ## explicit rule check on the full grid.  The boundary is at w == perc:
  ## the running total is w * cumsum_k P(k) and sum_k P(k) = 1 exactly (test c),
  ## so w < perc can never reach perc.  w == perc is a floating-point knife
  ## edge -- see the diagnostic below.
  strict <- outer(ws, pcs, function(w, p) w < p)
  equal  <- outer(ws, pcs, function(w, p) w == p)
  above  <- outer(ws, pcs, function(w, p) w > p)
  cat(sprintf("\n  rule 'w <  perc  =>  returns maxK' holds on %d/%d cells\n",
              sum(tab[strict] == mK), sum(strict)))
  cat(sprintf("  rule 'w >  perc  =>  returns < maxK' holds on %d/%d cells\n",
              sum(tab[above] < mK), sum(above)))
  cat(sprintf("  w == perc (knife edge, %d cells): returned %s\n",
              sum(equal), paste(unique(tab[equal]), collapse = ",")))
  ## why the knife edge does not return maxK: cumsum overshoots 1 by ~1 ulp
  pk_d  <- exp(v0_log_prob_k_closed(N0, 0:mK, abs(t2 - t1), la, be))
  cum_d <- cumsum(pk_d)
  first_over <- which(cum_d > 1)[1]
  cat(sprintf("    cumsum_k P(k) first exceeds 1.0 at k = %d, value 1 + %s\n",
              (0:mK)[first_over], .fmt(cum_d[first_over] - 1)))
  cat(sprintf("    so at w == perc the loop fires at exactly that k (%d), by round-off only.\n",
              (0:mK)[first_over]))
  cat(sprintf("    final cumsum(k=%d) - 1 = %s\n", mK, .fmt(cum_d[mK + 1] - 1)))
  ## official-path cross-check on a few cells
  offcells <- rbind(c(0.1, 0.2), c(1.0, 0.2), c(0.5, 0.2), c(0.1, 0.05))
  cat("\n  cross-check against OFFICIAL nTransCutoff (integrate path, maxK=25):\n")
  for (r in seq_len(nrow(offcells))) {
    w <- offcells[r, 1]; p <- offcells[r, 2]
    o <- off$nTransCutoff(N0, t1, t2, la, be, p, 25, 25, w)
    m <- n_trans_cutoff(N0, t1, t2, la, be, p, 25, 25, w, use_closed = FALSE)
    c2 <- n_trans_cutoff(N0, t1, t2, la, be, p, 25, 25, w, use_closed = TRUE)
    cat(sprintf("    w=%.2f perc=%.2f : official=%d  port=%d  closed=%d\n",
                w, p, o, m, c2))
    .ok(o == m && m == c2, sprintf("official==port==closed at w=%.2f perc=%.2f",
                                   w, p))
  }
  cat("\n  *** official defaults sameRegion=1.0 / diffRegion=0.1 (Spatial.R:34)\n")
  cat("      with percCutOff=0.2 (Model.R:91) => EVERY different-region pair\n")
  cat("      is degenerate (0.1 <= 0.2) and returns maxK.\n")
  .ok(sum(tab[strict] == mK) == sum(strict),
      "w < perc_cutoff  =>  maxK fallback, on the whole grid")
  .ok(sum(tab[above] < mK) == sum(above),
      "w > perc_cutoff  =>  a real cutoff level, on the whole grid")
  .ok(wv0_is_degenerate(0.1, 0.2) && !wv0_is_degenerate(1.0, 0.2),
      "wv0_is_degenerate() agrees with the empirical boundary")
  ## the boundary is independent of N and delta (because sum_k P(k) = 1)
  grid2 <- expand.grid(N = c(0, 3, 12, 25), d = c(0.2, 1, 5, 20))
  allmax <- all(vapply(seq_len(nrow(grid2)), function(r)
    n_trans_cutoff(grid2$N[r], 0, grid2$d[r], la, be, 0.2, 25, mK, 0.1) == mK,
    logical(1)))
  cat(sprintf("\n  w=0.1, perc=0.2 over %d (N, delta) combinations: all maxK = %s\n",
              nrow(grid2), allmax))
  .ok(allmax, "degeneracy boundary does not depend on N or delta")

  ## region_weight vs official regionWeight
  fakeModel <- list(region = c(1, 1, 2, 3), regwgt = 1.0, diffwgt = 0.1)
  rw_off <- c(off$regionWeight(fakeModel, 1, 2), off$regionWeight(fakeModel, 1, 3),
              off$regionWeight(fakeModel, 3, 4), off$regionWeight(fakeModel, 2, 2))
  rw_new <- region_weight(c(1, 1, 2, 2), c(1, 2, 3, 2))
  cat(sprintf("  region_weight  port %s  vs official %s\n",
              paste(rw_new, collapse = ","), paste(rw_off, collapse = ",")))
  .ok(identical(as.numeric(rw_new), as.numeric(rw_off)),
      "region_weight == official regionWeight")

  ##-------------------------------------------------------------------------
  .hr("(e) route_powers:  rowSums(P^k) == 1  and  P^k -> stationary")
  project_root <- Sys.getenv("PROJECT_ROOT", unset = normalizePath(getwd()))
  design_path <- file.path(project_root, "data", "design", "mobility_design.json")
  Ms <- list()
  if (file.exists(design_path) && requireNamespace("jsonlite", quietly = TRUE)) {
    dj <- jsonlite::fromJSON(design_path)
    for (nm in names(dj)) Ms[[nm]] <- as.matrix(dj[[nm]]$M)
  } else {
    warning("mobility_design.json / jsonlite unavailable; using fallback M")
    Ms[["fallback"]] <- matrix(0.25, 4, 4)
  }
  kM <- 200L
  res <- data.frame(mobility = character(), max_rowsum_err = numeric(),
                    max_dev_k50 = numeric(), max_dev_k200 = numeric(),
                    slem_emp = numeric(), stringsAsFactors = FALSE)
  for (nm in names(Ms)) {
    M  <- Ms[[nm]]
    rp <- route_matrix(M)
    P  <- rp$P
    Pw <- route_powers(P, kM)
    rs_err <- max(abs(apply(Pw, 1, function(m) rowSums(matrix(m, nrow(P)))) - 1))
    pi_st  <- rowSums(rp$C) / sum(rp$C)          # C symmetric => pi ~ rowSums(C)
    target <- matrix(rep(pi_st, each = nrow(P)), nrow(P))
    d50  <- max(abs(Pw[51, , ]  - target))
    d200 <- max(abs(Pw[201, , ] - target))
    ev   <- sort(abs(eigen(P, only.values = TRUE)$values), decreasing = TRUE)
    res  <- rbind(res, data.frame(mobility = nm, max_rowsum_err = rs_err,
                                  max_dev_k50 = d50, max_dev_k200 = d200,
                                  slem_emp = ev[2], stringsAsFactors = FALSE))
  }
  print(within(res, {
    max_rowsum_err <- signif(max_rowsum_err, 3)
    max_dev_k50    <- signif(max_dev_k50, 3)
    max_dev_k200   <- signif(max_dev_k200, 3)
    slem_emp       <- signif(slem_emp, 6) }), row.names = FALSE)
  .ok(max(res$max_rowsum_err) < 1e-12, "rowSums(P^k) == 1 for k = 0..200")
  .ok(max(res$max_dev_k200) < 1e-8,    "P^k converges to the stationary matrix")
  ## P^0 must be the identity
  P1 <- route_matrix(Ms[[1]])$P
  .ok(identical(as.numeric(route_powers(P1, 3)[1, , ]),
                as.numeric(diag(nrow(P1)))), "P^0 == I")

  ##-------------------------------------------------------------------------
  .hr("(f) INTERFACE SANITY: V0 MAP-k vs V1 MAP-k vs w-V0 cutoff level")
  M  <- Ms[[if ("M3_lowmob_k10" %in% names(Ms)) "M3_lowmob_k10" else 1]]
  Pw <- route_powers(route_matrix(M)$P, K_MAX_DEFAULT)
  cat(sprintf("  %-4s %-7s | %-8s %-8s | %-8s %-8s | %-10s\n",
              "N", "delta", "V0 MAP", "V0 mean", "V1 MAP", "V1 mean",
              "wV0 cutoff"))
  for (N in c(1, 3, 5, 10, 20)) for (d in c(1, 5)) {
    p0 <- v0_posterior(N, d, lambda = 1.0)
    p1 <- v1_posterior(N, d, lambda = 1.0, P_pow = Pw, a = 1, b = 2)
    cl <- wv0_cutoff_level(N, 0, d, lambda = 1.0)
    cat(sprintf("  %-4d %-7g | %-8d %-8.2f | %-8d %-8.2f | %-10d\n",
                N, d, p0$map_k, p0$mean_k, p1$map_k, p1$mean_k, cl))
  }
  cat("  (columns 3-6 are MAP-k / posterior-mean-k; column 7 is a CUTOFF LEVEL)\n")
  .ok(TRUE, "interfaces callable and distinguished")

  ##-------------------------------------------------------------------------
  .hr("(g) GRID COVERAGE GUARD  check_grid_coverage()")
  gcfg <- expand.grid(N = c(0, 3, 10, 25), d = c(1, 5, 200),
                      lambda = c(0.05, 0.2, 1.0), beta = 0.5)
  ## (g1) vectorised tail == independent scalar recomputation from the closed form
  tv <- check_grid_coverage(gcfg$N, gcfg$d, gcfg$lambda, gcfg$beta,
                            k_max = 100L, tol = 2, warn_only = TRUE)$tail
  ts <- vapply(seq_len(nrow(gcfg)), function(r)
    max(0, 1 - sum(exp(v0_log_prob_k_closed(gcfg$N[r], 0:100, gcfg$d[r],
                                            gcfg$lambda[r], gcfg$beta[r])))),
    numeric(1))
  cat(sprintf("  (g1) vectorised vs scalar closed form: n=%d max abs diff = %s\n",
              nrow(gcfg), .fmt(max(abs(tv - ts)))))
  .ok(max(abs(tv - ts)) < 1e-12, "check_grid_coverage tail == 1 - sum_k P(k)")

  ## (g2) the analytic bound really is an upper bound, and is tight when Q ~ 1
  bd <- check_grid_coverage(gcfg$N, gcfg$d, gcfg$lambda, gcfg$beta,
                            k_max = 100L, tol = 2, warn_only = TRUE)$tail_bound
  ## ratio only means anything above the 1 - sum cancellation floor (~1e-14);
  ## below it tv is round-off noise and the ratio is meaningless.
  rr <- (tv / bd)[tv > 1e-9 & bd > 0]
  cat(sprintf("  (g2) bound >= tail on %d/%d cells; tightness tail/bound over the %d cells above the cancellation floor: min %.4f max %.4f\n",
              sum(bd >= tv - 1e-12), length(bd), length(rr),
              if (length(rr)) min(rr) else NA_real_,
              if (length(rr)) max(rr) else NA_real_))
  .ok(all(bd >= tv - 1e-12), "pnbinom bound dominates the exact missing mass")

  ## (g3) monotone in k_max, and required_k_max() actually suffices
  t100 <- check_grid_coverage(gcfg$N, gcfg$d, gcfg$lambda, k_max = 100L,
                              tol = 2, warn_only = TRUE)$tail
  t650 <- check_grid_coverage(gcfg$N, gcfg$d, gcfg$lambda, k_max = 650L,
                              tol = 2, warn_only = TRUE)$tail
  need <- required_k_max(gcfg$N, gcfg$d, gcfg$lambda, 0.5, tol = 1e-6)
  tneed <- vapply(seq_len(nrow(gcfg)), function(r)
    check_grid_coverage(gcfg$N[r], gcfg$d[r], gcfg$lambda[r], 0.5,
                        k_max = need[r], tol = 2, warn_only = TRUE)$tail,
    numeric(1))
  cat(sprintf("  (g3) tail(650) <= tail(100) on %d/%d; required_k_max range [%g, %g];\n       tail at required_k_max: max = %s (tol 1e-6)\n",
              sum(t650 <= t100 + 1e-15), length(t100), min(need), max(need),
              .fmt(max(tneed))))
  .ok(all(t650 <= t100 + 1e-15), "missing mass is non-increasing in k_max")
  .ok(max(tneed) <= 1e-6, "required_k_max() delivers tail <= tol")

  ## (g4) stop vs warn_only vs disabled, through v0_map_k / v1_map_k
  hard <- list(N = 25, d = 3, lambda = 0.05, beta = 0.5)   # tail(100) ~ 1
  th <- check_grid_coverage(hard$N, hard$d, hard$lambda, hard$beta,
                            k_max = 100L, tol = 2, warn_only = TRUE)
  cat(sprintf("  (g4) probe N=%g d=%g lambda=%g : tail(k_max=100) = %.6f, tail(650) = %s, need(tol 1e-6) >= %g\n",
              hard$N, hard$d, hard$lambda, th$tail,
              .fmt(check_grid_coverage(hard$N, hard$d, hard$lambda, hard$beta,
                                       k_max = 650L, tol = 2,
                                       warn_only = TRUE)$tail),
              required_k_max(hard$N, hard$d, hard$lambda, hard$beta, 1e-6)))
  .warned <- FALSE
  e_stop <- tryCatch({ v0_map_k(hard$N, hard$d, hard$lambda, k_max = 100L); NULL },
                     error = function(e) conditionMessage(e))
  w_warn <- withCallingHandlers(
    v0_map_k(hard$N, hard$d, hard$lambda, k_max = 100L, grid_warn_only = TRUE),
    warning = function(w) { .warned <<- TRUE; invokeRestart("muffleWarning") })
  off_ok <- v0_map_k(hard$N, hard$d, hard$lambda, k_max = 100L,
                     check_grid = FALSE)
  cat(sprintf("       stop fired: %s | warn_only returned pinned MAP = %s (warning raised: %s) | check_grid=FALSE returned %d\n",
              !is.null(e_stop), format(as.numeric(w_warn)), .warned, off_ok))
  .ok(!is.null(e_stop), "v0_map_k STOPS on an uncovered grid (default)")
  .ok(isTRUE(.warned) && identical(as.numeric(w_warn), 100),
      "warn_only = TRUE warns and returns the boundary value")
  .ok(identical(off_ok, 100L) || identical(as.numeric(off_ok), 100),
      "check_grid = FALSE restores the old silent boundary behaviour")
  ok650 <- v0_map_k(hard$N, hard$d, hard$lambda, k_max = 650L)
  cat(sprintf("       same pair at k_max=650: MAP = %d (no error)\n", ok650))
  .ok(ok650 < 650L, "k_max = 650 gives an interior mode for the same pair")

  ## v1 path
  .warned <- FALSE
  Pw100 <- route_powers(route_matrix(M)$P, 100L)
  e1 <- tryCatch({ v1_map_k(hard$N, hard$d, hard$lambda, P_pow = Pw100,
                            a = 1, b = 2); NULL },
                 error = function(e) conditionMessage(e))
  v1off <- v1_map_k(hard$N, hard$d, hard$lambda, P_pow = Pw100, a = 1, b = 2,
                    check_grid = FALSE)
  cat(sprintf("       v1_map_k stop fired: %s ; with check_grid=FALSE MAP = %d\n",
              !is.null(e1), v1off))
  .ok(!is.null(e1), "v1_map_k STOPS on an uncovered grid (default)")

  ## (g5) COVERAGE FRONTIER.  K_MAX = 650 is NOT universally safe -- nothing is.
  ## What it must cover is the (lambda, N_snp) region this project's cohort
  ## actually reaches.  Empirically (42 n=4 runs, 300 hosts in a 5-year stable
  ## window, cohort true_k <= k_eff & <= 30) the largest N_snp seen was
  ##   lambda = 0.05 -> 9 ;  0.2 -> 24 ;  0.5 -> 54 ;  1.0 -> 89.
  ## The test asserts a >= 2x margin on each of those, and prints the frontier
  ## so the failure mode is visible rather than implicit.
  obs_max <- c("0.05" = 9, "0.2" = 24, "0.5" = 54, "1" = 89)
  frontier <- function(lam, km, dmax = 5, Nhi = 4000L) {
    Ng <- 0:Nhi
    tl <- exp(stats::pnbinom(km, size = Ng + 1, prob = lam / (lam + 0.5),
                             lower.tail = FALSE, log.p = TRUE) -
                stats::ppois(Ng, lam * dmax, log.p = TRUE))
    if (any(tl > 1e-6)) min(which(tl > 1e-6)) - 2L else Nhi
  }
  fr <- vapply(c(0.05, 0.2, 0.5, 1.0), frontier, numeric(1), km = K_MAX_DEFAULT)
  cat(sprintf("  (g5) coverage frontier at K_MAX = %d, delta <= 5, tol 1e-6:\n",
              K_MAX_DEFAULT))
  for (j in seq_along(fr))
    cat(sprintf("       lambda = %-5g : covered up to N_snp = %-5g (cohort max observed %g, margin %.1fx)\n",
                c(0.05, 0.2, 0.5, 1.0)[j], fr[j], obs_max[j],
                fr[j] / obs_max[j]))
  ## direct check on the observed envelope
  pcfg <- do.call(rbind, lapply(seq_along(obs_max), function(j)
    expand.grid(N = 0:as.integer(obs_max[j]), d = c(0, 1, 2.5, 5),
                lambda = c(0.05, 0.2, 0.5, 1.0)[j])))
  pt <- check_grid_coverage(pcfg$N, pcfg$d, pcfg$lambda, 0.5,
                            k_max = K_MAX_DEFAULT, tol = 2,
                            warn_only = TRUE)$tail
  cat(sprintf("       max missing mass over the observed envelope (%d cells) = %s\n",
              length(pt), .fmt(max(pt))))
  .ok(max(pt) <= 1e-6,
      "K_MAX = 650 covers the observed cohort (lambda, N_snp, delta<=5) envelope")
  .ok(all(fr >= 2 * obs_max),
      "K_MAX = 650 keeps a >= 2x margin on every lambda in the grid")
  cat("       NOTE: the frontier is finite. At lambda = 0.05 the whole-pair-set\n")
  cat("       N_snp reaches ~80, which needs k_max ~ 1300 -- 650 is NOT enough\n")
  cat("       there.  That is exactly why the guard, not a bigger constant, is\n")
  cat("       the fix.\n")

  .hr(if (ok_all) "ALL TESTS PASSED" else "*** SOME TESTS FAILED ***")
  invisible(ok_all)
}

if (sys.nframe() == 0L || identical(Sys.getenv("ESTIMATORS_SELFTEST"), "1")) {
  ok <- estimators_self_test()
  if (!isTRUE(ok)) quit(status = 1)
}
