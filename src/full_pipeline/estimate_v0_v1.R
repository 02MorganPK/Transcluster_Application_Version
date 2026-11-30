###############################################################################
#   V1        route = rownorm(C)，C = M M^T
###############################################################################
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
ROOT <- normalizePath(file.path(dirname(script_file), "../.."), mustWork=TRUE)
setwd(ROOT)
Sys.setenv(PROJECT_ROOT=ROOT)
suppressWarnings(suppressMessages({
  source("src/estimation/sampling_designs.R")
  source("src/estimation/truth_pipeline.R")
  source("src/estimation/estimators.R")
  library(parallel)
}))
SD_SIM_DIR <<- file.path(ROOT, "outputs", "full", "simulation")
SD_DESIGN  <<- file.path(ROOT, "data", "design", "mobility_design.json")

LAMBDAS  <- c(0.05, 0.2, 0.5, 1.0)
KMAX     <- 650L
BETA     <- BETA_EST_DEFAULT
BLOCK    <- 3000L
PERM_SEED<- 20260909L
WV0_W    <- c(0.01, 0.05, 0.1, 0.3, 0.5, 0.8, 1.0)
WV0_PERC <- c(0.2, 0.5, 0.8)
WV0_MAXN <- 25L
WV0_MAXK <- 25L
DESIGNS  <- c(n300 = file.path(ROOT, "outputs", "full", "truth", "n300"),
              strat500 = file.path(ROOT, "outputs", "full", "truth", "strat500"))
OUT <- file.path(ROOT, "outputs", "full", "estimates")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

KV <- 0:KMAX; KVn <- as.numeric(KV); LGK <- lgamma(KVn + 1)
KLB <- ifelse(KV == 0L, 0.0, KVn * log(BETA))

v0_score_mat <- function(N, delta, lambda) {
  n <- length(N); rate <- lambda + BETA
  SH <- outer(as.numeric(N), KVn, "+") + 1
  M <- rep(KLB - LGK, each = n) + lgamma(SH) - SH * log(rate) +
       stats::pgamma(delta, shape = SH, rate = rate, lower.tail = FALSE, log.p = TRUE)
  M[!is.finite(M)] <- -Inf
  M
}
post_summary <- function(LS) {
  n <- nrow(LS)
  m <- LS[cbind(seq_len(n), max.col(LS, ties.method = "first"))]
  P <- exp(LS - m); P <- P / rowSums(P); CP <- t(apply(P, 1L, cumsum))
  list(map = KV[max.col(P, ties.method = "first")], mean = as.numeric(P %*% KVn),
       q025 = rowSums(CP < 0.025), q50 = rowSums(CP < 0.5), q975 = rowSums(CP < 0.975))
}
grid_tail_vec <- function(LS0, N, delta, lambda) {
  cst <- (N + 1) * log(lambda) - lgamma(N + 1) -
         stats::ppois(N, lambda * delta, log.p = TRUE)
  pmax(1 - rowSums(exp(LS0 + cst)), 0)
}
route_log_mat <- function(LPflat, a, b, ncity)
  t(LPflat[, (a - 1L) + ncity * (b - 1L) + 1L, drop = FALSE])

wv0_cutoff_mat <- function(N, delta, lambda, same_city) {
  n <- length(N); kk <- 0:WV0_MAXK; rate <- lambda + BETA
  SH <- outer(as.numeric(N), as.numeric(kk), "+") + 1
  klb <- ifelse(kk == 0L, 0.0, as.numeric(kk) * log(BETA))
  LP <- rep(klb - lgamma(as.numeric(kk) + 1), each = n) + lgamma(SH) - SH * log(rate) +
        stats::pgamma(delta, shape = SH, rate = rate, lower.tail = FALSE, log.p = TRUE) +
        ((N + 1) * log(lambda) - lgamma(N + 1) -
           stats::ppois(N, lambda * delta, log.p = TRUE))
  LP[!is.finite(LP)] <- -Inf
  CUM <- t(apply(exp(LP), 1L, cumsum)); over <- N > WV0_MAXN
  out <- matrix(WV0_MAXK, n, length(WV0_W) * length(WV0_PERC))
  cn <- character(ncol(out)); z <- 0L
  for (pc in WV0_PERC) for (w in WV0_W) {
    z <- z + 1L
    cn[z] <- sprintf("wv0_cutoff_w%s_p%s", format(w, trim = TRUE), format(pc, trim = TRUE))
    thr <- ifelse(same_city, pc, pc / w)
    v <- pmin(rowSums(CUM <= thr), WV0_MAXK); v[over] <- WV0_MAXK; out[, z] <- v
  }
  colnames(out) <- cn; storage.mode(out) <- "integer"; out
}

args <- commandArgs(trailingOnly = TRUE)
gv <- function(nm, def) {
  h <- grep(paste0("^--", nm, "="), args, value = TRUE)
  if (length(h)) sub(paste0("^--", nm, "="), "", h[1]) else def
}
part   <- as.integer(gv("part", "1"))
nparts <- as.integer(gv("nparts", "1"))
cores  <- as.integer(gv("cores", "8"))
runs <- sort(list.files(SD_SIM_DIR))
runs <- runs[seq(part, length(runs), by = nparts)]
cat(sprintf("part %d/%d: %d runs x 18 windows x 2 designs, %d cores\n",
            part, nparts, length(runs), cores))
snpcols <- paste0("N_snp_lam", vapply(LAMBDAS, format, character(1), trim = TRUE))

one_run <- function(i) {
  rid <- runs[i]
  res <- try({
    L  <- sd_load_run(rid, sim_dir = SD_SIM_DIR)
    st <- screen_stability(L$prev, L$C, L$N)
    if (st$status != "stable")
      return(data.frame(run_id = rid, status = st$status, stringsAsFactors = FALSE))
    ncity <- L$n_cities; C <- L$C
    P_v1  <- C / rowSums(C)
    LP_v1 <- matrix(log(route_powers(P_v1, KMAX + 1L)[-1, , , drop = FALSE]),
                    nrow = KMAX + 1L)
    ucols <- paste0("U", seq_len(ncity))
    rows <- list(); z <- 0L
    for (wd in c(1, 5, 30)) {
      win <- make_phase_windows(st$reg, st$stable_start, st$stable_end, width = wd)
      for (ph in SD_PHASE_LEVELS) {
        w   <- win[as.character(win$phase) == ph, ][1, ]
        inw <- st$reg$time >= w$sample_start & st$reg$time <= w$sample_end
        Ubar <- colMeans(st$reg[inw, ucols, drop = FALSE])
        CU <- sweep(C, 2L, as.numeric(Ubar), "*")
        P_v1u <- CU / rowSums(CU)
        LP_v1u <- matrix(log(route_powers(P_v1u, KMAX + 1L)[-1, , , drop = FALSE]),
                         nrow = KMAX + 1L)
        tag <- sprintf("%s__%s__w%02d", rid, ph, wd)
        for (dz in names(DESIGNS)) {
          f <- file.path(DESIGNS[[dz]], paste0(tag, ".rds"))
          if (!file.exists(f)) next
          tt <- readRDS(f); np <- nrow(tt); if (np < 1L) next
          cA <- as.integer(tt$city_A); cB <- as.integer(tt$city_B); same <- cA == cB
          set.seed(PERM_SEED + i * 100L + wd * 10L + which(SD_PHASE_LEVELS == ph))
          sh <- sample.int(np); cAp <- cA[sh]; cBp <- cB[sh]
          pmap <- sample.int(ncity); cAr <- pmap[cA]; cBr <- pmap[cB]
          starts <- seq(1L, np, by = BLOCK); out <- list(); q <- 0L
          for (j in seq_along(LAMBDAS)) {
            lam <- LAMBDAS[j]; Nall <- as.integer(tt[[snpcols[j]]])
            for (s in starts) {
              e <- min(s + BLOCK - 1L, np); ix <- s:e
              Nb <- Nall[ix]; db <- tt$delta[ix]
              LS0 <- v0_score_mat(Nb, db, lam)
              gt  <- grid_tail_vec(LS0, Nb, db, lam)
              s0  <- post_summary(LS0)
              s1  <- post_summary(LS0 + route_log_mat(LP_v1,  cA[ix],  cB[ix],  ncity))
              s1u <- post_summary(LS0 + route_log_mat(LP_v1u, cA[ix],  cB[ix],  ncity))
              s1p <- post_summary(LS0 + route_log_mat(LP_v1,  cAp[ix], cBp[ix], ncity))
              s1r <- post_summary(LS0 + route_log_mat(LP_v1,  cAr[ix], cBr[ix], ncity))
              wv  <- wv0_cutoff_mat(Nb, db, lam, same[ix])
              q <- q + 1L
              out[[q]] <- cbind(data.frame(
                run_id = rid, phase = ph, width = wd, design = dz,
                pair_id = ix, lambda_mut = lam,
                true_k = as.integer(tt$true_k[ix]), delta = db, N_snp = Nb,
                city_A = cA[ix], city_B = cB[ix], same_city = same[ix],
                map_v0 = as.integer(s0$map), map_v1 = as.integer(s1$map),
                map_v1u = as.integer(s1u$map), map_v1perm = as.integer(s1p$map),
                map_v1relab = as.integer(s1r$map),
                mean_v0 = s0$mean, mean_v1 = s1$mean, mean_v1u = s1u$mean,
                q025_v0 = as.integer(s0$q025), q975_v0 = as.integer(s0$q975),
                q025_v1 = as.integer(s1$q025), q975_v1 = as.integer(s1$q975),
                grid_tail = gt, wv0_applicable = Nb <= WV0_MAXN,
                stringsAsFactors = FALSE), as.data.frame(wv))
            }
          }
          est <- do.call(rbind, out)
          saveRDS(est, file.path(OUT, sprintf("%s__%s.rds", tag, dz)), compress = "gzip")
          tgt <- est$true_k - 1L
          for (lam in LAMBDAS) for (cap in c(3L, 5L, 10L)) {
            kp <- est$lambda_mut == lam & est$true_k <= cap & is.finite(est$true_k)
            if (!any(kp)) next
            z <- z + 1L
            rows[[z]] <- data.frame(
              run_id = rid, phase = ph, width = wd, design = dz,
              lambda_mut = lam, cap = cap, n = sum(kp),
              mae_v0 = mean(abs(est$map_v0[kp] - tgt[kp])),
              mae_v1 = mean(abs(est$map_v1[kp] - tgt[kp])),
              mae_v1u = mean(abs(est$map_v1u[kp] - tgt[kp])),
              mae_v1perm = mean(abs(est$map_v1perm[kp] - tgt[kp])),
              mae_v1relab = mean(abs(est$map_v1relab[kp] - tgt[kp])),
              bias_v0 = mean(est$map_v0[kp] - tgt[kp]),
              bias_v1 = mean(est$map_v1[kp] - tgt[kp]),
              grid_tail_max = max(est$grid_tail[kp]), stringsAsFactors = FALSE)
          }
        }
      }
    }
    if (!length(rows)) return(data.frame(run_id = rid, status = "no_rows",
                                         stringsAsFactors = FALSE))
    do.call(rbind, rows)
  }, silent = TRUE)
  if (inherits(res, "try-error"))
    data.frame(run_id = rid, status = paste("ERR:", substr(res, 1, 140)),
               stringsAsFactors = FALSE)
  else res
}

R <- mclapply(seq_along(runs), one_run, mc.cores = cores)
good <- Filter(function(x) is.data.frame(x) && "mae_v0" %in% names(x), R)
bad  <- Filter(function(x) !(is.data.frame(x) && "mae_v0" %in% names(x)), R)
if (length(good)) {
  S <- do.call(rbind, good)
  out_tables <- file.path(ROOT, "outputs", "full", "tables")
  dir.create(out_tables, recursive=TRUE, showWarnings=FALSE)
  write.csv(S, file.path(out_tables, sprintf("estimation_summary_p%d.csv", part)), row.names = FALSE)
  cat(sprintf("\ndone: %d summary rows from %d runs, %d failed\n",
              nrow(S), length(good), length(bad)))
}
for (b in bad) cat(sprintf("  %s\n", paste(unlist(b), collapse = " | ")))
