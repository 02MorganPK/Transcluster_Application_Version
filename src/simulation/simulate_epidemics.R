###############################################################
# SIMULATE TB-LIKE DYNAMICS WITH MOBILITY-DERIVED CONTACT (C INTERFACE)
#
###############################################################

suppressPackageStartupMessages({
  library(jsonlite)
})

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
ROOT      <- normalizePath(file.path(dirname(script_file), "../.."), mustWork=TRUE)
SRC_DLL   <- file.path(ROOT, "src", "simulation_engine", "src", "rubellasims_mmt.so")
HELPERS   <- file.path(ROOT, "src", "simulation_engine", "R")
DESIGN    <- file.path(ROOT, "data", "design", "mobility_design.json")
OUT_ROOT  <- file.path(ROOT, "outputs", "full", "simulation")

source(file.path(HELPERS, "rubella_mmt_helpers.R"))
source(file.path(HELPERS, "rubella_gravity_mobility_helpers.R"))

######################################
######################################
N_PER_CITY <- 10000L
pop_vec <- function(n, arm) {
  if (arm == "equal") return(rep(N_PER_CITY, n))
  as.integer(round(N_PER_CITY * seq(1.6, 0.4, length.out = n)))
}
POP_ARMS <- c("equal", "unequal")
SUBSET <- Sys.getenv("MOBSUBSET", "")
digest_tag <- gsub("[^A-Za-z0-9]", "", substr(SUBSET, 1, 40))
R0         <- 2.0
mu         <- 1/70
nu         <- 0.5
epsilon    <- 0.0
import     <- 0.0
duration   <- 600
susfrac    <- 1.0
noextinct  <- 1L
thin       <- 10L
burn       <- 0.0

tau        <- c(1, 1)
rho        <- 1

SEEDS      <- c(20260817L)

######################################
######################################
design <- fromJSON(DESIGN, simplifyVector = FALSE)
cat(sprintf("Loaded %d mobility-matrix designs\n", length(design)))

manifest <- list(); mi <- 0L
dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)

mob_ids <- names(design)
if (nzchar(SUBSET)) mob_ids <- intersect(mob_ids, trimws(strsplit(SUBSET, ",")[[1]]))
cat(sprintf("Running %d matrices: %s\n", length(mob_ids), paste(mob_ids, collapse = " ")))

for (pop_arm in POP_ARMS) {
 for (mob_id in mob_ids) {
  spec     <- design[[mob_id]]
  n_cities <- as.integer(spec$n_cities)
  N        <- pop_vec(n_cities, pop_arm)
  theta    <- 1 / max(N)
  initinf  <- c(1L, rep(0L, n_cities - 1L))
  M <- matrix(unlist(spec$M), nrow = n_cities, byrow = TRUE)
  stopifnot(max(abs(rowSums(M) - 1)) < 1e-5)
  M <- M / rowSums(M)
  dimnames(M) <- list(paste0("city", seq_len(n_cities)),
                      paste0("place", seq_len(n_cities)))

  for (sd in SEEDS) {
    run_id  <- sprintf("%s__%s__seed%d", pop_arm, mob_id, sd)
    out_dir <- file.path(OUT_ROOT, run_id)
    if (file.exists(file.path(out_dir, "case_tracking.txt"))) {
      cat(sprintf("  [skip: already exists] %s\n", run_id)); next
    }
    t0 <- Sys.time()

    z <- rgm_run(dll = SRC_DLL, out_dir = out_dir, seed = sd,
                 N = N, M = M, R0 = R0, mu = mu, nu = nu,
                 epsilon = epsilon, tau = tau, rho = rho, theta = theta,
                 initial_infectives = initinf,
                 susceptible_fraction = susfrac, import = import,
                 duration = duration, thin = thin, burn = burn,
                 noextinction = noextinct)

    el  <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    trk <- z$track
    pop <- z$pop
    n_cases   <- nrow(trk)
    n_roots   <- sum(trk$source_id == 0L)
    I_tot     <- rowSums(pop[, grep("^I[0-9]+$", names(pop)), drop = FALSE])
    extinct   <- any(I_tot <= 0)
    n_I1      <- sum(I_tot == 1)
    frac_I1   <- n_I1 / length(I_tot)
    span      <- if (n_cases > 0) diff(range(trk$infection_time)) else 0
    cross     <- with(trk[trk$source_id > 0L, ], mean(source_city != host_city))
    city_tab  <- paste(as.integer(table(factor(trk$host_city, levels = seq_len(n_cities)))),
                       collapse = "/")

    cat(sprintf("  %-24s cases=%7d cross-city=%.3f distribution=%-26s I=1 fraction=%.4f %5.1fs\n",
                run_id, n_cases, cross, city_tab, frac_I1, el))

    mi <- mi + 1L
    manifest[[mi]] <- data.frame(
      run_id = run_id, pop_arm = pop_arm, mobility_id = mob_id, seed = sd,
      lambda_2 = spec$lambda_2, k_eff = spec$k_eff,
      level = spec$level, mob_rep = spec$rep, family = spec$family,
      s_target = spec$s_target, s = spec$s,
      colsum_dev = spec$colsum_dev, pi_ratio = spec$pi_ratio,
      rank_C = spec$rank_C, n_cities = n_cities,
      N_cities = paste(N, collapse = "/"), N_max = max(N), theta = theta,
      R0 = R0, mu = mu, nu = nu, beta_dgp = R0 * (mu + nu),
      epsilon = epsilon, import = import, susfrac = susfrac,
      noextinction = noextinct, duration = duration,
      n_cases = n_cases, n_roots = n_roots,
      time_span = span, extinct_observed = extinct,
      cross_city_frac = cross, city_counts = city_tab,
      n_steps_I_eq_1 = n_I1, frac_time_I_eq_1 = frac_I1,
      elapsed_sec = el, stringsAsFactors = FALSE)
  }
 }
}

if (length(manifest)) {
  mf <- do.call(rbind, manifest)
  dir.create(file.path(ROOT, "outputs", "full", "tables"), recursive = TRUE, showWarnings = FALSE)
  tag <- if (nzchar(SUBSET)) substr(digest_tag, 1, 8) else "all"
  write.csv(mf, file.path(ROOT, "outputs", "full", "tables",
            sprintf("simulation_manifest_%s.csv", tag)), row.names = FALSE)
  cat(sprintf("\nCompleted %d trajectories and wrote the manifest\n", nrow(mf)))
  cat(sprintf("beta_DGP = R0*(mu+nu) = %.6f; beta_est is fixed to nu = %.2f\n",
              R0 * (mu + nu), nu))
}
