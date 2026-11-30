###############################################################################
###############################################################################
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
ROOT <- normalizePath(file.path(dirname(script_file), "../.."), mustWork=TRUE)
setwd(ROOT)
Sys.setenv(PROJECT_ROOT=ROOT)
suppressWarnings(suppressMessages({
  source("src/estimation/sampling_designs.R")
  source("src/estimation/truth_pipeline.R")
  library(parallel)
}))
SD_SIM_DIR <<- file.path(ROOT, "outputs", "full", "simulation")
SD_DESIGN  <<- file.path(ROOT, "data", "design", "mobility_design.json")
TP_SIMROOT <<- SD_SIM_DIR

OUT300 <- file.path(ROOT, "outputs", "full", "truth", "n300");
dir.create(OUT300, recursive=TRUE, showWarnings=FALSE)
OUTSTR <- file.path(ROOT, "outputs", "full", "truth", "strat500");
dir.create(OUTSTR, recursive=TRUE, showWarnings=FALSE)
WIDTHS   <- c(1, 5, 30)
PHASES   <- SD_PHASE_LEVELS
N_SAMPLE <- 300L
LAMBDAS  <- c(0.05,0.2,0.5,1.0); GENOME <- 10000L; SEED_BASE <- 20260818L
K_STRATA <- 1:10; QUOTA <- 50L; N_HOST_SMALLK <- 2500L

runs <- sort(list.files(SD_SIM_DIR))
args  <- commandArgs(trailingOnly=TRUE)
gv <- function(nm, def) { h <- grep(paste0("^--",nm,"="), args, value=TRUE)
  if (length(h)) sub(paste0("^--",nm,"="), "", h[1]) else def }
part <- as.integer(gv("part","1")); nparts <- as.integer(gv("nparts","1"))
cores <- as.integer(gv("cores","8"))
runs <- runs[seq(part, length(runs), by=nparts)]
cat(sprintf("Partition %d/%d: %d trajectories, %d cores\n", part, nparts, length(runs), cores))

snpcols <- paste0("N_snp_lam", vapply(LAMBDAS, format, character(1), trim=TRUE))
slim_of <- function(tt) {
  s <- data.frame(true_k=as.integer(tt$true_k), delta=tt$delta,
    branch_time=tt$branch_time, same_city=tt$same_city,
    city_A=tt$city_A, city_B=tt$city_B,
    A_is_anc=tt$A_is_ancestor_of_B, stringsAsFactors=FALSE)
  for (cn in snpcols) s[[cn]] <- as.integer(tt[[cn]]); s
}

one_run <- function(i) {
  rid <- runs[i]
  res <- try({
    L  <- sd_load_run(rid, sim_dir=SD_SIM_DIR)
    st <- screen_stability(L$prev, L$C, L$N)
    if (st$status != "stable")
      return(data.frame(run_id=rid, status=st$status, stringsAsFactors=FALSE))
    idx <- build_tree_index(L$track)
    rows <- list(); z <- 0L
    for (wd in WIDTHS) {
      win <- make_phase_windows(st$reg, st$stable_start, st$stable_end, width=wd)
      for (ph in PHASES) {
        w <- win[as.character(win$phase)==ph, ][1, ]
        tag <- sprintf("%s__%s__w%02d", rid, ph, wd)
        sd_i <- SEED_BASE + i*100L + which(WIDTHS==wd)*10L + which(PHASES==ph)
        t0 <- Sys.time()
        smp <- sample_random(L$track, n=N_SAMPLE, t_lo=w$sample_start,
                             t_hi=w$sample_end, seed=sd_i)
        ids <- smp$sample$host_id
        n300p <- 0L; k300med <- NA_real_; d95 <- NA_real_; sk300 <- 0L
        if (length(ids) >= 2L) {
          cb <- utils::combn(length(ids), 2L)
          tt <- build_truth_table(idx, data.frame(id_A=ids[cb[1,]], id_B=ids[cb[2,]]),
                 run_id=rid, lambda_mut=LAMBDAS, genome_length=GENOME,
                 seed=sd_i, shared_tree=TRUE, index=idx)
          sl <- slim_of(tt)
          attr(sl,"run_id")<-rid; attr(sl,"phase")<-ph; attr(sl,"width")<-wd
          attr(sl,"pool_size")<-smp$pool_size; attr(sl,"design")<-"n300"
          saveRDS(sl, file.path(OUT300, paste0(tag,".rds")), compress="xz")
          n300p <- nrow(sl); k300med <- median(sl$true_k, na.rm=TRUE)
          d95 <- quantile(sl$delta,.95,names=FALSE); sk300 <- sum(sl$true_k<=10, na.rm=TRUE)
        }
        inwin <- L$track$host_id[L$track$infection_time >= w$sample_start &
                                 L$track$infection_time <= w$sample_end]
        avail <- integer(length(K_STRATA)); filled <- avail; nstr <- 0L; nenum <- 0
        if (length(inwin) >= 2L) {
          sk <- sample_pairs_smallk(idx, n_host=N_HOST_SMALLK, k_max=max(K_STRATA),
                 n_keep=10000000L, seed=sd_i+7L, pool=inwin)
          nenum <- attr(sk,"n_pairs_total")
          if (nrow(sk) > 0) {
            kk <- as.integer(compute_true_k(idx, sk$id_A, sk$id_B, index=idx))
            set.seed(sd_i+7777L)
            keep <- unlist(lapply(K_STRATA, function(kv){ w2<-which(kk==kv)
              if(!length(w2)) integer(0) else if(length(w2)<=QUOTA) w2 else sample(w2,QUOTA)}))
            avail <- vapply(K_STRATA, function(kv) sum(kk==kv), integer(1))
            if (length(keep) >= 1L) {
              prS <- sk[keep,,drop=FALSE]
              ttS <- build_truth_table(idx, prS, run_id=rid, lambda_mut=LAMBDAS,
                     genome_length=GENOME, seed=sd_i+13L, shared_tree=TRUE, index=idx)
              slS <- slim_of(ttS)
              attr(slS,"run_id")<-rid; attr(slS,"phase")<-ph; attr(slS,"width")<-wd
              attr(slS,"avail_by_k")<-avail; attr(slS,"n_enumerated")<-nenum
              attr(slS,"design")<-"strat500"
              saveRDS(slS, file.path(OUTSTR, paste0(tag,".rds")), compress="xz")
              nstr <- nrow(slS)
              filled <- vapply(K_STRATA, function(kv) sum(slS$true_k==kv, na.rm=TRUE), integer(1))
            }
          }
        }
        z <- z+1L
        r <- data.frame(run_id=rid, phase=ph, width=wd,
          win_start=w$sample_start, win_end=w$sample_end,
          pool_size=smp$pool_size, n_sampled=length(ids),
          n300_pairs=n300p, n300_k_med=k300med, n300_d_q95=d95, n300_smallk=sk300,
          strat_enum=nenum, strat_pairs=nstr,
          elapsed=as.numeric(difftime(Sys.time(),t0,units="secs")),
          stringsAsFactors=FALSE)
        for (j in seq_along(K_STRATA)) {
          r[[paste0("avail_k",K_STRATA[j])]]  <- avail[j]
          r[[paste0("filled_k",K_STRATA[j])]] <- filled[j] }
        rows[[z]] <- r
      }
    }
    do.call(rbind, rows)
  }, silent=TRUE)
  if (inherits(res,"try-error"))
    data.frame(run_id=rid, status=paste("ERR:",substr(res,1,120)), stringsAsFactors=FALSE)
  else res
}

R <- mclapply(seq_along(runs), one_run, mc.cores=cores)
good <- Filter(function(x) is.data.frame(x) && "phase" %in% names(x), R)
bad  <- Filter(function(x) !(is.data.frame(x) && "phase" %in% names(x)), R)
if (length(good)) {
  S <- do.call(rbind, good)
  out_tables <- file.path(ROOT, "outputs", "full", "tables")
  dir.create(out_tables, recursive=TRUE, showWarnings=FALSE)
  write.csv(S, file.path(out_tables, sprintf("truth_summary_p%d.csv", part)), row.names=FALSE)
  cat(sprintf("\nCompleted %d datasets (%d trajectories x 18 windows); %d failed\n",
      nrow(S), length(good), length(bad)))
}
for (b in bad) cat(sprintf("  %s\n", paste(unlist(b), collapse=" | ")))
