###############################################################################
#
#
#         branch_time = (t_A - t_MRCA) + (t_B - t_MRCA)
#
#
###############################################################################

TP_ROOT <- Sys.getenv("PROJECT_ROOT", unset = normalizePath(getwd()))
TP_HELPERS <- file.path(TP_ROOT, "src", "simulation_engine", "R", "rubella_mmt_helpers.R")
TP_SIMROOT <- file.path(TP_ROOT, "outputs", "full", "simulation")
TP_NU      <- 0.5
TP_MU      <- 1/70
TP_LAMBDA_GRID <- c(0.05, 0.2, 0.5, 1.0)

tp_assert <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)

## ---------------------------------------------------------------------------
## ---------------------------------------------------------------------------

tp_read_track <- function(run_id, sim_root = TP_SIMROOT) {
  if (!exists("rmmt_read_track", mode = "function")) source(TP_HELPERS)
  path <- if (file.exists(run_id) && !dir.exists(run_id)) run_id
          else if (dir.exists(run_id)) file.path(run_id, "case_tracking.txt")
          else file.path(sim_root, run_id, "case_tracking.txt")
  tp_assert(file.exists(path), sprintf("Missing case-tracking file: %s", path))
  rmmt_read_track(path)
}

tp_run_ids <- function(sim_root = TP_SIMROOT) {
  d <- list.dirs(sim_root, full.names = FALSE, recursive = FALSE)
  d <- d[file.exists(file.path(sim_root, d, "case_tracking.txt"))]
  sort(d)
}

## ---------------------------------------------------------------------------
## ---------------------------------------------------------------------------

#'        source_id, source_city
#'   time     infection_time
#'   city     host_city
build_tree_index <- function(track) {
  tp_assert(is.data.frame(track) && nrow(track) > 0, "track must be a non-empty data.frame")
  need <- c("host_id", "host_city", "infection_time", "source_id", "source_city")
  tp_assert(all(need %in% names(track)),
            sprintf("track is missing columns: %s", paste(setdiff(need, names(track)), collapse = ", ")))

  id  <- as.integer(track$host_id)
  src <- as.integer(track$source_id)
  tp_assert(!any(duplicated(id)), "host_id contains duplicates")
  tp_assert(all(id > 0L), "host_id must contain positive integers")

  n      <- length(id)
  maxid  <- max(id)
  pos_of <- integer(maxid + 1L)
  pos_of[id] <- seq_len(n)

  parent <- integer(n)
  has_p  <- src > 0L
  tp_assert(all(src[has_p] <= maxid), "source_id is outside the host_id range")
  parent[has_p] <- pos_of[src[has_p]]
  tp_assert(all(parent[has_p] > 0L), "A source_id is absent from host_id; the tree is incomplete")

  time <- as.numeric(track$infection_time)
  city <- as.integer(track$host_city)

  ord <- order(time, method = "radix")
  tp_assert(all(time[parent[has_p]] <= time[has_p]),
            "A parent infection time is later than its child's infection time")
  depth <- integer(n); root <- integer(n)
  for (v in ord) {
    p <- parent[v]
    if (p == 0L) { depth[v] <- 0L; root[v] <- v }
    else         { depth[v] <- depth[p] + 1L; root[v] <- root[p] }
  }

  edge_time <- rep(NA_real_, n)
  edge_time[has_p] <- time[has_p] - time[parent[has_p]]
  tp_assert(all(edge_time[has_p] >= 0), "A negative edge_time was found")

  L  <- max(1L, as.integer(ceiling(log2(max(depth) + 1))) + 1L)
  up <- matrix(0L, nrow = n, ncol = L)
  up[, 1L] <- ifelse(parent == 0L, seq_len(n), parent)
  if (L >= 2L) for (j in 2L:L) up[, j] <- up[up[, j - 1L], j - 1L]

  structure(list(n = n, id = id, pos_of = pos_of, parent = parent,
                 depth = depth, time = time, city = city,
                 edge_time = edge_time, root = root, up = up, L = L,
                 max_depth = max(depth), n_root = sum(parent == 0L)),
            class = "tp_tree_index")
}

print.tp_tree_index <- function(x, ...) {
  cat(sprintf("<tp_tree_index> n=%d roots=%d max_depth=%d mean_edge_length=%.4f\n",
              x$n, x$n_root, x$max_depth, mean(x$edge_time, na.rm = TRUE)))
  invisible(x)
}

.tp_index <- function(x) if (inherits(x, "tp_tree_index")) x else build_tree_index(x)

.tp_pos <- function(idx, ids) {
  ids <- as.integer(ids)
  tp_assert(all(ids > 0L & ids <= length(idx$pos_of) - 1L), "host_id is out of range")
  p <- idx$pos_of[ids]
  tp_assert(all(p > 0L), "A host_id is absent from this track")
  p
}

## ---------------------------------------------------------------------------
## ---------------------------------------------------------------------------

.tp_lca <- function(idx, a, b) {
  n <- idx$n; up <- idx$up; L <- idx$L; dep <- idx$depth
  a <- as.integer(a); b <- as.integer(b)

  cross <- idx$root[a] != idx$root[b]
  if (all(cross)) return(rep(NA_integer_, length(a)))
  keep <- !cross
  aa <- a[keep]; bb <- b[keep]

  sw <- dep[aa] < dep[bb]
  if (any(sw)) { t <- aa[sw]; aa[sw] <- bb[sw]; bb[sw] <- t }

  d <- dep[aa] - dep[bb]
  for (j in seq_len(L)) {
    mv <- which(bitwAnd(d, bitwShiftL(1L, j - 1L)) != 0L)
    if (length(mv)) aa[mv] <- up[aa[mv] + (j - 1L) * n]
  }

  res <- integer(length(aa))
  eq  <- aa == bb
  res[eq] <- aa[eq]
  act <- which(!eq)
  if (length(act)) {
    x <- aa[act]; y <- bb[act]
    for (j in rev(seq_len(L))) {
      ux <- up[x + (j - 1L) * n]; uy <- up[y + (j - 1L) * n]
      mv <- which(ux != uy)
      if (length(mv)) { x[mv] <- ux[mv]; y[mv] <- uy[mv] }
    }
    res[act] <- idx$parent[x]
  }

  out <- rep(NA_integer_, length(a))
  out[keep] <- res
  out
}

#'   true_k = depth(A) + depth(B) - 2*depth(MRCA)
#'         "B_is_ancestor_of_A"
compute_true_k <- function(track, id_A, id_B, index = NULL) {
  idx <- if (is.null(index)) .tp_index(track) else index
  m <- max(length(id_A), length(id_B))
  if (length(id_A) == 1L) id_A <- rep(id_A, m)
  if (length(id_B) == 1L) id_B <- rep(id_B, m)
  tp_assert(length(id_A) == length(id_B), "id_A and id_B have different lengths")

  a <- .tp_pos(idx, id_A); b <- .tp_pos(idx, id_B)
  mp <- .tp_lca(idx, a, b)
  k  <- idx$depth[a] + idx$depth[b] - 2L * idx$depth[mp]
  k[is.na(mp)] <- NA_integer_

  structure(as.integer(k),
            mrca_pos = mp,
            mrca_id  = ifelse(is.na(mp), NA_integer_, idx$id[mp]),
            A_is_ancestor_of_B = !is.na(mp) & mp == a & a != b,
            B_is_ancestor_of_A = !is.na(mp) & mp == b & a != b)
}

## ---------------------------------------------------------------------------
## ---------------------------------------------------------------------------

pair_delta <- function(track, id_A, id_B, index = NULL) {
  idx <- if (is.null(index)) .tp_index(track) else index
  a <- .tp_pos(idx, id_A); b <- .tp_pos(idx, id_B)
  abs(idx$time[b] - idx$time[a])
}

tp_order_pairs <- function(track, pairs, index = NULL) {
  idx <- if (is.null(index)) .tp_index(track) else index
  pairs <- .tp_as_pairs(pairs)
  a <- .tp_pos(idx, pairs$id_A); b <- .tp_pos(idx, pairs$id_B)
  sw <- (idx$time[a] > idx$time[b]) |
        (idx$time[a] == idx$time[b] & idx$id[a] > idx$id[b])
  A <- pairs$id_A; B <- pairs$id_B
  data.frame(id_A = ifelse(sw, B, A), id_B = ifelse(sw, A, B))
}

.tp_as_pairs <- function(pairs) {
  if (is.data.frame(pairs)) {
    if (all(c("id_A", "id_B") %in% names(pairs)))
      return(data.frame(id_A = as.integer(pairs$id_A), id_B = as.integer(pairs$id_B)))
    tp_assert(ncol(pairs) >= 2, "pairs must have at least two columns")
    return(data.frame(id_A = as.integer(pairs[[1]]), id_B = as.integer(pairs[[2]])))
  }
  pairs <- as.matrix(pairs)
  tp_assert(ncol(pairs) == 2L, "The pairs matrix must have exactly two columns")
  data.frame(id_A = as.integer(pairs[, 1]), id_B = as.integer(pairs[, 2]))
}

## ---------------------------------------------------------------------------
## ---------------------------------------------------------------------------

.tp_path_edges <- function(idx, a, b, mp) {
  par <- idx$parent
  bp <- list(); bn <- list(); bs <- list(); z <- 0L
  for (side in 1:2) {
    v   <- if (side == 1L) a else b
    act <- which(!is.na(mp) & v != mp)
    while (length(act)) {
      z <- z + 1L
      bp[[z]] <- act; bn[[z]] <- v[act]; bs[[z]] <- rep.int(side, length(act))
      v[act] <- par[v[act]]
      act <- act[v[act] != mp[act]]
    }
  }
  if (!z) return(list(pair = integer(0), node = integer(0), side = integer(0)))
  list(pair = unlist(bp, use.names = FALSE),
       node = unlist(bn, use.names = FALSE),
       side = unlist(bs, use.names = FALSE))
}

## ---------------------------------------------------------------------------
## ---------------------------------------------------------------------------

#'
simulate_snp <- function(track, pairs, lambda_mut = TP_LAMBDA_GRID,
                         genome_length = 10000L, seed = 1L,
                         shared_tree = TRUE, index = NULL) {
  idx <- if (is.null(index)) .tp_index(track) else index
  pairs <- .tp_as_pairs(pairs)
  np <- nrow(pairs)
  L  <- as.integer(genome_length)
  tp_assert(L > 0L, "genome_length must be positive")
  tp_assert(all(lambda_mut >= 0), "lambda_mut must be non-negative")

  a  <- .tp_pos(idx, pairs$id_A); b <- .tp_pos(idx, pairs$id_B)
  mp <- .tp_lca(idx, a, b)
  pe <- .tp_path_edges(idx, a, b, mp)
  et_all <- idx$edge_time

  out <- matrix(0, nrow = np, ncol = length(lambda_mut),
                dimnames = list(NULL, paste0("lam_", format(lambda_mut, trim = TRUE))))

  for (li in seq_along(lambda_mut)) {
    lam <- lambda_mut[li]
    set.seed(as.integer(seed) + 1000L * (li - 1L))
    if (lam == 0 || length(pe$pair) == 0L) { out[, li] <- 0; next }

    if (shared_tree) {
      inner <- which(idx$parent > 0L)
      p_e <- lam * et_all[inner] / L
      tp_assert(all(p_e <= 1), "lambda_mut*edge_time exceeds genome_length; increase genome_length")
      cnt_e <- rbinom(length(inner), L, p_e)
      tot   <- sum(cnt_e)
      sites_e <- if (tot > 0L) sample.int(L, tot, replace = TRUE) else integer(0)
      start_e <- integer(idx$n); len_e <- integer(idx$n)
      len_e[inner]   <- cnt_e
      start_e[inner] <- cumsum(c(1L, cnt_e))[seq_along(cnt_e)]
      ln <- len_e[pe$node]
      site  <- if (sum(ln) > 0L) sites_e[sequence(ln, from = start_e[pe$node])] else integer(0)
      pairid <- rep.int(pe$pair, ln)
    } else {
      p_e <- lam * et_all[pe$node] / L
      tp_assert(all(p_e <= 1), "lambda_mut*edge_time exceeds genome_length; increase genome_length")
      cnt <- rbinom(length(pe$node), L, p_e)
      site   <- if (sum(cnt) > 0L) sample.int(L, sum(cnt), replace = TRUE) else integer(0)
      pairid <- rep.int(pe$pair, cnt)
    }

    out[, li] <- .tp_fold_hamming(pairid, site, np, L)
  }

  attr(out, "true_k") <- idx$depth[a] + idx$depth[b] - 2L * idx$depth[mp]
  attr(out, "branch_time") <- (idx$time[a] - idx$time[mp]) + (idx$time[b] - idx$time[mp])
  out
}

.tp_fold_hamming <- function(pairid, site, np, L) {
  if (length(site) == 0L) return(rep(0L, np))
  key <- (as.double(pairid) - 1) * L + as.double(site)
  key <- sort.int(key, method = "radix")
  new <- c(TRUE, key[-1L] != key[-length(key)])
  runlen <- diff(c(which(new), length(key) + 1L))
  odd <- runlen %% 2L == 1L
  if (!any(odd)) return(rep(0L, np))
  kodd <- key[which(new)[odd]]
  as.integer(tabulate(as.integer(floor((kodd - 1) / L)) + 1L, nbins = np))
}

## ---------------------------------------------------------------------------
## ---------------------------------------------------------------------------

build_truth_table <- function(track, pairs, run_id = NA_character_,
                              lambda_mut = TP_LAMBDA_GRID, genome_length = 10000L,
                              seed = 1L, shared_tree = TRUE, index = NULL,
                              long = FALSE) {
  idx   <- if (is.null(index)) .tp_index(track) else index
  pairs <- tp_order_pairs(idx, pairs, index = idx)
  a <- .tp_pos(idx, pairs$id_A); b <- .tp_pos(idx, pairs$id_B)

  kk <- compute_true_k(idx, pairs$id_A, pairs$id_B, index = idx)
  mp <- attr(kk, "mrca_pos")

  df <- data.frame(
    run_id      = run_id,
    id_A        = idx$id[a],
    id_B        = idx$id[b],
    city_A      = idx$city[a],
    city_B      = idx$city[b],
    same_city   = idx$city[a] == idx$city[b],
    true_k      = as.integer(kk),
    delta       = idx$time[b] - idx$time[a],
    branch_time = (idx$time[a] - idx$time[mp]) + (idx$time[b] - idx$time[mp]),
    A_is_ancestor_of_B = attr(kk, "A_is_ancestor_of_B"),
    mrca_id     = attr(kk, "mrca_id"),
    mrca_time   = idx$time[mp],
    t_A         = idx$time[a],
    t_B         = idx$time[b],
    depth_A     = idx$depth[a],
    depth_B     = idx$depth[b],
    k_A         = idx$depth[a] - idx$depth[mp],
    k_B         = idx$depth[b] - idx$depth[mp],
    stringsAsFactors = FALSE
  )

  ns <- simulate_snp(idx, pairs, lambda_mut = lambda_mut,
                     genome_length = genome_length, seed = seed,
                     shared_tree = shared_tree, index = idx)
  if (!long) {
    for (j in seq_along(lambda_mut))
      df[[paste0("N_snp_lam", format(lambda_mut[j], trim = TRUE))]] <- ns[, j]
    attr(df, "lambda_mut") <- lambda_mut
    attr(df, "genome_length") <- genome_length
    return(df)
  }
  out <- do.call(rbind, lapply(seq_along(lambda_mut), function(j) {
    d <- df; d$lambda_mut <- lambda_mut[j]; d$N_snp <- ns[, j]; d
  }))
  rownames(out) <- NULL
  attr(out, "genome_length") <- genome_length
  out
}

## ---------------------------------------------------------------------------
## ---------------------------------------------------------------------------

.tp_children <- function(idx) {
  inner <- which(idx$parent > 0L)
  p  <- idx$parent[inner]
  o  <- inner[order(p, method = "radix")]
  cnt <- tabulate(p, nbins = idx$n)
  st  <- cumsum(c(1L, cnt))[seq_len(idx$n)]
  list(child = o, start = st, count = cnt)
}

sample_pairs_random <- function(idx, n_pairs, seed = 1L, pool = NULL) {
  idx <- .tp_index(idx)
  set.seed(seed)
  pool <- if (is.null(pool)) idx$id else as.integer(pool)
  a <- sample(pool, n_pairs, replace = TRUE)
  b <- sample(pool, n_pairs, replace = TRUE)
  ok <- a != b
  data.frame(id_A = a[ok], id_B = b[ok])
}

sample_pairs_close <- function(idx, n_pairs, max_extra = 15L, seed = 1L) {
  idx <- .tp_index(idx); ch <- .tp_children(idx)
  set.seed(seed)
  cand <- which(ch$count >= 2L)
  tp_assert(length(cand) > 0L, "The tree has no branching node")
  v <- cand[sample.int(length(cand), n_pairs, replace = TRUE)]
  pick <- function(node, excl = NULL) {
    r <- integer(length(node))
    for (i in seq_along(node)) {
      cs <- ch$child[ch$start[node[i]] + seq_len(ch$count[node[i]]) - 1L]
      if (!is.null(excl)) cs <- cs[cs != excl[i]]
      r[i] <- if (length(cs) == 1L) cs else cs[sample.int(length(cs), 1L)]
    }
    r
  }
  c1 <- pick(v); c2 <- pick(v, excl = c1)
  descend <- function(v0) {
    v <- v0
    steps <- sample.int(max_extra + 1L, length(v0), replace = TRUE) - 1L
    for (s in seq_len(max_extra)) {
      act <- which(steps >= s & ch$count[v] > 0L)
      if (!length(act)) next
      v[act] <- pick(v[act])
    }
    v
  }
  a <- descend(c1); b <- descend(c2)
  data.frame(id_A = idx$id[a], id_B = idx$id[b])
}

sample_pairs_parentchild <- function(idx, n_pairs, seed = 1L) {
  idx <- .tp_index(idx)
  set.seed(seed)
  inner <- which(idx$parent > 0L)
  s <- inner[sample.int(length(inner), min(n_pairs, length(inner)))]
  data.frame(id_A = idx$id[idx$parent[s]], id_B = idx$id[s])
}

sample_pairs_mixed <- function(idx, n_close = 3000L, n_random = 3000L,
                               n_pc = 1000L, max_extra = 20L, seed = 1L) {
  idx <- .tp_index(idx)
  rbind(sample_pairs_parentchild(idx, n_pc, seed = seed),
        sample_pairs_close(idx, n_close, max_extra = max_extra, seed = seed + 1L),
        sample_pairs_random(idx, n_random, seed = seed + 2L))
}

sample_pairs_smallk <- function(idx, n_host = 2500L, k_max = 30L, n_keep = 20000L,
                                seed = 1L, block = 200L, pool = NULL) {
  idx <- .tp_index(idx)
  set.seed(seed)
  pool <- if (is.null(pool)) idx$id else as.integer(pool)
  hs <- sample(pool, min(n_host, length(pool)))
  nh <- length(hs)
  tp_assert(nh >= 2L, "At least two hosts are required")
  kA <- kB <- kK <- vector("list", 0); z <- 0L; ntot <- 0
  for (i0 in seq(1L, nh - 1L, by = block)) {
    ii  <- i0:min(i0 + block - 1L, nh - 1L)
    cnt <- nh - ii
    A <- rep.int(hs[ii], cnt)
    B <- hs[sequence(cnt, from = ii + 1L)]
    k <- as.integer(compute_true_k(idx, A, B, index = idx))
    ntot <- ntot + length(k)
    s <- which(!is.na(k) & k <= k_max)
    if (length(s)) { z <- z + 1L; kA[[z]] <- A[s]; kB[[z]] <- B[s]; kK[[z]] <- k[s] }
  }
  if (!z) return(structure(data.frame(id_A = integer(0), id_B = integer(0)),
                           n_pairs_total = ntot, k_counts = integer(0)))
  A <- unlist(kA, use.names = FALSE); B <- unlist(kB, use.names = FALSE)
  K <- unlist(kK, use.names = FALSE)
  kc <- table(K)
  n_avail <- length(A)
  if (n_avail > n_keep) { s <- sample.int(n_avail, n_keep); A <- A[s]; B <- B[s] }
  structure(data.frame(id_A = A, id_B = B),
            n_pairs_total = ntot, n_host = nh, n_avail = n_avail, k_counts = kc)
}

## ---------------------------------------------------------------------------
## ---------------------------------------------------------------------------

tp_build_run <- function(run_id, pairs = NULL, n_close = 3000L, n_random = 3000L,
                         n_pc = 1000L, lambda_mut = TP_LAMBDA_GRID,
                         genome_length = 10000L, seed = 1L, shared_tree = TRUE,
                         sim_root = TP_SIMROOT, long = FALSE) {
  track <- tp_read_track(run_id, sim_root)
  idx   <- build_tree_index(track)
  if (is.null(pairs))
    pairs <- sample_pairs_mixed(idx, n_close, n_random, n_pc, seed = seed)
  build_truth_table(idx, pairs, run_id = basename(run_id),
                    lambda_mut = lambda_mut, genome_length = genome_length,
                    seed = seed, shared_tree = shared_tree, index = idx, long = long)
}

###############################################################################
###############################################################################
