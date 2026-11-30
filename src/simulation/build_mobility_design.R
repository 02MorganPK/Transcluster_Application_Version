###############################################################
###############################################################
suppressPackageStartupMessages(library(jsonlite))
RNGkind("L'Ecuyer-CMRG")
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
ROOT <- normalizePath(file.path(dirname(script_file), "../.."), mustWork=TRUE)
EPS <- 0.01

metrics <- function(M) {
  n <- nrow(M); C <- M %*% t(M); d <- rowSums(C); P <- C/d; pi <- d/sum(d)
  S <- diag(1/sqrt(d)) %*% C %*% diag(1/sqrt(d))
  e <- eigen(S, symmetric=TRUE); lam <- pmin(pmax(e$values,0),1); V <- e$vectors
  SM <- matrix(pi, n, n, byrow=TRUE)
  dk <- function(k) { Pk <- diag(1/sqrt(d)) %*% (V %*% diag(lam^k) %*% t(V)) %*% diag(sqrt(d))
                      max(rowSums(abs(Pk - SM)))/2 }
  keff <- NA_integer_
  if (dk(1) <= EPS) keff <- 1L else { lo <- 1L; hi <- 2L
    while (hi < 200000L && dk(hi) > EPS) { lo <- hi; hi <- hi*2L }
    if (dk(hi) <= EPS) { while (lo+1L < hi) { m <- (lo+hi)%/%2L
      if (dk(m) <= EPS) hi <- m else lo <- m }; keff <- hi } }
  rowtv <- Inf
  for (i in 1:(n-1)) for (j in (i+1):n) rowtv <- min(rowtv, sum(abs(P[i,]-P[j,]))/2)
  offmax <- max(sapply(1:n, function(i) max(M[i,-i])))
  domrat <- min(sapply(1:n, function(i) M[i,i] / max(M[i,-i])))
  list(s=1-mean(diag(P)), keff=keff, lam2=sort(lam,decreasing=TRUE)[2], pi=pi,
       colsum_dev=max(abs(colSums(M)-1)), pidev=max(abs(pi-1/n)),
       pi_ratio=max(pi)/min(pi), min_entry=min(M), rank_C=qr(C)$rank,
       min_row_tv=rowtv, min_leak=min(1-diag(P)), diag_mean=mean(diag(M)),
       dom_ratio=domrat, off_max=offmax, irred=sum(lam > 1-1e-9)==1L)
}
s_only <- function(M){ M<-M/rowSums(M); C<-M%*%t(M); 1-mean(diag(C)/rowSums(C)) }

ring_W <- function(n,sg,sd){ i<-1:n; D<-outer(i,i,function(a,b) pmin(abs(a-b),n-abs(a-b)))
  W<-exp(-D/sg)*matrix(rlnorm(n*n,0,sd),n,n); diag(W)<-0; W+1e-4 }
hub_W  <- function(n,nh,sd){ a<-rep(1,n); a[sample(n,max(1,nh))]<-4
  W<-outer(rep(1,n),a)*matrix(rlnorm(n*n,0,sd),n,n); diag(W)<-0; W+1e-4 }
hier_W <- function(n,nb,sd){ nb<-max(2,min(n%/%2,nb)); g<-rep(1:nb,length.out=n)
  W<-outer(g,g,function(a,b) ifelse(a==b,1,0.15))*matrix(rlnorm(n*n,0,sd),n,n)
  diag(W)<-0; W+1e-4 }

FAM<-c("ring","hub","hier"); LEV<-c(low=0.25, mid=0.55, high=0.85)
out<-list(); rows<-list()
for (n in c(4L,8L,16L)) {
  smax <- 1-1/n
  for (lv in names(LEV)) {
    tgt <- LEV[[lv]]*smax
    for (r in 1:3) {
      fam<-FAM[r]; seed<-20260818L+n*100L+r; best<-NULL; bestsc<--1
      for (try in 1:600) {
        set.seed((seed %% 100000L)*1000L + try)
        W <- switch(fam, ring=ring_W(n,runif(1,.5,4),runif(1,.2,1.0)),
                    hub=hub_W(n,max(1,round(n/6)),runif(1,.2,1.0)),
                    hier=hier_W(n,max(2,round(n/4)),runif(1,.2,1.0)))
        Wn <- W/rowSums(W)
        Wu <- matrix(1/(n-1), n, n); diag(Wu) <- 0
        f0 <- function(WW) s_only(WW) - tgt
        if (f0(Wn) < 0) {
          okq <- FALSE
          for (qq in seq(0.05, 1, by = 0.05)) {
            Wt <- (1-qq)*Wn + qq*Wu; Wt <- Wt/rowSums(Wt)
            if (f0(Wt) >= 0) { Wn <- Wt; okq <- TRUE; break }
          }
          if (!okq) next
        }
        f <- function(a) s_only(a*diag(n) + (1-a)*Wn) - tgt
        if (f(0) < 0) next
        a <- uniroot(f, c(0,1), tol=1e-12)$root
        M <- a*diag(n) + (1-a)*Wn; M <- M/rowSums(M)
        if (any(sapply(1:n, function(i) M[i,i] <= max(M[i,-i])))) next
        Cq <- M%*%t(M); Pq <- Cq/rowSums(Cq)
        if (qr(Cq)$rank < n) next
        z <- metrics(M); if (!is.finite(z$keff) || !z$irred) next
        sc <- (z$keff>=10) + (z$keff<=200) + (z$rank_C==n) + (z$min_row_tv>=0.05) +
              (z$min_leak>=0.02) + (z$colsum_dev>=0.01) + (z$min_entry>=1e-6) +
              (z$dom_ratio>=1.5)
        if (sc > bestsc) { bestsc<-sc; best<-list(M=M,z=z) }
        if (sc==8) break
      }
      id <- sprintf("n%02d_%s_R%d", n, lv, r)
      if (is.null(best)) {
        set.seed(seed)
        Wu2 <- matrix(1/(n-1), n, n); diag(Wu2) <- 0
        Wn2 <- Wu2 * matrix(rlnorm(n*n, 0, 0.25), n, n); diag(Wn2) <- 0
        Wn2 <- Wn2/rowSums(Wn2)
        ff <- function(a) s_only(a*diag(n) + (1-a)*Wn2) - tgt
        aa <- uniroot(ff, c(0,1), tol=1e-12)$root
        Mb <- aa*diag(n) + (1-aa)*Wn2; Mb <- Mb/rowSums(Mb)
        best <- list(M = Mb, z = metrics(Mb)); bestsc <- -1L; fam <- paste0(fam, "+u")
      }
      cat(sprintf("  %-16s score=%d  diag=%.4f  dom=%.2f  k_eff=%s\n", id, bestsc,
          best$z$diag_mean, best$z$dom_ratio, best$z$keff))
      M<-best$M; z<-best$z
      out[[id]] <- list(n_cities=n, level=lv, rep=r, family=fam, seed=seed,
        s_target=tgt, s=z$s, k_eff=z$keff, lambda_2=z$lam2, colsum_dev=z$colsum_dev,
        pi_ratio=z$pi_ratio, pidev=z$pidev, rank_C=z$rank_C, min_entry=z$min_entry,
        min_row_tv=z$min_row_tv, min_leak=z$min_leak, diag_mean=z$diag_mean,
        dom_ratio=z$dom_ratio, irreducible=z$irred, sim_seed=20260817L,
        M=lapply(seq_len(n), function(i) unname(M[i,])), pi=unname(z$pi))
      rows[[id]] <- data.frame(id=id,n=n,level=lv,rep=r,fam=fam,s_target=tgt,s=z$s,
        k_eff=z$keff,lam2=z$lam2,diag_mean=z$diag_mean,dom_ratio=z$dom_ratio,
        colsum_dev=z$colsum_dev,pi_ratio=z$pi_ratio,rank_C=z$rank_C,
        min_row_tv=z$min_row_tv,stringsAsFactors=FALSE)
    }
  }
  id<-sprintf("n%02d_uniform",n); M<-matrix(1/n,n,n); z<-metrics(M)
  out[[id]] <- list(n_cities=n, level="uniform", rep=0L, family="uniform", seed=20260818L,
    s_target=smax, s=z$s, k_eff=z$keff, lambda_2=z$lam2, colsum_dev=z$colsum_dev,
    pi_ratio=z$pi_ratio, pidev=z$pidev, rank_C=z$rank_C, min_entry=z$min_entry,
    min_row_tv=z$min_row_tv, min_leak=z$min_leak, diag_mean=z$diag_mean,
    dom_ratio=z$dom_ratio, irreducible=z$irred, sim_seed=20260817L,
    M=lapply(seq_len(n), function(i) unname(M[i,])), pi=unname(z$pi))
  rows[[id]] <- data.frame(id=id,n=n,level="uniform",rep=0L,fam="uniform",s_target=smax,
    s=z$s,k_eff=z$keff,lam2=z$lam2,diag_mean=z$diag_mean,dom_ratio=z$dom_ratio,
    colsum_dev=z$colsum_dev,pi_ratio=z$pi_ratio,rank_C=z$rank_C,
    min_row_tv=z$min_row_tv,stringsAsFactors=FALSE)
}
R<-do.call(rbind,rows)
write_json(out, file.path(ROOT,"data","design","mobility_design.json"),
           digits=17, auto_unbox=TRUE, pretty=TRUE)
write.csv(R, file.path(ROOT,"data","design","mobility_design_summary.csv"), row.names=FALSE)
cat("\n=== 30 mobility matrices ===\n")
cat(sprintf("%-16s %-8s %9s %9s %8s %8s %7s %9s %6s\n",
  "id","level","s_target","s_observed","diag(M)","diag/next","k_eff","row deviation","rank"))
for (i in seq_len(nrow(R)))
  cat(sprintf("%-16s %-8s %9.5f %9.5f %8.4f %8.2f %7s %9.4f %6d\n",
    R$id[i],R$level[i],R$s_target[i],R$s[i],R$diag_mean[i],R$dom_ratio[i],
    R$k_eff[i],R$colsum_dev[i],R$rank_C[i]))
nu <- R[R$level!="uniform",]
cat(sprintf("\nDiagonal is row maximum: %d/%d (minimum ratio %.2f); non-unit column sums: %s; k_eff>=10: %d/%d\n",
  sum(nu$dom_ratio>1), nrow(nu), min(nu$dom_ratio), all(nu$colsum_dev>0.01),
  sum(nu$k_eff>=10), nrow(nu)))
