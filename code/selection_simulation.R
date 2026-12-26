# Selection among doubled haploid lines when some lines are heterozygous
# Founders are homozygous CIMMYT lines. Crosses, DH lines and trials are simulated with AlphaSimR.
suppressPackageStartupMessages({library(AlphaSimR); library(rrBLUP)})
D <- "input/"   # scripts run from the repository root
L <- read.csv(paste0(D, "cimmyt_genotypes.csv"), colClasses = c(genotype = "character"))
M <- read.csv(paste0(D, "snp_map.csv"))
L <- L[L$family != "", ]
G <- do.call(rbind, lapply(strsplit(L$genotype, ""), as.integer))
G[G == 9 | G == 1] <- NA
p <- colMeans(G, na.rm = TRUE) / 2
for (j in seq_len(ncol(G))) G[is.na(G[, j]), j] <- 2 * round(p[j])
G <- G / 2
keepSnp <- apply(G, 2, function(x) min(mean(x), 1 - mean(x)) >= .02) & !duplicated(paste(M$chr, M$cM))
G <- G[, keepSnp]; M <- M[keepSnp, ]
gmap <- lapply(split(M$cM, M$chr), function(x) (x - min(x)) / 100)

one <- function(seed, trial, h2, dd, rate = .16, N = 400, nSel = 20) {
  set.seed(seed)
  f <- sample(nrow(G), 40)
  haps <- lapply(split(seq_len(ncol(G)), M$chr), function(i) { h <- G[f, i]; storage.mode(h) <- "integer"; h })
  fp <- newMapPop(gmap, haps, inbred = TRUE)
  SP <- SimParam$new(fp); SP$nThreads <- 1L
  SP$addTraitAD(nQtlPerChr = 20, meanDD = dd, varDD = if (dd > 0) .1 else 0)
  pop0 <- newPop(fp, simParam = SP)
  f1 <- makeCross(pop0, matrix(sample(40), ncol = 2), simParam = SP)
  dh <- makeDH(f1, nDH = N / 20, simParam = SP); fam <- rep(1:20, each = N / 20)
  a <- SP$traits[[1]]@addEff
  bvf <- function(x) as.vector((pullQtlGeno(x, simParam = SP) - 1) %*% a)
  bv <- bvf(dh); s <- sd(bv); mu <- mean(bv)
  nb <- round(rate * N); bad <- sort(sample(N, nb))
  out <- runif(nb) < .7                       # 70% outside family, 30% own family
  mate <- mapply(function(i, o) sample(which(if (o) fam != fam[i] else fam == fam[i] & seq_len(N) != i), 1), bad, out)
  cr <- makeCross(dh, cbind(bad, mate), simParam = SP)
  gDH <- pullSnpOrSeg(dh, SP); gCR <- pullSnpOrSeg(cr, SP)
  geno <- gDH; geno[bad, ] <- gCR
  tbv <- bv; if (trial != "mixed_dna") tbv[bad] <- bvf(cr)
  gvDH <- as.vector(gv(dh))
  if (trial == "per_se") { v <- gvDH; v[bad] <- as.vector(gv(cr)) }
  if (trial == "mixed_dna") v <- gvDH
  if (trial == "testcross") {
    ts <- makeDH(makeCross(pop0, matrix(sample(40, 2), 1), simParam = SP), 1, simParam = SP)
    tc <- function(x, n) { y <- hybridCross(x, ts, simParam = SP); as.vector(gv(y)) }
    v <- tc(dh, 1)
    pr <- makeCross2(cr, ts, cbind(rep(seq_len(nb), each = 10), 1), simParam = SP)
    v[bad] <- tapply(as.vector(gv(pr)), rep(seq_len(nb), each = 10), mean)
  }
  vs <- sd(v[-bad]); y <- v + rnorm(N, 0, vs * sqrt((1 - h2) / h2))
  het <- rowMeans(geno == 1)
  sel <- function(k, cov) {
    Z <- geno[k, ] - 1; K <- tcrossprod(Z) / ncol(Z)
    X <- if (cov) cbind(1, het[k]) else matrix(1, length(k), 1)
    u <- as.vector(mixed.solve(y[k], K = K, X = X)$u)
    w <- k[order(-u)[1:nSel]]
    c(gain = (mean(tbv[w]) - mu) / s, het = mean(w %in% bad))
  }
  c(keep = sel(seq_len(N), FALSE), drop = sel(setdiff(seq_len(N), bad), FALSE), model = sel(seq_len(N), TRUE),
    vigour = (mean(gv(cr)) - mean(gvDH)) / s)
}
pullSnpOrSeg <- function(x, SP) {
  g <- pullSegSiteGeno(x, simParam = SP)
  q <- colnames(pullQtlGeno(x, simParam = SP))
  g[, !colnames(g) %in% q, drop = FALSE]
}
if (!interactive() && length(commandArgs(TRUE)) == 2) {
  reps <- as.integer(commandArgs(TRUE)[1]); out <- commandArgs(TRUE)[2]
  g <- rbind(expand.grid(r = seq_len(reps), trial = "per_se", h2 = c(.2, .4, .6), dd = c(.1, .3, .6), stringsAsFactors = FALSE),
             expand.grid(r = seq_len(reps), trial = c("testcross", "mixed_dna"), h2 = c(.2, .4, .6), dd = .3, stringsAsFactors = FALSE))
  R <- parallel::mclapply(seq_len(nrow(g)), function(i) {
    v <- try(one(1000 + g$r[i], g$trial[i], g$h2[i], g$dd[i]), silent = TRUE)
    if (inherits(v, "try-error")) { cat(v, file = paste0(out, ".err"), append = TRUE); rep(NA_real_, 7) } else v
  }, mc.cores = 2)
  R <- do.call(rbind, R); colnames(R) <- c("keep.gain", "keep.het", "drop.gain", "drop.het", "model.gain", "model.het", "vigour")
  write.csv(cbind(g, R), out, row.names = FALSE)
}
