# Selection with the causes of heterozygosity in the proportions observed in the CIMMYT lines
# Usage (from the repository root): Rscript code/selection_observed_causes.R <replicates> <output csv>
args0 <- commandArgs(TRUE); commandArgs <- function(...) character(0); source("code/selection_simulation.R")
causes <- c(mixture = 61, cross = 27, self1 = 32, self2 = 6, back = 11); causes <- causes / sum(causes)   # lines with a resolved history
observed <- function(seed, trial, h2, dd = .3, rate = .16, N = 400, nSel = 20) {
  set.seed(seed); f <- sample(nrow(G), 40)
  haps <- lapply(split(seq_len(ncol(G)), M$chr), function(i) { h <- G[f, i]; storage.mode(h) <- "integer"; h })
  fp <- newMapPop(gmap, haps, inbred = TRUE); SP <- SimParam$new(fp); SP$nThreads <- 1L; SP$addTraitAD(nQtlPerChr = 20, meanDD = dd, varDD = .1)
  pop0 <- newPop(fp, simParam = SP); dh <- makeDH(makeCross(pop0, matrix(sample(40), ncol = 2), simParam = SP), nDH = N / 20, simParam = SP); fam <- rep(1:20, each = N / 20)
  a <- SP$traits[[1]]@addEff; bvf <- function(x) as.vector((pullQtlGeno(x, simParam = SP) - 1) %*% a); bv <- bvf(dh); s <- sd(bv); mu <- mean(bv)
  nb <- round(rate * N); bad <- sort(sample(N, nb)); out <- runif(nb) < .7; why <- sample(names(causes), nb, TRUE, causes)
  mate <- mapply(function(i, o) sample(which(if (o) fam != fam[i] else fam == fam[i] & seq_len(N) != i), 1), bad, out)
  cr <- makeCross(dh, cbind(bad, mate), simParam = SP); new <- vector("list", nb)
  for (i in seq_len(nb)) { x <- cr[i]
    if (why[i] == "back") x <- makeCross2(x, dh[sample(which(fam == fam[bad[i]]), 1)], cbind(1, 1), simParam = SP)
    if (why[i] %in% c("self1", "self2")) x <- self(x, simParam = SP); if (why[i] == "self2") x <- self(x, simParam = SP)
    new[[i]] <- if (why[i] == "mixture") dh[bad[i]] else x }
  new <- mergePops(new); true <- pullSnpOrSeg(dh, SP); F1 <- pullSnpOrSeg(cr, SP); geno <- true; geno[bad, ] <- pullSnpOrSeg(new, SP); fixed <- geno
  for (i in which(why == "mixture")) { g <- true[bad[i], ]; z <- which(F1[i, ] == 1 & runif(length(g)) < .33); g[z] <- 1; geno[bad[i], ] <- g }   # a third of the second genome is detected
  tbv <- bv; tbv[bad] <- bvf(new); v <- as.vector(gv(dh)); v[bad] <- as.vector(gv(new))
  if (trial == "testcross") { ts <- makeDH(makeCross(pop0, matrix(sample(40, 2), 1), simParam = SP), 1, simParam = SP); v <- as.vector(gv(hybridCross(dh, ts, simParam = SP)))
    pr <- makeCross2(new, ts, cbind(rep(seq_len(nb), each = 10), 1), simParam = SP); v[bad] <- tapply(as.vector(gv(pr)), rep(seq_len(nb), each = 10), mean) }
  y <- v + rnorm(N, 0, sd(v[-bad]) * sqrt((1 - h2) / h2)); crossed <- bad[why != "mixture"]
  sel <- function(k, g, cov) { Z <- g[k, ] - 1; K <- tcrossprod(Z) / ncol(Z); h <- rowMeans(g[k, ] == 1); X <- if (cov && sd(h) > 0) cbind(1, h) else matrix(1, length(k), 1)
    w <- k[order(-as.vector(mixed.solve(y[k], K = K, X = X)$u))[1:nSel]]; c(gain = (mean(tbv[w]) - mu) / s, crossed = mean(w %in% crossed)) }
  all <- seq_len(N)
  c(drop = sel(setdiff(all, bad), geno, FALSE), keep = sel(all, geno, FALSE), model = sel(all, geno, TRUE), cause = sel(setdiff(all, crossed), fixed, FALSE), cause_model = sel(all, fixed, TRUE))
}
g <- expand.grid(r = seq_len(as.integer(args0[1])), trial = c("per_se", "testcross"), h2 = c(.2, .4, .6), stringsAsFactors = FALSE)
R <- parallel::mclapply(seq_len(nrow(g)), function(i) { v <- try(observed(5000 + g$r[i], g$trial[i], g$h2[i]), silent = TRUE); if (inherits(v, "try-error")) { cat(v, file = stderr()); rep(NA_real_, 10) } else v }, mc.cores = 2)
R <- do.call(rbind, R); colnames(R) <- paste0(rep(c("drop", "keep", "model", "cause", "cause_model"), each = 2), c(".gain", ".crossed")); write.csv(cbind(g, R), args0[2], row.names = FALSE)
