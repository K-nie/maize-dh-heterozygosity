# Search for both parents of the heterozygous CIMMYT lines among the homozygous lines (sequoia 3.2.0)
# Usage: Rscript parent_search.R <input folder> <results folder>
suppressPackageStartupMessages(library(sequoia))
if (!exists("parent_args")) parent_args <- commandArgs(TRUE)
L <- read.csv(file.path(parent_args[1], "cimmyt_genotypes.csv"), colClasses = c(genotype = "character"))
G <- do.call(rbind, lapply(strsplit(L$genotype, ""), as.integer)); G[G == 9] <- -9; rownames(G) <- L$line
call <- rowMeans(G >= 0); hom <- which(L$heterozygosity < .01 & call > .8); het <- which(L$heterozygosity > .05 & call > .8)
set.seed(4); pr <- t(replicate(40, sample(hom, 2)))   # control crosses between real lines
F1 <- t(apply(pr, 1, function(i) { a <- G[i[1], ]; b <- G[i[2], ]; ifelse(a < 0 | b < 0, -9, ifelse(a == 1 | b == 1, 1, (a + b) / 2)) }))
rownames(F1) <- sprintf("CTRL%02d", 1:40)
p <- colMeans(replace(G, G < 0, NA), na.rm = TRUE) / 2; s <- which(pmin(p, 1 - p) > .25 & colMeans(G < 0) < .05); s <- s[round(seq(1, length(s), length.out = 500))]
M <- rbind(G[c(hom, het), s], F1[, s]); storage.mode(M) <- "integer"
LH <- data.frame(ID = rownames(M), Sex = 4, BirthYear = c(rep(1, length(hom)), rep(2, length(het) + 40)))
r <- GetMaybeRel(GenoM = M, LifeHistData = LH, Module = "par", Err = .005, quiet = TRUE, Complex = "full", Herm = "A")
t <- r$MaybeTrio; k <- grepl("^CTRL", t$id); i <- as.integer(sub("CTRL", "", t$id[k]))
ok <- mapply(function(a, b, i) setequal(c(a, b), L$line[pr[i, ]]), t$parent1[k], t$parent2[k], i)
cat("control crosses recovered:", sum(ok), "of 40, wrong:", sum(!ok), "| heterozygous lines searched:", length(het), ", with both parents:", length(unique(t$id[!k & t$id %in% L$line[het]])), "\n")
write.csv(t, file.path(parent_args[2], "parent_search.csv"), row.names = FALSE)
