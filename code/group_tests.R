# Tests among sets, series, varieties, chromosomes and origin classes; AMOVA and FST
# Usage: Rscript group_tests.R <input folder> <results folder>
suppressPackageStartupMessages({ library(lme4); library(lmerTest); library(emmeans); library(pegas); library(hierfstat) })
if (!exists("test_args")) test_args <- commandArgs(TRUE)
inp <- test_args[1]; res <- test_args[2]; set.seed(1)
P <- list(); keep <- function(q, t, p) P[[length(P) + 1]] <<- data.frame(question = q, test = t, p = p)

# sets
h <- read.csv(file.path(res, "heterozygosity_all_lines.csv"))
q <- chisq.test(table(h$set, h$het > .05)); k <- kruskal.test(het ~ set, h); print(q); print(k)
keep("Share above 5% differs among CIMMYT, WACCI and IITA", "chi-square", q$p.value); keep("Heterozygosity distribution differs among the three sets", "Kruskal-Wallis", k$p.value)

# series, with batches of 25 lines as a random effect
C <- read.csv(file.path(inp, "cimmyt_genotypes.csv"), colClasses = c(genotype = "character"))
G <- do.call(rbind, lapply(strsplit(C$genotype, ""), as.integer)); G[G == 9] <- NA
C$series <- paste0(ifelse(C$programme == "CKDHL", "CK", "CZ"), substr(C$number, 1, 2))
o <- order(C$programme, C$series, C$number); C <- C[o, ]; G <- G[o, ]
C$batch <- paste(C$series, ave(seq_len(nrow(C)), C$series, FUN = function(i) ceiling(seq_along(i) / 25)))
C$y <- as.integer(C$heterozygosity > .05); K <- C[C$series != "CK15", ]
ctl <- glmerControl(optimizer = "bobyqa")
m1 <- glmer(y ~ series + (1 | batch), K, family = binomial, control = ctl)
m0 <- glmer(y ~ 1 + (1 | batch), K, family = binomial, control = ctl)
q <- anova(m0, m1); print(q); keep("Share above 5% differs among CIMMYT series", "likelihood-ratio test, logistic mixed model", q[2, "Pr(>Chisq)"]); print(pairs(emmeans(m1, "series"), adjust = "tukey"))
ob <- var(tapply(C$y, C$batch, mean))
pm <- replicate(5000, var(tapply(ave(C$y, C$series, FUN = sample), C$batch, mean)))
keep("Heterozygous CIMMYT lines cluster in batches of 25", "permutation", (1 + sum(pm >= ob)) / 5001)

# chromosomes
chr <- read.csv(file.path(inp, "snp_map.csv"))$chr; i <- which(C$heterozygosity > .05)
L <- do.call(rbind, lapply(1:10, function(k) data.frame(line = C$line[i], chr = k, het = rowMeans(G[i, chr == k] == 1, na.rm = TRUE))))
L$chr <- factor(L$chr); q <- anova(lmer(asin(sqrt(het)) ~ chr + (1 | line), L)); print(q); keep("Heterozygosity differs among chromosomes", "F test, linear mixed model", q[1, "Pr(>F)"])

# origin classes
s <- read.csv(file.path(res, "cimmyt_line_sources.csv")); s <- s[s$source != "too few sister lines", ]
s$origin <- factor(ifelse(grepl("^non-family", s$source), "outside", ifelse(s$source == "unclear", "unclear", "own")))
a <- aov(asin(sqrt(heterozygosity)) ~ origin, s); print(summary(a)); print(TukeyHSD(a)); k <- kruskal.test(heterozygosity ~ origin, s); print(k)
keep("Heterozygosity differs by origin", "one-way ANOVA", summary(a)[[1]][1, "Pr(>F)"]); cat("Kruskal-Wallis p", k$p.value, "\n")

# AMOVA and FST
sq_dist <- function(M) { ok <- !is.na(M); X <- replace(M, !ok, 0) / 2; ok <- ok * 1
  S <- (X^2) %*% t(ok); D <- (S + t(S) - 2 * X %*% t(X)) / (ok %*% t(ok)) * ncol(M); diag(D) <- 0; pmax(D, 0) }
gen <- function(f) { x <- read.csv(file.path(inp, f), colClasses = c(genotype = "character"))
  M <- do.call(rbind, lapply(strsplit(x$genotype, ""), as.integer)); M[M == 9] <- NA; list(x = x, M = M) }
run_amova <- function(M, group, name) { d <<- as.dist(sq_dist(M)); g <<- factor(group)
  cat("\n", name, "\n"); print(pegas::amova(d ~ g, nperm = 999, is.squared = TRUE)) }
A <- gen("four_set_sample.csv"); W <- gen("wacci_genotypes.csv")
run_amova(A$M, A$x$set, "four sets"); k <- A$x$set != "Landraces"; run_amova(A$M[k, ], A$x$set[k], "three line sets")
k <- A$x$set == "Landraces"; run_amova(A$M[k, ], A$x$group[k], "landrace accessions")
k <- W$x$heterozygosity <= .05; run_amova(W$M[k, ], W$x$recorded_variety[k], "WACCI varieties, recorded")
run_amova(W$M[k, ], W$x$marker_group[k], "WACCI varieties, marker groups")
q <- fisher.test(table(W$x$recorded_variety, W$x$heterozygosity > .05)); print(q); keep("Share above 5% differs among WACCI varieties", "Fisher exact", q$p.value)
write.csv(do.call(rbind, P), file.path(res, "group_tests.csv"), row.names = FALSE)
f <- factor(A$x$set); print(levels(f)); print(pairwise.WCfst(data.frame(pop = as.integer(f), matrix(c(11, 12, 22)[A$M + 1], nrow(A$M)))))
