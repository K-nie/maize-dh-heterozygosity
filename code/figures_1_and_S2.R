# Figure 1 and Figure S2
# Usage: Rscript figure_1_and_S2.R <results folder> <CIMMYT genotype table> <output folder>
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggsignif) })
if (!exists("figure_args")) figure_args <- commandArgs(TRUE)
res <- figure_args[1]; geno <- figure_args[2]; out <- figure_args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
th <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 8, colour = "black"), legend.text = element_text(size = 8),
        legend.key.size = unit(3.4, "mm"), plot.tag = element_text(size = 12, face = "bold"),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        strip.background = element_blank(), strip.text = element_text(size = 9))
new_png <- function(name, h) png(file.path(out, name), width = 183, height = h, units = "mm", res = 400)

# ---- Fig 1 -------------------------------------------------------------------------
h <- read.csv(file.path(res, "heterozygosity_all_lines.csv"))
h$c <- cut(100 * h$het, c(-1, 1, 5, 10, 20, 30, 100), labels = c("0-1", "1-5", "5-10", "10-20", "20-30", ">30"))
nm <- c(CIMMYT = "CIMMYT DH lines (n = 2,555)", WACCI = "WACCI DH lines (n = 150)", IITA = "IITA inbred lines (n = 1,457)")
t1 <- as.data.frame(prop.table(table(h$set, h$c), 1)); t1$Var1 <- factor(nm[as.character(t1$Var1)], nm)
pa <- ggplot(t1, aes(Var2, 100 * Freq, fill = Var1)) + geom_col(position = position_dodge(.8), width = .72) +
  scale_fill_manual(values = setNames(c("#1F5A87", "#C46A1B", "#8C8C8C"), nm), name = NULL) +
  scale_y_continuous(expand = expansion(c(0, .04))) + geom_vline(xintercept = 2.5, linetype = 2, linewidth = .35) +
  labs(x = "Heterozygous SNPs per line (%)", y = "Lines (%)") + th + guides(fill = guide_legend(ncol = 1))
stack <- function(d, cols, white, yl) {
  d$lab <- paste0(d$set, "\nn = ", ave(d$n, d$set, FUN = sum)); d$p <- 100 * d$n / ave(d$n, d$set, FUN = sum)
  d$k <- factor(d$k, rev(names(cols))); d <- d[d$n > 0, ]
  ggplot(d, aes(lab, p, fill = k)) + geom_col(width = .65, colour = "black", linewidth = .25, show.legend = TRUE) +
    geom_text(aes(label = n, group = k), colour = ifelse(d$k %in% white, "white", "black"),
              position = position_stack(vjust = .5), size = 8 / .pt, show.legend = FALSE) +
    scale_fill_manual(values = cols, name = NULL, breaks = names(cols), drop = FALSE, limits = names(cols)) +
    scale_y_continuous(expand = expansion(c(0, .02))) + labs(x = NULL, y = yl) + th + guides(fill = guide_legend(ncol = 1))
}
c1 <- read.csv(file.path(res, "cimmyt_line_sources.csv")); w1 <- read.csv(file.path(res, "wacci_line_sources.csv"))
lv <- c("Non-family alleles, source identified", "Non-family alleles, source not identified", "Unclear", "Family or variety alleles only")
m1 <- c("own family only" = lv[4], "unclear" = lv[3], "non-family alleles, source not identified" = lv[2], "non-family alleles, source family identified" = lv[1])
m2 <- c("own variety" = lv[4], "unclear" = lv[3], "outside its variety" = lv[2])
b1 <- rbind(data.frame(set = "CIMMYT", k = m1[c1$source]), data.frame(set = "WACCI", k = m2[w1$source]))
b2 <- as.data.frame(table(b1[!is.na(b1$k), ]), responseName = "n")
pb <- stack(b2, setNames(c("#1F5A87", "#7FB3D5", "#E8E8E8", "#BDBDBD"), lv), lv[1], "Heterozygous lines (%)")
g <- read.csv(file.path(res, "gene_pool_cimmyt.csv")); g <- rbind(data.frame(set = "CIMMYT", shown = g$set), data.frame(set = "WACCI", shown = w1$set[w1$set != ""]))
g2 <- as.data.frame(table(set = g$set, k = factor(g$shown, c("CIMMYT", "WACCI", "IITA", "Landraces", "Unclear"))), responseName = "n")
pc <- stack(g2, c(CIMMYT = "#1F5A87", WACCI = "#C46A1B", IITA = "#8C8C8C", Landraces = "#4D9221", Unclear = "#E8E8E8"),
            c("CIMMYT", "Landraces"), "Lines with non-family\nalleles (%)") + guides(fill = guide_legend(ncol = 3))
c1$o <- factor(ifelse(grepl("^non-family", c1$source), "Non-family\nalleles", ifelse(c1$source == "unclear", "Unclear", ifelse(c1$source == "own family only", "Family\nalleles only", NA))), c("Non-family\nalleles", "Unclear", "Family\nalleles only"))
d1 <- c1[!is.na(c1$o), ]; tk <- TukeyHSD(aov(asin(sqrt(heterozygosity)) ~ o, d1))$o[, "p adj"]; print(tk); st <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))
levels(d1$o) <- paste0(levels(d1$o), "\nn = ", table(d1$o)); set.seed(1)
pd <- ggplot(d1, aes(o, 100 * heterozygosity, fill = o)) + geom_boxplot(width = .6, linewidth = .35, outlier.shape = NA) + geom_jitter(width = .14, size = .5, alpha = .6) +
  geom_signif(annotations = st(tk[c(1, 3, 2)]), xmin = c(1, 2.03, 1), xmax = c(1.97, 3, 3), y_position = c(46, 46, 52), tip_length = .015, textsize = 8 / .pt, size = .35) +
  scale_fill_manual(values = c("#7FB3D5", "#E8E8E8", "#BDBDBD")) + scale_y_continuous(limits = c(0, 56), breaks = seq(0, 50, 10)) + labs(x = NULL, y = "Heterozygous SNPs\nper line (%)") + th + theme(legend.position = "none")
new_png("Fig1.png", 160); print(((pa | pb) / (pc | pd)) + plot_layout(heights = c(1, 1.15)) + plot_annotation(tag_levels = "a")); dev.off()

# ---- Figure S2 ------------------------------------------------------------------------
C2 <- read.csv(geno, colClasses = c(genotype = "character")); C2$genotype <- NULL
C2$series <- paste0(ifelse(C2$programme == "CKDHL", "CK", "CZ"), substr(C2$number, 1, 2))
C2 <- C2[order(C2$programme, C2$series, C2$number), ]
C2$block <- paste(C2$series, ave(seq_len(nrow(C2)), C2$series, FUN = function(i) ceiling(seq_along(i) / 25)))
C2$y <- as.integer(C2$heterozygosity > .05); C2$ix <- seq_len(nrow(C2))
bb <- aggregate(cbind(y, ix) ~ block + series, C2, mean); bb$n <- aggregate(y ~ block + series, C2, length)$y; bb <- bb[bb$n >= 10, ]
ed <- aggregate(ix ~ series, C2, range); vl <- ed$ix[-1, 1] - .5; md <- rowMeans(ed$ix); sw <- ed$ix[, 2] - ed$ix[, 1] > 60
sa <- ggplot(bb, aes(ix, 100 * y)) + geom_vline(xintercept = vl, linewidth = .25, colour = "grey75") +
  geom_point(size = 1.1, colour = "#1F5A87") +
  scale_x_continuous(breaks = md[sw], labels = sub("CK18", "\nCK18", ed$series[sw]), expand = c(.01, 0)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(c(.02, .05))) +
  labs(x = "CIMMYT lines in number order, by series", y = "Lines more than 5%\nheterozygous (%)") + th
fs <- read.csv(file.path(res, "non_family_share_by_heterozygosity.csv"))
fs$c <- factor(fs$class, c("0-1", "1-3", "3-5", "5-10", "10-20", ">20"))
q <- do.call(rbind, lapply(split(fs$share_non_family > .011, fs$c), function(v) { b <- binom.test(sum(v), length(v))$conf.int
  data.frame(p = mean(v), lo = b[1], hi = b[2], n = length(v)) })); q$c <- factor(rownames(q), levels(fs$c))
sb <- ggplot(q, aes(c, 100 * p)) + geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi), width = 0, linewidth = .4) +
  geom_point(size = 1.8, colour = "#1F5A87") + geom_text(aes(label = n, y = 105), size = 8 / .pt) +
  geom_vline(xintercept = 3.5, linetype = 2, linewidth = .35) +
  scale_y_continuous(limits = c(0, 109), breaks = seq(0, 100, 25), expand = c(.01, 0)) +
  labs(x = "Heterozygous SNPs per line (%)", y = "Lines with excess\nnon-family alleles (%)") + th
s <- read.csv(file.path(res, "alphasimr_rates.csv"))
s$k <- 100 * (s$keep.gain - s$drop.gain); s$m <- 100 * (s$model.gain - s$drop.gain)
ky <- list(trial = s$trial, rate = s$rate, nSel = s$nSel); dn <- aggregate(s$drop.gain, ky, mean)$x
f <- function(v, w) { a <- aggregate(s[[v]], ky, function(z) c(mean(z), sd(z) / sqrt(length(z))))
  data.frame(a[, 1:3], m = a$x[, 1] / dn, se = a$x[, 2] / dn, w = w) }
R <- rbind(f("k", "Retained"), f("m", "Retained, heterozygosity in the model"))
R$x <- factor(ifelse(R$nSel == 20, paste0(100 * R$rate, "%\n20"), paste0("16%\n", R$nSel)), c("5%\n20", "10%\n20", "30%\n20", "16%\n10", "16%\n40"))
R$trial <- factor(c(per_se = "Lines per se", testcross = "Testcross", mixed_dna = "Mixed DNA only")[R$trial], c("Testcross", "Mixed DNA only", "Lines per se"))
sc <- ggplot(R, aes(x, m, colour = w, shape = w)) + geom_hline(yintercept = 0, linewidth = .3) +
  geom_errorbar(aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se), width = 0, linewidth = .4, position = position_dodge(.55)) +
  geom_point(size = 1.6, position = position_dodge(.55)) + facet_wrap(~trial) +
  scale_colour_manual(values = c("#C46A1B", "#1F5A87"), name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Heterozygous lines (%) and number of lines selected", y = "Gain relative to\nexclusion (%)") + th +
  theme(panel.border = element_rect(fill = NA, linewidth = .3))
new_png("Figure_S2.png", 140); print((((sa | sb) + plot_layout(widths = c(1.5, 1))) / sc) + plot_annotation(tag_levels = "a")); dev.off()
