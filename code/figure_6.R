# Figure 6: crosses and mixtures classified without family information, read counts, and series
# Usage: Rscript figure_6.R <results folder> <output folder>
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggsignif) })
a <- commandArgs(TRUE); res <- a[1]; out <- a[2]; set.seed(1)
th <- theme_classic(base_size = 9) + theme(axis.text = element_text(size = 8, colour = "black"), legend.text = element_text(size = 8), legend.title = element_blank(),
  legend.key.size = unit(3.4, "mm"), plot.tag = element_text(size = 12, face = "bold"), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
stars <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))
co <- c("Mixture" = "#1F5A87", "Cross" = "#C46A1B", "Not resolved" = "#E8E8E8")
s <- read.csv(file.path(res, "family_free_summary.csv"), check.names = FALSE)
s <- s[s$group != "All CIMMYT lines", ]; s$group[grepl("^Non-family", s$group)] <- "Non-family alleles"
d <- aggregate(cbind(Mixture = mixture, Cross = cross, `Not resolved` = `not resolved`) ~ group, s, sum)
d <- reshape(d, direction = "long", varying = names(co), v.names = "n", timevar = "k", times = names(co), idvar = "group"); d$tot <- ave(d$n, d$group, FUN = sum)
g <- c("Non-family alleles", "Family alleles only", "Unclear", "Not tested", "WACCI lines", "IITA lines"); lb <- c("Non-family", "Family", "Unclear", "Not tested", "WACCI", "IITA")
d$g <- factor(d$group, g, paste0(lb, "\n", d$tot[match(g, d$group)])); d$k <- factor(d$k, rev(names(co)))
pa <- ggplot(d, aes(g, 100 * n / tot, fill = k)) + geom_col(width = .7, colour = "black", linewidth = .25) +
  geom_text(aes(label = ifelse(n / tot < .05, "", n), colour = I(ifelse(k == "Mixture", "white", "black"))), position = position_stack(vjust = .5), size = 8 / .pt) +
  scale_fill_manual(values = co, breaks = names(co)) + scale_y_continuous(expand = expansion(c(0, .02))) + labs(x = "CIMMYT lines by origin of alleles, other sets", y = "Heterozygous lines (%)") + th
b <- read.csv(file.path(res, "read_count_by_line.csv")); q <- read.csv(file.path(res, "read_count_test.csv")); pv <- setNames(q$p, q$group)
b$g <- ifelse(b$group == "mixture", "m", ifelse(b$group == "cross", "c", ifelse(b$family_free == "mixture", "nm", ifelse(b$family_free == "cross", "nc", NA)))); b <- b[!is.na(b$g), ]
n <- table(b$g); lx <- c(m = "Mixture", c = "Cross", nm = "Not resolved,\nmixture", nc = "Not resolved,\ncross"); b$x <- factor(b$g, names(lx), paste0(lx, "\n", n[names(lx)]))
pb <- ggplot(b, aes(x, bias, fill = g)) + geom_hline(yintercept = 0, linetype = 2, linewidth = .3) + geom_boxplot(width = .6, linewidth = .35, outlier.shape = NA) + geom_jitter(width = .13, size = .5, alpha = .6) +
  geom_signif(annotations = stars(c(pv["mixture against cross, Mann-Whitney"], pv["history not resolved, family-free class cross"])), xmin = c(1, 3), xmax = c(2, 4), y_position = c(3.15, 3.15), tip_length = .02, textsize = 8 / .pt, size = .35) +
  scale_fill_manual(values = c(m = "#7FB3D5", c = "#E8B07F", nm = "#D3E5F1", nc = "#F7E0CC")) + scale_y_continuous(limits = c(NA, 3.6)) + labs(x = NULL, y = "Dependence of detection\non read count") + th + theme(legend.position = "none")
r <- read.csv(file.path(res, "read_count_detection.csv")); r <- r[r$group != "not resolved", ]
r$k <- factor(r$group, c("mixture", "cross"), c("Mixture (18 lines)", "Cross (14 lines)")); r$class <- factor(r$class, c("below -1", "-1 to 0", "0 to 1", "above 1"), c("Below \u22121", "\u22121 to 0", "0 to 1", "Above 1"))
c2 <- setNames(co[1:2], levels(r$k))
pc <- ggplot(r, aes(class, 100 * mean, colour = k, shape = k, group = k)) + geom_line(linewidth = .5, position = position_dodge(.25)) + geom_pointrange(aes(ymin = 100 * low, ymax = 100 * high), size = .3, linewidth = .5, position = position_dodge(.25)) +
  scale_colour_manual(values = c2) + scale_shape_manual(values = setNames(c(16, 18), names(c2))) + scale_y_continuous(limits = c(0, 100)) +
  labs(x = expression("log"[2] * " read count ratio"), y = "Source alleles detected (%)") + th
m <- read.csv(file.path(res, "mixture_by_series.csv")); ci <- t(mapply(function(x, n) 100 * binom.test(x, n)$conf.int, m$mixtures, m$resolved)); m$low <- ci[, 1]; m$high <- ci[, 2]
m$x <- factor(m$series, c("CZ14", "CZ15", "CK15", "CK16", "CK17", "CK18", "CK19")); m <- m[order(m$x), ]; m$x <- factor(paste0(m$series, "\n", m$resolved), paste0(m$series, "\n", m$resolved)); m$p <- substr(m$series, 1, 2)
pd <- ggplot(m, aes(x, 100 * share_mixtures, shape = p)) + geom_pointrange(aes(ymin = low, ymax = high), size = .35, linewidth = .5) + scale_shape_manual(values = c(CK = 16, CZ = 1), labels = c("CK programme", "CZ programme")) +
  scale_y_continuous(limits = c(0, 100)) + labs(x = "Line series and number of lines", y = "Mixtures among\nresolved lines (%)") + th
pd <- pd + theme(axis.text.x = element_text(size = 7)); pc <- pc + guides(colour = guide_legend(ncol = 1)); pd <- pd + guides(shape = guide_legend(ncol = 1))
png(file.path(out, "Fig6.png"), width = 183, height = 160, units = "mm", res = 400)
print(((pa | pb) / (pc | pd)) + plot_layout(heights = c(1.1, 1)) + plot_annotation(tag_levels = "a")); dev.off()
