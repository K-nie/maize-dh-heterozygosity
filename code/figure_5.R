# Figure 5: how the heterozygous CIMMYT lines arose
# Usage: Rscript figure_5.R <results folder> <output folder>
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
if (!exists("history_args")) history_args <- commandArgs(TRUE)
res <- history_args[1]; out <- history_args[2]
th <- theme_classic(base_size = 9) + theme(axis.text = element_text(size = 8, colour = "black"), legend.text = element_text(size = 8), legend.title = element_blank(),
  legend.key.size = unit(3.4, "mm"), plot.tag = element_text(size = 12, face = "bold"), strip.background = element_blank(), strip.text = element_text(size = 9), legend.margin = margin(0, 0, 0, 0))
d <- read.csv(file.path(res, "line_history.csv"))
kl <- c("unequal mixture", "unselfed cross or equal mixture", "backcross to own family", "cross, one selfing", "cross, two selfings", "not resolved")
lb <- c("Unequal mixture", "Unselfed cross or\nequal mixture", "Backcross to\nown family", "Cross, one\nselfing", "Cross, two\nselfings", "Not resolved")
co <- setNames(c("#1F5A87", "#7FB3D5", "#E3C878", "#C46A1B", "#7A3E0C", "#E8E8E8"), lb); sh <- setNames(c(16, 17, 15, 18, 4, 1), lb)
d$k <- factor(lb[match(d$history, kl)], lb); d$prog <- substr(d$series, 1, 2)
o <- factor(ifelse(d$origin == "outside", "Non-family alleles", "Family alleles only"), c("Non-family alleles", "Family alleles only"))
t <- as.data.frame(table(o = o, prog = d$prog, k = d$k), responseName = "n"); t$tot <- ave(t$n, t$o, t$prog, FUN = sum); t$p <- 100 * t$n / t$tot
t$x <- paste0(t$prog, "\nn = ", t$tot); t <- t[t$n > 0, ]; t$k <- factor(t$k, rev(lb)); t$ink <- ifelse(t$k %in% lb[c(1, 5)], "white", "black")
t <- t[order(t$x, -as.integer(t$k)), ]; t$y <- ave(t$p, t$o, t$x, FUN = cumsum) - t$p / 2; small <- t[t$p < 3, ]; small$px <- 1
pa <- ggplot(t, aes(x, p, fill = k)) + geom_col(width = .7, colour = "black", linewidth = .25, show.legend = TRUE) + facet_wrap(~o, scales = "free_x") +
  geom_text(aes(label = ifelse(p < 3, "", n), group = k, colour = I(ink)), position = position_stack(vjust = .5), size = 8 / .pt, show.legend = FALSE) +
  geom_text(data = small, aes(x = px + .43, y = y, label = n), inherit.aes = FALSE, size = 8 / .pt) +
  scale_fill_manual(values = co, breaks = lb, limits = lb, drop = FALSE) + scale_y_continuous(expand = expansion(c(0, .02))) + labs(x = "Line programme", y = "Heterozygous lines (%)") + th +
  theme(legend.position = "right", legend.key.spacing.y = unit(1.2, "mm"))
q <- d[d$origin == "outside" & d$history != "not resolved", ]
pb <- ggplot(q, aes(100 * relative_to_full_genome, 100 * non_family_homozygous, colour = k, shape = k)) + geom_point(size = 1.5) +
  scale_colour_manual(values = co, limits = lb) + scale_shape_manual(values = sh, limits = lb) + labs(x = "Non-family alleles detected (% of a complete genome)", y = "Non-family alleles in\nhomozygous state (%)") + th + theme(legend.position = "none") +
  scale_x_continuous(breaks = seq(0, 150, 25))
s <- read.csv(file.path(res, "shared_sources.csv")); obs <- 100 * s$pairs_above_80pct[s$data == "observed"]; s <- s[s$data == "simulated", ]
s$m <- factor(s$shared_sources, c("independent", 1, 2, 3, 5, 8)); levels(s$m)[1] <- "None"
s$h <- factor(s$history, c("no selfing", "one selfing", "two selfings", "unequal mixture"), c("No selfing", "One selfing", "Two selfings", "Unequal mixture"))
pc <- ggplot(s, aes(m, pmax(100 * pairs_above_80pct, .01), colour = h, shape = h)) + geom_hline(yintercept = obs, linetype = 2, linewidth = .4) + geom_point(size = 1.8, position = position_dodge(.5)) +
  scale_y_log10(breaks = c(.01, .1, 1, 10, 100), labels = c("0.01", "0.1", "1", "10", "100")) + scale_colour_manual(values = c("#7FB3D5", "#C46A1B", "#7A3E0C", "#1F5A87")) + scale_shape_manual(values = c(17, 18, 4, 16)) +
  labs(x = "Shared sources in simulated lines", y = "Pairs sharing more than\n80% of alleles (%)") + th + theme(legend.position = "right")
png(file.path(out, "Fig5.png"), width = 183, height = 135, units = "mm", res = 400)
print(pa / (pb | pc) + plot_layout(heights = c(1, .9)) + plot_annotation(tag_levels = "a")); dev.off()
