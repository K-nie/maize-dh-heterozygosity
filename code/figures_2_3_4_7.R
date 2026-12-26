# Figures 2, 3, 4 and 7 and Figure S1
# Usage: Rscript figures_2_3_4_7.R <figure data folder> <results folder> <output folder>
suppressPackageStartupMessages({
  library(ape); library(ggtree); library(ggplot2); library(circlize)
  library(ComplexHeatmap); library(grid); library(karyoploteR); library(png)
})
if (!exists("figure_args")) figure_args <- commandArgs(TRUE)
dat <- figure_args[1]; res <- figure_args[2]; out <- figure_args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

series_col <- c(CK15 = "#666666", CK16 = "#0072B2", CK17 = "#56B4E9", CK18 = "#009E73",
                CK19 = "#E69F00", CZ14 = "#CC79A7", CZ15 = "#D55E00")
copy_col <- c("0" = "#D9D9D9", "1" = "#F4A582", "2" = "#B2182B")
new_png <- function(name, h, w = 183) png(file.path(out, name), width = w, height = h, units = "mm", res = 400)
tag <- function(l, x, y) grid.text(l, x = x, y = y, gp = gpar(fontsize = 12, fontface = "bold"))

# ---- Fig 2: neighbour-joining tree --------------------------------------------
lines <- read.csv(file.path(dat, "cimmyt_line_status.csv"))
lines$series <- paste0(ifelse(lines$programme == "CKDHL", "CK", "CZ"), substr(lines$number, 1, 2))
tr <- read.tree(file.path(dat, "cimmyt_nj_tree.nwk"))
B <- lines[match(tr$tip.label, lines$line), ]
grp <- ifelse(B$status == "", NA, ifelse(grepl("^Non-family", B$status), "Non-family alleles",
       ifelse(B$status == "Own family", "Family alleles only", "Unclear or not tested")))
grp <- factor(grp, c("Non-family alleles", "Family alleles only", "Unclear or not tested"))
p <- ggtree(tr, layout = "circular", linewidth = .12, colour = "grey35")
p$data$grp <- grp[match(p$data$label, B$line)]
p2 <- gheatmap(p, data.frame(series = B$series, row.names = B$line), width = .06, offset = .012,
               colnames = FALSE, color = NA) +
  scale_fill_manual(values = series_col, name = "Line series", breaks = intersect(names(series_col), unique(B$series))) +
  geom_tippoint(aes(subset = !is.na(grp), colour = grp, shape = grp), size = .75, stroke = .35) +
  scale_colour_manual(values = c("#B2182B", "black", "grey55"), name = "Heterozygous lines", drop = FALSE) +
  scale_shape_manual(values = c(16, 17, 1), name = "Heterozygous lines", drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 2))) +
  theme(legend.text = element_text(size = 8), legend.title = element_text(size = 9),
        legend.key.size = unit(4, "mm"), plot.margin = margin(-8, 0, -8, -8, "mm")) +
  geom_treescale(x = .03, y = 1650, width = .05, fontsize = 0, linesize = .5) +
  annotate("text", x = .075, y = 1740, label = "0.05", size = 8 / .pt, hjust = .25)
new_png("Fig2.png", 140); print(p2); dev.off()

# ---- Fig 3: links between families --------------------------------------------
Tn <- read.csv(file.path(dat, "traced_lines.csv")); Fm <- read.csv(file.path(dat, "families.csv"))
Q <- as.matrix(read.csv(file.path(dat, "traced_lines_ancestry.csv"), row.names = 1))
Fm$prog <- substr(Fm$series, 1, 2); Fm <- Fm[order(Fm$prog, Fm$series, Fm$med), ]
ln <- aggregate(line ~ own_family + fm_donor, Tn, length)
used <- Fm[Fm$family %in% c(ln$own_family, ln$fm_donor), ]
sv <- setNames(used$series, used$family); same <- sv[ln$own_family] == sv[ln$fm_donor]
Tn <- Tn[order(match(Tn$own_family, Fm$family), match(Tn$fm_donor, Fm$family)), ]
Q <- Q[Tn$line, used$family]
sl <- factor(used$series, unique(used$series)); rs <- factor(sv[Tn$own_family], levels(sl))
hm <- Heatmap(Q, name = "Ancestry", col = colorRamp2(c(0, .25, .5, 1), c("white", "#9ECAE1", "#3182BD", "#08306B")),
  cluster_rows = FALSE, cluster_columns = FALSE, row_split = rs, column_split = sl,
  show_row_names = FALSE, show_column_names = FALSE, column_title_rot = 90, row_title_rot = 0,
  row_title_gp = gpar(fontsize = 8), column_title_gp = gpar(fontsize = 8),
  row_gap = unit(.8, "mm"), column_gap = unit(.8, "mm"), border = TRUE, rect_gp = gpar(col = "grey90", lwd = .3),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8),
                              grid_width = unit(3, "mm"), legend_height = unit(20, "mm")),
  cell_fun = function(j, i, x, y, w, h, fill) {
    if (colnames(Q)[j] == Tn$own_family[i]) grid.points(x, y, pch = 1, size = unit(1.5, "mm"), gp = gpar(lwd = .8))
    if (colnames(Q)[j] == Tn$fm_donor[i]) grid.points(x, y, pch = 16, size = unit(1.2, "mm"), gp = gpar(col = "#B2182B"))
  })
key_pt <- Legend(labels = c("Own family", "Source family"), type = "points", pch = c(1, 16),
  legend_gp = gpar(col = c("black", "#B2182B")), background = "white", labels_gp = gpar(fontsize = 8), size = unit(2, "mm"))
key_ln <- Legend(labels = c("Same series", "Different series"), legend_gp = gpar(fill = c("#1F5A87", "#C46A1B")),
  labels_gp = gpar(fontsize = 8), nrow = 1, grid_height = unit(2.8, "mm"), grid_width = unit(3.8, "mm"))
gap <- ifelse(c(used$series[-1] != used$series[-nrow(used)], TRUE), 5, .8)
new_png("Fig3.png", 98)
plot.new(); par(mar = c(0, 0, 0, 0), fig = c(0, .47, .06, 1), new = TRUE, cex = .6)
circos.clear(); circos.par(gap.after = setNames(gap, used$family), start.degree = 90)
chordDiagram(ln[, c("fm_donor", "own_family", "line")], order = used$family,
  grid.col = setNames(series_col[used$series], used$family), col = ifelse(same, "#1F5A87CC", "#C46A1BCC"),
  directional = 1, direction.type = "arrows", link.arr.type = "big.arrow", annotationTrack = "grid",
  annotationTrackHeight = mm_h(2.2), preAllocateTracks = list(track.height = mm_h(5)))
for (s in unique(used$series)) highlight.sector(used$family[used$series == s], track.index = 1, col = NA,
  border = NA, text = s, cex = 1.2, facing = "bending.inside", niceFacing = TRUE, text.vjust = "4mm")
circos.clear()
pushViewport(viewport(x = .485, y = .01, width = .515, height = .97, just = c(0, 0)))
draw(hm, newpage = FALSE, annotation_legend_list = list(key_pt), merge_legend = TRUE); popViewport()
draw(key_ln, x = unit(.235, "npc"), y = unit(.03, "npc"))
tag("a", .014, .96); tag("b", .49, .96); dev.off()

# ---- Fig 4 and Figure S1: source family copies along chromosomes ----------------------------
PT <- read.csv(file.path(dat, "local_ancestry_examples.csv")); ex <- unique(PT$line)
len <- c(307041717, 244442276, 235667834, 246994605, 223902240, 174033170, 182381542, 181122637, 159769782, 150982314)
gen <- toGRanges(data.frame(chr = paste0("chr", 1:10), start = 1, end = len))
blocks <- function(d) do.call(rbind, lapply(split(d, d$chr), function(x) {
  x <- x[order(x$bp), ]; r <- rle(x$source_copies); e <- cumsum(r$lengths); L <- len[x$chr[1]]
  b <- if (length(e) > 1) c(1, (x$bp[head(e, -1)] + x$bp[head(e, -1) + 1]) / 2, L) else c(1, L)
  data.frame(chr = paste0("chr", x$chr[1]), start = head(b, -1), end = tail(b, -1), n = r$values) }))
key_cp <- Legend(labels = c("No source copy", "One source copy", "Two source copies"), legend_gp = gpar(fill = copy_col),
  labels_gp = gpar(fontsize = 8), nrow = 1, grid_height = unit(3, "mm"), grid_width = unit(4, "mm"))
karyo <- function(L0) {
  f <- tempfile(fileext = ".png"); d <- PT[PT$line == L0, ]; s <- blocks(d)
  pp <- getDefaultPlotParams(1); pp$ideogramheight <- 75; pp$data1height <- 62; pp$data1inmargin <- 8
  pp$data1outmargin <- 22; pp$topmargin <- 10; pp$bottommargin <- 10; pp$leftmargin <- .1; pp$rightmargin <- .02
  png(f, width = 59, height = 78, units = "mm", res = 400, pointsize = 8)
  kp <- plotKaryotype(genome = gen, chromosomes = "all", plot.type = 1, plot.params = pp, ideogram.plotter = NULL, labels.plotter = NULL)
  kpAddChromosomeNames(kp, chr.names = as.character(1:10), cex = 1.05)
  kpRect(kp, chr = s$chr, x0 = s$start, x1 = s$end, y0 = 0, y1 = 1, col = copy_col[paste(s$n)], border = NA, data.panel = "ideogram")
  kpRect(kp, chr = paste0("chr", 1:10), x0 = 1, x1 = len, y0 = 0, y1 = 1, border = "grey30", lwd = .5, data.panel = "ideogram")
  h <- d[d$het == "True", ]; kpSegments(kp, chr = paste0("chr", h$chr), x0 = h$bp, x1 = h$bp, y0 = 0, y1 = 1, lwd = .45)
  dev.off(); readPNG(f)
}
im <- lapply(ex, karyo)
new_png("Fig4.png", 90); grid.newpage()
for (k in 1:3) {
  grid.raster(im[[k]], x = unit(3 + (k - 1) * 60, "mm"), y = unit(86, "mm"), width = unit(59, "mm"),
              height = unit(78, "mm"), just = c(0, 1), interpolate = FALSE)
  tag(letters[k], unit(3 + (k - 1) * 60, "mm"), unit(86, "mm"))
}
draw(key_cp, x = unit(.5, "npc"), y = unit(4, "mm")); dev.off()

cd <- data.frame(chr = paste0(1:10), start = 0, end = len)
circle <- function(L0) {
  d <- PT[PT$line == L0, ]; s <- blocks(d); s$chr <- sub("chr", "", s$chr); circos.clear()
  circos.par(gap.degree = c(rep(1.5, 9), 8), start.degree = 86, cell.padding = c(0, 0, 0, 0), track.margin = c(.01, .01))
  circos.genomicInitialize(cd, plotType = NULL)
  circos.track(ylim = c(0, 1), bg.border = NA, track.height = .09,
    panel.fun = function(x, y) circos.text(CELL_META$xcenter, .5, CELL_META$sector.index, cex = 1.1))
  circos.genomicTrack(s, ylim = c(0, 1), track.height = .2, bg.border = "grey40", bg.lwd = .4,
    panel.fun = function(region, value, ...) circos.genomicRect(region, value, ybottom = 0, ytop = 1, col = copy_col[paste(value$n)], border = NA))
  h <- data.frame(chr = paste(d$chr), start = d$bp, end = d$bp, v = 1)[d$het == "True", ]
  circos.genomicTrack(h, ylim = c(0, 1), track.height = .14, bg.border = "grey70", bg.lwd = .3,
    panel.fun = function(region, value, ...) circos.genomicLines(region, value, type = "h", lwd = .45, col = "black"))
  circos.clear()
}
new_png("Figure_S1.png", 72); par(mfrow = c(1, 3), mar = c(3, .3, .8, .3))
for (k in 1:3) { circle(ex[k]); mtext(letters[k], side = 3, adj = 0, font = 2, cex = 1, line = -.8) }
draw(key_cp, x = unit(.5, "npc"), y = unit(.05, "npc")); dev.off()

# ---- Fig 7: simulated selection gain ---------------------------------------------
s1 <- read.csv(file.path(res, "alphasimr_selection.csv"))
s1$keep <- 100 * (s1$keep.gain - s1$drop.gain); s1$mod <- 100 * (s1$model.gain - s1$drop.gain)
key <- list(trial = s1$trial, dd = s1$dd, h2 = s1$h2); den <- aggregate(s1$drop.gain, key, mean)$x
vg <- aggregate(s1$vigour, list(dd = s1$dd), mean)
f0 <- function(v, w) { a <- aggregate(s1[[v]], key, function(z) c(mean(z), sd(z) / sqrt(length(z))))
  data.frame(a[, 1:3], m = a$x[, 1] / den, se = a$x[, 2] / den, w = w) }
S1 <- rbind(f0("keep", "Retained"), f0("mod", "Retained, heterozygosity in the model"))
S1$pan <- ifelse(S1$trial == "testcross", "Testcross", ifelse(S1$trial == "mixed_dna", "Mixed DNA only",
  paste0("Lines per se,\nheterosis ", round(vg$x[match(S1$dd, vg$dd)], 1), " SD")))
S1$pan <- factor(S1$pan, c("Testcross", "Mixed DNA only", sort(setdiff(unique(S1$pan), c("Testcross", "Mixed DNA only")))))
pd <- ggplot(S1, aes(factor(h2), m, shape = w, colour = w)) + geom_hline(yintercept = 0, linewidth = .3) +
  geom_errorbar(aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se), width = 0, linewidth = .4, position = position_dodge(.55)) +
  geom_point(size = 1.8, position = position_dodge(.55)) + facet_wrap(~pan, nrow = 1) +
  scale_colour_manual(values = c("#C46A1B", "#1F5A87"), name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Heritability", y = "Gain relative to\nexclusion (%)") + theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 8, colour = "black"), legend.text = element_text(size = 8),
        strip.background = element_blank(), strip.text = element_text(size = 8), legend.position = "bottom",
        panel.border = element_rect(fill = NA, linewidth = .3))
# causes of heterozygosity in the observed proportions
s2 <- read.csv(file.path(res, "selection_observed_causes.csv")); k2 <- list(trial = s2$trial, h2 = s2$h2); d2 <- aggregate(s2$drop.gain, k2, mean)$x
lb2 <- c(keep = "All retained", model = "All retained, heterozygosity in the model", cause = "Crosses excluded, mixtures regenotyped", cause_model = "All retained, mixtures regenotyped, heterozygosity in the model")
S2 <- do.call(rbind, lapply(names(lb2), function(v) { a <- aggregate(100 * (s2[[paste0(v, ".gain")]] - s2$drop.gain), k2, function(z) c(mean(z, na.rm = TRUE), sd(z, na.rm = TRUE) / sqrt(sum(!is.na(z)))))
  data.frame(a[, 1:2], m = a$x[, 1] / d2, se = a$x[, 2] / d2, w = lb2[[v]]) }))
S2$w <- factor(S2$w, lb2); S2$pan <- factor(ifelse(S2$trial == "testcross", "Testcross", "Lines per se"), c("Testcross", "Lines per se"))
pe <- ggplot(S2, aes(factor(h2), m, shape = w, colour = w)) + geom_hline(yintercept = 0, linewidth = .3) +
  geom_errorbar(aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se), width = 0, linewidth = .4, position = position_dodge(.65)) + geom_point(size = 1.8, position = position_dodge(.65)) + facet_wrap(~pan, nrow = 1) +
  scale_colour_manual(values = c("#C46A1B", "#1F5A87", "#4D9221", "#762A83"), name = NULL) + scale_shape_manual(values = c(16, 17, 15, 18), name = NULL) + guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2)) +
  labs(x = "Heritability", y = "Gain relative to\nexclusion (%)") + pd$theme
write.csv(rbind(data.frame(run = "single cross or mixture type", trial = as.character(S1$pan), h2 = S1$h2, gain_pct = S1$m, se = S1$se, handling = S1$w), data.frame(run = "observed causes", trial = as.character(S2$pan), h2 = S2$h2, gain_pct = S2$m, se = S2$se, handling = as.character(S2$w))), file.path(res, "selection_gain_summary.csv"), row.names = FALSE)
library(patchwork); new_png("Fig7.png", 145); print(pd / pe + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 12, face = "bold"))); dev.off()
