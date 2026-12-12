# Recompute totals after subsetting columns. Keep counts untouched.
# 保留原始计数，归一化矩阵另存为 logcounts。
s <- spe[, spe$pass]
xy <- SpatialExperiment::spatialCoords(s)
raw <- SummarizedExperiment::assay(s, "counts")
logx <- log1p(1e4 * sweep(raw, 2, colSums(raw), "/"))
SummarizedExperiment::assay(s, "logcounts") <- logx

# Cluster on expression only, with no location or answer key in the inputs.
# 仅根据表达分群，不输入坐标或参考答案。
var_gene <- apply(logx, 1, var)
top <- head(order(var_gene, decreasing = TRUE), 80)
pc <- prcomp(t(logx[top, ]), center = TRUE, scale. = FALSE, rank. = 10)
set.seed(302)
domains <- kmeans(pc$x[, 1:5], centers = 3, nstart = 30, iter.max = 100)
s$domain <- factor(domains$cluster)
save_table(data.frame(barcode = colnames(s), xy, domain = s$domain,
                      pc1 = pc$x[, 1], pc2 = pc$x[, 2]), "domains.csv")
save_table(do.call(rbind, lapply(levels(s$domain), function(g) {
  delta <- rowMeans(logx[, s$domain == g, drop = FALSE]) -
    rowMeans(logx[, s$domain != g, drop = FALSE])
  ix <- head(order(delta, decreasing = TRUE), 10)
  data.frame(domain = g, gene = names(delta)[ix], mean_log_diff = delta[ix])
})), "domain-markers.csv")

# x points right, y points down. Fix the aspect ratio / 图像原点在左上角，固定纵横比。
draw_map <- function(coords, values, title, categorical = FALSE) {
  if (categorical) {
    f <- factor(values)
    pal <- hcl.colors(nlevels(f), "Dark 3")
    col <- pal[f]
    labels <- levels(f)
  } else {
    limits <- range(values)
    pal <- hcl.colors(5, "Viridis")
    cuts <- seq(limits[1], limits[2] + 1e-10, length.out = 6)
    col <- pal[cut(values, cuts, include.lowest = TRUE)]
    labels <- sprintf("%.2f to %.2f", cuts[-6], cuts[-1])
  }
  plot(coords[, 1], coords[, 2], xlim = range(loc$x), ylim = rev(range(loc$y)),
       asp = 1, pch = 15, cex = 1.22, col = col, xlab = "x (grid)", ylab = "y (grid)", main = title)
  usr <- par("usr")
  legend(usr[2] + 0.35, usr[4], legend = labels, col = pal, pch = 15,
         xpd = NA, bty = "n", cex = 0.75, xjust = 0, yjust = 1)
}
plot_domains <- function() {
  pdf(file.path(out, "maps.pdf"), width = 13, height = 10)
  on.exit(dev.off())
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 8))
  draw_map(loc, log10(1 + loc$total), "log10(1 + UMI)")
  draw_map(loc, ifelse(!loc$in_tissue, "outside", ifelse(loc$pass, "pass", "low")), "QC", TRUE)
  draw_map(xy, logx["Band1", ], "Band1, normalized log expression")
  draw_map(xy, s$domain, "Expression clusters", TRUE)
}
plot_domains()
