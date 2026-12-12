# Optional overview from four completed demos. / 先运行四章，再用本脚本画总览。
local({
  read <- function(file) read.csv(file.path("results", file))
  bulk <- read("01-bulk/rna_de.csv")
  cells <- read("02-single-cell/embedding.csv")
  space <- read("03-spatial/domains.csv")
  gwas <- read("04-post-gwas/region/variants.csv")
  cs <- read("04-post-gwas/region/sets.csv")
  navy <- "#102E47"
  slate <- "#586D7F"
  pale <- "#C1CEDE"
  teal <- "#008577"
  rust <- "#C55729"
  blue <- "#4463AB"
  ink <- c(teal, rust, blue)
  panel <- function(title, caption, ticks = axTicks(1)) {
    mtext(title, 3, adj = 0, line = 1.95, cex = 1.22, font = 2, col = navy)
    mtext(caption, 3, adj = 0, line = 0.45, cex = 0.93, col = slate)
    axis(1, at = ticks, col = pale, col.axis = slate, lwd.ticks = 0, line = 0)
    axis(2, col = pale, col.axis = slate, lwd.ticks = 0, las = 1)
  }
  png("results/gallery.png", width = 1800, height = 1230, res = 155)
  tryCatch({
    par(mfrow = c(2, 2), mar = c(4.1, 4.4, 4.3, 2.15), oma = c(.5, .6, .4, .7),
        cex = 1, family = "sans", cex.lab = 1, col.lab = slate, cex.axis = .85,
        mgp = c(2.45, .7, 0), bg = "#F8FAFC")
    # Null or filtered calls stay grey. / 未通过筛选的点以灰色显示。
    cols <- c(up = teal, down = rust, other = pale)
    plot(bulk$log2FoldChange, -log10(bulk$padj), axes = FALSE, pch = 16,
         col = cols[bulk$call], cex = .83, xlab = "log2 fold change", ylab = "-log10 adjusted P")
    abline(h = -log10(.05), lty = 3, col = slate)
    panel("01   Bulk RNA", sprintf("%d up and %d down across %d tested features",
                                  sum(bulk$call == "up"), sum(bulk$call == "down"), nrow(bulk)))
    # UMAP coordinates have no physical units. / UMAP 轴没有物理单位。
    plot(cells$UMAP1, cells$UMAP2, axes = FALSE, pch = 16, cex = .52,
         col = ink[match(cells$label, c("A","B","C"))], xlab = "UMAP 1", ylab = "UMAP 2")
    panel("02   Single cells", sprintf("%s retained cells from %d donors, colored by label",
                                     format(nrow(cells), big.mark = ","), length(unique(cells$donor))))
    # Fixed grid geometry with y increasing downward. / 等比例方格，纵轴向下。
    plot(space$x, space$y, ylim = rev(range(space$y)), asp = 1, axes = FALSE, pch = 15,
         cex = 1.01, col = ink[space$domain], xlab = "Grid column", ylab = "Grid row")
    panel("03   Spatial expression", sprintf("%d spots grouped into %d expression domains",
                                           nrow(space), length(unique(space$domain))), c(1, 5, 10, 15, 20))
    match_cs <- match(gwas$snp, cs$snp)
    line_col <- ifelse(is.na(match_cs), pale, ink[as.integer(factor(cs$set[match_cs]))])
    pos <- gwas$position / 1000
    plot(pos, gwas$pip, type = "h", ylim = c(0, max(gwas$pip) * 1.15), col = line_col,
         axes = FALSE, xlab = "Position (kb)", ylab = "Inclusion probability", lwd = 2.3)
    points(pos, gwas$pip, pch = 16, cex = .78, col = line_col)
    panel("04   Variant fine-mapping", sprintf("SuSiE identified %d credible sets in one region",
                                              length(unique(cs$set))))
  }, finally = dev.off())
  message("OK -> results/gallery.png")
})
