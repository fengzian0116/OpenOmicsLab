# Keep raw intact, add a decision for every barcode / 保留原始矩阵和每个条形码的去留依据。
umi <- Matrix::colSums(raw)
pct <- function(pattern) {
  hit <- grepl(pattern, rownames(raw))
  if (!any(hit)) stop("Check feature IDs / 检查基因名: ", pattern)
  100 * Matrix::colSums(raw[hit, , drop = FALSE]) / pmax(1, umi)
}
qc <- transform(meta, umi = umi, detected = Matrix::colSums(raw > 0),
                mt = pct("^MT-"), tracer = pct("^Soup"))
# These limits come from the simulated UMI and gene distributions within each capture.
# 每个捕获通道单独估计下限，零 MAD 时应先检查数据。
limits <- do.call(rbind, lapply(split(qc, qc$capture), function(d) {
  lower <- function(z) {
    v <- log1p(z)
    if (mad(v) == 0) stop("Zero MAD / 离散度为零")
    max(1, floor(expm1(median(v) - 3 * mad(v))))
  }
  data.frame(capture = d$capture[1], umi = lower(d$umi), detected = lower(d$detected),
             mt = median(d$mt) + 4 * mad(d$mt), tracer = 5)
}))
save_table(limits, "thresholds.csv")
threshold <- limits[match(qc$capture, limits$capture), ]
qc$low_umi <- qc$umi < threshold$umi
qc$low_genes <- qc$detected < threshold$detected
qc$high_mt <- qc$mt > threshold$mt
# Only this simulator has a known contamination tracer. Do not transfer this rule.
# 这里的污染示踪基因是虚构的，真实数据不可照搬。
qc$high_tracer <- qc$tracer > threshold$tracer
qc$core_pass <- with(qc, !(low_umi | low_genes | high_mt | high_tracer))
draw_qc <- function() {
  pdf(file.path(out, "qc.pdf"), width = 11, height = 6)
  on.exit(dev.off())
  par(mfrow = c(2, 4), mar = c(4, 4, 3, 1))
  for (id in limits$capture) {
    for (metric in c("umi", "detected", "mt", "tracer")) {
      z <- qc[qc$capture == id, metric]
      hist(z, breaks = 35, col = "#347B80", border = "white", main = id,
           xlab = if (metric %in% c("mt", "tracer")) paste(metric, "%") else metric)
      abline(v = limits[limits$capture == id, metric], col = "#BF412F", lwd = 2)
    }
  }
}
draw_qc()
# dbr = 48/1200 was planted here. A pooled capture is the unit for collisions.
# 双细胞按捕获通道检测。这里已知模拟混合率，真实数据按平台另估。
ok <- qc$core_pass
sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = raw[, ok]))
dbl <- scDblFinder::scDblFinder(
  sce, samples = qc$capture[ok], dbr = 0.04, dims = 12, nfeatures = 500,
  score = "weighted", verbose = FALSE, BPPARAM = BiocParallel::SerialParam(RNGseed = 202)
)
stopifnot(identical(colnames(dbl), qc$cell[ok]))
qc$doublet_score <- NA_real_
qc$doublet_class <- "not_tested"
qc$doublet_score[ok] <- dbl$scDblFinder.score
qc$doublet_class[ok] <- as.character(dbl$scDblFinder.class)
qc$passes_QC <- ok & qc$doublet_class == "singlet"
save_table(qc, "qc.csv")
save_table(aggregate(cbind(input = rep(1, nrow(qc)), low_umi, low_genes, high_mt,
                           high_tracer, doublet = doublet_class == "doublet", passes_QC) ~
                       capture + donor + condition, qc, sum), "qc-by-donor.csv")
stopifnot(sum(qc$passes_QC) > 0, !anyNA(qc$passes_QC))
