source("01-bulk/common.R", encoding = "UTF-8")
s <- read_samples(input("samples.csv"))
design <- model.matrix(analysis_formula(s), s)
min_fraction <- 0.75
center_medians <- TRUE
assays <- c("protein", "metabolite")  # Keep only your assay if needed. / 可只保留一种。
for (assay in assays) {
  x <- read_assay(input(paste0(assay, ".csv")), s, counts = FALSE)
  if (any(x <= 0, na.rm = TRUE))
    stop("Expected positive linear intensity / 先确认零值含义和数据尺度")
  # Each group must be sufficiently observed. / 分组计算检出率，避免单组缺失被平均掉。
  detected <- sapply(levels(s$group), function(g) rowMeans(!is.na(x[, s$group == g, drop = FALSE])))
  keep <- rowSums(detected < min_fraction) == 0
  if (sum(keep) < 3) stop("Too few detected features / 通过检出率筛选的特征过少")
  # A complete design can lose rank after row-wise missingness. / 逐行检查设计是否仍可估计。
  estimable <- apply(x, 1, function(row) {
    sub <- design[!is.na(row), , drop = FALSE]
    nrow(sub) > ncol(sub) && qr(sub)$rank == ncol(sub)
  })
  keep <- keep & estimable
  write_table(data.frame(feature_id = rownames(x), detected, estimable, keep),
              paste0(assay, "_detection.csv"))
  if (sum(keep) < 3 || any(colSums(!is.na(x[keep, , drop = FALSE])) == 0))
    stop("Insufficient data / 设计不可估计或有空样本")
  y <- log2(x[keep, ])
  # Assumption: most features have no global shift. / 假定多数特征无系统性整体偏移。
  before <- apply(y, 2, median, na.rm = TRUE)
  if (center_medians) y <- sweep(y, 2, before - median(before), "-")
  export_matrix(y, paste0(assay, "_log2.csv"))
  pdf(out(paste0(assay, "_qc.pdf")), width = 9, height = 6)
  par(mfrow = c(2, 1))
  plot(before, xlab = "Sample", ylab = "Median log2 intensity", main = assay)
  plot(apply(y, 2, median, na.rm = TRUE), xlab = "Sample", ylab = "After preprocessing")
  invisible(dev.off())
  # Missing values remain NA. / 保留缺失值，由线性模型逐行处理。
  fit <- limma::eBayes(limma::lmFit(y, design), trend = TRUE)
  tt <- limma::topTable(fit, coef = "groupcase", number = Inf, adjust.method = "BH", confint = TRUE)
  write_table(data.frame(feature_id = rownames(tt), tt), paste0(assay, "_de.csv"))
  message(assay, ": ", nrow(tt), " rows tested")
}
