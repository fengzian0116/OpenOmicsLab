# One independent donor per column after summing raw counts in class A.
# 先固定一类细胞，再按供者汇总原始计数，每列代表一个独立供者。
target <- "A"
donors <- unique(meta[, c("donor", "capture", "condition")])
if (anyDuplicated(donors$donor)) stop("Use a repeated-measures design / 需要重复测量设计")
donors <- donors[order(donors$donor), ]
sel <- info[info$label == target, ]
donors$n_cells <- as.integer(table(factor(sel$donor, levels = donors$donor)))
save_table(donors, "design.csv")
if (any(donors$n_cells < 15)) stop("Too few cells in a donor / 至少一位供者目标细胞太少")
pb <- vapply(donors$donor, function(id) {
  ids <- sel$cell[sel$donor == id]
  Matrix::rowSums(raw[, ids, drop = FALSE])
}, numeric(nrow(raw)))
dimnames(pb) <- list(rownames(raw), donors$donor)
save_table(data.frame(gene = rownames(pb), pb, check.names = FALSE), "pseudobulk.csv")

donors$condition <- factor(donors$condition, levels = c("control", "case"))
stopifnot(!anyNA(donors$condition), all(table(donors$condition) >= 2),
          identical(colnames(pb), donors$donor))
X <- model.matrix(~ capture + condition, data = donors)
if (qr(X)$rank < ncol(X) || nrow(X) <= ncol(X)) stop("Check design / 检查混杂或自由度")
# TMM scales library sizes, quasi-likelihood accounts for between-donor variation.
# TMM 校正文库组成，准似然检验利用供者间变异。
y <- edgeR::DGEList(pb)
keep <- edgeR::filterByExpr(y, design = X)
y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
y <- edgeR::estimateDisp(y, X, robust = TRUE)
fit <- edgeR::glmQLFit(y, X, robust = TRUE)
test <- edgeR::glmQLFTest(fit, coef = "conditioncase")
de <- edgeR::topTags(test, n = Inf, adjust.method = "BH")$table
save_table(data.frame(gene = rownames(de), de), "case-vs-control.csv")
stopifnot(nrow(de) > 0, all(is.finite(de$FDR)), all(de$FDR >= 0 & de$FDR <= 1))
# Plot all donor values for one pre-selected feature / 展示预先选定基因的每位供者。
plot_donors <- function(gene) {
  if (!gene %in% rownames(y)) stop("Filtered gene / 基因已被过滤")
  pdf(file.path(out, "donors.pdf"), width = 6, height = 4)
  on.exit(dev.off())
  z <- edgeR::cpm(y, log = TRUE, prior.count = 2)[gene, ]
  shift <- ave(seq_along(z), donors$condition, FUN = function(i) seq(-0.09, 0.09, length.out = length(i)))
  palette <- setNames(hcl.colors(length(unique(donors$capture)), "Dark 3"), unique(donors$capture))
  plot(as.integer(donors$condition) + shift,
       z, pch = 16, col = palette[donors$capture],
       main = gene, xlab = "", ylab = "TMM log2 CPM", xlim = c(0.65, 2.35), xaxt = "n")
  axis(1, 1:2, levels(donors$condition))
  legend("top", names(palette), col = palette, pch = 16, bty = "n")
}
plot_donors("Shift1")
