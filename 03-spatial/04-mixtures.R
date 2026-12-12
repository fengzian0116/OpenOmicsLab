# Known simulation reference. Match genes before fitting on a linear scale.
# 这里使用模拟器的已知参考谱。对齐基因后在线性尺度拟合。
ref <- as.matrix(read.csv(file.path(out, "reference.csv"), row.names = 1))
stopifnot(setequal(rownames(ref), rownames(raw)), all(ref >= 0),
          all(abs(colSums(ref) - 1) < 1e-8), qr(ref)$rank == ncol(ref))
ref <- ref[rownames(raw), ]
# Nonnegative regression followed by normalization / 非负最小二乘后归一化。
fit_spot <- function(y) {
  y <- y / sum(y)
  loss <- function(b) sum((y - ref %*% b)^2)
  fit <- optim(rep(1 / ncol(ref), ncol(ref)), loss, method = "L-BFGS-B", lower = 0)
  if (fit$convergence != 0 || sum(fit$par) <= 0) stop("Fit failed / 拟合失败")
  fit$par / sum(fit$par)
}
proportions <- t(apply(raw, 2, fit_spot))
colnames(proportions) <- colnames(ref)
stopifnot(all(abs(rowSums(proportions) - 1) < 1e-8),
          identical(rownames(proportions), colnames(s)))
s$rna_A <- proportions[, "A"]
s$rna_B <- proportions[, "B"]
s$rna_C <- proportions[, "C"]
save_table(data.frame(barcode = colnames(s), proportions), "rna-fractions.csv")
saveRDS(s, file.path(out, "filtered.rds"))
# Only now look up truth / 模拟真值仅用于最后的误差评估。
truth <- read.csv(file.path(out, "answer-key.csv"), row.names = 1)
err <- abs(proportions - as.matrix(truth[colnames(s), colnames(ref)]))
save_table(data.frame(profile = colnames(ref), MAE = colMeans(err)), "accuracy.csv")
plot_fractions <- function() {
  pdf(file.path(out, "mixtures.pdf"), width = 13, height = 10)
  on.exit(dev.off())
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 8))
  for (g in colnames(ref)) draw_map(xy, proportions[, g], paste("RNA fraction", g))
  draw_map(xy, rowMeans(err), "Mean absolute error")
}
plot_fractions()
