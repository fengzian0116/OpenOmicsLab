source("04-post-gwas/region-functions.R", local = TRUE, encoding = "UTF-8")
out <- "results/04-post-gwas/region"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(865)
n <- 1800
X <- fake_dosage(n)
R <- cor(X)
# 性状 A 有两个信号，B/C/D 各有一个 / Two signals in A, one each in B/C/D.
A <- make_trait(X, c(16, 57), c(.27, -.30))
B <- make_trait(fake_dosage(n), 16, .23)
C <- make_trait(fake_dosage(n), 16, -.25)
D <- make_trait(fake_dosage(n), 57, .25)

# 用本样本 LD，显式允许估计残差方差 / Estimate residual variance with in-sample LD.
fine <- fit_region(A, R, L = 4, in_sample = TRUE)
write.csv(fine$variants, file.path(out, "variants.csv"), row.names = FALSE)
write.csv(fine$cs, file.path(out, "sets.csv"), row.names = FALSE)
write.csv(R, file.path(out, "signed-LD.csv"))
print(fine$cs)

# 故意翻转一个强信号的方向，观察一致性诊断。
# Flip one strong z score to demonstrate a consistency diagnostic.
z <- A$beta / A$se
bad <- z
bad[which.max(abs(z))] <- -bad[which.max(abs(z))]
diagnostic <- data.frame(pair = c("aligned", "one_flip"),
                         s = c(susieR::estimate_s_rss(z, R, n),
                               susieR::estimate_s_rss(bad, R, n)))
write.csv(diagnostic, file.path(out, "diagnostic.csv"), row.names = FALSE)
print(diagnostic)

# 多信号 A 不传给单信号模型 / Only one signal per trait for coloc.abf.
comparisons <- lapply(c(1e-5, 1e-6, 1e-7), function(prior) {
  rbind(data.frame(pair = "B-C", compare_region(B, C, prior)),
        data.frame(pair = "B-D", compare_region(B, D, prior)))
})
post <- do.call(rbind, comparisons)
write.csv(post, file.path(out, "coloc.csv"), row.names = FALSE)
print(post)
pdf(file.path(out, "region.pdf"), width = 7, height = 7)
par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
v <- fine$variants
plot(v$position / 1000, v$z, pch = 16, xlab = "Position (kb)", ylab = "Marginal z",
     main = "Trait A, 72 simulated SNPs", col = "#19647E")
abline(h = 0, lty = 2)
plot(v$position / 1000, v$pip, type = "h", lwd = 2, ylim = c(0, 1),
     xlab = "Position (kb)", ylab = "PIP", main = "SuSiE posterior inclusion", col = "#9F4233")
abline(v = c(16, 57), lty = 2, col = "#73828B")
invisible(dev.off())
