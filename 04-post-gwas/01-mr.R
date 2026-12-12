source("04-post-gwas/mr-functions.R", local = TRUE, encoding = "UTF-8")
out <- "results/04-post-gwas/mr"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(245)
theta <- 0.30                # 模拟真值 / Simulated slope
direct <- 0.095              # 第一条工具的直接效应 / Direct effect at instrument 1
x <- fake_panel(20, "IV")
y <- x
y$se <- .015
y$beta <- theta * x$beta + rnorm(nrow(x), sd = y$se)
y$beta[1] <- y$beta[1] + direct
x$beta <- x$beta + rnorm(nrow(x), sd = x$se)
# 刻意设置六种排除理由、两个翻转和乱序 / Six exclusions, two swaps, shuffled rows.
x$oa[15] <- y$oa[15] <- "T"
y$oa[16] <- "C"
y$pos[17] <- y$pos[17] + 1L
y$eaf[18] <- .75
x$beta[19] <- .009
flip <- c(3, 7)
y$ea[flip] <- "G"
y$oa[flip] <- "A"
y$eaf[flip] <- 1 - y$eaf[flip]
y$beta[flip] <- -y$beta[flip]
y <- y[sample(19), ]
write.csv(x, file.path(out, "exposure.csv"), row.names = FALSE)
write.csv(y, file.path(out, "outcome.csv"), row.names = FALSE)

# 换数据从这里开始 / Start here to replace the two inputs.
x <- read.csv(file.path(out, "exposure.csv"))
y <- read.csv(file.path(out, "outcome.csv"))
a <- align_iv(x, y)
write.csv(a$audit, file.path(out, "audit.csv"), row.names = FALSE)
d <- a$keep
if (nrow(d) < 4) stop("Too few for this sensitivity lesson / 本课敏感性分析工具不足")
iv <- estimate_mr(d)
obj <- mr_object(d)
eg <- MendelianRandomization::mr_egger(obj)
md <- MendelianRandomization::mr_median(obj, iterations = 1000, seed = 731)
s <- data.frame(method = c("IVW", "Weighted median", "Egger slope", "Egger intercept"),
                estimate = c(iv$estimate, md@Estimate, eg@Estimate, eg@Intercept),
                se = c(iv$se, md@StdError, eg@StdError.Est, eg@StdError.Int),
                p = c(iv$p, md@Pvalue, eg@Pvalue.Est, eg@Pvalue.Int))
s$lower <- s$estimate - qnorm(.975) * s$se
s$upper <- s$estimate + qnorm(.975) * s$se
write.csv(s, file.path(out, "sensitivity.csv"), row.names = FALSE)
write.csv(iv, file.path(out, "ivw.csv"), row.names = FALSE)

# 逐一剔除，在原始工具集合上重复拟合 / Drop one instrument at a time.
loo <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
  data.frame(omitted = d$id[i], estimate_mr(d[-i, ]))
}))
write.csv(loo, file.path(out, "leave-one-out.csv"), row.names = FALSE)
pdf(file.path(out, "leave-one-out.pdf"), width = 7, height = 5)
i <- seq_len(nrow(loo))
lo <- loo$estimate - 1.96 * loo$se
hi <- loo$estimate + 1.96 * loo$se
plot(loo$estimate, i, xlim = range(lo, hi, iv$estimate), xlab = "IVW slope (SD / SD)",
     ylab = "Omitted variant", yaxt = "n", pch = 16, main = "Leave-one-out estimates and 95% CIs")
segments(lo, i, hi, i)
axis(2, at = i, labels = loo$omitted, las = 1, cex.axis = .8)
abline(v = iv$estimate, lty = 2, col = "#19647E")
invisible(dev.off())
print(iv)
