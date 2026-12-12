out <- "results/04-post-gwas/sem"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# S 表示遗传协方差。V 描述 S 下三角各元素的抽样协方差。
# S is genetic covariance. V is sampling covariance of its lower triangle.
# 仅模拟第二阶段输入，绝不可用这两个矩阵替代真实 LDSC 结果。
# Simulate stage two inputs only. Never substitute these for real LDSC output.
lambda <- c(.44, .38, .31, .27)
S <- tcrossprod(lambda) + diag(c(.12, .13, .10, .15))
colnames(S) <- rownames(S) <- paste0("Trait", 1:4)
m <- sum(lower.tri(S, diag = TRUE))
V <- .00009 * diag(m) + .00001
model <- "F1 =~ Trait1 + Trait2 + Trait3 + Trait4"

# 比较两种残差相关强度 / Compare two strengths of residual covariance.
fit_factor <- function(S, V, model) {
  p <- nrow(S)
  stopifnot(identical(rownames(S), colnames(S)), !is.null(colnames(S)),
            isSymmetric(S), isSymmetric(V), nrow(V) == p * (p + 1) / 2,
            min(eigen(S, symmetric = TRUE)$values) > 0,
            min(eigen(V, symmetric = TRUE)$values) > 0)
  GenomicSEM::usermodel(covstruc = list(V = V, S = S), model = model,
                        estimation = "DWLS", std.lv = TRUE, fix_resid = FALSE)
}
write.csv(V, file.path(out, "V.csv"), row.names = FALSE)
delta <- c(small = .014, large = .065)
for (scenario in names(delta)) {
  perturbed <- S
  perturbed[1, 4] <- perturbed[4, 1] <- S[1, 4] + delta[scenario]
  fit <- fit_factor(perturbed, V, model)
  stopifnot(nrow(fit$results) > 0, all(is.finite(fit$results$Unstand_Est)))
  write.csv(perturbed, file.path(out, paste0(scenario, "-S.csv")))
  write.csv(fit$results, file.path(out, paste0(scenario, "-paths.csv")), row.names = FALSE)
  write.csv(fit$modelfit, file.path(out, paste0(scenario, "-fit.csv")), row.names = FALSE)
  print(fit$modelfit)
}
