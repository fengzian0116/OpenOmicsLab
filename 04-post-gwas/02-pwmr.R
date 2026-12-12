source("04-post-gwas/mr-functions.R", local = TRUE, encoding = "UTF-8")
out <- "results/04-post-gwas/pwmr"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(331)

# 每个预先设定的检验占一行，包括未能估计的条目。
# Keep the full planned family, including unsuccessful estimates.
scan_mr <- function(exposures, outcomes) {
  plan <- expand.grid(x = names(exposures), y = names(outcomes), stringsAsFactors = FALSE)
  stopifnot(nrow(plan) > 0, !anyDuplicated(names(exposures)), !anyDuplicated(names(outcomes)))
  tests <- lapply(seq_len(nrow(plan)), function(i) {
    a <- align_iv(exposures[[plan$x[i]]], outcomes[[plan$y[i]]])
    data.frame(plan[i, ], discarded = nrow(a$audit) - nrow(a$keep), estimate_mr(a$keep))
  })
  ans <- do.call(rbind, tests)
  ans$p_BH <- p.adjust(ans$p, method = "BH", n = nrow(plan))
  ans$p_Bonf <- p.adjust(ans$p, method = "bonferroni", n = nrow(plan))
  ans
}

# 多个蛋白，单个结局 / Multiple proteins, one outcome.
# 模拟不同独立位点，末个蛋白的工具很弱 / Disjoint loci, weak final panel.
size <- c(4, 4, 3, 2, 1, 4, 1, 2)
protein <- rep(paste0("P", seq_along(size)), times = size)
px <- fake_panel(sum(size), "PQ")
py <- px
px$beta[protein == "P8"] <- .01
py$se <- .019
effects <- c(.45, 0, 0, 0, -.62, 0, 0, 0)
py$beta <- px$beta * rep(effects, times = size) + rnorm(nrow(py), sd = py$se)
proteins <- split(px, protein)
wide_protein <- scan_mr(proteins, list(Trait = py))
write.csv(wide_protein, file.path(out, "proteome.csv"), row.names = FALSE)

# 单个暴露，多个表型 / One exposure, multiple outcomes.
# 这里各表型误差独立，真实表型常相关 / Real phenotypes can be correlated.
exposure <- fake_panel(9, "PH")
theta <- c(0, .25, 0, 0, 0, -.21, 0, 0)
phenotypes <- lapply(theta, function(b) {
  trait <- exposure
  trait$se <- .025
  trait$beta <- exposure$beta * b + rnorm(nrow(trait), sd = trait$se)
  trait
})
names(phenotypes) <- paste0("Trait", seq_along(theta))
wide_outcome <- scan_mr(list(X = exposure), phenotypes)
write.csv(wide_outcome, file.path(out, "phenome.csv"), row.names = FALSE)
print(wide_protein[c("x", "k", "method", "estimate", "p_BH", "p_Bonf")])
print(wide_outcome[c("y", "k", "estimate", "p_BH", "p_Bonf")])
