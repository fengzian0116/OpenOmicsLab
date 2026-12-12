# 模拟一段带连锁不平衡的局部区域 / Correlated biallelic dosages in one synthetic region.
fake_dosage <- function(n, p = 72, copy = .975) {
  stopifnot(n > 5, p >= 2, copy >= 0, copy < 1)
  hap <- matrix(rbinom(2 * n * p, 1, .34), nrow = 2 * n)
  for (j in 2:p) {
    inherit <- runif(2 * n) < copy
    hap[inherit, j] <- hap[inherit, j - 1]
  }
  X <- hap[seq_len(n), ] + hap[n + seq_len(n), ]
  colnames(X) <- paste0("v", seq_len(p))
  X
}

# 每位点一次带截距的线性回归 / Marginal linear regression with intercept.
make_trait <- function(X, causal, effects) {
  stopifnot(length(causal) == length(effects))
  y <- drop(scale(X[, causal, drop = FALSE] %*% effects + rnorm(nrow(X))))
  b <- vapply(seq_len(ncol(X)), function(i) {
    coef(summary(lm(y ~ X[, i])))[2, 1:2]
  }, numeric(2))
  data.frame(snp = colnames(X), position = seq_len(ncol(X)) * 1000,
             ea = "A", oa = "C", beta = b[1, ], se = b[2, ],
             n = nrow(X), row.names = NULL)
}

# 已对齐版本、坐标及正链的双等位 SNP。按 LD 面板计数等位基因纠正符号。
# Requires matched build, positions and forward strand. Correct LD dosage polarity.
orient_ld <- function(d, R, coding) {
  stopifnot(all(c("snp", "ea", "oa") %in% names(coding)),
            all(c("snp", "ea", "oa") %in% names(d)),
            !anyNA(coding[c("snp", "ea", "oa")]), !anyNA(d[c("snp", "ea", "oa")]),
            !anyDuplicated(coding$snp), !anyDuplicated(d$snp),
            identical(rownames(R), coding$snp), identical(colnames(R), coding$snp),
            setequal(d$snp, coding$snp), all(d$ea != d$oa),
            all(c(d$ea, d$oa) %in% c("A", "C", "G", "T")))
  if (any(paste0(d$ea, d$oa) %in% c("AT", "TA", "CG", "GC")))
    stop("Resolve palindrome before orientation / 请先处理回文 SNP")
  idx <- match(d$snp, coding$snp)
  same <- d$ea == coding$ea[idx] & d$oa == coding$oa[idx]
  flip <- d$ea == coding$oa[idx] & d$oa == coding$ea[idx]
  stopifnot(all(same | flip))
  # 交换计数等位基因同时影响该行和列 / Both the row and column change sign.
  sign <- ifelse(flip, -1, 1)
  R[idx, idx, drop = FALSE] * tcrossprod(sign)
}

fit_region <- function(d, R, L = 4, coverage = .95, in_sample = FALSE) {
  stopifnot(all(c("snp", "beta", "se", "n") %in% names(d)),
            nrow(d) > 1, length(in_sample) == 1, is.logical(in_sample), !is.na(in_sample))
  # LD 是按效应等位基因编码的有符号相关，行列均要同序。
  # LD must be signed, coded to effect alleles, with matching row and column order.
  if (!is.matrix(R) || !identical(d$snp, colnames(R)) || !identical(d$snp, rownames(R)) ||
      anyNA(d$snp) || anyDuplicated(d$snp)) stop("LD order or ID mismatch / LD 顺序或 ID 错误")
  if (!all(is.finite(R)) || !isSymmetric(R) || any(abs(diag(R) - 1) > 1e-6) ||
      min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) < -1e-6)
    stop("Invalid LD correlation matrix / LD 相关矩阵无效")
  stopifnot(length(unique(d$n)) == 1, all(is.finite(d$n)), all(d$n > 2),
            all(is.finite(d$beta)), all(is.finite(d$se)), all(d$se > 0),
            length(L) == 1, L >= 1, L <= nrow(d), L %% 1 == 0,
            length(coverage) == 1, coverage > 0, coverage < 1)
  z <- d$beta / d$se
  fit <- susieR::susie_rss(z = z, R = R, n = d$n[1], L = L, coverage = coverage,
                           estimate_residual_variance = in_sample, max_iter = 200)
  if (!isTRUE(fit$converged)) stop("SuSiE failed to converge / SuSiE 未收敛")
  pip <- as.numeric(susieR::susie_get_pip(fit))
  stopifnot(all(is.finite(pip)), all(pip >= 0 & pip <= 1))
  sets <- susieR::susie_get_cs(fit, Xcorr = R, coverage = coverage, min_abs_corr = .5)
  cs <- data.frame(set = character(), snp = character(), achieved = numeric())
  if (length(sets$cs)) {
    for (i in seq_along(sets$cs)) {
      cs <- rbind(cs, data.frame(set = names(sets$cs)[i], snp = d$snp[sets$cs[[i]]],
                                 achieved = sets$coverage[i]))
    }
  }
  list(variants = data.frame(d, z, pip), cs = cs)
}

# 仅用于已经标准化的连续性状 / Standardized continuous traits only.
as_coloc <- function(d) {
  stopifnot(all(is.finite(d$beta)), all(is.finite(d$se)), all(d$se > 0),
            !anyDuplicated(d$snp), length(unique(d$n)) == 1)
  list(snp = d$snp, position = d$position, beta = d$beta, varbeta = d$se^2,
       N = d$n[1], sdY = 1, type = "quant")
}

compare_region <- function(a, b, p12) {
  keys <- c("snp", "position", "ea", "oa")
  if (!identical(a[keys], b[keys])) stop("Align shared region first / 请先对齐整个区域")
  abf <- coloc::coloc.abf(as_coloc(a), as_coloc(b), p1 = 1e-4, p2 = 1e-4, p12 = p12)
  probs <- abf$summary[paste0("PP.H", 0:4, ".abf")]
  stopifnot(abs(sum(probs) - 1) < 1e-6)
  names(probs) <- paste0("H", 0:4)
  data.frame(p12, as.list(probs))
}
