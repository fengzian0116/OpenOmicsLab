# 按暴露关联和 LD 筛选独立工具。不得按结局 P 值筛选。
# Select instruments on exposure association and LD. Never select on outcome P.
check_sumstats <- function(d) {
  required <- c("id", "build", "chr", "pos", "ea", "oa", "eaf", "beta", "se")
  if (!all(required %in% names(d)) || anyDuplicated(names(d))) {
    stop("Missing or duplicate columns / 列缺失或重名")
  }
  if (nrow(d) < 1 || anyNA(d[required]) || anyDuplicated(d$id) ||
      anyDuplicated(d[c("chr", "pos")]) || length(unique(d$build)) != 1 ||
      any(!nzchar(trimws(as.matrix(d[c("id", "build", "chr")]))))) {
    stop("Empty, missing, duplicate or mixed-build rows / 空表、缺失、重复或版本混杂")
  }
  if (any(!c(d$ea, d$oa) %in% c("A", "C", "G", "T")) || any(d$ea == d$oa))
    stop("Expected two distinct uppercase SNP alleles / 请检查双等位 SNP")
  num <- d[c("pos", "eaf", "beta", "se")]
  if (!all(vapply(num, is.numeric, logical(1))) || any(!is.finite(as.matrix(num))) ||
      any(d$pos < 1 | d$pos %% 1 != 0 | d$eaf <= 0 | d$eaf >= 1 | d$se <= 0))
    stop("Invalid coordinate, frequency, effect or SE / 坐标、频率、效应或标准误错误")
}

# 小型候选集的贪心筛选，R 是有符号相关矩阵，不是 r²。
# Greedy pruning for a small candidate set. R is a signed correlation matrix.
select_iv <- function(x, R, max_p = 5e-8, max_r2 = .001) {
  check_sumstats(x)
  stopifnot(is.matrix(R), isSymmetric(R), all(is.finite(R)),
            identical(rownames(R), x$id), identical(colnames(R), x$id),
            all(abs(diag(R) - 1) < 1e-6),
            min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) >= -1e-6,
            length(max_p) == 1, max_p > 0, max_p <= 1,
            length(max_r2) == 1, max_r2 >= 0, max_r2 < 1)
  z <- abs(x$beta / x$se)
  p <- 2 * pnorm(-z)
  index <- order(-z, x$id)
  keep <- integer(0)
  reason <- rep("p", nrow(x))
  for (i in index[p[index] <= max_p]) {
    if (any(R[i, keep]^2 > max_r2)) {
      reason[i] <- "LD"
    } else {
      keep <- c(keep, i)
      reason[i] <- "selected"
    }
  }
  list(keep = x[keep, ], audit = data.frame(id = x$id, p, reason))
}

align_iv <- function(x, y, max_eaf_diff = 0.10, min_F = 10) {
  check_sumstats(x)
  check_sumstats(y)
  if (x$build[1] != y$build[1]) stop("Build mismatch / 基因组版本不一致")
  stopifnot(length(max_eaf_diff) == 1, max_eaf_diff >= 0, max_eaf_diff <= 1,
            length(min_F) == 1, is.finite(min_F), min_F > 0)
  # 按暴露表保留每一行以便审计 / Retain every exposure row for an audit.
  idx <- match(x$id, y$id)
  d <- y[idx, ]
  same <- x$ea == d$ea & x$oa == d$oa
  swap <- x$ea == d$oa & x$oa == d$ea
  palindrome <- paste0(x$ea, x$oa) %in% c("AT", "TA", "CG", "GC")
  # 交换效应等位基因时，翻转 beta 和频率，保留 SE。
  # A swap reverses beta and complements EAF, leaving SE unchanged.
  by <- ifelse(swap, -d$beta, d$beta)
  fy <- ifelse(swap, 1 - d$eaf, d$eaf)
  F_stat <- (x$beta / x$se)^2
  status <- ifelse(is.na(idx), "missing",
            ifelse(x$chr != d$chr | x$pos != d$pos, "coordinate",
            ifelse(palindrome, "palindrome",
            ifelse(!same & !swap, "alleles",
            ifelse(abs(x$eaf - fy) > max_eaf_diff, "frequency",
            ifelse(F_stat < min_F, "weak", ifelse(swap, "flipped", "matched")))))))
  audit <- data.frame(id = x$id, ea = x$ea, oa = x$oa, bx = x$beta, sx = x$se,
                      by, sy = d$se, fx = x$eaf, fy, F_stat, status)
  list(audit = audit, keep = audit[status %in% c("matched", "flipped"), ])
}

mr_object <- function(d) {
  MendelianRandomization::mr_input(bx = d$bx, bxse = d$sx, by = d$by, byse = d$sy,
                                  snps = d$id, effect_allele = d$ea,
                                  other_allele = d$oa, eaf = d$fx)
}

estimate_mr <- function(d) {
  # 无工具也保留该检验 / Keep a row even if no instrument survives.
  k <- nrow(d)
  if (k == 0) return(data.frame(k, method = "none", estimate = NA_real_,
                               se = NA_real_, p = NA_real_, Q = NA_real_, Q_p = NA_real_))
  if (k == 1) {
    # 一阶近似忽略 bx 的不确定性 / First-order approximation treats bx as fixed.
    b <- d$by / d$bx
    s <- d$sy / abs(d$bx)
    return(data.frame(k, method = "Wald", estimate = b, se = s,
                      p = 2 * pnorm(-abs(b / s)), Q = NA_real_, Q_p = NA_real_))
  }
  iv <- MendelianRandomization::mr_ivw(mr_object(d), model = "random", weights = "simple")
  data.frame(k, method = "IVW", estimate = iv@Estimate, se = iv@StdError,
             p = iv@Pvalue, Q = iv@Heter.Stat[1], Q_p = iv@Heter.Stat[2])
}

# 虚构、相互独立的工具 / Synthetic, mutually independent instruments.
fake_panel <- function(n, prefix) {
  data.frame(id = paste0(prefix, seq_len(n)), build = "SIM", chr = 1L,
             pos = seq_len(n) * 1000000L, ea = "A", oa = "G", eaf = runif(n, .15, .42),
             beta = runif(n, .08, .22), se = .01)
}
