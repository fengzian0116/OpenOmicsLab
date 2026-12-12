# Run from the repository root. Base R only. All names and genotypes are artificial.
# 从仓库根目录运行。仅依赖基础 R。所有名字及基因型都是模拟的。
local({
  set.seed(409)
  out <- "results/04-post-gwas/external"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  dest <- function(name) file.path(out, name)
  emit <- function(x, name, header = TRUE, sep = "\t") {
    write.table(x, dest(name), row.names = FALSE, col.names = header,
                sep = sep, quote = FALSE)
  }

  # Two independent virtual cohorts share a correlation structure.
  # 两批虚拟个体彼此独立，变异之间具有相似的相关结构。
  m <- 24L
  ids <- sprintf("sim%03d", seq_len(m))
  bp <- 1500000L + 1000L * seq_len(m)
  simulate_dosage <- function(n) {
    hap <- matrix(rbinom(2 * n * m, 1, 0.32), 2 * n, m)
    for (j in 2:m) {
      copied <- runif(2 * n) < 0.82
      hap[copied, j] <- hap[copied, j - 1]
    }
    g <- hap[seq_len(n), ] + hap[n + seq_len(n), ]
    colnames(g) <- ids
    g
  }
  G <- simulate_dosage(1200L)
  Q <- simulate_dosage(800L)
  # A1 dosage, same direction for regression, LD and weights.
  # 回归、LD 和预测权重统一以 A1 剂量为准。
  allele1 <- rep(c("A", "C"), length.out = m)
  allele2 <- rep(c("G", "T"), length.out = m)
  f <- colMeans(G) / 2
  R <- cor(G)
  marginal <- function(geno, y) {
    t(apply(geno, 2, function(x) {
      s <- coef(summary(lm(y ~ x)))[2, ]
      setNames(unname(s), c("b", "se", "z", "p"))
    }))
  }
  # The column called z is a t ratio used as a large-sample Z approximation.
  # z 列用 t 统计量近似大样本 Z 值。
  a <- marginal(G, 0.35 * G[, 9] + rnorm(nrow(G)))
  e <- marginal(Q, 0.60 * Q[, 9] + rnorm(nrow(Q)))
  stopifnot(identical(rownames(a), colnames(R)), identical(rownames(e), ids),
            isSymmetric(R), all(abs(diag(R) - 1) < 1e-10),
            min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) > 0,
            all(is.finite(a)), all(a[, "se"] > 0), all(f > 0 & f < 1))

  # SMR uses A1 frequency, FINEMAP uses minor allele frequency.
  # SMR 用效应等位基因频率。FINEMAP 的 maf 始终是较小的频率。
  emit(data.frame(SNP = ids, A1 = allele1, A2 = allele2, freq = f,
                  b = a[,1], se = a[,2], p = a[,4], n = nrow(G)), "trait.ma")
  emit(data.frame(SNP = ids, Chr = 1, BP = bp, A1 = allele1, A2 = allele2,
                  Freq = colMeans(Q) / 2, Probe = "probeA", Probe_Chr = 1,
                  Probe_bp = bp[9], Gene = "ToyA", Orientation = "+",
                  b = e[,1], se = e[,2], p = e[,4]), "exposure.txt")
  emit(data.frame(rsid = ids, chromosome = 1, position = bp, allele1, allele2,
                  maf = pmin(f, 1 - f), beta = a[,1], se = a[,2]), "toy.z", TRUE, " ")
  emit(R, "toy.ld", FALSE, " ")
  emit(data.frame(index = seq_len(m), SNP = ids, A1 = allele1, A2 = allele2), "ld-order.tsv")
  writeLines(c("z;ld;snp;config;cred;log;n_samples",
               paste("toy.z;toy.ld;toy.snp;toy.config;toy.cred;toy.log",
                     nrow(G), sep = ";")), dest("toy.master"))

  # Write a tiny SNP-major PLINK 1 reference, four samples per byte.
  # 写出教学专用 PLINK 1 参考面板，每字节四个样本，仅支持完整且样本数为 4 的倍数的矩阵。
  stopifnot(nrow(G) %% 4L == 0L, all(G %in% 0:2))
  two_bits <- c(3L, 2L, 0L)[as.vector(G) + 1L]
  packed <- as.vector(c(1, 4, 16, 64) %*% matrix(two_bits, nrow = 4L))
  writeBin(as.raw(c(108L, 27L, 1L, packed)), dest("panel.1.bed"))
  snps <- data.frame(CHR = 1, SNP = ids, CM = 0, BP = bp, A1 = allele1, A2 = allele2)
  emit(snps, "panel.1.bim", FALSE)
  emit(data.frame(1, seq_len(nrow(G)), 0, 0, 0, -9), "panel.1.fam", FALSE)
  emit(data.frame(SNP = ids, A1 = allele1, A2 = allele2, Z = a[,3]), "trait.sumstats")

  # Fixed toy predictors, no trained model or invented cross-validation scores.
  # 权重是人为指定的教学数值，未训练模型，交叉验证表现留空。
  W <- matrix(0, m, 3, dimnames = list(ids, c("ToyA", "ToyB", "ToyC")))
  W[8:10, 1] <- c(0.10, 0.82, 0.08)
  W[8:10, 2] <- c(0.18, 0.72, 0.10)
  W[20:22, 3] <- c(0.20, 0.55, 0.25)
  for (gene in colnames(W)) {
    wgt.matrix <- cbind(toy = W[, gene])
    cv.performance <- matrix(NA_real_, 2, 1, dimnames = list(c("rsq", "pval"), "toy"))
    save(snps, wgt.matrix, cv.performance, file = dest(paste0(gene, ".wgt.RDat")))
  }
  emit(data.frame(WGT = paste0(colnames(W), ".wgt.RDat"), ID = colnames(W),
                  CHR = 1, P0 = bp[c(8,8,20)], P1 = bp[c(10,10,22)]), "toy.pos")

  # Standardize each linear predictor using its LD-based variance.
  # 用 LD 计算每个预测量的方差，再将加权和标准化。
  cov_pred <- crossprod(W, R %*% W)
  scores <- drop(crossprod(W, a[,3])) / sqrt(diag(cov_pred))
  emit(data.frame(ID = names(scores), Z = scores, P = 2 * pnorm(-abs(scores))), "expected.tsv")
  emit(data.frame(ID = colnames(W), cov2cor(cov_pred)), "predictor-correlation.tsv")
  stopifnot(nrow(read.table(dest("toy.z"), header = TRUE)) == m,
            isTRUE(all.equal(unname(R), as.matrix(read.table(dest("toy.ld"))),
                             check.attributes = FALSE)),
            file.size(dest("panel.1.bed")) == 3 + m * nrow(G) / 4)
  print(round(scores, 3))
  cat("Wrote simulated inputs / 已生成模拟输入 ->", out, "\n")
})
