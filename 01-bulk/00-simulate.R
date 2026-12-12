source("01-bulk/common.R", encoding = "UTF-8")
if (!is_demo) stop("Clear openomics.bulk.input before simulating / 先取消自定义输入选项")
# Artificial labels and signals, no external data. / 所有标签和信号都由本脚本生成。
set.seed(221)
n <- 64L
p <- 440L
s <- data.frame(sample_id = sprintf("S%02d", seq_len(n)),
                batch = rep(c("A","A","B","B"), n / 4),
                group = rep(c("control", "case"), n / 2))
is_case <- as.numeric(s$group == "case")
is_B <- as.numeric(s$batch == "B")
write_table(s[sample(n), ], "samples.csv") # Deliberate shuffle / 故意打乱行序

# Generate a known group effect plus latent co-expression and a batch shift.
# 加入已知组间差异、共表达结构和批次偏移。
baseline <- runif(p, 5, 9)
effect <- c(rep(1.45, 24), rep(-1.45, 24), rep(0, p - 48))
log_mu <- baseline + outer(effect, is_case) + outer(as.numeric(seq_len(p) %in% 261:320), is_B)
for (start in c(1, 25, 61, 121, 181)) {
  ix <- start:(start + if (start < 60) 23 else 49)
  log_mu[ix, ] <- sweep(log_mu[ix, ], 2, rnorm(n, sd = 0.85), "+")
}
log_mu[421:440, ] <- -4
mu <- 2^sweep(log_mu, 2, rnorm(n, sd = 0.24), "+")
counts <- matrix(rnbinom(p * n, mu = as.vector(mu), size = 14), p,
                 dimnames = list(sprintf("G%03d", 1:p), s$sample_id))
export_matrix(counts, "counts.csv")
write_table(data.frame(feature_id = rownames(counts), planted_log2FC = effect), "truth.csv")

# Positive linear intensities with scattered missing values and one nearly empty row.
# 在正强度中加入随机缺失值及一行几乎完全缺失的特征。
for (assay in c("protein", "metabolite")) {
  k <- if (assay == "protein") 160L else 100L
  level <- matrix(rnorm(k * n, sd = 0.45), k) + runif(k, 12, 18)
  level[1:8, ] <- sweep(level[1:8, ], 2, 0.9 * is_case, "+")
  level <- sweep(level, 2, rnorm(n, sd = 0.24) + 0.2 * is_B, "+")
  level[runif(k * n) < 0.04] <- NA
  level[k, -1] <- NA
  dimnames(level) <- list(sprintf("%s%03d", substr(assay, 1, 1), seq_len(k)), s$sample_id)
  export_matrix(2^level, paste0(assay, ".csv"))
}
# Predefined sets, independent of observed p-values. / 在查看统计量前定义集合。
sets <- list(Set_A = 1:32, Set_B = 25:56, Set_C = 61:110, Set_D = 141:170,
             Set_E = seq(201, 400, by = 4), Set_F = seq(15, 410, by = 10))
write_table(do.call(rbind, lapply(names(sets), function(id) {
  data.frame(set = id, feature_id = rownames(counts)[sets[[id]]])
})), "sets.csv")
