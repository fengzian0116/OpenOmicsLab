source("01-bulk/common.R", encoding = "UTF-8")
s <- read_samples(input("samples.csv"))
x <- read_assay(input("counts.csv"), s)
stopifnot(identical(colnames(x), rownames(s)))
print(table(s$batch, s$group))

# Use all samples for this exploratory QC. / 仅为探索性分析做全样本质控。
min_count <- 10
min_samples <- min(table(s$group))
keep <- rowSums(x >= min_count) >= min_samples
if (sum(keep) < 3 || any(colSums(x[keep, , drop = FALSE]) == 0))
  stop("Too few features or empty library after filtering / 过滤后特征太少或文库为空")
write_table(data.frame(feature_id = rownames(x), mean_count = rowMeans(x),
                       passed = keep), "filter.csv")
# Approximate library normalization for QC plots only. / 粗略按文库大小归一化，仅供初筛画图。
z <- log2(1 + sweep(x[keep, ], 2, colSums(x) / 1e6, "/"))
pcs <- prcomp(t(z), center = TRUE, scale. = FALSE)
var_pct <- 100 * pcs$sdev^2 / sum(pcs$sdev^2)
qc <- data.frame(s, library_size = colSums(x), detected = colSums(x > 0),
                 pcs$x[, 1:2])
write_table(qc, "qc.csv")
write_table(as.data.frame(table(batch = s$batch, group = s$group)), "design.csv")

pdf(out("qc.pdf"), width = 9, height = 6)
par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
pal <- c("#196d76", "#b54223")
barplot(qc$library_size, col = pal[s$group], las = 2, cex.names = .55, ylab = "Library size")
barplot(qc$detected, col = pal[s$group], las = 2, cex.names = .55, ylab = "Detected features")
par(mfrow = c(1, 1))
plot(qc$PC1, qc$PC2, col = pal[s$group], pch = 14 + as.integer(s$batch),
     xlab = sprintf("PC1 (%.1f%%)", var_pct[1]), ylab = sprintf("PC2 (%.1f%%)", var_pct[2]),
     main = "QC | log2(CPM + 1)")
text(qc$PC1, qc$PC2, labels = s$sample_id, pos = 3, cex = .55)
legend("topright", legend = c(levels(s$group), levels(s$batch)), bty = "n",
       col = c(pal, rep("grey30", nlevels(s$batch))),
       pch = c(16, 16, 14 + seq_len(nlevels(s$batch))), cex = .8)
heatmap(as.matrix(dist(t(z))), scale = "none", symm = TRUE, main = "Sample distances")
invisible(dev.off())

# Save untransformed counts for the model. / 模型所用数据保留整数计数。
saveRDS(list(samples = s, counts = x[keep, ]), out("checked.rds"))
message("QC: ", sum(keep), " / ", nrow(x), " features passed")
