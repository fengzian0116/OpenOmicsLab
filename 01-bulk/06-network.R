source("01-bulk/common.R", encoding = "UTF-8")
# WGCNA 1.73 resolves cor by name. / 该版本按名称调用 cor，需要加载包。
suppressPackageStartupMessages(library(WGCNA))
a <- readRDS(out("expression.rds"))
if (nrow(a$samples) < 20L) stop("Small sample for this demo / 本示例至少需要二十个样本")
# Remove the modeled batch signal while preserving the group contrast.
# 只为探索网络去批次，保留组间信号。不要把这个矩阵交给 DESeq2。
adjusted <- a$vst
if (nlevels(a$samples$batch) > 1L) {
  adjusted <- limma::removeBatchEffect(a$vst, batch = a$samples$batch,
                                       design = model.matrix(~ group, a$samples))
}
dat <- t(adjusted)
stopifnot(identical(rownames(dat), rownames(a$samples)))
checks <- WGCNA::goodSamplesGenes(dat, verbose = 0)
if (!checks$allOK) stop("Inspect goodSamplesGenes flags / 请查看缺失或零方差标记")
powers <- c(1:10, 12, 14, 16, 18)
scan <- WGCNA::pickSoftThreshold(dat, powerVector = powers, networkType = "signed",
                                 verbose = 0)
write_table(scan$fitIndices, "powers.csv")
power <- 6L  # Fixed teaching choice, inspect fit and connectivity. / 教学固定值，请同时考察拟合与连通性。
net <- WGCNA::blockwiseModules(dat, power = power, networkType = "signed",
                               TOMType = "signed", minModuleSize = 18, mergeCutHeight = .2,
                               numericLabels = FALSE, nThreads = 1, randomSeed = 33, verbose = 0)
# Exclude the unassigned grey bin. / 灰色为未归类特征。
me <- net$MEs[, names(net$MEs) != "MEgrey", drop = FALSE]
if (!ncol(me)) stop("No modules detected / 未检出模块")
labels <- sub("^ME", "", names(me))
stats_tbl <- do.call(rbind, lapply(seq_along(labels), function(i) {
  md <- a$samples
  md$eigengene <- me[[i]]
  fit <- lm(update(analysis_formula(md), eigengene ~ .), data = md)
  est <- coef(summary(fit))["groupcase", ]
  data.frame(module = labels[i], n = sum(net$colors == labels[i]),
             difference = unname(est[1]), p = unname(est[4]))
}))
stats_tbl$padj <- p.adjust(stats_tbl$p, "BH")
write_table(stats_tbl[order(stats_tbl$padj), ], "modules.csv")
kme <- stats::cor(dat, me)
membership <- data.frame(feature_id = colnames(dat), module = net$colors,
                         kME = kme[cbind(seq_len(ncol(dat)), match(net$colors, labels))])
write_table(membership[order(membership$module, -abs(membership$kME)), ], "membership.csv")
pdf(out("network.pdf"), width = 9, height = 5)
par(mfrow = c(1, 2))
plot(scan$fitIndices[, 1], scan$fitIndices[, 2], xlab = "Power", ylab = "Scale-free fit R2")
abline(v = power, lty = 2)
plot(scan$fitIndices[, 1], scan$fitIndices[, 5], xlab = "Power", ylab = "Mean connectivity")
abline(v = power, lty = 2)
par(mfrow = c(1, 1))
for (i in seq_along(net$dendrograms)) {
  WGCNA::plotDendroAndColors(net$dendrograms[[i]], net$colors[net$blockGenes[[i]]],
                             groupLabels = "Module", dendroLabels = FALSE, main = paste("Block", i))
}
invisible(dev.off())
print(stats_tbl)
