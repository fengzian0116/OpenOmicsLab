source("01-bulk/common.R", encoding = "UTF-8")
# Inspect qc.pdf first for your own study. / 自有数据应先检查 qc.pdf。
a <- readRDS(out("checked.rds"))
alpha <- 0.05
effect_cutoff <- 1
model <- analysis_formula(a$samples)
dds <- DESeq2::DESeqDataSetFromMatrix(a$counts, a$samples, design = model)
dds <- DESeq2::DESeq(dds, quiet = TRUE)
res <- DESeq2::results(dds, contrast = c("group", "case", "control"), alpha = alpha)
tab <- data.frame(feature_id = rownames(res), as.data.frame(res))
# Wald CI on the log2 scale, unadjusted for multiplicity. / 对数尺度下单个基因的近似区间。
tab$lower95 <- tab$log2FoldChange - qnorm(.975) * tab$lfcSE
tab$upper95 <- tab$log2FoldChange + qnorm(.975) * tab$lfcSE
tab$call <- ifelse(is.na(tab$padj), "NA_padj",
                   ifelse(tab$padj < alpha & abs(tab$log2FoldChange) >= effect_cutoff,
                          ifelse(tab$log2FoldChange > 0, "up", "down"), "other"))
tab <- tab[order(tab$padj, -abs(tab$log2FoldChange)), ]
write_table(tab, "rna_de.csv")
write_table(data.frame(design = deparse(model), contrast = "case vs control",
                       alpha, effect_cutoff), "contrast.csv")
export_matrix(DESeq2::counts(dds, normalized = TRUE), "normalized.csv")
# VST for visualisation and networks only. / 方差稳定化仅供可视化及网络分析。
vst <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
v <- SummarizedExperiment::assay(vst)
export_matrix(v, "vst.csv")
saveRDS(list(samples = a$samples, vst = v, de = tab), out("expression.rds"))

pdf(out("de.pdf"), width = 8, height = 6)
cols <- c(up = "#bf4424", down = "#20658a", other = "grey65", NA_padj = "grey85")
plot(tab$log2FoldChange, -log10(pmax(tab$padj, 1e-300)), col = cols[tab$call], pch = 19,
     xlab = "log2 fold change (case / control)", ylab = "-log10 adjusted P",
     main = "Bulk RNA | case vs control")
abline(v = c(-effect_cutoff, effect_cutoff), h = -log10(alpha), lty = 2)
legend("topright", names(cols)[1:3], col = cols[1:3], pch = 19, bty = "n")
DESeq2::plotMA(res, alpha = alpha)
DESeq2::plotDispEsts(dds)
heatmap(v[head(tab$feature_id, 25), ], scale = "row",
        ColSideColors = c("#196d76", "#b54223")[a$samples$group], main = "Top rows | VST z-scores")
invisible(dev.off())
print(table(tab$call))
