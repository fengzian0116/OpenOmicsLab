source("01-bulk/common.R", encoding = "UTF-8")
a <- readRDS(out("expression.rds"))
d <- a$de
links <- unique(read_sheet(input("sets.csv")))
if (!all(c("set", "feature_id") %in% names(links)) || anyNA(links))
  stop("Check sets.csv / 检查集合和特征编号列")
sets <- split(links$feature_id, links$set)
min_size <- 10
max_size <- 500
# Keep only sets with enough measurable members. / 按每种分析的实际背景重新计算集合大小。
restrict_sets <- function(sets, ids) {
  gs <- lapply(sets, intersect, ids)
  gs <- gs[lengths(gs) >= min_size & lengths(gs) <= min(max_size, length(ids) - 1)]
  if (length(gs) < 2) stop("Need >=2 usable sets / 至少需要两个满足大小要求的集合，请检查编号")
  gs
}
# ORA: upper-tail probability for upregulated hits, including zero-hit sets.
# 超几何分布上尾检验，使用有调整后 P 值的背景，保留零命中的集合。
universe <- d$feature_id[is.finite(d$padj)]
hits <- d$feature_id[d$call == "up"]
ora_sets <- restrict_sets(sets, universe)
overlap <- vapply(ora_sets, function(gs) length(intersect(gs, hits)), integer(1))
ora <- data.frame(set = names(ora_sets), overlap, size = lengths(ora_sets),
                  hits = length(hits), background = length(universe))
ora$p <- with(ora, phyper(overlap - 1, size, background - size, hits, lower.tail = FALSE))
ora$padj <- p.adjust(ora$p, "BH")
write_table(ora[order(ora$padj), ], "ora.csv")

# Preranked GSEA uses a signed statistic before significance selection.
# GSEA 使用全部有有效统计量和原始 P 值的基因，保留方向。
ok <- is.finite(d$stat) & is.finite(d$pvalue)
ranks <- sort(setNames(d$stat[ok], d$feature_id[ok]), decreasing = TRUE)
rank_sets <- restrict_sets(sets, names(ranks))
set.seed(17)
serial <- BiocParallel::SerialParam()
gsea <- as.data.frame(fgsea::fgseaMultilevel(rank_sets, ranks, minSize = min_size,
                                            maxSize = max_size, eps = 0, BPPARAM = serial))
gsea$leadingEdge <- vapply(gsea$leadingEdge, paste, collapse = "|", FUN.VALUE = character(1))
write_table(gsea[order(gsea$padj), ], "gsea.csv")
write_table(data.frame(feature_id = names(ranks), stat = ranks), "ranks.csv")

# GSVA on continuous VST values, then model sample scores.
# 在连续表达值上计算 GSVA 分数，再按样本做差异分析。
v <- a$vst[apply(a$vst, 1, sd) > 0, , drop = FALSE]
params <- GSVA::gsvaParam(v, restrict_sets(sets, rownames(v)), kcdf = "Gaussian",
                          minSize = min_size, maxSize = max_size)
scores <- GSVA::gsva(params, verbose = FALSE, BPPARAM = serial)
stopifnot(identical(colnames(scores), rownames(a$samples)))
export_matrix(scores, "gsva.csv")
design <- model.matrix(analysis_formula(a$samples), a$samples)
fit <- limma::eBayes(limma::lmFit(scores, design))
tt <- limma::topTable(fit, coef = "groupcase", number = Inf, adjust.method = "BH")
names(tt)[names(tt) == "logFC"] <- "score_difference"
write_table(data.frame(set = rownames(tt), tt), "gsva_de.csv")
pdf(out("sets.pdf"), width = 8, height = 6)
heatmap(as.matrix(scores), scale = "none", main = "GSVA scores",
        ColSideColors = c("#196d76", "#b54223")[a$samples$group])
invisible(dev.off())
