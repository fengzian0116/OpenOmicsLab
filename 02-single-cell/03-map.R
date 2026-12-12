# Only passing cells enter the map / 仅将通过质控的细胞用于构图。
use <- qc$passes_QC
obj <- SeuratObject::CreateSeuratObject(raw[, use], meta.data = qc[use, ], project = "Classroom")
obj <- Seurat::NormalizeData(obj, scale.factor = 1e4, verbose = FALSE)
# Take the union of the top features per capture. Exclude synthetic QC markers.
# 每通道分别筛选高变基因并取并集，排除质控标记。
features <- unique(unlist(lapply(split(colnames(obj), obj$capture), function(cells) {
  piece <- Seurat::FindVariableFeatures(obj[, cells], nfeatures = 180, verbose = FALSE)
  SeuratObject::VariableFeatures(piece)
})))
features <- grep("^(MT-|Soup)", features, value = TRUE, invert = TRUE)
writeLines(features, file.path(out, "features.txt"))
obj <- Seurat::ScaleData(obj, features = features, verbose = FALSE)
obj <- Seurat::RunPCA(obj, features = features, npcs = 20, seed.use = 203, verbose = FALSE)
pcs <- 1:10
save_table(data.frame(pc = 1:20, sd = SeuratObject::Stdev(obj[["pca"]])), "pca.csv")
# The graph uses PCs, not UMAP / 聚类在主成分空间建图，不在二维图上画界线。
obj <- Seurat::FindNeighbors(obj, dims = pcs, k.param = 20, verbose = FALSE)
obj <- Seurat::FindClusters(obj, resolution = 0.3, random.seed = 203, verbose = FALSE)
obj <- Seurat::RunUMAP(obj, dims = pcs, umap.method = "uwot", metric = "cosine",
                      n.neighbors = 25, seed.use = 203, verbose = FALSE)

# Rank by mean log expression inside versus outside the cluster, for description.
# 用簇内外平均对数表达差排序。这是描述性标志物表，未做显著性检验。
norm <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
cl <- as.character(obj$seurat_clusters)
stopifnot(length(unique(cl)) > 1, identical(colnames(norm), colnames(obj)))
markers <- do.call(rbind, lapply(sort(unique(cl)), function(k) {
  inside <- norm[, cl == k, drop = FALSE]
  outside <- norm[, cl != k, drop = FALSE]
  delta <- Matrix::rowMeans(inside) - Matrix::rowMeans(outside)
  top <- head(order(delta, decreasing = TRUE), 15)
  data.frame(cluster = k, gene = rownames(norm)[top], mean_log_diff = delta[top],
             fraction_in = Matrix::rowMeans(inside[top, ] > 0),
             fraction_out = Matrix::rowMeans(outside[top, ] > 0))
}))
save_table(markers, "markers.csv")

# Label only clusters with a clear winner / 只有领先幅度足够才分配标签。
scores <- sapply(panels, function(p) Matrix::colMeans(norm[p[1:5], , drop = FALSE]))
votes <- aggregate(scores, list(cluster = cl), mean)
m <- as.matrix(votes[, names(panels)])
votes$gap <- apply(m, 1, function(v) -diff(sort(v, decreasing = TRUE)[1:2]))
votes$label <- ifelse(votes$gap >= 0.5, colnames(m)[max.col(m, ties.method = "first")], "unknown")
save_table(votes, "labels.csv")
obj$label <- votes$label[match(cl, votes$cluster)]
xy <- SeuratObject::Embeddings(obj, "umap")
info <- data.frame(obj[[]], UMAP1 = xy[, 1], UMAP2 = xy[, 2])
save_table(info, "embedding.csv")
save_table(as.data.frame(table(info$donor, info$label, dnn = c("donor", "label"))), "composition.csv")
saveRDS(obj, file.path(out, "cells.rds"))
plot_map <- function() {
  pdf(file.path(out, "map.pdf"), width = 10, height = 8)
  on.exit(dev.off())
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  for (field in c("seurat_clusters", "label", "capture", "condition")) {
    f <- factor(info[[field]])
    pal <- hcl.colors(nlevels(f), "Dark 3")
    plot(xy, pch = 16, cex = 0.55, col = pal[f], main = field,
         xlab = "UMAP 1", ylab = "UMAP 2", ylim = extendrange(xy[, 2], f = c(.05, .25)))
    legend("top", legend = paste0(levels(f), " (", table(f), ")"), pch = 16,
           col = pal, horiz = nlevels(f) <= 4, bty = "n", cex = 0.8)
  }
}
plot_map()
