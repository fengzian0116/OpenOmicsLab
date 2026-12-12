# Symmetric, binary four-neighbor graph. Store directed edges, including reverse edges.
# 整数方格的上下左右邻接图。边双向记录，空洞不能被直接跨过。
grid_edges <- function(xy) {
  stopifnot(ncol(xy) == 2, !anyDuplicated(xy), all(xy == round(xy)))
  key <- function(x, y) paste(x, y, sep = ":")
  x <- xy[, 1]
  y <- xy[, 2]
  id <- key(x, y)
  to <- match(c(key(x-1, y), key(x+1, y), key(x, y-1), key(x, y+1)), id)
  from <- rep(seq_along(x), 4)
  e <- data.frame(from, to)[!is.na(to), ]
  stopifnot(nrow(e) > 0, !any(e$from == e$to),
            all(tabulate(e$from, nbins = nrow(xy)) > 0))
  e
}
edges <- grid_edges(xy)
save_table(data.frame(from = colnames(s)[edges$from], to = colnames(s)[edges$to]), "neighbors.csv")
# Null: expression values are exchangeable across retained spots in this section.
# 零假设为本张切片内保留点位的表达值可交换，单侧检验正空间相关。
moran <- function(x, e) {
  z <- x - mean(x)
  if (sum(z^2) == 0) stop("Constant feature / 常量基因")
  length(z) / nrow(e) * sum(z[e$from] * z[e$to]) / sum(z^2)
}
set.seed(303)
B <- 999L
panel <- c("Band1", "Band21", "Band41", paste0("Base", 1:5))
spatial <- do.call(rbind, lapply(panel, function(g) {
  x <- logx[g, ]
  obs <- moran(x, edges)
  null <- replicate(B, moran(sample(x), edges))
  data.frame(gene = g, I = obs, null_mean = mean(null),
             p_positive = (1 + sum(null >= obs)) / (B + 1))
}))
spatial$BH <- p.adjust(spatial$p_positive, method = "BH")
save_table(spatial, "moran.csv")
stopifnot(all(spatial$p_positive >= 1 / (B + 1)), all(is.finite(spatial$I)))
