# 从项目根目录 source 此文件后调用 run_visium()。/ Source from the repository root.
visium_edges <- function(row, col) {
  # 每隔一列才有一个点，相邻行交错 / Adjacent rows are staggered.
  stopifnot(length(row) == length(col), is.numeric(row), is.numeric(col),
            all(is.finite(c(row, col))), all(row >= 0 & row == floor(row)),
            all(col >= 0 & col == floor(col)), all(row %% 2 == col %% 2))
  key <- function(r, c) paste(r, c, sep = ":")
  ids <- key(row, col)
  stopifnot(!anyDuplicated(ids))
  dr <- c(0, 0, -1, -1, 1, 1)
  dc <- c(-2, 2, -1, 1, -1, 1)
  e <- do.call(rbind, lapply(seq_along(dr), function(i) {
    to <- match(key(row + dr[i], col + dc[i]), ids)
    data.frame(from = which(!is.na(to)), to = to[!is.na(to)])
  }))
  stopifnot(!any(e$from == e$to), all(tabulate(e$from) <= 6),
            setequal(key(e$from, e$to), key(e$to, e$from)))
  e
}

# 以广度优先搜索标出最大连通区域 / Use breadth-first search to find the largest component.
visium_component <- function(e, n) {
  adjacent <- split(e$to, factor(e$from, levels = seq_len(n)))
  group <- integer(n)
  queue <- integer(n)
  id <- 0L
  for (start in seq_len(n)) {
    if (group[start] > 0L) next
    id <- id + 1L
    group[start] <- id
    queue[1] <- start
    begin <- end <- 1L
    while (begin <= end) {
      neighbors <- adjacent[[queue[begin]]]
      fresh <- neighbors[group[neighbors] == 0L]
      if (length(fresh)) {
        group[fresh] <- id
        queue[end + seq_along(fresh)] <- fresh
        end <- end + length(fresh)
      }
      begin <- begin + 1L
    }
  }
  group == which.max(tabulate(group))
}

run_visium <- function(outs = "data/section1/outs", section = "section1",
                       min_umi = 300, min_genes = 80, n_features = 300,
                       n_pc = 8, k = 4, genes = NULL, permutations = 999, seed = 315) {
  source("03-spatial/import-visium.R", local = TRUE, encoding = "UTF-8")
  if (!requireNamespace("Seurat", quietly = TRUE)) stop("Install Seurat first / 请先安装 Seurat")
  stopifnot(length(section) == 1, grepl("^[A-Za-z0-9_-]+$", section))
  for (param in list(min_umi, min_genes, n_features, n_pc, k, permutations, seed)) {
    stopifnot(length(param) == 1, is.finite(param), param >= 1, param == floor(param))
  }
  stopifnot(k >= 2, k <= 12, n_pc >= 2, n_features >= n_pc,
            permutations >= 99, permutations <= 99999)
  if (!is.null(genes)) stopifnot(is.character(genes), length(genes) >= 1, !anyDuplicated(genes))
  out <- file.path("results", "03-visium", section)
  if (dir.exists(out) && length(list.files(out))) {
    stop("Choose a new section label to preserve previous outputs / 请换新名称保护已有输出")
  }
  set.seed(seed)
  spe <- read_visium_section(outs, section)
  x <- SummarizedExperiment::assay(spe, "counts")
  stopifnot(inherits(x, "dgCMatrix"), !anyDuplicated(rownames(x)),
            all(is.finite(x@x)), all(x@x >= 0), all(x@x == round(x@x)))
  xy <- SpatialExperiment::spatialCoords(spe)
  qc <- data.frame(barcode = colnames(x), xy, row = spe$array_row, col = spe$array_col,
                   tissue = spe$in_tissue, umi = Matrix::colSums(x),
                   detected = Matrix::colSums(x > 0), row.names = NULL)
  qc$pass <- with(qc, tissue == 1 & umi >= min_umi & detected >= min_genes)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_csv <- function(d, file) write.csv(d, file.path(out, file), row.names = FALSE)
  save_csv(qc, "qc.csv")
  if (sum(qc$pass) < max(10, k + 1, n_pc + 1))
    stop("Too few retained spots. Inspect qc.csv / 可用点位不足，请查看 qc.csv")
  s <- spe[, qc$pass]
  info <- qc[qc$pass, ]
  raw <- x[, qc$pass, drop = FALSE]

  # 只处理非零计数，避免展开基因全矩阵 / Normalize nonzeros without densifying.
  logx <- raw
  logx@x <- log1p(raw@x * rep(1e4 / info$umi, diff(raw@p)))
  var_score <- Matrix::rowMeans(logx^2) - Matrix::rowMeans(logx)^2
  order_var <- order(var_score, decreasing = TRUE)
  ix <- head(order_var[var_score[order_var] > 1e-10], n_features)
  if (length(ix) < n_pc) stop("Too few variable genes / 表达有变异的基因不足")
  dense <- t(as.matrix(logx[ix, , drop = FALSE]))
  pc <- prcomp(dense, center = TRUE, scale. = FALSE, rank. = n_pc)
  fit <- kmeans(pc$x, centers = k, nstart = 20, iter.max = 100)
  stopifnot(fit$ifault == 0)
  info$domain <- fit$cluster
  e <- visium_edges(info$row, info$col)
  info$degree <- tabulate(e$from, nbins = nrow(info))
  info$in_moran <- visium_component(e, nrow(info))
  save_csv(data.frame(info, pc$x), "domains.csv")
  save_csv(data.frame(from = info$barcode[e$from], to = info$barcode[e$to]), "neighbors.csv")
  save_csv(data.frame(feature = rownames(logx)[ix], variance = var_score[ix]), "pca-genes.csv")
  SummarizedExperiment::assay(s, "logcounts") <- logx
  s$domain <- info$domain
  s$in_moran <- info$in_moran
  saveRDS(s, file.path(out, "filtered.rds"))

  # 只在最大连通区域内置换，保留双向、未标准化的二元边。
  # Permute within the largest component. Use symmetric binary weights.
  j <- which(info$in_moran)
  keep <- which(info$in_moran[e$from])
  a <- match(e$from[keep], j)
  b <- match(e$to[keep], j)
  auto <- is.null(genes)
  if (auto) genes <- rownames(logx)[ix[1]]
  result <- do.call(rbind, lapply(genes, function(g) {
    ans <- data.frame(gene = g, n = length(j), status = "ok", I = NA_real_, p = NA_real_)
    if (!g %in% rownames(logx)) ans$status <- "missing"
    if (length(j) < 10) ans$status <- "component_too_small"
    if (ans$status != "ok") return(ans)
    values <- as.numeric(logx[g, j])
    z <- values - mean(values)
    if (sum(z^2) <= 1e-10) {
      ans$status <- "constant"
      return(ans)
    }
    factor_I <- length(j) / (length(a) * sum(z^2))
    statistic <- function(v) factor_I * sum(v[a] * v[b])
    ans$I <- statistic(z)
    null <- replicate(permutations, statistic(sample(z)))
    ans$p <- (1 + sum(null >= ans$I)) / (permutations + 1)
    ans
  }))
  result$BH <- p.adjust(result$p, method = "BH", n = length(genes))
  save_csv(result, "moran.csv")
  save_csv(data.frame(section, min_umi, min_genes, n_features, n_pc, k, permutations, seed,
                      selection = if (auto) "exploratory" else "specified"), "settings.csv")
  writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))

  # 全分辨率像素，y 向下，边仅画一次 / Full-resolution pixels, y down, draw each edge once.
  pdf(file.path(out, "maps.pdf"), width = 10, height = 8)
  on.exit(dev.off())
  par(mar = c(4, 4, 3, 10))
  map <- function(data, value, title, discrete = FALSE, draw_edges = FALSE) {
    if (discrete) {
      group <- factor(value)
      pal <- hcl.colors(nlevels(group), "Dark 3")
      labels <- levels(group)
    } else {
      breaks <- seq(min(value), max(value) + 1e-8, length.out = 6)
      group <- cut(value, breaks, include.lowest = TRUE)
      pal <- hcl.colors(5, "Viridis")
      labels <- sprintf("%.2f to %.2f", breaks[-6], breaks[-1])
    }
    plot(data$x, data$y, type = "n", asp = 1, xlim = range(qc$x), ylim = rev(range(qc$y)),
         xlab = "x (px)", ylab = "y (px)", main = title)
    if (draw_edges) {
      once <- e[e$from < e$to, ]
      segments(info$x[once$from], info$y[once$from], info$x[once$to], info$y[once$to],
               col = "#A5B3C2", lwd = .5)
    }
    points(data$x, data$y, pch = 16, col = pal[as.integer(group)],
           cex = min(1.2, 42 / sqrt(nrow(qc))))
    usr <- par("usr")
    legend(usr[2], usr[4], legend = labels, col = pal, pch = 16, bty = "n", xpd = NA, cex = .8)
  }
  map(qc, log10(1 + qc$umi), "log10(1 + UMI)")
  map(qc, ifelse(qc$pass, "pass", "excluded"), "QC", TRUE)
  map(info, info$domain, "Expression clusters", TRUE)
  map(info, ifelse(info$in_moran, "largest", "other"), "Neighbor graph", TRUE, TRUE)
  for (g in intersect(genes, rownames(logx))) map(info, as.numeric(logx[g, ]), paste(g, "log expression"))
  message("OK -> ", out)
  invisible(list(spots = info, moran = result, directory = out))
}
