# Local 10X data, one capture per independent donor / 本地 10X，每位独立供者一个捕获通道。
source("02-single-cell/import-10x.R", encoding = "UTF-8", local = TRUE)

map_captures <- function(sheet, out = "results/02-custom", mt_pattern = "^MT-",
                         min_umi = 500, min_genes = 200, max_mt = 15,
                         dbr = NULL, dbr_sd = NULL, pcs = 15L, resolution = 0.4, qc_only = FALSE) {
  set.seed(211)
  stopifnot(min_umi >= 1, min_genes >= 1, max_mt > 0, max_mt <= 100,
            is.null(dbr) || (length(dbr) == 1 && dbr > 0 && dbr < 1),
            pcs >= 2, pcs == as.integer(pcs), resolution > 0)
  if (file.exists(out)) stop("Choose a fresh output directory / 请使用新的输出目录")
  z <- read_captures(sheet)
  raw <- z$raw
  meta <- z$meta
  donors <- unique(meta[c("donor", "capture", "condition")])
  if (anyDuplicated(donors$donor))
    stop("Repeated donors require a different design / 本入口仅支持每人一个独立文库")
  stopifnot(all(raw@x >= 0), all(is.finite(raw@x)), all(raw@x == round(raw@x)),
            identical(rownames(meta), colnames(raw)), !anyDuplicated(colnames(raw)))
  mt <- grepl(mt_pattern, rownames(raw))
  if (!any(mt) || all(mt)) stop("Check mitochondrial feature pattern / 请核对线粒体基因前缀")
  if (!dir.create(out, recursive = TRUE)) stop("Cannot create directory / 无法创建目录")
  write_table <- function(x, filename) write.csv(x, file.path(out, filename), row.names = FALSE)
  params <- list(mt_pattern = mt_pattern, min_umi = min_umi, min_genes = min_genes,
                 max_mt = max_mt, dbr = dbr, dbr_sd = dbr_sd, pcs = pcs, resolution = resolution)
  dput(params, file.path(out, "settings.txt"))
  meta$umi <- Matrix::colSums(raw)
  meta$genes <- Matrix::colSums(raw > 0)
  meta$mt <- 100 * Matrix::colSums(raw[mt, , drop = FALSE]) / pmax(meta$umi, 1)
  meta$core_pass <- with(meta, umi >= min_umi & genes >= min_genes & mt <= max_mt)
  write_table(meta, "screen.csv")
  # Inspect thresholds per capture before committing to them / 每个捕获通道单独画阈值。
  draw_screen <- function() {
    pdf(file.path(out, "screen.pdf"), width = 10, height = 4)
    on.exit(dev.off())
    par(mfrow = c(1, 3))
    for (id in donors$capture) {
      d <- meta[meta$capture == id, ]
      for (key in c("umi", "genes", "mt")) {
        hist(d[[key]], main = id, breaks = 30, xlab = if (key == "mt") "mt (%)" else key,
             col = "#286A72", border = "white")
        abline(v = c(umi = min_umi, genes = min_genes, mt = max_mt)[key], col = "#B63929", lwd = 2)
      }
    }
  }
  draw_screen()
  if (qc_only) return(invisible(out))

  # Estimate doublets within captures. Leave the count data unchanged.
  # 按捕获通道判断双细胞，不改动原始分子计数。
  ok <- meta$core_pass
  if (any(tapply(ok, meta$capture, sum) < 100))
    stop("Fewer than 100 passing cells in a capture. Review screen.pdf / 至少一个通道初筛后不足 100 个细胞")
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = raw[, ok]))
  dbl <- scDblFinder::scDblFinder(sce, samples = meta$capture[ok], dbr = dbr,
    score = "weighted", dims = 12, dbr.sd = dbr_sd, verbose = FALSE,
    BPPARAM = BiocParallel::SerialParam(RNGseed = 212))
  stopifnot(identical(colnames(dbl), meta$cell[ok]))
  meta$doublet_class <- "not_tested"
  meta$doublet_score <- NA_real_
  meta$doublet_class[ok] <- as.character(dbl$scDblFinder.class)
  meta$doublet_score[ok] <- dbl$scDblFinder.score
  pass <- meta$pass <- ok & meta$doublet_class == "singlet"
  write_table(meta, "qc.csv")
  if (any(tapply(pass, meta$capture, sum) == 0)) stop("Capture lost / 整个通道被过滤")

  # Use a common PC space for graph clustering and UMAP / 在同一主成分空间构建邻域及 UMAP。
  obj <- SeuratObject::CreateSeuratObject(raw[, pass], meta.data = meta[pass, ], project = "Local")
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = min(2000L, nrow(obj)), verbose = FALSE)
  hv <- grep(mt_pattern, SeuratObject::VariableFeatures(obj), invert = TRUE, value = TRUE)
  if (pcs >= min(length(hv), ncol(obj))) stop("Reduce pcs / 请减小主成分数量")
  obj <- Seurat::ScaleData(obj, features = hv, verbose = FALSE)
  obj <- Seurat::RunPCA(obj, features = hv, npcs = pcs, seed.use = 213, verbose = FALSE)
  obj <- Seurat::FindNeighbors(obj, dims = seq_len(pcs), verbose = FALSE)
  obj <- Seurat::FindClusters(obj, resolution = resolution, random.seed = 213, verbose = FALSE)
  obj <- Seurat::RunUMAP(obj, dims = seq_len(pcs), umap.method = "uwot", metric = "cosine",
                         seed.use = 213, verbose = FALSE)
  xy <- SeuratObject::Embeddings(obj, "umap")
  info <- data.frame(obj[[]], UMAP1 = xy[, 1], UMAP2 = xy[, 2])
  write_table(info, "embedding.csv")
  write_table(data.frame(cell = info$cell, label = ""), "labels-template.csv")
  saveRDS(obj, file.path(out, "cells.rds"))
  draw_embedding <- function() {
    pdf(file.path(out, "umap.pdf"), width = 9, height = 6)
    on.exit(dev.off())
    par(mar = c(4, 4, 3, 10))
    for (key in c("seurat_clusters", "donor", "condition")) {
      f <- factor(info[[key]])
      pal <- hcl.colors(nlevels(f), "Dark 3")
      plot(xy, col = pal[f], pch = 16, cex = .45, xlab = "UMAP 1", ylab = "UMAP 2", main = key)
      legend(par("usr")[2], par("usr")[4], legend = levels(f), col = pal, pch = 16,
             xpd = NA, bty = "n", cex = min(0.9, 26 / nlevels(f)))
    }
  }
  draw_embedding()

  # Descriptive marker ranking. Avoid cell-level significance tests.
  # 按簇内外平均对数表达差排序，不做细胞层面的组间显著性检验。
  mat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
  cl <- as.character(info$seurat_clusters)
  stopifnot(identical(colnames(mat), info$cell))
  if (length(unique(cl)) < 2) stop("Only one cluster. Inspect umap.pdf / 仅有一个簇，无法比较")
  markers <- do.call(rbind, lapply(unique(cl), function(k) {
    inside <- mat[, cl == k, drop = FALSE]
    outside <- mat[, cl != k, drop = FALSE]
    delta <- Matrix::rowMeans(inside) - Matrix::rowMeans(outside)
    top <- head(order(delta, decreasing = TRUE), 30)
    data.frame(cluster = k, gene = rownames(mat)[top], mean_log_diff = delta[top],
               fraction_in = Matrix::rowMeans(inside[top, , drop = FALSE] > 0),
               fraction_out = Matrix::rowMeans(outside[top, , drop = FALSE] > 0))
  }))
  write_table(markers, "markers.csv")
  writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
  invisible(out)
}

# Accept independently reviewed labels. Require all passing cells and all original donors.
# 标签须经独立复核。所有通过质控的细胞及原始供者都要有记录。
compare_donors <- function(out, labels, target, reference, test,
                           destination = file.path(out, "contrast"), min_cells = 20L) {
  stopifnot(length(target) == 1, nzchar(target), reference != test, min_cells >= 1)
  obj <- readRDS(file.path(out, "cells.rds"))
  info <- obj[[]]
  raw <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  ann <- read.csv(labels, colClasses = "character")
  if (!all(c("cell", "label") %in% names(ann)) || anyDuplicated(ann$cell) ||
      !setequal(ann$cell, info$cell) || anyNA(ann$label) || any(!nzchar(trimws(ann$label))))
    stop("Match each retained barcode once and supply a label / 每个通过质控的条形码必须有一个标签")
  info$label <- trimws(ann$label[match(info$cell, ann$cell)])
  design <- unique(info[c("donor", "condition")])
  design$condition <- factor(design$condition, levels = c(reference, test))
  stopifnot(!anyNA(design$condition), !anyDuplicated(design$donor),
            all(table(design$condition) >= 2), identical(colnames(raw), info$cell))
  selected <- info[info$label == target, ]
  design$n_cells <- as.integer(table(factor(selected$donor, levels = design$donor)))
  print(design)
  if (any(design$n_cells < min_cells)) stop("Sparse or absent class / 有供者缺少足够的目标细胞")
  pb <- vapply(design$donor, function(id) {
    ids <- selected$cell[selected$donor == id]
    Matrix::rowSums(raw[, ids, drop = FALSE])
  }, numeric(nrow(raw)))
  dimnames(pb) <- list(rownames(raw), design$donor)
  # Unpaired two-group model with no additional covariates / 无额外协变量的两组非配对设计。
  X <- model.matrix(~ condition, design)
  stopifnot(qr(X)$rank == 2L, ncol(X) == 2L)
  y <- edgeR::DGEList(pb)
  keep <- edgeR::filterByExpr(y, design = X)
  if (!any(keep)) stop("No genes passed the expression filter / 没有基因通过表达过滤")
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  y <- edgeR::estimateDisp(y, X, robust = TRUE)
  fit <- edgeR::glmQLFit(y, X, robust = TRUE)
  res <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = 2), n = Inf, adjust.method = "BH")$table
  if (file.exists(destination) || !dir.create(destination, recursive = TRUE))
    stop("Choose a new contrast folder / 请另选新的差异结果目录")
  write.csv(design, file.path(destination, "design.csv"), row.names = FALSE)
  write.csv(data.frame(gene = rownames(pb), pb, check.names = FALSE),
            file.path(destination, "counts.csv"), row.names = FALSE)
  write.csv(data.frame(gene = rownames(res), res), file.path(destination, "de.csv"), row.names = FALSE)
  dput(list(target = target, reference = reference, test = test, min_cells = min_cells),
       file.path(destination, "settings.txt"))
  writeLines(capture.output(sessionInfo()), file.path(destination, "session.txt"))
  invisible(res)
}
