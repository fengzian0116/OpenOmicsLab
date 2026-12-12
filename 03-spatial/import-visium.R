# Classic Visium with headered tissue_positions.csv, not HD or legacy headerless files.
# 适用于经典 Visium 有表头的坐标文件。这里只读取，不套用方格邻接规则。
read_visium_section <- function(outs, section) {
  m <- Seurat::Read10X(file.path(outs, "filtered_feature_bc_matrix"))
  if (is.list(m)) m <- m[["Gene Expression"]]
  loc <- read.csv(file.path(outs, "spatial", "tissue_positions.csv"))
  stopifnot(!is.null(m), ncol(m) > 0, !anyDuplicated(colnames(m)),
            all(c("barcode", "in_tissue", "array_row", "array_col",
                  "pxl_col_in_fullres", "pxl_row_in_fullres") %in% names(loc)),
            !anyDuplicated(loc$barcode), all(colnames(m) %in% loc$barcode))
  # The position file may contain more barcodes than the filtered matrix.
  # 坐标表通常还有组织外点位。用表达矩阵条形码取子集并排序。
  loc <- loc[match(colnames(m), loc$barcode), ]
  stopifnot(!anyNA(loc), all(loc$in_tissue %in% c(0, 1)), identical(loc$barcode, colnames(m)))
  rownames(loc) <- loc$barcode
  xy <- as.matrix(loc[c("pxl_col_in_fullres", "pxl_row_in_fullres")])
  colnames(xy) <- c("x", "y")
  stopifnot(is.numeric(xy), all(is.finite(xy)), !anyDuplicated(xy))
  SpatialExperiment::SpatialExperiment(assays = list(counts = m),
    colData = S4Vectors::DataFrame(loc), spatialCoords = xy, sample_id = section)
}
