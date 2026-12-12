# 自建一个带表头和压缩矩阵的小型示例 / A miniature headered Visium-format dataset.
local({
  source("03-spatial/visium.R", local = TRUE, encoding = "UTF-8")
  set.seed(316)
  base <- file.path("results", "03-visium")
  dir.create(base, recursive = TRUE, showWarnings = FALSE)
  id <- basename(tempfile("fixture", tmpdir = base))
  outs <- file.path(base, id, "outs")
  mex <- file.path(outs, "filtered_feature_bc_matrix")
  dir.create(mex, recursive = TRUE)
  dir.create(file.path(outs, "spatial"))
  grid <- expand.grid(r = 0:9, c = 0:11)
  loc <- data.frame(barcode = sprintf("spot%03d-1", seq_len(nrow(grid))),
                    in_tissue = 1L, array_row = grid$r, array_col = 2*grid$c + grid$r %% 2)
  loc$pxl_row_in_fullres <- round(loc$array_row * 50 * sqrt(3)) + 200
  loc$pxl_col_in_fullres <- loc$array_col * 50 + 100
  loc$in_tissue[119:120] <- 0L
  write.csv(loc[sample(nrow(loc)), ], file.path(outs, "spatial", "tissue_positions.csv"),
            row.names = FALSE)
  m <- matrix(rpois(100 * 119, lambda = 6), 100)
  m[1:10, loc$array_col[1:119] < 12] <- m[1:10, loc$array_col[1:119] < 12] + 22
  m[, 2] <- 0
  write_gz <- function(file, rows) {
    handle <- gzfile(file.path(mex, file), "wt")
    on.exit(close(handle))
    writeLines(rows, handle)
  }
  write_gz("barcodes.tsv.gz", loc$barcode[1:119])
  write_gz("features.tsv.gz", paste0("Feature", 1:100, "\tSignal", 1:100, "\tGene Expression"))
  ix <- which(m > 0, arr.ind = TRUE)
  write_gz("matrix.mtx.gz", c("%%MatrixMarket matrix coordinate integer general",
                              paste(nrow(m), ncol(m), nrow(ix)), paste(ix[, 1], ix[, 2], m[ix])))
  ans <- run_visium(outs, section = paste0(id, "-demo"),
                    genes = c("Signal1", "Unavailable"), permutations = 199)
  stopifnot(nrow(ans$spots) == 117, max(ans$spots$degree) == 6,
            all(ans$spots$in_moran), ans$moran$I[1] > .4, ans$moran$p[1] <= .05,
            ans$moran$status[2] == "missing", !any(ans$spots$barcode == loc$barcode[2]),
            file.size(file.path(ans$directory, "maps.pdf")) > 1000,
            inherits(try(visium_edges(0, 1), silent = TRUE), "try-error"))
  edge <- visium_edges(c(0, 0, 2), c(0, 2, 8))
  stopifnot(identical(visium_component(edge, 3), c(TRUE, TRUE, FALSE)))
  print(ans$moran)
  message("Fixture / 模拟输入 -> ", outs)
})
