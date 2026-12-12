# Optional adapter for one donor per capture / 可选入口，每个捕获通道仅一名供者。
# Input is a local sample sheet with relative paths from the repository root.
# 路径相对于仓库根目录。隐私数据请留在受保护的本地目录。
read_captures <- function(sheet_path) {
  sheet <- read.csv(sheet_path, colClasses = "character")
  stopifnot(all(c("capture", "donor", "condition", "path") %in% names(sheet)),
            nrow(sheet) > 0, !anyNA(sheet), all(nzchar(unlist(sheet))),
            !anyDuplicated(sheet$capture), !anyDuplicated(sheet$path))
  mats <- lapply(seq_len(nrow(sheet)), function(i) {
    m <- Seurat::Read10X(sheet$path[i], gene.column = 2, strip.suffix = FALSE)
    if (is.list(m)) m <- m[["Gene Expression"]]
    if (is.null(m) || !ncol(m) || anyDuplicated(colnames(m))) stop("Check RNA barcodes / 检查条形码")
    colnames(m) <- paste(sheet$capture[i], colnames(m), sep = ":")
    m
  })
  # Stop on inconsistent reference/order instead of combining mismatched genes.
  # 各库必须使用相同的基因标识和排列顺序。
  stopifnot(all(vapply(mats, function(m) identical(rownames(m), rownames(mats[[1]])), logical(1))))
  raw <- do.call(cbind, mats)
  meta <- sheet[rep(seq_len(nrow(sheet)), vapply(mats, ncol, integer(1))),
                c("capture", "donor", "condition")]
  meta$cell <- colnames(raw)
  rownames(meta) <- meta$cell
  list(raw = raw, meta = meta)
}
