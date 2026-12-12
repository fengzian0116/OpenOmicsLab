# All paths start at the repository root. / 在仓库根目录运行所有脚本。
is_demo <- is.null(getOption("openomics.bulk.input"))
out <- function(...) {
  if (is_demo) file.path("results", "01-bulk", ...)
  else file.path("results", "01-bulk", "custom", ...)
}
input <- function(name) {
  if (is_demo) out(name) else file.path(getOption("openomics.bulk.input"), name)
}
dir.create(out(), recursive = TRUE, showWarnings = FALSE)
write_table <- function(x, name) {
  write.csv(x, out(name), row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}
export_matrix <- function(x, name) {
  write_table(data.frame(feature_id = rownames(x), x, check.names = FALSE), name)
}
# Keep leading zeros in IDs and keep headers unchanged. / 保留编号前导零和原始列名。
read_sheet <- function(path) {
  read.csv(path, check.names = FALSE, colClasses = "character", na.strings = c("", "NA"),
           fileEncoding = "UTF-8-BOM", strip.white = TRUE, row.names = NULL)
}
validate_ids <- function(ids) {
  if (!length(ids) || anyNA(ids) || any(trimws(ids) == "") || anyDuplicated(ids))
    stop("Blank or duplicate ID / 编号为空或重复")
  if (any(trimws(ids) != ids)) stop("Spaces around ID / 请去掉编号两侧空格")
}
analysis_formula <- function(s) {
  # A single declared batch has no estimable effect. / 单一批次时不估计批次项。
  if (nlevels(s$batch) > 1L) ~ batch + group else ~ group
}
read_samples <- function(path) {
  s <- read_sheet(path)
  need <- c("sample_id", "batch", "group")
  if (anyDuplicated(names(s)) || !all(need %in% names(s)) || anyNA(s[need]))
    stop("Expected sample_id, batch, group without missing values / 样本表列名或缺失值错误")
  validate_ids(s$sample_id)
  rownames(s) <- s$sample_id
  s$group <- factor(s$group, levels = c("control", "case"))
  s$batch <- factor(s$batch)
  if (anyNA(s$group) || any(table(s$group) < 3L))
    stop("Need >=3 control and >=3 case samples in this lesson / 本课每组至少三个独立样本")
  design <- model.matrix(analysis_formula(s), data = s)
  if (qr(design)$rank != ncol(design) || nrow(design) <= ncol(design))
    stop("Confounded or saturated design / 设计混杂或没有剩余自由度")
  s
}
read_assay <- function(path, s, counts = TRUE) {
  t <- read_sheet(path)
  if (!identical(names(t)[1], "feature_id")) stop("First column must be feature_id / 首列名应是 feature_id")
  validate_ids(t[[1]])
  validate_ids(names(t))
  if (!setequal(names(t)[-1], s$sample_id)) stop("Sample IDs disagree / 请核对样本编号")
  # Reorder by ID, never by position. / 用编号匹配，禁止按原始行序硬拼。
  raw <- as.matrix(t[, s$sample_id, drop = FALSE])
  x <- suppressWarnings(matrix(as.numeric(raw), nrow = nrow(t),
                               dimnames = list(t[[1]], s$sample_id)))
  if (any(is.na(x) & !is.na(raw)) || any(is.infinite(x))) stop("Invalid number / 数值列含非法字符")
  if (counts) {
    if (anyNA(x) || any(x < 0 | x != floor(x) | x > .Machine$integer.max) || any(colSums(x) == 0))
      stop("Need nonnegative integer counts and nonempty libraries / 检查缺失、小数、负值和空文库")
    storage.mode(x) <- "integer"
  }
  x
}
