source("01-bulk/common.R", encoding = "UTF-8")
if (!is_demo) stop("Only for synthetic inputs / 仅限合成数据")
read_result <- function(name) read.csv(out(paste0(name, ".csv")))
s <- read_result("qc")
d <- read_result("rna_de")
ora <- read_result("ora")
gs <- read_result("gsea")
test <- read_result("held_out")
split <- read_result("split")
stopifnot(nrow(s) == 64L, nrow(d) == 420L, !anyDuplicated(d$feature_id),
          median(d$log2FoldChange[d$feature_id %in% sprintf("G%03d", 1:24)]) > 1,
          median(d$log2FoldChange[d$feature_id %in% sprintf("G%03d", 25:48)]) < -1,
          nrow(read_result("protein_de")) == 159, nrow(read_result("metabolite_de")) == 99,
          ora$overlap[ora$set == "Set_A"] >= 15,
          gs$NES[gs$pathway == "Set_B"] < 0, nrow(read_result("gsva")) == 6,
          nrow(test) == 16, setequal(test$sample_id, split$sample_id[split$inner_fold == 0]),
          !any(test$sample_id %in% split$sample_id[split$inner_fold > 0]),
          nrow(read_result("membership")) == 420, nrow(read_result("modules")) > 0)

# Negative tests with temporary copies, leaving generated inputs intact.
# 临时构造错误样本，不触碰生成的原始数据。
test_errors <- function() {
  tmp <- tempfile(tmpdir = out(), fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  expect_error <- function(expr) stopifnot(inherits(try(expr, silent = TRUE), "try-error"))
  s <- read_samples(input("samples.csv"))
  bad <- s
  bad$batch <- bad$group
  write.csv(bad, tmp, row.names = FALSE)
  expect_error(read_samples(tmp))
  bad$batch <- "A"
  write.csv(bad, tmp, row.names = FALSE)
  one_batch <- read_samples(tmp)
  stopifnot(ncol(model.matrix(analysis_formula(one_batch), one_batch)) == 2L)
  m <- read_result("counts")
  m[1, 2] <- 1.5
  write.csv(m, tmp, row.names = FALSE)
  expect_error(read_assay(tmp, s))
  expect_error(validate_ids(c("a", "a")))
}
test_errors()
