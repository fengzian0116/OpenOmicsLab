# Check the external outputs requested on the command line. No packages needed.
# 只检查命令行指定的工具输出。无需额外软件包。
local({
  checks <- commandArgs(trailingOnly = TRUE)
  valid <- c("smr", "fusion", "finemap")
  if (!length(checks) || !all(checks %in% valid)) stop("Choose: smr fusion finemap")
  get_data <- function(f) read.table(file.path("results/04-post-gwas/external", f),
                                    header = TRUE, stringsAsFactors = FALSE, quote = "")
  if ("smr" %in% checks) {
    y <- get_data("shared.smr")
    stopifnot(nrow(y) == 1, all(c("b_SMR", "b_eQTL", "b_GWAS", "p_HEIDI",
                                 "nsnp_HEIDI", "p_SMR") %in% names(y)),
              abs(y$b_SMR - y$b_GWAS / y$b_eQTL) < 1e-4,
              is.finite(y$p_HEIDI), y$p_HEIDI >= 0, y$p_HEIDI <= 1,
              y$nsnp_HEIDI >= 3, y$p_SMR < 1e-5)
  }
  if ("fusion" %in% checks) {
    expected <- get_data("expected.tsv")
    x <- get_data("twas.tsv")
    stopifnot(nrow(x) == 3, "TWAS.Z" %in% names(x), setequal(x$ID, expected$ID))
    # FUSION writes three significant digits in this revision.
    # 该版本输出三位有效数字，允许最后一位的舍入误差。
    z <- x$TWAS.Z[match(expected$ID, x$ID)]
    stopifnot(max(abs(z - expected$Z)) < 0.0051)
  }
  if ("finemap" %in% checks) {
    tab <- get_data("toy.snp")
    stopifnot(all(c("rsid", "prob") %in% names(tab)), nrow(tab) == 24,
              setequal(tab$rsid, get_data("toy.z")$rsid),
              all(is.finite(tab$prob) & tab$prob >= 0 & tab$prob <= 1))
    print(head(tab[order(-tab$prob), c("rsid", "prob")]))
  }
  cat("OK:", paste(checks, collapse = ", "), "\n")
})
