# Miihkinen et al., 2026. https://doi.org/10.1038/s41467-026-78221-5
# Recalculate cluster stability from matched connectivity tables in Fig. 3G.
# 从匹配后的连通度表重算图 3G 的聚类稳定性。
local({
  if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
    previous <- Sys.getlocale("LC_CTYPE")
    Sys.setlocale("LC_CTYPE", "English_United States.utf8")
    on.exit(Sys.setlocale("LC_CTYPE", previous))
  }
  source("02-single-cell/papers/common.R", encoding = "UTF-8", local = TRUE)
  out <- start_case("case1", "arrow")
  path <- fetch_input(
    "https://raw.githubusercontent.com/mitroe/AtlasCompleteness/4ed49afbd63b1fe4874acd4f0d56cbce816edb9c/code/stability_long.parquet",
    "c9e8ede1423e05bbd26d1fd3fb0d8611379a623c321a31257ec987f4957cf7d7", out)
  z <- as.data.frame(arrow::read_parquet(path))
  stopifnot(nrow(z) == 1991060, setequal(z$kind, c("full", "assign", "inter")))
  # Recode sample keys immediately. Export only summary statistics.
  # 立即编码样本键，不输出原始标识。行号对应固定版本按字节排序后的样本。
  ids <- sort(unique(z$sample), method = "radix")
  stopifnot(length(ids) == 12)
  z$sample <- match(z$sample, ids)
  rm(ids)
  selected <- c(2L, 3L, 5L, 6L, 8L, 9L, 12L)   # paper's seven samples / 原文七个样本
  # Each run has a reference graph, a cross-graph and a cluster assignment.
  # 每次抽样有参照图、跨图连通度和匹配记录。键必须包含样本、深度和轮次。
  reference <- z[z$kind == "full" & z$row == z$col, c("sample", "N", "iter", "row", "value")]
  pairs <- z[z$kind == "assign", c("sample", "N", "iter", "row", "col")]
  cross <- z[z$kind == "inter", ]
  key <- function(d, j) {
    stopifnot(all(d$N < 10000), all(d$iter < 100), all(d$row < 100), all(j < 100))
    # Pack nonnegative integer fields into a unique numeric key / 用固定进位编码索引。
    (((d$sample * 1e4 + d$N) * 100 + d$iter) * 100 + d$row) * 100 + j
  }
  cross_key <- key(cross, cross$col)
  ref_key <- key(reference, 0)
  stopifnot(!anyDuplicated(cross_key), !anyDuplicated(ref_key), !anyDuplicated(pairs))
  baseline <- reference$value[match(key(pairs, 0), ref_key)]
  matched <- cross$value[match(key(pairs, pairs$col), cross_key)]
  stopifnot(all(is.finite(baseline)), all(is.finite(matched)), nrow(pairs) == 49967)

  # The published analysis adds a small offset and caps connectivity and ratios at one.
  # 复现作者的零值处理。偏移量取两侧最小正值的平均数，连通度和比值上限均为 1。
  epsilon <- mean(c(min(baseline[baseline > 0]), min(matched[matched > 0])))
  pairs$agreement <- pmin(1, pmin(1, matched + epsilon) / pmin(1, baseline + epsilon))
  d <- pairs[pairs$sample %in% selected, ]
  by_sample <- aggregate(agreement ~ sample + N, d, mean)
  # A second summary gives each subsampling iteration equal weight.
  # 敏感性检查让每次抽样等权，防止匹配簇更多的轮次权重更大。
  by_run <- aggregate(agreement ~ sample + N + iter, d, mean)
  alt <- aggregate(agreement ~ sample + N, by_run, mean)
  names(alt)[3] <- "equal_run_weight"
  scores <- merge(by_sample, alt, by = c("sample", "N"))
  summary <- do.call(rbind, lapply(split(scores, scores$N), function(s) {
    data.frame(cells = s$N[1], samples = nrow(s), median_CA = median(s$agreement),
               min_CA = min(s$agreement), max_CA = max(s$agreement),
               median_CA_equal_runs = median(s$equal_run_weight))
  }))
  summary <- summary[order(summary$cells), ]
  save_csv(summary, "stability.csv")
  focus <- summary[match(c(3000, 4000), summary$cells), ]
  print(focus, row.names = FALSE)
  plot_stability <- function() {
    pdf(file.path(out, "stability.pdf"), width = 8, height = 5)
    on.exit(dev.off())
    par(mar = c(4, 4.5, 3, 1))
    with(summary, {
      plot(cells, median_CA, type = "n", ylim = range(min_CA, max_CA),
           main = "Cluster agreement across available samples",
           xlab = "Cells per subsample", ylab = "Cluster agreement")
      segments(cells, min_CA, cells, max_CA, col = "#A3BBC5", lwd = 3)
      abline(h = 0.95, lty = 2, col = "#B65C32")
      lines(cells, median_CA, type = "b", pch = 16, col = "#065D62", lwd = 2)
      legend("bottomright", c("Median", "Range", "0.95"), lty = c(1,1,2),
             col = c("#065D62", "#A3BBC5", "#B65C32"), bty = "n")
    })
  }
  plot_stability()
  # First check the paper's reported inequality, then the pinned-data fingerprints.
  # 先复核论文的不等式，再核对当前输入版本的精确计算结果。
  finish_case(rbind(
    check_values(c("paper_CA_above_0.95_at_3000", "paper_CA_above_0.95_at_4000"),
                 c(1, 1), as.integer(focus$median_CA > .95), 0),
    check_values(c("n_3000", "n_4000"), c(7, 6), focus$samples, 0),
    check_values(c("median_3000", "median_4000"), c(.966450, .969126), focus$median_CA, 1e-6)
  ))
})
