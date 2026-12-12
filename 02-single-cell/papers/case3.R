# Kim et al., 2026. https://doi.org/10.1038/s41592-026-03295-4
# Fig. 2d-f. Average performance across atlases / 按图谱等权比较四种注释配置。
local({
  if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
    previous <- Sys.getlocale("LC_CTYPE")
    Sys.setlocale("LC_CTYPE", "English_United States.utf8")
    on.exit(Sys.setlocale("LC_CTYPE", previous))
  }
  source("02-single-cell/papers/common.R", encoding = "UTF-8", local = TRUE)
  out <- start_case("case3", "readxl")
  path <- fetch_input(
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-026-03295-4/MediaObjects/41592_2026_3295_MOESM7_ESM.xlsx",
    "56c15755ac40a11bdaf93091a25606eb3a4cf34ff650b210af915da901f37fc6", out)
  # Only aggregate evaluation scores / 仅读取注释模型汇总分数。
  x <- as.data.frame(readxl::read_excel(path, sheet = "Fig. 2d-f"))
  methods <- c("PANGEA", "SingleR", "scType", "scType_Target")
  metrics <- c("accuracy", "ARI")
  check_panel <- function(z) {
    stopifnot(!anyNA(z), length(unique(z$Dataset)) == 13,
              setequal(z$Method, methods), setequal(z$Parameter, metrics),
              all(table(z$Dataset, z$Method, z$Parameter) == 1L),
              all(is.finite(z$Score)), all(z$Score <= 1), all(z$Score >= -1),
              all(z$Score[z$Parameter == "accuracy"] >= 0))
  }
  check_panel(x)
  stopifnot(inherits(try(check_panel(x[-1, ]), silent = TRUE), "try-error"))
  # Unweighted means across datasets, sample standard deviation divided by sqrt(n).
  # 数据集等权。均值标准误按样本标准差除以样本量平方根计算。
  summarize_panel <- function(d) {
    n <- nrow(d)
    leave_one_out <- (sum(d$Score) - d$Score) / (n - 1)
    data.frame(metric = d$Parameter[1], method = d$Method[1], datasets = n,
               average = mean(d$Score), se = sd(d$Score) / sqrt(n),
               omitted_low = min(leave_one_out), omitted_high = max(leave_one_out))
  }
  results <- do.call(rbind, lapply(split(x, interaction(x$Method, x$Parameter)), summarize_panel))
  results <- results[order(match(results$metric, metrics), match(results$method, methods)), ]
  save_csv(results, "benchmark.csv")
  print(results, row.names = FALSE)
  # Additional sensitivity analysis. Pair scores by dataset and metric before subtracting.
  # 额外敏感性分析。同一数据集同一指标下比较，不按表格中的行号相减。
  delta <- do.call(rbind, lapply(metrics, function(metric) {
    d <- x[x$Parameter == metric, ]
    target <- d[d$Method == "PANGEA", ]
    do.call(rbind, lapply(methods[-1], function(m) {
      other <- d[d$Method == m, ]
      v <- target$Score - other$Score[match(target$Dataset, other$Dataset)]
      data.frame(metric = metric, comparator = m, wins = sum(v > 0), ties = sum(v == 0),
                 losses = sum(v < 0), mean_gap = mean(v), min_gap = min(v), max_gap = max(v),
                 min_leave_one_out_gap = min((sum(v) - v)/(length(v) - 1)))
    }))
  }))
  save_csv(delta, "paired-differences.csv")
  draw_scores <- function() {
    pdf(file.path(out, "benchmark.pdf"), width = 10, height = 4.6)
    on.exit(dev.off())
    par(mfrow = c(1, 2), mar = c(4, 7.5, 3, 1.5))
    for (metric in metrics) {
      d <- results[results$metric == metric, ]
      y <- rev(seq_len(nrow(d)))
      plot(d$average, y, xlim = c(0, 1), ylim = c(.5, 4.5), yaxt = "n", ylab = "",
           main = metric, xlab = "Mean and one standard error", pch = 16, col = "#15565E")
      axis(2, at = y, labels = d$method, las = 2, cex.axis = .8)
      segments(d$average - d$se, y, d$average + d$se, y, col = "#15565E", lwd = 2)
    }
  }
  draw_scores()
  # The paper gives the ranking. Numeric checkpoints were computed from the archived table.
  # 正文给出排名。精确核对值由固定版本表格另行计算。
  finish_case(rbind(
    check_values(c("accuracy_highest_PANGEA", "ARI_highest_PANGEA"), c(1, 1),
                 as.integer(vapply(metrics, function(m) {
                   d <- results[results$metric == m, ]
                   d$average[d$method == "PANGEA"] > max(d$average[d$method != "PANGEA"])
                 }, logical(1))), 0),
    check_values(paste(results$metric, results$method, "mean", sep = "_"),
                 c(.938066, .814771, .406421, .569944, .634092, .525987, .408783, .430595),
                 results$average, 1e-6),
    check_values(paste(results$metric, results$method, "SE", sep = "_"),
                 c(.018852, .037974, .064857, .074159, .081338, .063800, .050060, .055642),
                 results$se, 1e-6)
  ))
})
